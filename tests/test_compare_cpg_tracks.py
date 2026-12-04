import gzip
import os
import random
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "module/resources/usr/bin/compare_cpg_tracks.py"


class CompareCpgTracksTests(unittest.TestCase):
    def run_comparison(self, left, right, directory, env=None):
        left_file = directory / "left.bed"
        left_file.write_text(left)
        right_file = directory / "right.bed.gz"
        data = right.encode()
        right_file.write_bytes(gzip.compress(data[:20]) + gzip.compress(data[20:]))
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(left_file), str(right_file),
             "--out", str(directory / "comparison"), "--temp-dir", str(directory),
             "--threads", "2", "--sort-memory", "32K"],
            text=True, capture_output=True, env=env,
        )

    def test_coordinates_ignore_ids_and_preserve_ambiguous_crosswalks(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            result = self.run_comparison(
                "sample#1#chr1\t30\t32\t3,0,+\n"
                "GRCh38#0#chr1\t10\t12\t1,0,+\n"
                "sample#1#chr1\t10\t12\t1,0,+\n"
                "sample#1#chr1\t10\t12\t1,0,+\n"
                "sample#1#chr1\t20\t22\t>1 >2\n"
                "sample#2#chr1\t10\t12\t1,0,+\n"
                "sample#1#chr1\t20\t22\t9,0,+\n",
                "sample#1#chr1\t20\t22\t100,0,+\n"
                "sample#1#chr1\t10\t12\t101,0,+\n"
                "sample#1#chr1\t40\t42\t102,0,+\n"
                "CHM13#0#chr1\t10\t12\t101,0,+\n"
                "sample#2#chr1\t11\t13\t103,0,+\n",
                directory,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            output = directory / "comparison"
            self.assertEqual((output / "shared.tsv").read_text(),
                             "path\tstart\tend\tleft_cpg\tright_cpg\n"
                             "sample#1#chr1\t10\t12\t1,0,+\t101,0,+\n"
                             "sample#1#chr1\t20\t22\t9,0,+\t100,0,+\n"
                             "sample#1#chr1\t20\t22\t>1 >2\t100,0,+\n")
            self.assertEqual((output / "left_only.bed").read_text(),
                             "sample#1#chr1\t30\t32\t3,0,+\n"
                             "sample#2#chr1\t10\t12\t1,0,+\n")
            self.assertEqual((output / "right_only.bed").read_text(),
                             "sample#1#chr1\t40\t42\t102,0,+\n"
                             "sample#2#chr1\t11\t13\t103,0,+\n")
            self.assertEqual((output / "left_uncompared.bed").read_text(),
                             "GRCh38#0#chr1\t10\t12\t1,0,+\n")
            self.assertEqual((output / "right_uncompared.bed").read_text(),
                             "CHM13#0#chr1\t10\t12\t101,0,+\n")

    def test_invalid_inputs_do_not_create_output(self):
        for left, right, message in [
            ("p\t1\t3\ta", "p\t1\t3\tb\n", "incomplete row"),
            ("p\t1\t4\ta\n", "p\t1\t3\tb\n", "two-base"),
            ("p\tbad\t3\ta\n", "p\t1\t3\tb\n", "invalid BED"),
            ("p\t1\t3\n", "p\t1\t3\tb\n", "four nonempty"),
            ("p\t1\t3\ta\n", "q\t1\t3\tb\n", "No common paths"),
        ]:
            with self.subTest(message=message), tempfile.TemporaryDirectory() as work:
                directory = Path(work)
                result = self.run_comparison(left, right, directory)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertFalse((directory / "comparison").exists())

    def test_existing_outputs_are_not_overwritten(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            output = directory / "comparison"
            output.mkdir()
            sentinel = output / "shared.tsv"
            sentinel.write_text("keep\n")
            result = self.run_comparison("p\t1\t3\ta\n", "p\t1\t3\tb\n", directory)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("already exists", result.stderr)
            self.assertEqual(sentinel.read_text(), "keep\n")

    def test_truncated_gzip_is_rejected(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            left = directory / "left.bed.gz"
            right = directory / "right.bed"
            left.write_bytes(gzip.compress(b"p\t1\t3\ta\n")[:-4])
            right.write_text("p\t1\t3\tb\n")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(left), str(right),
                 "--out", str(directory / "comparison")],
                text=True, capture_output=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Error:", result.stderr)
            self.assertFalse((directory / "comparison").exists())

    def test_external_merge_matches_set_join_with_spilled_unsorted_inputs(self):
        rng = random.Random(12)
        left = {
            ("common", i * 2, i * 2 + 2, f"left{i}")
            for i in range(5000) if i % 3
        }
        right = {
            ("common", i * 2, i * 2 + 2, f"right{i}")
            for i in range(5000) if i % 5
        }
        left.update({("common", 20, 22, "alternate"), ("left-path", 0, 2, "l")})
        right.update({("common", 20, 22, "alternate"), ("right-path", 0, 2, "r")})

        def shuffled(rows):
            rows = list(rows) * 2
            rng.shuffle(rows)
            return "".join("\t".join(map(str, row)) + "\n" for row in rows)

        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            tools = directory / "tools"
            tools.mkdir()
            compressor = tools / "gzip"
            log = directory / "compression.log"
            compressor.write_text(
                "#!/bin/sh\n"
                f"printf '%s\\n' \"$*\" >> {shlex.quote(str(log))}\n"
                f"exec {shlex.quote(shutil.which('gzip'))} \"$@\"\n"
            )
            compressor.chmod(0o755)
            result = self.run_comparison(
                shuffled(left), shuffled(right), directory,
                env={**os.environ, "PATH": str(tools) + os.pathsep + os.environ["PATH"]},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            calls = log.read_text().splitlines()
            self.assertIn("", calls)
            self.assertIn("-d", calls)
            self.assertEqual(calls.count("-1 -c"), 2)
            output = directory / "comparison"
            right_by_coord = {}
            for path, start, end, motif in right:
                right_by_coord.setdefault((path, start, end), set()).add(motif)
            expected_shared = sorted(
                (path, start, end, motif, other)
                for path, start, end, motif in left
                for other in right_by_coord.get((path, start, end), [])
            )
            expected_text = "path\tstart\tend\tleft_cpg\tright_cpg\n" + "".join(
                "\t".join(map(str, row)) + "\n" for row in expected_shared
            )
            self.assertEqual((output / "shared.tsv").read_text(), expected_text)
            for label, rows, others in [("left", left, right), ("right", right, left)]:
                other_coordinates = {row[:3] for row in others}
                for category in ["only", "uncompared"]:
                    expected = sorted(
                        row for row in rows
                        if (row[0] == "common" and row[:3] not in other_coordinates
                            if category == "only" else row[0] != "common")
                    )
                    self.assertEqual(
                        (output / f"{label}_{category}.bed").read_text(),
                        "".join("\t".join(map(str, row)) + "\n" for row in expected),
                    )

    def test_sort_failure_is_reported_without_publishing(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            graph = directory / "track.bed"
            graph.write_text("p\t1\t3\ta\n")
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(graph), str(graph),
                 "--out", str(directory / "comparison"), "--sort-memory", "invalid"],
                text=True, capture_output=True, timeout=30,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("GNU sort failed", result.stderr)
            self.assertFalse((directory / "comparison").exists())

    def test_sorted_track_compression_failure_is_not_published(self):
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            tools = directory / "tools"
            tools.mkdir()
            compressor = tools / "gzip"
            compressor.write_text(
                "#!/bin/sh\n"
                'if [ "$1" = "-1" ]; then echo "compression failed" >&2; exit 1; fi\n'
                f"exec {shlex.quote(shutil.which('gzip'))} \"$@\"\n"
            )
            compressor.chmod(0o755)
            result = self.run_comparison(
                "p\t1\t3\ta\n", "p\t1\t3\tb\n", directory,
                env={**os.environ, "PATH": str(tools) + os.pathsep + os.environ["PATH"]},
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("compression failed", result.stderr)
            self.assertFalse((directory / "comparison").exists())


if __name__ == "__main__":
    unittest.main()
