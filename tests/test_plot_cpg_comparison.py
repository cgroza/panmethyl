import gzip
import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


SCRIPT = Path(__file__).resolve().parents[1] / "module/resources/usr/bin/plot_cpg_comparison.py"
spec = importlib.util.spec_from_file_location("plot_cpg_comparison", SCRIPT)
plot = importlib.util.module_from_spec(spec)
with patch.object(sys, "path", [str(SCRIPT.parent), *sys.path]):
    spec.loader.exec_module(plot)


class PlotCpgComparisonTests(unittest.TestCase):
    def test_counts_deduplicate_and_validate_categories(self):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            shared = work / "shared.ids"
            unmatched = work / "unmatched.ids.gz"
            shared.write_text("a\na\nc\n")
            with gzip.open(unmatched, "wt") as out:
                out.write("b\nb\nd\n")
            self.assertEqual(plot.count_graph(shared, unmatched), [2, 2])
            with gzip.open(unmatched, "wt") as out:
                out.write("c\n")
            with self.assertRaisesRegex(ValueError, "both shared and unmatched"):
                plot.count_graph(shared, unmatched)
            shared.write_text("c\na\n")
            with self.assertRaisesRegex(ValueError, "sorted"):
                list(plot.read_ids(shared))
            shared.write_text("a")
            with self.assertRaisesRegex(ValueError, "incomplete"):
                list(plot.read_ids(shared))

    @unittest.skipUnless(importlib.util.find_spec("matplotlib"), "matplotlib is not installed")
    def test_plot_and_counts_with_compressed_ids(self):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            for name, data in [
                ("left_shared", "a\nb\n"), ("left_unmatched", "c\n"),
                ("right_shared", "x\n"), ("right_unmatched", ""),
            ]:
                with gzip.open(work / f"{name}.ids.gz", "wt") as out:
                    out.write(data)
            output = work / "comparison.svg"
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(work), "--use-existing-ids",
                 "--out", str(output)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("<svg", output.read_text())
            self.assertIn("Unmatched (candidate unique)", output.read_text())
            self.assertEqual(output.with_suffix(".counts.tsv").read_text(),
                             "side\tgraph\tshared_cpg_ids\tunmatched_cpg_ids\n"
                             "left\tGRCh38-based\t2\t1\n"
                             "right\tCHM13-based\t1\t0\n")

    def test_generate_ids_sorts_deduplicates_and_subtracts_shared(self):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            with gzip.open(work / "shared.tsv.gz", "wt") as out:
                out.write(
                    "path\tstart\tend\tleft_cpg\tright_cpg\n"
                    "p\t1\t3\tb\ty\np\t2\t4\ta\tx\np\t3\t5\tb\tx\n"
                )
            (work / "left_only.bed").write_text(
                "p\t0\t2\tz\np\t1\t3\tb\np\t2\t4\tz\np\t3\t5\tc\n"
            )
            with gzip.open(work / "right_only.bed.gz", "wt") as out:
                out.write("p\t1\t3\ty\np\t2\t4\tw\np\t3\t5\tw\n")
            plot.generate_ids(work, work, threads=2, sort_memory="32K")
            for name, expected in [
                ("left_shared", "a\nb\n"), ("right_shared", "x\ny\n"),
                ("left_unmatched", "c\nz\n"), ("right_unmatched", "w\n"),
            ]:
                self.assertEqual((work / f"{name}.ids").read_text(), expected)
            with self.assertRaisesRegex(ValueError, "already exist"):
                plot.generate_ids(work, work)

    @unittest.skipUnless(importlib.util.find_spec("matplotlib"), "matplotlib is not installed")
    def test_comparison_outputs_to_plot_in_one_command(self):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            with gzip.open(work / "shared.tsv.gz", "wt") as out:
                out.write("path\tstart\tend\tleft_cpg\tright_cpg\np\t1\t3\ta\tb\n")
            for side in ["left", "right"]:
                with gzip.open(work / f"{side}_only.bed.gz", "wt") as out:
                    out.write("p\t3\t5\tc\n")
            output = work / "plot.png"
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(work), "--out", str(output),
                 "--temp-dir", str(work), "--sort-memory", "32K"],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG"))
            self.assertEqual((work / "left_unmatched.ids").read_text(), "c\n")

    def test_failed_generation_does_not_publish_id_lists(self):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            (work / "shared.tsv").write_text("wrong header\n")
            for side in ["left", "right"]:
                (work / f"{side}_only.bed").write_text("")
            with self.assertRaisesRegex(ValueError, "header"):
                plot.generate_ids(work, work, sort_memory="32K")
            self.assertEqual(list(work.glob("*.ids")), [])


if __name__ == "__main__":
    unittest.main()
