#!/usr/bin/env python3
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import gzip
import io
from itertools import groupby
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def find_sort():
    for candidate in ["gsort", "sort"]:
        executable = shutil.which(candidate)
        if executable:
            result = subprocess.run(
                [executable, "--version"], text=True, capture_output=True,
            )
            if result.returncode == 0 and "GNU" in result.stdout:
                return executable
    raise ValueError("GNU sort is required (install coreutils; gsort on macOS)")


def sort_track(filename, destination, sorter, threads, memory, scratch):
    paths = set()
    command = [
        sorter, "--parallel", str(threads), "--buffer-size", memory,
        "--temporary-directory", str(scratch), "--unique",
        "--compress-program", "gzip",
        "--field-separator", "\t", "-k1,1", "-k2,2n", "-k3,3n", "-k4,4",
    ]
    with open(destination, "wb") as out, tempfile.TemporaryFile() as errors, subprocess.Popen(
        ["gzip", "-1", "-c"], stdin=subprocess.PIPE, stdout=out, stderr=errors,
    ) as compressor:
        with subprocess.Popen(
            command, stdin=subprocess.PIPE, stdout=compressor.stdin, stderr=errors,
            env={**os.environ, "LC_ALL": "C"},
        ) as process:
            compressor.stdin.close()
            try:
                with open(filename, "rb") as raw:
                    stream = (
                        gzip.GzipFile(fileobj=raw)
                        if raw.peek(2).startswith(b"\x1f\x8b") else raw
                    )
                    with io.TextIOWrapper(stream, encoding="utf-8") as tracks:
                        for number, line in enumerate(tracks, 1):
                            if not line.endswith("\n"):
                                raise ValueError(
                                    f"{filename}:{number}: incomplete row (missing newline)"
                                )
                            fields = line.rstrip("\r\n").split("\t")
                            if len(fields) != 4 or not fields[0] or not fields[3]:
                                raise ValueError(
                                    f"{filename}:{number}: expected four nonempty BED fields"
                                )
                            try:
                                start, end = int(fields[1]), int(fields[2])
                            except ValueError as error:
                                raise ValueError(
                                    f"{filename}:{number}: invalid BED coordinates"
                                ) from error
                            if start < 0 or end - start != 2:
                                raise ValueError(
                                    f"{filename}:{number}: expected a two-base CpG interval"
                                )
                            paths.add(fields[0])
                            process.stdin.write(
                                f"{fields[0]}\t{start}\t{end}\t{fields[3]}\n".encode("utf-8")
                            )
                process.stdin.close()
                status = process.wait()
                compression_status = compressor.wait()
                if status or compression_status:
                    errors.seek(0)
                    raise ValueError(
                        f"GNU sort failed or gzip compression failed: "
                        f"{errors.read().decode(errors='replace')}"
                    )
            except BaseException as error:
                try:
                    process.stdin.close()
                except BrokenPipeError:
                    pass
                if process.poll() is None:
                    process.terminate()
                process.wait()
                if compressor.poll() is None:
                    compressor.terminate()
                compressor.wait()
                if isinstance(error, BrokenPipeError):
                    errors.seek(0)
                    raise ValueError(
                        f"GNU sort failed: {errors.read().decode(errors='replace')}"
                    ) from error
                raise
    return paths


def coordinate_groups(track):
    def records():
        for line in track:
            path, start, end, motif = line.rstrip("\n").split("\t")
            yield (path, int(start), int(end)), motif

    for coordinate, rows in groupby(records(), key=lambda row: row[0]):
        yield coordinate, [row[1] for row in rows]


def compare(left, right, output, temp_dir=None, threads=4, sort_memory="1G"):
    output = Path(output)
    if output.exists():
        raise ValueError(f"Output directory already exists: {output}")
    sorter = find_sort()
    with tempfile.TemporaryDirectory(dir=temp_dir, prefix="compare-cpg-") as work:
        work = Path(work)
        sorted_tracks = [work / "left.bed.gz", work / "right.bed.gz"]
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = [
                pool.submit(
                    sort_track, source, destination, sorter,
                    max(1, threads // 2), sort_memory, work,
                )
                for source, destination in zip([left, right], sorted_tracks)
            ]
            path_sets = [job.result() for job in jobs]
        common_paths = path_sets[0] & path_sets[1]
        if not common_paths:
            raise ValueError("No common paths with CpG records; check path naming and inputs")

        # Stage results beside the destination so publication is a single rename.
        output.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".compare-cpg-", dir=output.parent) as stage:
            stage = Path(stage)
            counts = {}
            with ExitStack() as stack:
                files = {}
                for name in [
                    "shared.tsv", "left_only.bed", "right_only.bed",
                    "left_uncompared.bed", "right_uncompared.bed",
                ]:
                    files[name] = stack.enter_context(open(stage / name, "w", encoding="utf-8"))
                    counts[name] = 0
                files["shared.tsv"].write("path\tstart\tend\tleft_cpg\tright_cpg\n")
                inputs = [
                    coordinate_groups(stack.enter_context(gzip.open(path, "rt", encoding="utf-8")))
                    for path in sorted_tracks
                ]
                current = [next(track, None) for track in inputs]
                while any(row is not None for row in current):
                    if all(row is not None for row in current) and current[0][0] == current[1][0]:
                        coordinate = current[0][0]
                        prefix = "\t".join(str(value) for value in coordinate)
                        for left_id in current[0][1]:
                            for right_id in current[1][1]:
                                files["shared.tsv"].write(f"{prefix}\t{left_id}\t{right_id}\n")
                                counts["shared.tsv"] += 1
                        current = [next(track, None) for track in inputs]
                    else:
                        side = (
                            0 if current[1] is None
                            or (current[0] is not None and current[0][0] < current[1][0])
                            else 1
                        )
                        coordinate, identifiers = current[side]
                        label = "left" if side == 0 else "right"
                        category = "only" if coordinate[0] in common_paths else "uncompared"
                        name = f"{label}_{category}.bed"
                        prefix = "\t".join(str(value) for value in coordinate)
                        for identifier in identifiers:
                            files[name].write(f"{prefix}\t{identifier}\n")
                            counts[name] += 1
                        current[side] = next(inputs[side], None)
            if output.exists():
                raise ValueError(f"Output directory already exists: {output}")
            stage.rename(output)
        print(f"common paths with CpG records: {len(common_paths)}", file=sys.stderr)
        for name, count in counts.items():
            print(f"{name}: {count}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(
        description="Compare CpG tracks exactly using parallel GNU sort and a streaming merge join.",
    )
    parser.add_argument("left", type=Path, help="First GFA_paths.bed[.gz]")
    parser.add_argument("right", type=Path, help="Second GFA_paths.bed[.gz]")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--temp-dir", type=Path, help="Scratch directory for external sorting")
    parser.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 2),
                        help="Sort CPU budget, divided between two concurrent sorts (default: up to 8)")
    parser.add_argument("--sort-memory", default="1G",
                        help="GNU sort memory budget per input, e.g. 8G (default: 1G)")
    args = parser.parse_args()
    if args.threads < 2:
        parser.error("--threads must be at least 2")
    try:
        compare(args.left, args.right, args.out, args.temp_dir, args.threads, args.sort_memory)
    except (ValueError, OSError, EOFError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
