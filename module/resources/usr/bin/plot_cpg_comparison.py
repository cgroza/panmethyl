#!/usr/bin/env python3
import argparse
from contextlib import ExitStack
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from compare_cpg_tracks import find_sort


def sort_column(source, column, destination, sorter, temp_dir, threads, memory):
    with destination.open("wb") as out, tempfile.TemporaryFile() as errors:
        with subprocess.Popen(
            [sorter, "-u", "--compress-program=gzip", "--parallel", str(threads),
             "-S", memory, "-T", str(temp_dir)],
            stdin=subprocess.PIPE, stdout=out, stderr=errors,
            env={**os.environ, "LC_ALL": "C"},
        ) as process:
            try:
                with open(source, "rb") as raw:
                    stream = (
                        gzip.GzipFile(fileobj=raw)
                        if raw.peek(2).startswith(b"\x1f\x8b") else raw
                    )
                    with ExitStack() as stack:
                        if stream is not raw:
                            stack.enter_context(stream)
                        if source.name.startswith("shared.tsv"):
                            header = next(stream, b"")
                            if header != b"path\tstart\tend\tleft_cpg\tright_cpg\n":
                                raise ValueError(f"{source}: invalid shared TSV header")
                        for number, line in enumerate(stream, 1):
                            if not line.endswith(b"\n"):
                                raise ValueError(f"{source}:{number}: incomplete row")
                            fields = line.rstrip(b"\r\n").split(b"\t")
                            expected = 5 if source.name.startswith("shared.tsv") else 4
                            if len(fields) != expected or not fields[column]:
                                raise ValueError(f"{source}:{number}: invalid comparison row")
                            process.stdin.write(fields[column] + b"\n")
                process.stdin.close()
                if process.wait():
                    errors.seek(0)
                    raise ValueError(f"GNU sort failed: {errors.read().decode(errors='replace')}")
            except BaseException as error:
                try:
                    process.stdin.close()
                except BrokenPipeError:
                    pass
                if process.poll() is None:
                    process.terminate()
                process.wait()
                if isinstance(error, BrokenPipeError):
                    errors.seek(0)
                    raise ValueError(f"GNU sort failed: {errors.read().decode(errors='replace')}") from error
                raise


def generate_ids(directory, temp_dir=None, threads=8, sort_memory="16G"):
    names = [f"{side}_{kind}.ids" for side in ["left", "right"]
             for kind in ["shared", "unmatched"]]
    for name in names:
        if (directory / name).exists() or (directory / (name + ".gz")).exists():
            raise ValueError("ID lists already exist; use --use-existing-ids or remove stale lists")
    shared = find_ids(directory, "shared.tsv")
    only = [find_ids(directory, f"{side}_only.bed") for side in ["left", "right"]]
    sorter = find_sort()
    with tempfile.TemporaryDirectory(dir=temp_dir, prefix="plot-cpg-sort-") as scratch:
        with tempfile.TemporaryDirectory(dir=directory, prefix=".cpg-ids-") as stage:
            stage = Path(stage)
            for side, column, source in zip(["left", "right"], [3, 4], only):
                shared_ids = stage / f"{side}_shared.ids"
                candidates = Path(scratch) / f"{side}_candidates.ids"
                sort_column(shared, column, shared_ids, sorter, scratch, threads, sort_memory)
                sort_column(source, 3, candidates, sorter, scratch, threads, sort_memory)
                shared_stream = read_ids(shared_ids)
                try:
                    shared_id = next(shared_stream, None)
                    with (stage / f"{side}_unmatched.ids").open("wb") as out:
                        for identifier in read_ids(candidates):
                            while shared_id is not None and shared_id < identifier:
                                shared_id = next(shared_stream, None)
                            if identifier != shared_id:
                                out.write(identifier + b"\n")
                finally:
                    shared_stream.close()
            for name in names:
                (stage / name).rename(directory / name)


def read_ids(filename):
    with open(filename, "rb") as raw:
        stream = gzip.GzipFile(fileobj=raw) if raw.peek(2).startswith(b"\x1f\x8b") else raw
        previous = None
        for number, line in enumerate(stream, 1):
            if not line.endswith(b"\n"):
                raise ValueError(f"{filename}:{number}: incomplete ID row")
            identifier = line.rstrip(b"\r\n")
            if not identifier:
                raise ValueError(f"{filename}:{number}: empty ID")
            if previous is not None and identifier < previous:
                raise ValueError(f"{filename}:{number}: IDs must be sorted with LC_ALL=C")
            if identifier != previous:
                yield identifier
            previous = identifier


def count_graph(shared_file, unmatched_file):
    counts = [0, 0]
    with ExitStack() as stack:
        streams = [read_ids(shared_file), read_ids(unmatched_file)]
        for stream in streams:
            stack.callback(stream.close)
        current = [next(stream, None) for stream in streams]
        while any(value is not None for value in current):
            if current[0] is not None and current[0] == current[1]:
                raise ValueError(
                    "A CpG ID occurs in both shared and unmatched lists: "
                    + current[0].decode("utf-8", errors="replace")
                )
            side = (
                0 if current[1] is None
                or (current[0] is not None and current[0] < current[1]) else 1
            )
            counts[side] += 1
            current[side] = next(streams[side], None)
    return counts


def find_ids(directory, name):
    plain = directory / name
    compressed = directory / (name + ".gz")
    if plain.exists() and compressed.exists():
        raise ValueError(f"Both {plain} and {compressed} exist; keep only the intended input")
    if plain.exists():
        return plain
    if compressed.exists():
        return compressed
    raise ValueError(f"Missing {plain} or {compressed}")


def main():
    parser = argparse.ArgumentParser(
        description="Generate deduplicated graph CpG ID lists from comparison outputs and plot counts.",
    )
    parser.add_argument("directory", type=Path, help="Comparison directory containing shared.tsv and left/right_only.bed (optionally .gz)")
    parser.add_argument("--use-existing-ids", action="store_true",
                        help="Skip generation and use existing sorted .ids[.gz] lists")
    parser.add_argument("--temp-dir", type=Path, default=Path(tempfile.gettempdir()),
                        help="Scratch directory for external sort")
    parser.add_argument("--threads", type=int, default=8, help="GNU sort threads (default: 8)")
    parser.add_argument("--sort-memory", default="16G", help="Sort memory per sequential sort (default: 16G)")
    parser.add_argument("--left-label", default="GRCh38-based")
    parser.add_argument("--right-label", default="CHM13-based")
    parser.add_argument("--out", type=Path, default=Path("cpg_comparison.png"),
                        help="Plot filename (.png, .pdf, or .svg); also writes .counts.tsv")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    counts_file = args.out.with_suffix(".counts.tsv")
    try:
        if args.out.suffix.lower() not in {".png", ".pdf", ".svg"}:
            raise ValueError("--out must end in .png, .pdf, or .svg")
        if args.out.exists() or counts_file.exists():
            raise ValueError("Plot or counts output already exists")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.ticker import FuncFormatter

        if not args.use_existing_ids:
            generate_ids(args.directory, args.temp_dir, args.threads, args.sort_memory)
        counts = [
            count_graph(
                find_ids(args.directory, f"{side}_shared.ids"),
                find_ids(args.directory, f"{side}_unmatched.ids"),
            )
            for side in ["left", "right"]
        ]
        labels = [args.left_label, args.right_label]
        shared = [row[0] for row in counts]
        unmatched = [row[1] for row in counts]
        fig, ax = plt.subplots(figsize=(8, 6))
        shared_bars = ax.bar(labels, shared, label="Shared", color="#4477AA", width=0.55)
        unmatched_bars = ax.bar(
            labels, unmatched, bottom=shared, label="Unmatched (candidate unique)",
            color="#EE7733", width=0.55,
        )
        for bars, values in [(shared_bars, shared), (unmatched_bars, unmatched)]:
            ax.bar_label(bars, labels=[f"{value:,}" if value else "" for value in values],
                         label_type="center", fontsize=9)
        ax.set_ylabel("Unique graph CpG IDs")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value / 1e6:g}M"))
        ax.set_title("CpG correspondence between pangenomes")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), frameon=False)
        ax.margins(y=0.2)
        fig.text(
            0.5, 0.02,
            "Shared: at least one matching path occurrence. Unmatched: no match on compared paths.\n"
            "Not proof of graph-wide absence; uncompared-only and unexported IDs are excluded.\n"
            "Shared ID counts can differ between graphs due to split/merge correspondences.",
            ha="center", fontsize=8,
        )
        fig.tight_layout(rect=(0, 0.12, 1, 1))
        fig.savefig(args.out, dpi=200)
        plt.close(fig)
        with counts_file.open("w") as out:
            out.write("side\tgraph\tshared_cpg_ids\tunmatched_cpg_ids\n")
            for side, label, row in zip(["left", "right"], labels, counts):
                out.write(f"{side}\t{label}\t{row[0]}\t{row[1]}\n")
        print(f"Wrote {args.out} and {counts_file}")
    except ImportError:
        parser.exit(1, "Error: matplotlib is required; install with python3 -m pip install matplotlib\n")
    except (ValueError, OSError, EOFError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
