#!/usr/bin/env python3
import argparse
import csv
from contextlib import ExitStack
import gzip
from pathlib import Path
import sys
import tempfile

def shared_identifiers(filename):
    identifiers = [set(), set()]
    with open(filename, "rb") as raw, ExitStack() as stack:
        stream = raw
        if raw.peek(2).startswith(b"\x1f\x8b"):
            stream = stack.enter_context(gzip.GzipFile(fileobj=raw))
        if next(stream, b"") != b"path\tstart\tend\tleft_cpg\tright_cpg\n":
            raise ValueError(f"{filename}: invalid shared TSV header")
        for number, line in enumerate(stream, 2):
            if not line.endswith(b"\n"):
                raise ValueError(f"{filename}:{number}: incomplete row")
            fields = line.rstrip(b"\r\n").split(b"\t")
            if len(fields) != 5 or not fields[3] or not fields[4]:
                raise ValueError(f"{filename}:{number}: invalid comparison row")
            for index, identifier in zip(identifiers, fields[3:]):
                index.add(identifier)
    return identifiers


def unmatched_ids(filename, shared):
    identifiers = set()
    with open(filename, "rb") as raw, ExitStack() as stack:
        stream = raw
        if raw.peek(2).startswith(b"\x1f\x8b"):
            stream = stack.enter_context(gzip.GzipFile(fileobj=raw))
        for number, line in enumerate(stream, 1):
            if not line.endswith(b"\n"):
                raise ValueError(f"{filename}:{number}: incomplete row")
            fields = line.rstrip(b"\r\n").split(b"\t")
            if len(fields) != 4 or not fields[3]:
                raise ValueError(f"{filename}:{number}: invalid comparison row")
            if fields[3] not in shared:
                identifiers.add(fields[3])
    return identifiers


def generate_ids(directory):
    names = [f"{side}_{kind}.ids" for side in ["left", "right"]
             for kind in ["shared", "unmatched"]]
    for name in names:
        if (directory / name).exists() or (directory / (name + ".gz")).exists():
            raise ValueError("ID lists already exist; use --use-existing-ids or remove stale lists")
    shared = find_ids(directory, "shared.tsv")
    only = [find_ids(directory, f"{side}_only.bed") for side in ["left", "right"]]
    shared_ids = shared_identifiers(shared)
    counts = []
    with tempfile.TemporaryDirectory(dir=directory, prefix=".cpg-ids-") as stage:
        stage = Path(stage)
        for side, index, source in zip(["left", "right"], shared_ids, only):
            unmatched = unmatched_ids(source, index)
            counts.append([len(index), len(unmatched)])
            for kind, identifiers in [("shared", index), ("unmatched", unmatched)]:
                with (stage / f"{side}_{kind}.ids").open("wb") as out:
                    for identifier in identifiers:
                        out.write(identifier + b"\n")
            unmatched.clear()
            index.clear()
        for name in names:
            (stage / name).rename(directory / name)
    return counts


def read_ids(filename):
    with open(filename, "rb") as raw, ExitStack() as stack:
        stream = raw
        if raw.peek(2).startswith(b"\x1f\x8b"):
            stream = stack.enter_context(gzip.GzipFile(fileobj=raw))
        for number, line in enumerate(stream, 1):
            if not line.endswith(b"\n"):
                raise ValueError(f"{filename}:{number}: incomplete ID row")
            identifier = line.rstrip(b"\r\n")
            if not identifier:
                raise ValueError(f"{filename}:{number}: empty ID")
            yield identifier


def count_graph(shared_file, unmatched_file):
    shared = set(read_ids(shared_file))
    unmatched = set(read_ids(unmatched_file))
    overlap = next((identifier for identifier in unmatched if identifier in shared), None)
    if overlap is not None:
        raise ValueError(
            "A CpG ID occurs in both shared and unmatched lists: "
            + overlap.decode("utf-8", errors="replace")
        )
    return [len(shared), len(unmatched)]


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


def load_counts(filename):
    rows = {}
    with filename.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["side", "graph", "shared_cpg_ids", "unmatched_cpg_ids"]:
            raise ValueError(f"{filename}: invalid counts TSV header")
        for row in reader:
            side = row["side"]
            if side not in {"left", "right"} or side in rows:
                raise ValueError(f"{filename}: expected one left and one right row")
            try:
                counts = [int(row["shared_cpg_ids"]), int(row["unmatched_cpg_ids"])]
            except (TypeError, ValueError) as error:
                raise ValueError(f"{filename}: invalid CpG counts") from error
            if min(counts) < 0 or not row["graph"]:
                raise ValueError(f"{filename}: invalid CpG counts or graph label")
            rows[side] = (row["graph"], counts)
    if set(rows) != {"left", "right"}:
        raise ValueError(f"{filename}: expected one left and one right row")
    return [rows[side][0] for side in ["left", "right"]], [
        rows[side][1] for side in ["left", "right"]
    ]


def main():
    parser = argparse.ArgumentParser(
        description="Plot shared IDs from the right graph and unmatched IDs from each graph.",
    )
    parser.add_argument("directory", type=Path, nargs="?", help="Comparison directory containing shared.tsv and left/right_only.bed (optionally .gz)")
    parser.add_argument("--counts-table", type=Path, help="Plot an existing .counts.tsv without reading occurrence or ID files")
    parser.add_argument("--use-existing-ids", action="store_true",
                        help="Use existing .ids[.gz] lists (any order)")
    parser.add_argument("--temp-dir", type=Path, help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--threads", type=int, help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--sort-memory", help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--left-label", default="GRCh38-based")
    parser.add_argument("--right-label", default="CHM13-based")
    parser.add_argument("--out", type=Path, default=Path("cpg_comparison.png"),
                        help="Plot filename (.png, .pdf, or .svg); also writes .counts.tsv and .plot_counts.tsv")
    args = parser.parse_args()
    if (args.directory is None) == (args.counts_table is None):
        parser.error("Provide either a comparison directory or --counts-table")
    if args.counts_table and args.use_existing_ids:
        parser.error("--use-existing-ids requires a comparison directory")
    if any(value is not None for value in [args.temp_dir, args.threads, args.sort_memory]):
        print("Warning: --temp-dir, --threads and --sort-memory are unused; "
              "deduplication now uses in-memory hash tables.", file=sys.stderr)
    counts_file = args.out.with_suffix(".counts.tsv")
    plot_counts_file = args.out.with_suffix(".plot_counts.tsv")
    try:
        if args.out.suffix.lower() not in {".png", ".pdf", ".svg"}:
            raise ValueError("--out must end in .png, .pdf, or .svg")
        if any(path.exists() for path in [args.out, counts_file, plot_counts_file]):
            raise ValueError("Plot or counts output already exists")
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.ticker import FuncFormatter

        labels = [args.left_label, args.right_label]
        if args.counts_table:
            labels, counts = load_counts(args.counts_table)
        elif not args.use_existing_ids:
            counts = generate_ids(args.directory)
        else:
            counts = [
                count_graph(
                    find_ids(args.directory, f"{side}_shared.ids"),
                    find_ids(args.directory, f"{side}_unmatched.ids"),
                )
                for side in ["left", "right"]
            ]
        bar_labels = ["Shared", f"{labels[1]}\nonly", f"{labels[0]}\nonly"]
        values = [counts[1][0], counts[1][1], counts[0][1]]
        fig, ax = plt.subplots(figsize=(8, 6))
        bars = ax.bar(
            bar_labels, values, color=["#4477AA", "#EE7733", "#228833"], width=0.55,
        )
        ax.bar_label(bars, labels=[f"{value:,}" for value in values], padding=3, fontsize=9)
        ax.set_ylabel("Unique graph CpG IDs")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value / 1e6:g}M"))
        ax.set_title("CpG correspondence between pangenomes")
        ax.margins(y=0.2)
        fig.tight_layout()
        fig.savefig(args.out, dpi=200)
        plt.close(fig)
        with counts_file.open("w") as out:
            out.write("side\tgraph\tshared_cpg_ids\tunmatched_cpg_ids\n")
            for side, label, row in zip(["left", "right"], labels, counts):
                out.write(f"{side}\t{label}\t{row[0]}\t{row[1]}\n")
        with plot_counts_file.open("w") as out:
            out.write("category\tlabel\tcount\tunit\n")
            for category, label, value, unit in zip(
                ["shared", "right_only", "left_only"],
                [f"Shared ({labels[1]} IDs)", labels[1], labels[0]], values,
                ["graph_cpg_ids", "graph_cpg_ids", "graph_cpg_ids"],
            ):
                out.write(f"{category}\t{label}\t{value}\t{unit}\n")
        print(f"Wrote {args.out}, {counts_file}, and {plot_counts_file}")
    except ImportError:
        parser.exit(1, "Error: matplotlib is required; install with python3 -m pip install matplotlib\n")
    except (ValueError, OSError, EOFError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
