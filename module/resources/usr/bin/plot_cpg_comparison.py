#!/usr/bin/env python3
import argparse
from array import array
from contextlib import ExitStack
import gzip
from pathlib import Path
import sys
import tempfile

def shared_components(filename):
    identifiers = [{}, {}]
    parents = array("Q")
    ranks = bytearray()
    groups = 0

    def root(node):
        while parents[node] != node:
            parents[node] = parents[parents[node]]
            node = parents[node]
        return node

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
            nodes = []
            for index, identifier in zip(identifiers, fields[3:]):
                node = index.get(identifier)
                if node is None:
                    node = len(parents)
                    index[identifier] = node
                    parents.append(node)
                    ranks.append(0)
                    groups += 1
                nodes.append(root(node))
            left, right = nodes
            if left != right:
                if ranks[left] < ranks[right]:
                    left, right = right, left
                parents[right] = left
                if ranks[left] == ranks[right]:
                    ranks[left] += 1
                groups -= 1
    return groups, identifiers


def count_shared_groups(filename):
    groups, identifiers = shared_components(filename)
    return groups, [len(index) for index in identifiers]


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
    groups, shared_ids = shared_components(shared)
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
    return groups, counts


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


def main():
    parser = argparse.ArgumentParser(
        description="Deduplicate CpG IDs in memory using hash tables and plot shared groups and graph-only counts.",
    )
    parser.add_argument("directory", type=Path, help="Comparison directory containing shared.tsv and left/right_only.bed (optionally .gz)")
    parser.add_argument("--use-existing-ids", action="store_true",
                        help="Use existing .ids[.gz] lists (any order); shared.tsv[.gz] is still required")
    parser.add_argument("--temp-dir", type=Path, help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--threads", type=int, help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--sort-memory", help="Deprecated; unused by hash-based deduplication")
    parser.add_argument("--left-label", default="GRCh38-based")
    parser.add_argument("--right-label", default="CHM13-based")
    parser.add_argument("--out", type=Path, default=Path("cpg_comparison.png"),
                        help="Plot filename (.png, .pdf, or .svg); also writes .counts.tsv and .plot_counts.tsv")
    args = parser.parse_args()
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

        if not args.use_existing_ids:
            shared_groups, counts = generate_ids(args.directory)
        else:
            counts = [
                count_graph(
                    find_ids(args.directory, f"{side}_shared.ids"),
                    find_ids(args.directory, f"{side}_unmatched.ids"),
                )
                for side in ["left", "right"]
            ]
            shared_groups, shared_id_counts = count_shared_groups(find_ids(args.directory, "shared.tsv"))
            if shared_id_counts != [row[0] for row in counts]:
                raise ValueError("Shared ID counts disagree with shared.tsv; regenerate stale ID lists")
        labels = [args.left_label, args.right_label]
        bar_labels = ["Shared", f"{args.right_label}\nonly", f"{args.left_label}\nonly"]
        values = [shared_groups, counts[1][1], counts[0][1]]
        fig, ax = plt.subplots(figsize=(8, 6))
        bars = ax.bar(
            bar_labels, values, color=["#4477AA", "#EE7733", "#228833"], width=0.55,
        )
        ax.bar_label(bars, labels=[f"{value:,}" for value in values], padding=3, fontsize=9)
        ax.set_ylabel("CpG count (shared groups / graph-specific IDs)")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value / 1e6:g}M"))
        ax.set_title("CpG correspondence between pangenomes")
        ax.margins(y=0.2)
        fig.text(
            0.5, 0.02,
            "Shared: connected groups of IDs linked by matching path occurrences.\n"
            "Graph-only: IDs with no match on compared paths (candidate unique).\n"
            "Not proof of graph-wide absence; uncompared-only and unexported IDs are excluded.",
            ha="center", fontsize=8,
        )
        fig.tight_layout(rect=(0, 0.12, 1, 1))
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
                ["Shared", args.right_label, args.left_label], values,
                ["connected_groups", "graph_cpg_ids", "graph_cpg_ids"],
            ):
                out.write(f"{category}\t{label}\t{value}\t{unit}\n")
        print(f"Wrote {args.out}, {counts_file}, and {plot_counts_file}")
    except ImportError:
        parser.exit(1, "Error: matplotlib is required; install with python3 -m pip install matplotlib\n")
    except (ValueError, OSError, EOFError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
