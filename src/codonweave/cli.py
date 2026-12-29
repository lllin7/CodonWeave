"""Command-line interface for CodonWeave."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from .__init__ import __version__
from .codon_table import CodonTable, CodonTableError, default_table
from .constraints import ConstraintError, build_constraint_set
from .io import read_protein_records, write_fasta
from .optimizer import (
    CodonWeaveError,
    OptimizationParameters,
    optimize_protein,
)
from .validation import validate_protein


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="codonweave",
        description=(
            "CodonWeave: constraint-aware, multi-objective codon optimization "
            "for Escherichia coli."
        ),
    )
    parser.add_argument("--version", action="version", version=f"CodonWeave {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    optimize = subparsers.add_parser(
        "optimize",
        help="optimize one or more protein sequences",
        description="Design E. coli coding sequences with hard constraints and repeat-aware scoring.",
    )
    optimize.add_argument("-i", "--input", required=True, help="protein FASTA or plain sequence file")
    optimize.add_argument("-o", "--output", required=True, help="output directory")
    optimize.add_argument("--beam", "--beam-width", dest="beam_width", type=int, default=64)
    optimize.add_argument("--top", "--top-k", dest="top_k", type=int, default=5)
    optimize.add_argument("--kmer", type=int, default=8, help="k for the repeat objective (default: 8)")
    optimize.add_argument("--gc-min", type=float, default=0.30)
    optimize.add_argument("--gc-max", type=float, default=0.70)
    optimize.add_argument("--gc-target", type=float, default=0.50)
    optimize.add_argument(
        "--max-homopolymer",
        type=int,
        default=5,
        help="maximum run of one nucleotide; 0 disables (default: 5)",
    )
    optimize.add_argument(
        "--no-restriction-sites",
        action="store_true",
        help="do not forbid the built-in cloning-site panel",
    )
    optimize.add_argument(
        "--no-sd",
        action="store_true",
        help="do not forbid the built-in Shine-Dalgarno-like motifs",
    )
    optimize.add_argument(
        "--forbid",
        action="append",
        default=[],
        metavar="MOTIF",
        help="extra forbidden DNA motif (repeatable; U is accepted as T)",
    )
    optimize.add_argument("--repeat-window", type=int, default=48)
    optimize.add_argument("--repeat-weight", type=float, default=0.1)
    optimize.add_argument("--gc-weight", type=float, default=2.0)
    optimize.add_argument("--diversity", type=float, default=0.005)
    optimize.add_argument("--table", help="custom codon table CSV (aa,codon,count|fraction)")
    optimize.add_argument("--csv", help="optional summary CSV path")

    info = subparsers.add_parser("info", help="show the bundled codon table and default constraints")
    info.add_argument("--table", help="inspect a custom codon table CSV instead")
    return parser


def _load_table(path: str | None) -> CodonTable:
    if path:
        return CodonTable.from_csv(path, name=Path(path).stem, source=str(path))
    return default_table()


def _run_optimize(args: argparse.Namespace) -> int:
    params = OptimizationParameters(
        beam_width=args.beam_width,
        top_k=args.top_k,
        kmer=args.kmer,
        repeat_window=args.repeat_window,
        repeat_weight=args.repeat_weight,
        gc_weight=args.gc_weight,
        diversity=args.diversity,
    )
    params.validate()
    table = _load_table(args.table)
    constraints = build_constraint_set(
        use_restriction_sites=not args.no_restriction_sites,
        use_sd_motifs=not args.no_sd,
        max_homopolymer=args.max_homopolymer,
        extra_forbidden=args.forbid,
    )
    records = read_protein_records(args.input)
    cleaned_records: list[tuple[str, str]] = []
    for name, raw_protein in records:
        try:
            cleaned_records.append((name, validate_protein(raw_protein)))
        except ValueError as exc:
            raise CodonWeaveError(f"{name}: {exc}") from exc
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_rows: list[dict[str, object]] = []
    print(
        f"CodonWeave {__version__} | table: {table.name} | proteins: {len(records)} | "
        f"beam: {params.beam_width}"
    )
    for name, protein in cleaned_records:
        result = optimize_protein(
            protein,
            table,
            constraints,
            gc_min=args.gc_min,
            gc_max=args.gc_max,
            gc_target=args.gc_target,
            parameters=params,
        )
        fasta_records = []
        for design in result.designs:
            header = (
                f"{name}|design={design.rank} cai={design.cai:.4f} "
                f"gc={design.gc:.4f} dup8={design.duplicate_kmer_rate:.5f}"
            )
            fasta_records.append((header, design.sequence))
        fasta_path = output_dir / f"{name}.designs.fasta"
        write_fasta(fasta_path, fasta_records)
        report_path = output_dir / f"{name}.report.json"
        report = result.to_dict()
        report["record_name"] = name
        report_path.write_text(
            json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
        top = result.designs[0]
        print(
            f"  {name}: length={len(protein)} aa, designs={len(result.designs)}, "
            f"CAI={top.cai:.4f}, GC={top.gc:.4f}, dup{kmer_label(params)}="
            f"{top.duplicate_kmer_rate:.5f}, {result.elapsed_seconds:.2f}s"
        )
        summary_rows.append(
            {
                "name": name,
                "protein_length": len(protein),
                "designs": len(result.designs),
                "cai": f"{top.cai:.6f}",
                "gc": f"{top.gc:.6f}",
                "gc_deviation": f"{top.gc_deviation:.6f}",
                "duplicate_kmer_rate": f"{top.duplicate_kmer_rate:.8f}",
                "duplicate_kmers": top.duplicate_kmers,
                "total_kmers": top.total_kmers,
                "max_homopolymer": top.max_homopolymer,
                "forbidden_motifs": top.forbidden_motifs,
                "beam_width": params.beam_width,
                "pareto_front_size": result.pareto_front_size,
                "elapsed_seconds": f"{result.elapsed_seconds:.3f}",
            }
        )
    if args.csv:
        csv_path = Path(args.csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        with csv_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(summary_rows[0]))
            writer.writeheader()
            writer.writerows(summary_rows)
        print(f"  summary CSV: {csv_path}")
    print(f"  output directory: {output_dir}")
    return 0


def kmer_label(params: OptimizationParameters) -> str:
    return str(params.kmer)


def _run_info(args: argparse.Namespace) -> int:
    table = _load_table(args.table)
    print(f"CodonWeave {__version__}")
    print(f"Codon table: {table.name}")
    print(f"Source: {table.source}")
    print(f"Total codon counts: {sum(table.counts.values()):.0f}")
    print("Best codons:")
    for aa in "ACDEFGHIKLMNPQRSTVWY":
        print(f"  {aa}: {table.best_codon(aa)}  (w=1.000)")
    constraints = build_constraint_set()
    print(
        f"Default hard constraints: {len(constraints.motifs)} motifs, "
        f"max homopolymer={constraints.max_homopolymer}, "
        "E. coli W3110 standard-code table"
    )
    print("Default GC window: 0.30-0.70; target 0.50")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "optimize":
            return _run_optimize(args)
        if args.command == "info":
            return _run_info(args)
        parser.error(f"unknown command: {args.command}")
        return 2
    except (CodonWeaveError, CodonTableError, ConstraintError, ValueError, OSError) as exc:
        print(f"codonweave: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
