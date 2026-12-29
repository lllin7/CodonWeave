"""Reproduce the multi-objective weight sensitivity experiments in the README.

This script intentionally uses a small, transparent grid so that readers can
inspect the trade-off between CAI, GC target deviation and low-complexity
repeats. It is not a hyper-parameter optimisation routine.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from codonweave import OptimizationParameters, optimize_protein  # noqa: E402
from codonweave.io import read_protein_records  # noqa: E402


def _row(result, *, setting: str, value: float) -> dict[str, object]:
    design = result.designs[0]
    return {
        "setting": setting,
        "value": value,
        "cai": round(design.cai, 4),
        "gc": round(design.gc, 4),
        "duplicate_kmer_rate": round(design.duplicate_kmer_rate, 4),
        "valid": design.valid,
        "elapsed_seconds": round(result.elapsed_seconds, 2),
    }


def run(input_path: Path, beam_width: int, proteins: list[str]) -> dict[str, object]:
    records = dict(read_protein_records(str(input_path)))
    missing = [name for name in proteins if name not in records]
    if missing:
        raise SystemExit(f"missing proteins in {input_path}: {', '.join(missing)}")

    report: dict[str, object] = {
        "beam_width": beam_width,
        "top_k": 1,
        "proteins": proteins,
        "repeat_weight": [],
        "gc_program": [],
    }
    for name in proteins:
        protein = records[name]
        for weight in (0.0, 0.05, 0.1, 0.25, 0.5):
            result = optimize_protein(
                protein,
                parameters=OptimizationParameters(
                    beam_width=beam_width, top_k=1, repeat_weight=weight
                ),
            )
            report["repeat_weight"].append(
                {"protein": name, **_row(result, setting="repeat_weight", value=weight)}
            )
        for gc_weight in (2.0, 10.0):
            for target in (0.4, 0.5, 0.6):
                result = optimize_protein(
                    protein,
                    gc_target=target,
                    parameters=OptimizationParameters(
                        beam_width=beam_width, top_k=1, gc_weight=gc_weight
                    ),
                )
                report["gc_program"].append(
                    {
                        "protein": name,
                        "gc_weight": gc_weight,
                        "gc_target": target,
                        **_row(result, setting="gc_target", value=target),
                    }
                )
        print(f"finished {name}", flush=True)
    return report


def write_markdown(report: dict[str, object], path: Path) -> None:
    lines = [
        "# CodonWeave weight sensitivity",
        "",
        f"beam_width={report['beam_width']}, top_k=1, default constraints.",
        "",
        "## Repeat weight",
        "",
        "| protein | repeat_weight | CAI | GC | dup8 |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for row in report["repeat_weight"]:
        lines.append(
            f"| {row['protein']} | {row['value']} | {row['cai']:.4f} | "
            f"{row['gc']:.4f} | {row['duplicate_kmer_rate']:.4f} |"
        )
    lines += [
        "",
        "## GC target with two GC weights",
        "",
        "| protein | gc_weight | target | CAI | GC | dup8 |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in report["gc_program"]:
        lines.append(
            f"| {row['protein']} | {row['gc_weight']} | {row['value']} | "
            f"{row['cai']:.4f} | {row['gc']:.4f} | {row['duplicate_kmer_rate']:.4f} |"
        )
    lines += [
        "",
        "Higher gc_weight makes the GC target more influential but generally costs",
        "CAI. The GC minimum and maximum remain hard constraints at every setting.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=ROOT / "examples" / "benchmark_proteins.fasta"
    )
    parser.add_argument("--output", type=Path, default=ROOT / "benchmark")
    parser.add_argument("--beam", type=int, default=256)
    parser.add_argument(
        "--proteins", nargs="+", default=["GFP", "TEM1", "GROEL"]
    )
    args = parser.parse_args()
    report = run(args.input, args.beam, args.proteins)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "sensitivity.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    write_markdown(report, args.output / "sensitivity.md")
    print(f"wrote {args.output / 'sensitivity.json'}")
    print(f"wrote {args.output / 'sensitivity.md'}")


if __name__ == "__main__":
    main()
