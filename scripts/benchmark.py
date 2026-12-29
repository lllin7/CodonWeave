"""Reproduce the CodonWeave benchmark table and machine-readable results.

The script compares three strategies on eight real UniProt proteins:

* CodonWeave: hard-constraint-aware beam search (beam width 256 by default here).
* Naive: independently choose the most frequent E. coli codon for each residue.
* Random: uniformly sample synonymous codons; 200 independent sequences per
protein, with the best valid sample also reported.

No third-party dependencies are required.  Run from the project root:

    python scripts/benchmark.py
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import statistics
from pathlib import Path

from codonweave import (
    OptimizationParameters,
    audit_design,
    build_constraint_set,
    default_table,
    optimize_protein,
)
from codonweave.io import read_protein_records


def naive_sequence(protein: str, table) -> str:
    """Highest-frequency codon per residue; no constraint awareness."""
    return "".join(table.best_codon(aa) for aa in protein)


def random_sequence(protein: str, table, rng: random.Random) -> str:
    """Uniform synonymous codon sample; no constraint awareness."""
    choices = {
        aa: [c for c in table.synonyms[aa]]
        for aa in "ACDEFGHIKLMNPQRSTVWY"
    }
    return "".join(rng.choice(choices[aa]) for aa in protein)


def metrics(sequence: str, protein: str, table, constraints, kmer: int) -> dict:
    audit = audit_design(
        sequence,
        protein,
        table,
        constraints,
        gc_min=0.30,
        gc_max=0.70,
        kmer=kmer,
    )
    return {
        "valid": audit.valid,
        "cai": round(audit.cai, 6),
        "gc": round(audit.gc, 6),
        "duplicate_kmer_rate": round(audit.duplicate_kmer_rate, 8),
        "duplicate_kmers": audit.duplicate_kmers,
        "max_homopolymer": audit.max_homopolymer,
        "forbidden_occurrences": sum(audit.forbidden_motifs.values()),
        "forbidden_motifs": audit.forbidden_motifs,
        "errors": audit.errors,
    }


def run_benchmark(
    input_path: str | Path,
    *,
    beam_width: int = 256,
    top_k: int = 5,
    random_samples: int = 200,
    seed: int = 20261229,
) -> list[dict]:
    table = default_table()
    constraints = build_constraint_set()
    params = OptimizationParameters(beam_width=beam_width, top_k=top_k)
    records = read_protein_records(input_path)
    rng = random.Random(seed)
    results: list[dict] = []
    for index, (name, protein) in enumerate(records):
        result = optimize_protein(
            protein,
            table,
            constraints,
            parameters=params,
        )
        top = result.designs[0]
        optimizer_metrics = {
            "valid": top.valid,
            "cai": round(top.cai, 6),
            "gc": round(top.gc, 6),
            "gc_deviation": round(top.gc_deviation, 6),
            "duplicate_kmer_rate": round(top.duplicate_kmer_rate, 8),
            "duplicate_kmers": top.duplicate_kmers,
            "max_homopolymer": top.max_homopolymer,
            "forbidden_occurrences": top.forbidden_motifs,
            "pareto": top.pareto,
        }
        if len(result.designs) > 1:
            differences = []
            for i in range(len(result.designs)):
                for j in range(i + 1, len(result.designs)):
                    a = result.designs[i].sequence
                    b = result.designs[j].sequence
                    differences.append(sum(x != y for x, y in zip(a, b)))
            optimizer_metrics["min_pairwise_hamming"] = min(differences)
            optimizer_metrics["designs"] = len(result.designs)
        else:
            optimizer_metrics["min_pairwise_hamming"] = None
            optimizer_metrics["designs"] = 1

        naive = metrics(
            naive_sequence(protein, table), protein, table, constraints, params.kmer
        )
        random_metrics = [
            metrics(
                random_sequence(protein, table, rng),
                protein,
                table,
                constraints,
                params.kmer,
            )
            for _ in range(random_samples)
        ]
        valid_random = [m for m in random_metrics if m["valid"]]
        best_valid = (
            max(valid_random, key=lambda m: (m["cai"], -m["duplicate_kmer_rate"]))
            if valid_random
            else None
        )
        results.append(
            {
                "name": name,
                "protein_length": len(protein),
                "codonweave": {
                    **optimizer_metrics,
                    "beam_width": beam_width,
                    "designs": len(result.designs),
                    "pareto_front_size": result.pareto_front_size,
                    "candidates_evaluated": result.candidates_evaluated,
                    "elapsed_seconds": round(result.elapsed_seconds, 4),
                },
                "naive": naive,
                "random": {
                    "samples": random_samples,
                    "seed": seed,
                    "valid_fraction": round(len(valid_random) / random_samples, 4),
                    "mean_cai": round(statistics.fmean(m["cai"] for m in random_metrics), 6),
                    "mean_gc": round(statistics.fmean(m["gc"] for m in random_metrics), 6),
                    "mean_duplicate_kmer_rate": round(
                        statistics.fmean(
                            m["duplicate_kmer_rate"] for m in random_metrics
                        ),
                        8,
                    ),
                    "mean_forbidden_occurrences": round(
                        statistics.fmean(
                            m["forbidden_occurrences"] for m in random_metrics
                        ),
                        4,
                    ),
                    "best_valid": best_valid,
                },
            }
        )
        print(
            f"{name:6s} len={len(protein):4d} "
            f"CW_CAI={optimizer_metrics['cai']:.4f} "
            f"naive_valid={naive['valid']} "
            f"random_valid={len(valid_random) / random_samples:.1%} "
            f"t={result.elapsed_seconds:.2f}s",
            flush=True,
        )
    return results


def write_outputs(results: list[dict], output_dir: str | Path) -> None:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "results.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    fields = [
        "name",
        "protein_length",
        "cw_cai",
        "cw_gc",
        "cw_dup8",
        "cw_time_s",
        "cw_valid",
        "naive_cai",
        "naive_gc",
        "naive_dup8",
        "naive_forbidden",
        "naive_valid",
        "random_valid_fraction",
        "random_mean_cai",
        "random_best_valid_cai",
        "random_mean_forbidden",
    ]
    with (output_dir / "results.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in results:
            best = row["random"]["best_valid"]
            writer.writerow(
                {
                    "name": row["name"],
                    "protein_length": row["protein_length"],
                    "cw_cai": row["codonweave"]["cai"],
                    "cw_gc": row["codonweave"]["gc"],
                    "cw_dup8": row["codonweave"]["duplicate_kmer_rate"],
                    "cw_time_s": row["codonweave"]["elapsed_seconds"],
                    "cw_valid": row["codonweave"]["valid"],
                    "naive_cai": row["naive"]["cai"],
                    "naive_gc": row["naive"]["gc"],
                    "naive_dup8": row["naive"]["duplicate_kmer_rate"],
                    "naive_forbidden": row["naive"]["forbidden_occurrences"],
                    "naive_valid": row["naive"]["valid"],
                    "random_valid_fraction": row["random"]["valid_fraction"],
                    "random_mean_cai": row["random"]["mean_cai"],
                    "random_best_valid_cai": best["cai"] if best else "",
                    "random_mean_forbidden": row["random"]["mean_forbidden_occurrences"],
                }
            )
    lines = [
        "# CodonWeave benchmark",
        "",
        f"Random baseline: {results[0]['random']['samples']} uniform synonymous samples "
        f"per protein, seed {results[0]['random']['seed']}.",
        "",
        "| Protein | aa | CodonWeave CAI | GC | dup-8mer | time (s) | Naive valid | Naive motifs | Random valid | Random best valid CAI |",
        "|---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|",
    ]
    for row in results:
        cw = row["codonweave"]
        naive = row["naive"]
        random_info = row["random"]
        best = random_info["best_valid"]
        lines.append(
            f"| {row['name']} | {row['protein_length']} | {cw['cai']:.4f} | "
            f"{cw['gc']:.4f} | {cw['duplicate_kmer_rate']:.4f} | "
            f"{cw['elapsed_seconds']:.2f} | {'yes' if naive['valid'] else 'no'} | "
            f"{naive['forbidden_occurrences']} | "
            f"{random_info['valid_fraction']:.1%} | "
            f"{best['cai']:.4f} |"
            if best
            else f"| {row['name']} | {row['protein_length']} | {cw['cai']:.4f} | "
            f"{cw['gc']:.4f} | {cw['duplicate_kmer_rate']:.4f} | "
            f"{cw['elapsed_seconds']:.2f} | {'yes' if naive['valid'] else 'no'} | "
            f"{naive['forbidden_occurrences']} | "
            f"{random_info['valid_fraction']:.1%} | n/a |"
        )
    lines.append("")
    (output_dir / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", default="examples/benchmark_proteins.fasta", help="protein FASTA"
    )
    parser.add_argument("--output", default="benchmark", help="output directory")
    parser.add_argument("--beam", type=int, default=256, help="beam width")
    parser.add_argument("--top", type=int, default=5, help="maximum designs per protein")
    parser.add_argument("--samples", type=int, default=200, help="random baseline samples")
    parser.add_argument("--seed", type=int, default=20261229)
    args = parser.parse_args()
    params = OptimizationParameters(beam_width=args.beam, top_k=args.top)
    results = run_benchmark(
        args.input,
        beam_width=params.beam_width,
        top_k=params.top_k,
        random_samples=args.samples,
        seed=args.seed,
    )
    write_outputs(results, args.output)
    print(f"Wrote {args.output}/results.json, results.csv, and summary.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
