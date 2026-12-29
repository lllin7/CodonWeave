"""Independent validation, translation and sequence metrics."""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import asdict, dataclass, field
from typing import Iterable

from .codon_table import AMINO_ACIDS, STANDARD_CODE, CodonTable
from .constraints import ConstraintSet


def normalize_protein(protein: str) -> str:
    """Uppercase a protein sequence, ignore whitespace, strip one terminal '*'.

    Internal stop codons are rejected later by ``translate``/validation.
    """
    seq = "".join(protein.split()).upper()
    if seq.endswith("*"):
        seq = seq[:-1]
    return seq


def translate(sequence: str) -> str:
    """Translate a DNA sequence with the standard genetic code."""
    dna = sequence.strip().upper().replace("U", "T")
    if len(dna) % 3:
        raise ValueError("DNA length is not a multiple of three")
    amino_acids: list[str] = []
    for i in range(0, len(dna), 3):
        codon = dna[i : i + 3]
        try:
            amino_acids.append(STANDARD_CODE[codon])
        except KeyError as exc:
            raise ValueError(f"invalid codon {codon!r} at position {i}") from exc
    return "".join(amino_acids)


def gc_content(sequence: str) -> float:
    """GC fraction (0–1) of a DNA sequence."""
    dna = sequence.strip().upper()
    if not dna:
        return 0.0
    return (dna.count("G") + dna.count("C")) / len(dna)


def max_homopolymer(sequence: str) -> int:
    """Longest run of an identical nucleotide."""
    longest = 0
    run = 0
    previous = ""
    for base in sequence:
        if base == previous:
            run += 1
        else:
            previous = base
            run = 1
        longest = max(longest, run)
    return longest


def cai_of(sequence: str, table: CodonTable) -> float:
    """Codon Adaptation Index as the geometric mean of relative adaptiveness.

    All codons, including methionine and tryptophan (w = 1), contribute.
    The sequence must be an in-frame coding sequence without stop codons.
    """
    dna = sequence.strip().upper().replace("U", "T")
    if not dna or len(dna) % 3:
        raise ValueError("CAI requires a non-empty in-frame coding sequence")
    log_sum = 0.0
    for i in range(0, len(dna), 3):
        codon = dna[i : i + 3]
        if codon not in STANDARD_CODE or STANDARD_CODE[codon] == "*":
            raise ValueError(f"CAI cannot use invalid/stop codon {codon!r} at {i}")
        weight = table.weight(codon)
        if weight <= 0:
            raise ValueError(f"codon {codon} has zero relative adaptiveness")
        log_sum += math.log(weight)
    return math.exp(log_sum / (len(dna) // 3))


def kmer_repeat_metrics(sequence: str, kmer: int) -> tuple[int, int, float]:
    """Return (duplicate occurrences, total k-mers, duplicate rate).

    A duplicate occurrence is any occurrence after the first of the same
    k-mer; for counts c this contributes c-1.  This captures both dispersed
    and tandem repeats and is independent of reverse complements.
    """
    dna = sequence.strip().upper()
    if kmer < 1:
        raise ValueError("kmer must be >= 1")
    if len(dna) < kmer:
        return 0, 0, 0.0
    total = len(dna) - kmer + 1
    counts = Counter(dna[i : i + kmer] for i in range(total))
    duplicate = sum(count - 1 for count in counts.values() if count > 1)
    return duplicate, total, duplicate / total


@dataclass
class AuditReport:
    """Result of an independent audit of an optimised DNA design."""

    valid: bool
    errors: list[str] = field(default_factory=list)
    protein_match: bool = False
    length_multiple_of_three: bool = False
    gc: float = 0.0
    gc_in_range: bool = False
    cai: float = 0.0
    duplicate_kmers: int = 0
    total_kmers: int = 0
    duplicate_kmer_rate: float = 0.0
    max_homopolymer: int = 0
    forbidden_motifs: dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def audit_design(
    sequence: str,
    protein: str,
    table: CodonTable,
    constraints: ConstraintSet,
    *,
    gc_min: float,
    gc_max: float,
    kmer: int = 8,
) -> AuditReport:
    """Recompute every hard constraint and metric without trusting the optimiser."""
    dna = sequence.strip().upper().replace("U", "T")
    target = normalize_protein(protein)
    errors: list[str] = []
    length_ok = len(dna) % 3 == 0 and len(dna) > 0
    if not length_ok:
        errors.append("DNA length is not a positive multiple of three")

    protein_match = False
    gc_val = gc_content(dna)
    gc_ok = gc_min - 1e-12 <= gc_val <= gc_max + 1e-12
    if not gc_ok:
        errors.append(f"GC {gc_val:.4f} outside [{gc_min:.4f}, {gc_max:.4f}]")

    cai_val = 0.0
    if length_ok:
        try:
            translated = translate(dna)
            protein_match = translated == target
            if not protein_match:
                errors.append("translation does not match the input protein")
            if "*" in translated:
                errors.append("internal or terminal stop codon present")
        except ValueError as exc:
            errors.append(str(exc))
        try:
            cai_val = cai_of(dna, table)
        except ValueError as exc:
            errors.append(str(exc))

    duplicate, total, dup_rate = kmer_repeat_metrics(dna, kmer)
    run = max_homopolymer(dna)
    if constraints.max_homopolymer > 0 and run > constraints.max_homopolymer:
        errors.append(
            f"homopolymer run {run} exceeds limit {constraints.max_homopolymer}"
        )

    matches = constraints.automaton.find_all(dna)
    pattern_names = constraints.pattern_to_names()
    forbidden: dict[str, int] = {}
    for match in matches:
        pattern = str(match["pattern"])
        for name in pattern_names.get(pattern, [pattern]):
            forbidden[name] = forbidden.get(name, 0) + 1
    if forbidden:
        errors.append("forbidden motifs present: " + ", ".join(sorted(forbidden)))

    valid = (
        length_ok
        and protein_match
        and gc_ok
        and not forbidden
        and (constraints.max_homopolymer == 0 or run <= constraints.max_homopolymer)
        and "*" not in (translate(dna) if length_ok else "")
    )
    return AuditReport(
        valid=valid,
        errors=errors,
        protein_match=protein_match,
        length_multiple_of_three=length_ok,
        gc=gc_val,
        gc_in_range=gc_ok,
        cai=cai_val,
        duplicate_kmers=duplicate,
        total_kmers=total,
        duplicate_kmer_rate=dup_rate,
        max_homopolymer=run,
        forbidden_motifs=forbidden,
    )


def validate_protein(protein: str) -> str:
    """Normalise and validate a protein sequence for optimization."""
    seq = normalize_protein(protein)
    if not seq:
        raise ValueError("protein sequence is empty")
    invalid = sorted(set(seq) - set(AMINO_ACIDS))
    if invalid:
        raise ValueError(f"invalid amino-acid letter(s): {''.join(invalid)}")
    return seq
