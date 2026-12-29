"""Constraint-aware multi-objective codon optimization with beam search."""

from __future__ import annotations

import math
import time
from dataclasses import asdict, dataclass
from typing import Iterable

from .codon_table import AMINO_ACIDS, CodonTable, default_table
from .constraints import ConstraintSet, build_constraint_set
from .validation import (
    audit_design,
    kmer_repeat_metrics,
    normalize_protein,
    validate_protein,
)


class CodonWeaveError(Exception):
    """Base class for user-facing CodonWeave errors."""


class InvalidInputError(CodonWeaveError, ValueError):
    """Raised when an input protein or parameter is invalid."""


class InfeasibleDesignError(CodonWeaveError):
    """Raised when hard constraints admit no design at the chosen search width."""


@dataclass(frozen=True)
class OptimizationParameters:
    """Search and scoring parameters.

    Attributes
    ----------
    beam_width:
        Number of partial designs retained at each amino acid.
    top_k:
        Maximum number of diverse designs returned.
    kmer:
        k for the k-mer repeat objective.
    repeat_window:
        Half-window (in nucleotides) for the beam-search surrogate that
        penalises a new k-mer when the same k-mer occurs nearby.
    repeat_weight:
        Weight of the exact duplicate-k-mer rate in final scoring.
    gc_weight:
        Weight of squared GC-target deviation in scoring.
    diversity:
        Minimum Hamming distance between returned DNA sequences, as a
        fraction of total nucleotide length.
    """

    beam_width: int = 64
    top_k: int = 5
    kmer: int = 8
    repeat_window: int = 48
    repeat_weight: float = 0.1
    gc_weight: float = 2.0
    diversity: float = 0.005

    def validate(self) -> None:
        if self.beam_width < 1:
            raise InvalidInputError("beam_width must be >= 1")
        if self.top_k < 1:
            raise InvalidInputError("top_k must be >= 1")
        if self.kmer < 1:
            raise InvalidInputError("kmer must be >= 1")
        if self.repeat_window < 0:
            raise InvalidInputError("repeat_window must be >= 0")
        if self.repeat_weight < 0 or self.gc_weight < 0:
            raise InvalidInputError("objective weights must be non-negative")
        if not 0 <= self.diversity <= 1:
            raise InvalidInputError("diversity must be between 0 and 1")


@dataclass
class Design:
    """One optimised coding sequence and its independently audited metrics."""

    rank: int
    sequence: str
    score: float
    cai: float
    gc: float
    gc_deviation: float
    duplicate_kmer_rate: float
    local_repeat_rate: float
    duplicate_kmers: int
    total_kmers: int
    forbidden_motifs: int
    max_homopolymer: int
    pareto: bool
    valid: bool
    errors: list[str]

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


@dataclass
class OptimizationResult:
    """Complete result of optimizing one protein."""

    protein: str
    table: CodonTable
    constraints: ConstraintSet
    parameters: OptimizationParameters
    gc_min: float
    gc_max: float
    gc_target: float
    designs: list[Design]
    pareto_front_size: int
    candidates_evaluated: int
    elapsed_seconds: float

    def to_dict(self) -> dict[str, object]:
        return {
            "schema": "codonweave.report.v1",
            "protein": self.protein,
            "protein_length": len(self.protein),
            "table": self.table.to_dict(),
            "constraints": {
                "gc_min": self.gc_min,
                "gc_max": self.gc_max,
                "gc_target": self.gc_target,
                "max_homopolymer": self.constraints.max_homopolymer,
                "motifs": self.constraints.motifs,
            },
            "parameters": asdict(self.parameters),
            "search": {
                "candidates_evaluated": self.candidates_evaluated,
                "pareto_front_size": self.pareto_front_size,
                "elapsed_seconds": self.elapsed_seconds,
            },
            "designs": [design.to_dict() for design in self.designs],
        }


class _BeamState:
    """A partial design held during beam search (tail is a local-repeat window)."""

    __slots__ = ("seq", "ac_state", "gc", "log_sum", "tail", "local_repeats", "score")

    def __init__(
        self,
        seq: str,
        ac_state: int,
        gc: int,
        log_sum: float,
        tail: str,
        local_repeats: int,
        score: float,
    ) -> None:
        self.seq = seq
        self.ac_state = ac_state
        self.gc = gc
        self.log_sum = log_sum
        self.tail = tail
        self.local_repeats = local_repeats
        self.score = score


def _local_repeat_increment(tail: str, codon: str, kmer: int, window: int) -> int:
    """Count new k-mers in ``codon`` that recur within the nearby window.

    This is a cheap beam-search surrogate for global repeat burden.  Exact
    genome-wide duplicate k-mer counts are recomputed for every complete
    candidate before final re-ranking and reporting.
    """
    extended = tail + codon
    base_len = len(tail)
    increment = 0
    for offset in range(1, 4):
        end_exclusive = base_len + offset
        if end_exclusive < kmer:
            continue
        word = extended[end_exclusive - kmer : end_exclusive]
        context_start = max(0, end_exclusive - window - kmer)
        context = extended[context_start : end_exclusive - 1]
        if word in context:
            increment += 1
    return increment


def _dominates(a: tuple[float, float, float], b: tuple[float, float, float]) -> bool:
    """Whether objective tuple ``a`` Pareto-dominates ``b`` (all maximised)."""
    return all(x >= y - 1e-12 for x, y in zip(a, b)) and any(
        x > y + 1e-12 for x, y in zip(a, b)
    )


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def _prune_beam(states: list[_BeamState], width: int) -> list[_BeamState]:
    """Keep high-scoring states while preserving AC/GC state diversity.

    Pure top-k beam pruning can discard every path that remains compatible
    with a short forbidden motif near a difficult codon, even when a feasible
    path exists.  Capping how many states may share an Aho-Corasick/GC state
    keeps lower-scoring but structurally different prefixes alive.
    """
    states.sort(key=lambda s: (-s.score, s.seq))
    if len(states) <= width:
        return states
    cap = max(2, width // 16)
    selected: list[_BeamState] = []
    deferred: list[_BeamState] = []
    counts: dict[tuple[int, int], int] = {}
    for state in states:
        key = (state.ac_state, state.gc)
        used = counts.get(key, 0)
        if used < cap:
            selected.append(state)
            counts[key] = used + 1
        else:
            deferred.append(state)
        if len(selected) == width:
            break
    if len(selected) < width:
        selected.extend(deferred[: width - len(selected)])
    return selected


def optimize_protein(
    protein: str,
    table: CodonTable | None = None,
    constraints: ConstraintSet | None = None,
    *,
    gc_min: float = 0.30,
    gc_max: float = 0.70,
    gc_target: float = 0.50,
    parameters: OptimizationParameters | None = None,
) -> OptimizationResult:
    """Optimise a protein-coding sequence for expression in E. coli.

    Hard constraints (forbidden motifs, GC bounds, homopolymer limit) are
    enforced during search, not repaired afterwards.  Among feasible designs,
    beam search maximises codon adaptation while controlling GC-target error
    and repetitive k-mers.  The returned designs are independently audited.
    """
    table = table or default_table()
    constraints = constraints or build_constraint_set()
    params = parameters or OptimizationParameters()
    params.validate()
    try:
        clean_protein = validate_protein(protein)
    except ValueError as exc:
        raise InvalidInputError(str(exc)) from exc

    if not (0.0 <= gc_min <= gc_max <= 1.0):
        raise InvalidInputError("require 0 <= gc_min <= gc_max <= 1")
    if not (gc_min <= gc_target <= gc_max):
        raise InvalidInputError("gc_target must lie within [gc_min, gc_max]")
    if not isinstance(table, CodonTable) or not isinstance(constraints, ConstraintSet):
        raise InvalidInputError("table/constraints must be CodonTable/ConstraintSet objects")

    started = time.perf_counter()
    length = len(clean_protein)
    dna_length = 3 * length
    min_total = math.ceil(gc_min * dna_length - 1e-12)
    max_total = math.floor(gc_max * dna_length + 1e-12)

    # Candidate codons with cached GC count and log relative adaptiveness.
    candidates: dict[str, list[tuple[str, int, float]]] = {}
    for aa in AMINO_ACIDS:
        options: list[tuple[str, int, float]] = []
        for codon in table.synonyms[aa]:
            weight = table.weight(codon)
            if weight <= 0:
                continue
            options.append((codon, table.gc_of_codon(codon), math.log(weight)))
        if not options:
            raise InfeasibleDesignError(f"no usable codon for amino acid {aa}")
        candidates[aa] = options

    # Suffix bounds for exact GC feasibility pruning.
    suffix_min = [0] * (length + 1)
    suffix_max = [0] * (length + 1)
    for i in range(length - 1, -1, -1):
        options = candidates[clean_protein[i]]
        suffix_min[i] = suffix_min[i + 1] + min(gc for _, gc, _ in options)
        suffix_max[i] = suffix_max[i + 1] + max(gc for _, gc, _ in options)
    global_min = suffix_min[0]
    global_max = suffix_max[0]
    if min_total > global_max or max_total < global_min:
        raise InfeasibleDesignError(
            f"GC constraint [{gc_min:.3f}, {gc_max:.3f}] is incompatible with the "
            f"protein's attainable GC range [{global_min / dna_length:.3f}, "
            f"{global_max / dna_length:.3f}]"
        )

    total_kmers = max(1, dna_length - params.kmer + 1)
    tail_keep = params.repeat_window + params.kmer - 1
    target_total = gc_target * dna_length
    automaton = constraints.automaton
    transition_cache: dict[tuple[int, str], int] = {}
    candidates_evaluated = 0

    beam: list[_BeamState] = [_BeamState("", 0, 0, 0.0, "", 0, 0.0)]
    for position, aa in enumerate(clean_protein):
        next_beam: list[_BeamState] = []
        remaining_min = suffix_min[position + 1]
        remaining_max = suffix_max[position + 1]
        prefix_length = 3 * (position + 1)
        target_prefix = gc_target * prefix_length
        for state in beam:
            for codon, codon_gc, log_weight in candidates[aa]:
                candidates_evaluated += 1
                key = (state.ac_state, codon)
                next_ac = transition_cache.get(key)
                if next_ac is None:
                    next_ac = automaton.transition_codon(state.ac_state, codon)
                    transition_cache[key] = next_ac
                if next_ac < 0:
                    continue
                new_gc = state.gc + codon_gc
                if new_gc + remaining_min > max_total:
                    continue
                if new_gc + remaining_max < min_total:
                    continue
                new_log = state.log_sum + log_weight
                local_increment = _local_repeat_increment(
                    state.tail, codon, params.kmer, params.repeat_window
                )
                new_local = state.local_repeats + local_increment
                gc_deviation = (new_gc - target_prefix) / dna_length
                score = (
                    new_log / (position + 1)
                    - params.repeat_weight * new_local / total_kmers
                    - params.gc_weight * gc_deviation * gc_deviation
                )
                combined = state.seq + codon
                next_beam.append(
                    _BeamState(
                        combined,
                        next_ac,
                        new_gc,
                        new_log,
                        combined[-tail_keep:],
                        new_local,
                        score,
                    )
                )
        if not next_beam:
            raise InfeasibleDesignError(
                f"no feasible partial design at amino acid {position + 1} "
                f"({aa}); increase beam_width or relax constraints"
            )
        beam = _prune_beam(next_beam, params.beam_width)

    # Final exact re-ranking and Pareto filtering on the three reported objectives.
    records: list[dict[str, object]] = []
    for state in beam:
        duplicates, exact_total, duplicate_rate = kmer_repeat_metrics(
            state.seq, params.kmer
        )
        cai = math.exp(state.log_sum / length)
        gc = state.gc / dna_length
        gc_deviation = abs(gc - gc_target)
        score = (
            state.log_sum / length
            - params.repeat_weight * duplicate_rate
            - params.gc_weight * gc_deviation * gc_deviation
        )
        records.append(
            {
                "state": state,
                "cai": cai,
                "gc": gc,
                "gc_deviation": gc_deviation,
                "duplicates": duplicates,
                "total_kmers": exact_total,
                "duplicate_rate": duplicate_rate,
                "score": score,
            }
        )

    def objective_tuple(record: dict[str, object]) -> tuple[float, float, float]:
        return (
            float(record["cai"]),
            -float(record["gc_deviation"]) if params.gc_weight > 0 else 0.0,
            -float(record["duplicate_rate"]) if params.repeat_weight > 0 else 0.0,
        )

    objectives = [objective_tuple(record) for record in records]
    pareto_indices: set[int] = set()
    for i, objective in enumerate(objectives):
        if not any(
            i != j and _dominates(other, objective)
            for j, other in enumerate(objectives)
        ):
            pareto_indices.add(i)
    min_distance = math.ceil(params.diversity * dna_length)
    selected: list[tuple[int, dict[str, object]]] = []
    ranked_indices = sorted(
        range(len(records)),
        key=lambda i: (-float(records[i]["score"]), str(records[i]["state"].seq)),
    )
    for index in ranked_indices:
        record = records[index]
        sequence = str(record["state"].seq)
        if all(
            _hamming(sequence, str(chosen[1]["state"].seq)) >= min_distance
            for chosen in selected
        ):
            selected.append((index, record))
        if len(selected) >= params.top_k:
            break
    # Return designs in descending score order, not in discovery order.
    selected.sort(key=lambda pair: (-float(pair[1]["score"]), str(pair[1]["state"].seq)))

    designs: list[Design] = []
    for rank, (record_index, record) in enumerate(selected, start=1):
        state = record["state"]
        assert isinstance(state, _BeamState)
        audit = audit_design(
            state.seq,
            clean_protein,
            table,
            constraints,
            gc_min=gc_min,
            gc_max=gc_max,
            kmer=params.kmer,
        )
        if not audit.valid:
            raise CodonWeaveError(
                "internal audit rejected a design that passed search constraints: "
                + "; ".join(audit.errors)
            )
        duplicates = int(record["duplicates"])
        total = int(record["total_kmers"])
        designs.append(
            Design(
                rank=rank,
                sequence=state.seq,
                score=float(record["score"]),
                cai=float(record["cai"]),
                gc=float(record["gc"]),
                gc_deviation=float(record["gc_deviation"]),
                duplicate_kmer_rate=float(record["duplicate_rate"]),
                local_repeat_rate=state.local_repeats / total_kmers,
                duplicate_kmers=duplicates,
                total_kmers=total,
                forbidden_motifs=sum(audit.forbidden_motifs.values()),
                max_homopolymer=audit.max_homopolymer,
                pareto=record_index in pareto_indices,
                valid=audit.valid,
                errors=audit.errors,
            )
        )
    if not designs:
        raise InfeasibleDesignError("no diverse feasible designs were found")

    return OptimizationResult(
        protein=clean_protein,
        table=table,
        constraints=constraints,
        parameters=params,
        gc_min=gc_min,
        gc_max=gc_max,
        gc_target=gc_target,
        designs=designs,
        pareto_front_size=len(pareto_indices),
        candidates_evaluated=candidates_evaluated,
        elapsed_seconds=time.perf_counter() - started,
    )


def optimize_many(
    proteins: Iterable[str],
    table: CodonTable | None = None,
    constraints: ConstraintSet | None = None,
    **kwargs: object,
) -> list[OptimizationResult]:
    """Convenience wrapper that optimizes several proteins with shared settings."""
    return [
        optimize_protein(protein, table, constraints, **kwargs)  # type: ignore[arg-type]
        for protein in proteins
    ]
