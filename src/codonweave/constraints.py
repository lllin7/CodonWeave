"""Hard sequence constraints and the Aho-Corasick matcher."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from typing import Iterable, Mapping

DNA_ALPHABET = "ACGT"
BASE_INDEX = {base: i for i, base in enumerate(DNA_ALPHABET)}


class ConstraintError(ValueError):
    """Raised when a constraint definition is invalid."""


def normalize_motif(motif: str) -> str:
    """Normalise a DNA motif to upper-case DNA and validate its alphabet."""
    norm = motif.strip().upper().replace("U", "T")
    if not norm:
        raise ConstraintError("empty forbidden motif")
    if any(base not in DNA_ALPHABET for base in norm):
        raise ConstraintError(
            f"forbidden motif {motif!r} must contain only A/C/G/T (or U); "
            "ambiguous bases are not supported"
        )
    return norm


# Common cloning sites.  All entries are palindromic except BsaI/BsmBI, for
# which both orientations are listed explicitly.
BUILTIN_RESTRICTION_SITES: dict[str, str] = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "XhoI": "CTCGAG",
    "NotI": "GCGGCCGC",
    "NdeI": "CATATG",
    "XbaI": "TCTAGA",
    "SacI": "GAGCTC",
    "PstI": "CTGCAG",
    "KpnI": "GGTACC",
    "SalI": "GTCGAC",
    "NcoI": "CCATGG",
    "SpeI": "ACTAGT",
    "MluI": "ACGCGT",
    "BglII": "AGATCT",
    "AvrII": "CCTAGG",
    "BsaI": "GGTCTC",
    "BsaI_rc": "GAGACC",
    "BsmBI": "CGTCTC",
    "BsmBI_rc": "GAGACG",
}

# Heuristic internal ribosome-entry-like motifs.  These are deliberately
# short and conservative; they are not a mechanistic RBS accessibility model.
BUILTIN_SD_MOTIFS: dict[str, str] = {
    "SD_AGGAGG": "AGGAGG",
    "SD_AAGGAG": "AAGGAG",
    "SD_GGAGG": "GGAGG",
}


class AhoCorasick:
    """Aho-Corasick automaton over the DNA alphabet.

    The automaton reports every forbidden pattern ending at each nucleotide,
    including overlapping occurrences.  ``step`` is O(1) per base so the
    optimiser can test a codon extension in constant time.
    """

    def __init__(self, patterns: Iterable[str]):
        self.patterns = tuple(sorted(set(patterns)))
        self._next: list[list[int]] = [[-1, -1, -1, -1]]
        self._fail: list[int] = [0]
        self._out: list[bool] = [False]
        self._outputs: list[list[str]] = [[]]

        for pattern in self.patterns:
            node = 0
            for base in pattern:
                if base not in BASE_INDEX:
                    raise ConstraintError(f"invalid base in motif: {pattern!r}")
                idx = BASE_INDEX[base]
                nxt = self._next[node][idx]
                if nxt == -1:
                    nxt = len(self._next)
                    self._next[node][idx] = nxt
                    self._next.append([-1, -1, -1, -1])
                    self._fail.append(0)
                    self._out.append(False)
                    self._outputs.append([])
                node = nxt
            self._out[node] = True
            if pattern not in self._outputs[node]:
                self._outputs[node].append(pattern)

        queue: deque[int] = deque()
        for idx in range(4):
            child = self._next[0][idx]
            if child == -1:
                self._next[0][idx] = 0
            else:
                self._fail[child] = 0
                queue.append(child)

        while queue:
            node = queue.popleft()
            fail = self._fail[node]
            self._out[node] = self._out[node] or self._out[fail]
            for pattern in self._outputs[fail]:
                if pattern not in self._outputs[node]:
                    self._outputs[node].append(pattern)
            for idx in range(4):
                child = self._next[node][idx]
                if child == -1:
                    self._next[node][idx] = self._next[fail][idx]
                else:
                    self._fail[child] = self._next[fail][idx]
                    queue.append(child)

    @property
    def start_state(self) -> int:
        return 0

    def step(self, state: int, base: str) -> int:
        """Advance one nucleotide and return the new state."""
        try:
            return self._next[state][BASE_INDEX[base]]
        except KeyError as exc:
            raise ConstraintError(f"invalid DNA base: {base!r}") from exc

    def transition_codon(self, state: int, codon: str) -> int:
        """Advance by three bases, returning -1 if a motif ends on any base.

        Checking after every base is essential: a motif can end at the first
        or second base of a codon and no longer be visible in the final state.
        """
        for base in codon:
            state = self._next[state][BASE_INDEX[base]]
            if self._out[state]:
                return -1
        return state

    def is_forbidden(self, state: int) -> bool:
        """Whether any forbidden motif ends in ``state``."""
        return self._out[state]

    def find_all(self, text: str) -> list[dict[str, object]]:
        """Return every match as ``{pattern, start, end}`` (0-based, end-exclusive)."""
        state = 0
        matches: list[dict[str, object]] = []
        for pos, base in enumerate(text):
            if base not in BASE_INDEX:
                continue
            state = self._next[state][BASE_INDEX[base]]
            if self._out[state]:
                for pattern in self._outputs[state]:
                    matches.append(
                        {"pattern": pattern, "start": pos + 1 - len(pattern), "end": pos + 1}
                    )
        matches.sort(key=lambda m: (m["start"], m["end"], m["pattern"]))
        return matches

    def count_matches(self, text: str) -> int:
        """Count all motif occurrences, including overlaps."""
        state = 0
        count = 0
        for base in text:
            if base not in BASE_INDEX:
                continue
            state = self._next[state][BASE_INDEX[base]]
            if self._out[state]:
                count += len(self._outputs[state])
        return count


@dataclass(frozen=True)
class ConstraintSet:
    """Definition of all hard sequence constraints."""

    motif_names: Mapping[str, str]
    max_homopolymer: int
    automaton: AhoCorasick

    @property
    def motifs(self) -> dict[str, str]:
        return dict(self.motif_names)

    def pattern_to_names(self) -> dict[str, list[str]]:
        mapping: dict[str, list[str]] = {}
        for name, pattern in self.motif_names.items():
            mapping.setdefault(pattern, []).append(name)
        return mapping


def homopolymer_motifs(max_homopolymer: int) -> dict[str, str]:
    """Motifs of length max_homopolymer+1 for each base."""
    if max_homopolymer < 0:
        raise ConstraintError("max_homopolymer must be >= 0 (0 disables the limit)")
    if max_homopolymer == 0:
        return {}
    length = max_homopolymer + 1
    return {f"poly_{base}_{length}": base * length for base in DNA_ALPHABET}


def build_constraint_set(
    *,
    use_restriction_sites: bool = True,
    use_sd_motifs: bool = True,
    max_homopolymer: int = 5,
    extra_forbidden: Iterable[str] = (),
) -> ConstraintSet:
    """Build the automaton and metadata for the requested hard constraints.

    Parameters
    ----------
    use_restriction_sites:
        Forbid common cloning sites, including both orientations of the type
        IIS sites BsaI and BsmBI.
    use_sd_motifs:
        Forbid short Shine-Dalgarno-like motifs inside the coding sequence.
    max_homopolymer:
        Maximum allowed run of one nucleotide; 0 disables the homopolymer
        constraint.
    extra_forbidden:
        Additional DNA motifs (U is accepted and converted to T).
    """
    motifs: dict[str, str] = {}
    if use_restriction_sites:
        motifs.update(BUILTIN_RESTRICTION_SITES)
    if use_sd_motifs:
        motifs.update(BUILTIN_SD_MOTIFS)
    for name, pattern in homopolymer_motifs(max_homopolymer).items():
        if pattern not in motifs.values():
            motifs[name] = pattern
    for idx, raw in enumerate(extra_forbidden, start=1):
        pattern = normalize_motif(raw)
        existing = next((n for n, p in motifs.items() if p == pattern), None)
        if existing is None:
            motifs[f"user_{idx}"] = pattern

    # Aho-Corasick works on unique patterns; metadata keeps every name.
    automaton = AhoCorasick(motifs.values())
    return ConstraintSet(motif_names=dict(motifs), max_homopolymer=max_homopolymer, automaton=automaton)
