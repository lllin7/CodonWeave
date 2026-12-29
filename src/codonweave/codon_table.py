"""Codon usage tables and the standard genetic code."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from functools import cached_property, lru_cache
from importlib import resources
from pathlib import Path
from typing import Mapping

DNA_ALPHABET = "ACGT"

STANDARD_CODE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AMINO_ACIDS = tuple("ACDEFGHIKLMNPQRSTVWY")
ALL_CODONS = tuple(STANDARD_CODE)

DEFAULT_TABLE_NAME = "Escherichia coli W3110"
DEFAULT_TABLE_SOURCE = (
    "Kazusa Codon Usage Database, E. coli W3110, 4332 CDS / 1,372,057 codons; "
    "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=316407&aa=1&style=N"
)


class CodonTableError(ValueError):
    """Raised when a codon usage table is malformed."""


def normalize_codon(codon: str) -> str:
    """Convert a DNA/RNA codon to upper-case DNA (U -> T)."""
    norm = codon.strip().upper().replace("U", "T")
    if len(norm) != 3 or any(base not in DNA_ALPHABET for base in norm):
        raise CodonTableError(f"invalid codon: {codon!r}")
    return norm


@dataclass(frozen=True)
class CodonTable:
    """A codon usage table with standard-code synonyms and CAI weights.

    ``counts`` maps each of the 64 standard codons to a non-negative count
    (or frequency).  Counts are normalised per amino acid to obtain relative
    adaptiveness weights, so a table may be supplied as raw codon counts from
    a genome or as arbitrary positive frequencies.
    """

    name: str
    source: str
    counts: Mapping[str, float]
    _synonyms: dict[str, tuple[str, ...]] = field(init=False, repr=False, compare=False)
    _weights: dict[str, float] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if set(self.counts) != set(STANDARD_CODE):
            missing = sorted(set(STANDARD_CODE) - set(self.counts))
            extra = sorted(set(self.counts) - set(STANDARD_CODE))
            raise CodonTableError(
                f"table must contain exactly the 64 standard codons; "
                f"missing={missing}, extra={extra}"
            )
        cleaned: dict[str, float] = {}
        for codon in ALL_CODONS:
            try:
                value = float(self.counts[codon])
            except (TypeError, ValueError) as exc:
                raise CodonTableError(f"non-numeric count for {codon}") from exc
            if value < 0:
                raise CodonTableError(f"negative count for {codon}: {value}")
            cleaned[codon] = value
        object.__setattr__(self, "counts", cleaned)

        synonyms: dict[str, list[str]] = {aa: [] for aa in AMINO_ACIDS + ("*",)}
        for codon, aa in STANDARD_CODE.items():
            synonyms[aa].append(codon)
        object.__setattr__(
            self, "_synonyms", {aa: tuple(codons) for aa, codons in synonyms.items()}
        )

        weights: dict[str, float] = {}
        for aa, codons in synonyms.items():
            positive = [cleaned[c] for c in codons if cleaned[c] > 0]
            if not positive:
                raise CodonTableError(f"all codons for amino acid {aa!r} have zero count")
            maximum = max(positive)
            for codon in codons:
                weights[codon] = cleaned[codon] / maximum if maximum > 0 else 0.0
        object.__setattr__(self, "_weights", weights)

    @classmethod
    def from_csv(
        cls,
        path: str | Path,
        *,
        name: str | None = None,
        source: str | None = None,
    ) -> "CodonTable":
        """Load a table from ``amino_acid,codon,count`` CSV.

        ``count`` is the preferred column name; ``fraction`` is accepted as
        an alias.  Counts need not sum to a fixed pre-specified total because
        they are normalised per amino acid.
        """
        path = Path(path)
        counts: dict[str, float] = {}
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            fields = set(reader.fieldnames or ())
            codon_col = "codon" if "codon" in fields else None
            count_col = "count" if "count" in fields else ("fraction" if "fraction" in fields else None)
            if codon_col is None or count_col is None:
                raise CodonTableError(
                    f"{path}: CSV needs columns 'codon' and 'count' (or 'fraction')"
                )
            for lineno, row in enumerate(reader, start=2):
                codon = normalize_codon(row[codon_col])
                expected = STANDARD_CODE[codon]
                if "amino_acid" in fields and row["amino_acid"].strip():
                    supplied = row["amino_acid"].strip().upper().replace("STOP", "*")
                    if supplied != expected:
                        raise CodonTableError(
                            f"{path}:{lineno}: amino acid {supplied!r} does not match "
                            f"{codon} ({expected})"
                        )
                if codon in counts:
                    raise CodonTableError(f"{path}:{lineno}: duplicate codon {codon}")
                counts[codon] = float(row[count_col])
        return cls(
            name=name or path.stem,
            source=source or str(path),
            counts=counts,
        )

    @property
    def synonyms(self) -> dict[str, tuple[str, ...]]:
        """All standard codons grouped by amino acid (including stops)."""
        return {aa: tuple(codons) for aa, codons in self._synonyms.items()}

    @property
    def weights(self) -> dict[str, float]:
        """Relative adaptiveness w(c) = count(c) / max synonymous count."""
        return dict(self._weights)

    def weight(self, codon: str) -> float:
        """Relative adaptiveness of a codon."""
        return self._weights[normalize_codon(codon)]

    def best_codon(self, amino_acid: str) -> str:
        """Return the highest-frequency codon for an amino acid."""
        codons = self._synonyms[amino_acid]
        return max(codons, key=lambda c: (self.counts[c], c))

    def gc_of_codon(self, codon: str) -> int:
        """Number of G/C nucleotides in a codon."""
        return sum(base in "GC" for base in normalize_codon(codon))

    def to_dict(self) -> dict[str, str]:
        return {"name": self.name, "source": self.source}


def default_table_path() -> Path:
    """Filesystem path to the bundled E. coli W3110 table."""
    return Path(resources.files("codonweave").joinpath("data", "ecoli_w3110.csv"))


@lru_cache(maxsize=1)
def default_table() -> CodonTable:
    """Load the bundled E. coli W3110 codon usage table."""
    return CodonTable.from_csv(
        default_table_path(),
        name=DEFAULT_TABLE_NAME,
        source=DEFAULT_TABLE_SOURCE,
    )
