"""Small FASTA helpers used by the CLI and example scripts."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable

DNA_ALPHABET = set("ACGT")


class InputFormatError(ValueError):
    """Raised when an input FASTA/protein file cannot be parsed."""


def safe_record_name(name: str, used: set[str] | None = None) -> str:
    """Return a filename-safe, unique record name."""
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", name.strip()).strip("._-")
    if not cleaned:
        cleaned = "protein"
    if used is None:
        return cleaned
    candidate = cleaned
    suffix = 2
    while candidate in used:
        candidate = f"{cleaned}_{suffix}"
        suffix += 1
    used.add(candidate)
    return candidate


def read_protein_records(path: str | Path) -> list[tuple[str, str]]:
    """Read protein records from FASTA or a plain single-sequence file.

    The returned names are filename-safe and unique within the file.
    """
    path = Path(path)
    text = path.read_text(encoding="utf-8-sig")
    stripped = text.lstrip()
    used: set[str] = set()
    records: list[tuple[str, str]] = []
    if stripped.startswith(">"):
        name: str | None = None
        chunks: list[str] = []

        def flush() -> None:
            nonlocal name, chunks
            if name is None:
                return
            sequence = "".join("".join(chunks).split())
            if not sequence:
                raise InputFormatError(f"{path}: empty FASTA record {name!r}")
            records.append((safe_record_name(name, used), sequence))
            name = None
            chunks = []

        for lineno, raw_line in enumerate(text.splitlines(), start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                if not header:
                    raise InputFormatError(f"{path}:{lineno}: empty FASTA header")
                name = header.split()[0]
            else:
                if name is None:
                    raise InputFormatError(f"{path}:{lineno}: sequence before first header")
                chunks.append(line)
        flush()
    else:
        sequence = "".join(stripped.split())
        if not sequence:
            raise InputFormatError(f"{path}: empty protein file")
        records.append((safe_record_name(path.stem, used), sequence))
    if not records:
        raise InputFormatError(f"{path}: no protein records found")
    return records


def wrap_sequence(sequence: str, width: int = 60) -> str:
    return "\n".join(sequence[i : i + width] for i in range(0, len(sequence), width))


def write_fasta(path: str | Path, records: Iterable[tuple[str, str]], width: int = 60) -> None:
    """Write (header, sequence) records in FASTA format."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            handle.write(wrap_sequence(sequence, width))
            handle.write("\n")

