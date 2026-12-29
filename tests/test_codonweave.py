"""Standard-library unit tests for CodonWeave."""

from __future__ import annotations

import contextlib
import csv
import io
import json
import math
import shutil
import unittest
import uuid
from pathlib import Path

from codonweave import (
    CodonTable,
    ConstraintSet,
    OptimizationParameters,
    audit_design,
    build_constraint_set,
    cai_of,
    optimize_protein,
    translate,
)
from codonweave.cli import main as cli_main
from codonweave.codon_table import STANDARD_CODE, CodonTableError, default_table
from codonweave.constraints import (
    ConstraintError,
    AhoCorasick,
    normalize_motif,
)
from codonweave.io import read_protein_records, safe_record_name, write_fasta
from codonweave.optimizer import (
    InfeasibleDesignError,
    InvalidInputError,
)
from codonweave.validation import (
    kmer_repeat_metrics,
    max_homopolymer,
    normalize_protein,
)

# A 63-residue N-terminal fragment of GFP (P42212), used as a realistic
# but fast test protein.
TEST_PROTEIN = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTT"
)
_TEST_TMP = Path(__file__).resolve().parent / "_tmp"
_TEST_TMP.mkdir(exist_ok=True)


@contextlib.contextmanager
def _workdir():
    """A disposable directory that inherits the workspace ACLs on Windows."""
    path = _TEST_TMP / ("case_" + uuid.uuid4().hex)
    path.mkdir()
    try:
        yield path
    finally:
        shutil.rmtree(path, ignore_errors=True)


def _all_ones_table(**overrides: float) -> CodonTable:
    counts = {codon: 1.0 for codon in STANDARD_CODE}
    counts.update(overrides)
    return CodonTable(name="unit", source="unit-test", counts=counts)


class CodonTableTests(unittest.TestCase):
    def test_bundled_table_has_64_codons_and_valid_fractions(self) -> None:
        table = default_table()
        self.assertEqual(len(table.counts), 64)
        self.assertEqual(sum(table.counts.values()), 1_372_057)
        self.assertAlmostEqual(table.weight("ATG"), 1.0)
        self.assertAlmostEqual(table.weight("TGG"), 1.0)
        for aa in "ACDEFGHIKLMNPQRSTVWY":
            self.assertAlmostEqual(max(table.weight(c) for c in table.synonyms[aa]), 1.0)

    def test_equal_table_makes_all_cai_one(self) -> None:
        table = _all_ones_table()
        self.assertAlmostEqual(cai_of("ATGAAATTTGCTTAC", table), 1.0)

    def test_relative_adaptiveness_geometric_mean(self) -> None:
        table = _all_ones_table(AAA=2.0)
        self.assertAlmostEqual(table.weight("AAA"), 1.0)
        self.assertAlmostEqual(table.weight("AAG"), 0.5)
        self.assertAlmostEqual(cai_of("AAAAAG", table), math.sqrt(0.5))

    def test_invalid_or_missing_codon_is_rejected(self) -> None:
        counts = {codon: 1 for codon in STANDARD_CODE}
        del counts["ATG"]
        with self.assertRaises(CodonTableError):
            CodonTable(name="bad", source="test", counts=counts)
        with self.assertRaises(CodonTableError):
            CodonTable(name="bad", source="test", counts={**counts, "ATG": -1})


class ConstraintTests(unittest.TestCase):
    def test_motif_normalisation(self) -> None:
        self.assertEqual(normalize_motif("  augguu "), "ATGGTT")
        with self.assertRaises(ConstraintError):
            normalize_motif("")
        with self.assertRaises(ConstraintError):
            normalize_motif("ACGN")

    def test_overlapping_matches_are_all_reported(self) -> None:
        automaton = AhoCorasick(["AG", "GAT", "GA"])
        matches = automaton.find_all("AGAT")
        self.assertEqual(
            [(m["pattern"], m["start"], m["end"]) for m in matches],
            [("AG", 0, 2), ("GA", 1, 3), ("GAT", 1, 4)],
        )
        self.assertEqual(automaton.count_matches("AGAT"), 3)

    def test_motif_can_end_inside_a_codon(self) -> None:
        automaton = AhoCorasick(["AGGA"])
        state_after_ag = automaton.step(automaton.start_state, "A")
        state_after_ag = automaton.step(state_after_ag, "G")
        self.assertGreater(state_after_ag, 0)
        # AG + GAT contains AGGA ending at the second base of the codon.
        self.assertEqual(automaton.transition_codon(state_after_ag, "GAT"), -1)
        self.assertGreaterEqual(automaton.transition_codon(state_after_ag, "GCT"), 0)

    def test_homopolymer_and_reverse_complement_sites(self) -> None:
        constraints = build_constraint_set(max_homopolymer=3)
        automaton = constraints.automaton
        state = automaton.start_state
        for base in "AAAA":
            state = automaton.step(state, base)
        self.assertTrue(automaton.is_forbidden(state))
        self.assertIn("BsaI_rc", constraints.motifs)
        self.assertIn("BsmBI_rc", constraints.motifs)
        self.assertEqual(constraints.automaton.count_matches("GGTCTC"), 1)

    def test_custom_forbidden_motif(self) -> None:
        constraints = build_constraint_set(
            use_restriction_sites=False,
            use_sd_motifs=False,
            max_homopolymer=0,
            extra_forbidden=["aug"],
        )
        self.assertIn("ATG", constraints.motifs.values())
        self.assertEqual(constraints.automaton.count_matches("ATGAAA"), 1)


class ValidationTests(unittest.TestCase):
    def test_translation_and_protein_normalisation(self) -> None:
        self.assertEqual(translate("ATGAAATTTGCTTAA"), "MKFA*")
        self.assertEqual(normalize_protein(" msK aaa*\n"), "MSKAAA")
        with self.assertRaises(ValueError):
            translate("ATGA")

    def test_kmer_repeat_metrics(self) -> None:
        duplicate, total, rate = kmer_repeat_metrics("AAAAAAA", 3)
        self.assertEqual((duplicate, total), (4, 5))
        self.assertAlmostEqual(rate, 0.8)
        self.assertEqual(kmer_repeat_metrics("ACGTACGT", 8), (0, 1, 0.0))

    def test_homopolymer_length(self) -> None:
        self.assertEqual(max_homopolymer("ACGGGGTAA"), 4)
        self.assertEqual(max_homopolymer(""), 0)

    def test_audit_rejects_forbidden_site_and_stop(self) -> None:
        constraints = build_constraint_set()
        report = audit_design(
            "ATGGAATTCTGC",
            "MEFC",
            _all_ones_table(),
            constraints,
            gc_min=0.0,
            gc_max=1.0,
        )
        self.assertFalse(report.valid)
        self.assertIn("EcoRI", report.forbidden_motifs)
        stop_report = audit_design(
            "ATGTGAAAA",
            "M*A",
            _all_ones_table(),
            build_constraint_set(use_restriction_sites=False, use_sd_motifs=False),
            gc_min=0.0,
            gc_max=1.0,
        )
        self.assertFalse(stop_report.valid)
        self.assertTrue(any("stop codon" in error for error in stop_report.errors))


class OptimizerTests(unittest.TestCase):
    def test_optimisation_satisfies_hard_constraints(self) -> None:
        result = optimize_protein(
            TEST_PROTEIN,
            parameters=OptimizationParameters(beam_width=64, top_k=3),
        )
        self.assertEqual(len(result.designs), len(set(d.sequence for d in result.designs)))
        self.assertLessEqual(len(result.designs), 3)
        self.assertGreaterEqual(result.pareto_front_size, 1)
        self.assertTrue(result.designs[0].pareto)
        for design in result.designs:
            self.assertTrue(design.valid)
            self.assertEqual(translate(design.sequence), TEST_PROTEIN)
            self.assertGreaterEqual(design.gc, 0.30 - 1e-12)
            self.assertLessEqual(design.gc, 0.70 + 1e-12)
            self.assertEqual(result.constraints.automaton.find_all(design.sequence), [])
            self.assertLessEqual(design.max_homopolymer, 5)
            audit = audit_design(
                design.sequence,
                TEST_PROTEIN,
                result.table,
                result.constraints,
                gc_min=0.30,
                gc_max=0.70,
            )
            self.assertTrue(audit.valid)
            self.assertAlmostEqual(design.cai, audit.cai)
            self.assertEqual(design.duplicate_kmers, audit.duplicate_kmers)

    def test_result_is_deterministic(self) -> None:
        params = OptimizationParameters(beam_width=64, top_k=3)
        a = optimize_protein(TEST_PROTEIN, parameters=params)
        b = optimize_protein(TEST_PROTEIN, parameters=params)
        self.assertEqual(
            [design.sequence for design in a.designs],
            [design.sequence for design in b.designs],
        )
        self.assertEqual(a.pareto_front_size, b.pareto_front_size)

    def test_extra_forbidden_motif_is_avoided(self) -> None:
        constraints = build_constraint_set(extra_forbidden=["AAA", "TTT"])
        result = optimize_protein(
            TEST_PROTEIN,
            constraints=constraints,
            parameters=OptimizationParameters(beam_width=64, top_k=3),
        )
        for design in result.designs:
            self.assertNotIn("AAA", design.sequence)
            self.assertNotIn("TTT", design.sequence)

    def test_diversity_is_respected(self) -> None:
        params = OptimizationParameters(beam_width=64, top_k=5, diversity=0.05)
        result = optimize_protein(TEST_PROTEIN, parameters=params)
        sequences = [design.sequence for design in result.designs]
        minimum = math.ceil(params.diversity * len(sequences[0]))
        for i in range(len(sequences)):
            for j in range(i + 1, len(sequences)):
                distance = sum(a != b for a, b in zip(sequences[i], sequences[j]))
                self.assertGreaterEqual(distance, minimum)

    def test_infeasible_gc_is_reported(self) -> None:
        with self.assertRaises(InfeasibleDesignError):
            optimize_protein(
                "M",
                gc_min=0.40,
                gc_max=0.60,
                gc_target=0.50,
                parameters=OptimizationParameters(beam_width=16),
            )
        # Alanine's synonymous codons have two or three G/C bases.
        with self.assertRaises(InfeasibleDesignError):
            optimize_protein("A" * 10, gc_min=0.30, gc_max=0.50, gc_target=0.40)

    def test_invalid_inputs(self) -> None:
        with self.assertRaises(InvalidInputError):
            optimize_protein("")
        with self.assertRaises(InvalidInputError):
            optimize_protein("MKZ")
        with self.assertRaises(InvalidInputError):
            optimize_protein("MK", gc_min=0.6, gc_max=0.4)
        with self.assertRaises(InvalidInputError):
            optimize_protein("MK", parameters=OptimizationParameters(beam_width=0))
        with self.assertRaises(InvalidInputError):
            optimize_protein("MK", parameters=OptimizationParameters(top_k=0))


class IoTests(unittest.TestCase):
    def test_safe_names_are_unique_and_filename_safe(self) -> None:
        used: set[str] = set()
        self.assertEqual(safe_record_name("sp|P42212|GFP", used), "sp_P42212_GFP")
        self.assertEqual(safe_record_name("sp|P42212|GFP", used), "sp_P42212_GFP_2")
        self.assertEqual(safe_record_name("***", used), "protein")

    def test_read_fasta_and_plain_sequence(self) -> None:
        with _workdir() as root:
            fasta = root / "two.fasta"
            write_fasta(fasta, [("one", "MKTAYIAKQR"), ("two", "MKT")], width=4)
            records = read_protein_records(fasta)
            self.assertEqual(records, [("one", "MKTAYIAKQR"), ("two", "MKT")])
            plain = root / "single.txt"
            plain.write_text("MKTAYIAKQR\n", encoding="utf-8")
            self.assertEqual(read_protein_records(plain), [("single", "MKTAYIAKQR")])


class CliTests(unittest.TestCase):
    def test_info_command(self) -> None:
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            code = cli_main(["info"])
        self.assertEqual(code, 0)
        self.assertIn("Escherichia coli W3110", buffer.getvalue())

    def test_optimize_command_writes_artifacts(self) -> None:
        with _workdir() as root:
            input_path = root / "input.fasta"
            output_dir = root / "out"
            csv_path = root / "summary.csv"
            input_path.write_text(
                f">fragment fragment from GFP\n{TEST_PROTEIN}\n", encoding="utf-8"
            )
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                code = cli_main(
                    [
                        "optimize",
                        "-i",
                        str(input_path),
                        "-o",
                        str(output_dir),
                        "--beam",
                        "64",
                        "--top",
                        "3",
                        "--csv",
                        str(csv_path),
                    ]
                )
            self.assertEqual(code, 0)
            fasta = output_dir / "fragment.designs.fasta"
            report = output_dir / "fragment.report.json"
            self.assertTrue(fasta.exists())
            self.assertTrue(report.exists())
            payload = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(payload["schema"], "codonweave.report.v1")
            self.assertEqual(payload["record_name"], "fragment")
            self.assertEqual(payload["protein_length"], 63)
            self.assertGreaterEqual(len(payload["designs"]), 1)
            self.assertLessEqual(len(payload["designs"]), 3)
            with csv_path.open("r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["name"], "fragment")
            self.assertEqual(rows[0]["designs"], str(len(payload["designs"])))

    def test_errors_return_exit_code_two(self) -> None:
        with _workdir() as root:
            bad = root / "bad.fasta"
            bad.write_text(">bad\nMKZ\n", encoding="utf-8")
            out = root / "out"
            stdout = io.StringIO()
            stderr = io.StringIO()
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                code = cli_main(
                    ["optimize", "-i", str(bad), "-o", str(out)]
                )
            self.assertEqual(code, 2)
            self.assertIn("invalid amino-acid", stderr.getvalue())
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
