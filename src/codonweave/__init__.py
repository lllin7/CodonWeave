"""CodonWeave: constraint-aware codon optimization for E. coli."""

__version__ = "0.1.0"

from .codon_table import CodonTable, default_table
from .constraints import ConstraintSet, build_constraint_set
from .optimizer import (
    CodonWeaveError,
    Design,
    InfeasibleDesignError,
    OptimizationParameters,
    OptimizationResult,
    optimize_protein,
)
from .validation import audit_design, cai_of, gc_content, translate

__all__ = [
    "CodonTable",
    "CodonWeaveError",
    "ConstraintSet",
    "Design",
    "InfeasibleDesignError",
    "OptimizationParameters",
    "OptimizationResult",
    "audit_design",
    "build_constraint_set",
    "cai_of",
    "default_table",
    "gc_content",
    "optimize_protein",
    "translate",
]

