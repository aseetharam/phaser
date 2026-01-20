"""Analysis module for haplotype proportion results.

This module provides tools for summarizing, comparing, and
visualizing haplotype proportion results.
"""

from __future__ import annotations

from phaser.analysis.comparison import (
    SampleComparison,
    SimilarityMethod,
)
from phaser.analysis.painting import (
    AncestryPainter,
    AncestryPainting,
)
from phaser.analysis.qc import (
    ProportionQC,
    QCReport,
)
from phaser.analysis.summary import (
    GenomeSummary,
    PopulationSummary,
    SampleSummary,
)

__all__ = [
    # Summary
    "GenomeSummary",
    "SampleSummary",
    "PopulationSummary",
    # Comparison
    "SampleComparison",
    "SimilarityMethod",
    # Painting
    "AncestryPainter",
    "AncestryPainting",
    # QC
    "ProportionQC",
    "QCReport",
]
