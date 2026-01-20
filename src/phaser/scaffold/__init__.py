"""
Scaffold ordering and orientation module.

This module provides tools for ordering and orienting contigs into
pseudomolecules using genetic map information and haplotype continuity.
"""

from __future__ import annotations

from phaser.scaffold.contig_markers import (
    ContigMarkerMap,
    ContigPlacement,
    MappedMarker,
)
from phaser.scaffold.continuity import (
    ContinuityScore,
    HaplotypeContinuityScorer,
    ProblematicJoin,
)
from phaser.scaffold.gaps import (
    GapEstimate,
    GapEstimator,
)
from phaser.scaffold.ordering import (
    OrderedContig,
    ScaffoldOrderer,
    ScaffoldOrdering,
)
from phaser.scaffold.orientation import (
    ContigOrienter,
    OrientationCall,
)
from phaser.scaffold.validation import (
    Inversion,
    ScaffoldValidator,
    UnexpectedSwitch,
    ValidationReport,
)

__all__ = [
    # Contig markers
    "ContigMarkerMap",
    "ContigPlacement",
    "MappedMarker",
    # Ordering
    "OrderedContig",
    "ScaffoldOrderer",
    "ScaffoldOrdering",
    # Orientation
    "ContigOrienter",
    "OrientationCall",
    # Continuity
    "ContinuityScore",
    "HaplotypeContinuityScorer",
    "ProblematicJoin",
    # Gaps
    "GapEstimate",
    "GapEstimator",
    # Validation
    "Inversion",
    "ScaffoldValidator",
    "UnexpectedSwitch",
    "ValidationReport",
]
