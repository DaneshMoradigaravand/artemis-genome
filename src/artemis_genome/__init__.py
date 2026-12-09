"""artemis-genome: a Python reimplementation of the Artemis genome browser
and annotation tool (originally developed in Julian Parkhill's group at the
Wellcome Sanger Institute).

Quick start::

    import artemis_genome as art
    entry = art.load("genome.embl")
    for cds in entry.find(key="CDS"):
        print(cds.label, cds.translate()[:20])
"""

from .codon import GeneticCode, available_codes, get_code
from .entry import Entry, EntryGroup
from .feature import Feature, Qualifiers
from .io import load, load_group, read, write
from .location import Location, LocationError, Segment
from .sequence import FRAMES, ORF, Frame, Sequence, reverse_complement, translate

__version__ = "0.6.0"

__all__ = [
    "Entry", "EntryGroup", "Feature", "Qualifiers", "Location", "LocationError", "Segment",
    "Sequence", "Frame", "FRAMES", "ORF", "GeneticCode", "get_code", "available_codes",
    "translate", "reverse_complement", "load", "load_group", "read", "write", "__version__",
]
