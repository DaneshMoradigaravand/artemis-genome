"""Genetic code tables.

Amino-acid strings follow the NCBI layout (codons ordered TCAG x TCAG x TCAG).
Start codons follow the defaults shipped with the original Artemis ``options``
file, which are deliberately narrower than NCBI's full "alternative start" sets.
"""

from __future__ import annotations

from dataclasses import dataclass, field

_BASES = "tcag"

_TABLES: dict[int, tuple[str, str, tuple[str, ...]]] = {
    1: ("Standard", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    2: ("Vertebrate Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG", ("atg",)),
    3: ("Yeast Mitochondrial", "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("ata", "atg")),
    4: ("Mold, Protozoan, Coelenterate Mitochondrial; Mycoplasma", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    5: ("Invertebrate Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG", ("ttg", "att", "atc", "ata", "atg", "gtg")),
    6: ("Ciliate, Dasycladacean and Hexamita Nuclear", "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    9: ("Echinoderm and Flatworm Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", ("atg", "gtg")),
    10: ("Euplotid Nuclear", "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    11: ("Bacterial, Archaeal and Plant Plastid", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg", "gtg", "ttg")),
    12: ("Alternative Yeast Nuclear", "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("ctg", "atg")),
    13: ("Ascidian Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG", ("atg",)),
    14: ("Alternative Flatworm Mitochondrial", "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", ("atg",)),
    15: ("Blepharisma Nuclear", "FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    16: ("Chlorophycean Mitochondrial", "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    21: ("Trematode Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG", ("atg", "gtg")),
    22: ("Scenedesmus obliquus Mitochondrial", "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("atg",)),
    23: ("Thraustochytrium Mitochondrial", "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("att", "atg", "gtg")),
    24: ("Rhabdopleuridae Mitochondrial", "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG", ("ttg", "ctg", "atg", "gtg")),
    25: ("Candidate Division SR1 and Gracilibacteria", "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", ("ttg", "atg", "gtg")),
}


@dataclass(frozen=True)
class GeneticCode:
    """A translation table: codon -> amino acid, plus start and stop codons."""

    id: int
    name: str
    codons: dict[str, str] = field(repr=False)
    start_codons: frozenset[str] = field(repr=False)

    @property
    def stop_codons(self) -> frozenset[str]:
        return frozenset(c for c, aa in self.codons.items() if aa == "*")

    def translate_codon(self, codon: str) -> str:
        """Translate one codon. Ambiguous or invalid codons become ``X``."""
        return self.codons.get(codon.lower().replace("u", "t"), "X")

    def is_stop(self, codon: str) -> bool:
        return self.translate_codon(codon) == "*"

    def is_start(self, codon: str) -> bool:
        return codon.lower().replace("u", "t") in self.start_codons


def _build(table_id: int) -> GeneticCode:
    name, aas, starts = _TABLES[table_id]
    codons = {}
    i = 0
    for a in _BASES:
        for b in _BASES:
            for c in _BASES:
                codons[a + b + c] = aas[i]
                i += 1
    return GeneticCode(table_id, name, codons, frozenset(starts))


_CACHE: dict[int, GeneticCode] = {}


def get_code(table_id: int = 11) -> GeneticCode:
    """Return the :class:`GeneticCode` for an NCBI translation table number."""
    if table_id not in _TABLES:
        raise KeyError(f"unknown genetic code {table_id}; known: {sorted(_TABLES)}")
    if table_id not in _CACHE:
        _CACHE[table_id] = _build(table_id)
    return _CACHE[table_id]


def available_codes() -> dict[int, str]:
    return {k: v[0] for k, v in _TABLES.items()}
