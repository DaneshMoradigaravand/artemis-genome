# artemis-genome

A Python reimplementation of **Artemis**, the genome browser and annotation
tool developed in Julian Parkhill's group at the Wellcome Sanger Institute
([sanger-pathogens/Artemis](https://github.com/sanger-pathogens/Artemis)),
packaged as a pip-installable library with a Qt desktop app.

![Artemis main window](docs/screenshot.png)

## Install

```bash
pip install "artemis-genome[gui]"      # library + desktop app (PySide6)
pip install artemis-genome             # library + command line only, no dependencies
```

From a checkout: `pip install -e ".[gui]"` (or `".[test]"` for the test suite).

### With conda

The repository ships a conda recipe (`recipe/meta.yaml`, noarch, PySide6 from
conda-forge). Build and install it locally:

```bash
conda install -c conda-forge conda-build
conda build -c conda-forge recipe
conda create -n artemis -c local -c conda-forge artemis-genome
conda activate artemis
artemis genome.embl
```

Or get a development environment with everything, installed editable:

```bash
conda env create -f environment.yml
conda activate artemis-genome
```

The `conda` GitHub Actions workflow builds the package on Linux, macOS and
Windows and uploads the `.conda` file as a build artifact. Publishing on
bioconda/conda-forge needs a public repository and a tagged release; the
recipe header explains the one-line source change for that.

## The desktop app

```bash
artemis genome.embl                    # like the original `art genome.embl`
artemis genome.fasta predictions.gff3  # sequence plus extra feature entries
```

The window follows the classic Artemis layout:

* **GC plot** (Graph menu: GC content, GC skew, AT skew, GC3; adjustable window).
* **Overview display** and a **base-level display**, each with the nine Artemis
  lanes: forward frames +3/+2/+1, forward DNA, scale, reverse DNA and reverse
  frames -1/-2/-3. Stop codons are black ticks in the frame lanes (start
  codons optional), coding features sit in the frame they are translated in
  (each exon separately, honouring `/codon_start`), other features on the DNA
  lines. Zoomed in, bases and six-frame amino acids are drawn
  ([example](docs/base-view.png)).
* **Feature list** with a filter box; selection is shared by every view.
* **Feature editor** (double-click a feature): key, location and qualifiers
  in EMBL syntax, with validation and a button to recompute `/translation`.
* **Navigator** (Ctrl+G): go to a base, a feature name or qualifier text,
  a base pattern (both strands) or an amino acid string (six frames).
* **Create**: new feature from a dragged base range, mark open reading frames.
* **Edit**: delete or reverse-complement features, insert bases (features
  downstream shift, as in Artemis).
* **Genetic code** menu with the NCBI tables Artemis ships (1-6, 9-16, 21-25).
* Save as EMBL, GenBank, GFF3 or FASTA; export selected bases or proteins.

Mouse: click to select, Shift-click to add, drag on the DNA lines to select
bases, wheel to scroll, Ctrl+wheel to zoom, right-click for options.

## The library

```python
import artemis_genome as art

entry = art.load("genome.gbk")              # EMBL, GenBank, GFF3, FASTA, raw; .gz ok
print(entry.name, entry.length, entry.translation_table)

for cds in entry.find(key="CDS"):
    print(cds.label, cds.location, cds.translate()[:30])

gene = entry.get("SPBC1215.02c")            # by ID, locus_tag, systematic_id, gene...
gene.qualifiers.set("product", "DEC1 homologue")
entry.add(art.Feature("misc_feature", "complement(100..250)", [("note", "manual")]))

seq = entry.sequence
seq.stop_codons()                           # {'+1': [...], ..., '-3': [...]}
list(seq.orfs(min_length=300))              # ORFs in all six frames
seq.window_plot("gc_skew", window=5000)

art.write(entry, "out.gff3")                # format from extension
```

Locations keep the full INSDC syntax (`join`, `order`, `complement`, `<`/`>`
partials, `^`, `a.b`, remote `ACC:1..5`) and trans-spliced mixed-strand joins.
GFF3 lines sharing an `ID`, or CDS/exon/UTR lines sharing a `Parent`, become
one multi-segment feature as Artemis shows them, and GFF phases are written
back from the reading frame.

## Command line

```
artemis info      genome.embl                  # entries, GC, feature counts by key
artemis convert   genome.embl genome.gff3      # any -> EMBL/GenBank/GFF3/FASTA
artemis translate genome.gbk -o proteins.fa    # CDS protein FASTA
artemis orfs      genome.fa -m 300 -o orfs.gff3
artemis gc        genome.fa -w 1000 --kind gc_skew
artemis stops     genome.fa
```

## Status

Milestone 1 covers the core of Artemis: file formats, the feature model and
the main browsing/annotation window. Not yet ported: ACT (comparison view),
BAM/CRAM and VCF tracks (BamView), DNAPlotter, Chado database access, running
external programs (BLAST etc.), undo, and indexed FASTA/GFF for very large
genomes.

## Tests

```bash
pip install -e ".[test]"
QT_QPA_PLATFORM=offscreen pytest
```

The test data in `tests/data` comes from the original Artemis repository.

## License

GPL-3.0-or-later, the same as the original Artemis.
