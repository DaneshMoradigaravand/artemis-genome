<img src="src/artemis_genome/resources/artemis.svg" width="96" align="right" alt="Artemis icon">

# artemis-genome

A Python reimplementation of **Artemis**, the genome browser and annotation
tool developed in Julian Parkhill's group at the Wellcome Sanger Institute
([sanger-pathogens/Artemis](https://github.com/sanger-pathogens/Artemis)),
packaged as a pip-installable library with a Qt desktop app.

![Artemis main window](docs/screenshot.png)

## Download the desktop app

Ready-to-run builds are attached to each
[GitHub Release](https://github.com/DaneshMoradigaravand/artemis-genome/releases):

| Platform | File |
|---|---|
| macOS, Apple Silicon (M1-M4) | `Artemis-<version>-macos-arm64.dmg` |
| Windows 10/11 | `Artemis-<version>-windows-x64.zip` (run `Artemis\Artemis.exe`) |
| Linux x86-64 | `Artemis-<version>-linux-x64.tar.gz` (run `Artemis/Artemis`) |

On macOS open the .dmg and drag **Artemis** onto **Applications**. The app is
not notarized by Apple yet, so the first time you open it right-click (or
Ctrl-click) Artemis ▸ **Open** ▸ **Open**, or use System Settings ▸ Privacy &
Security ▸ **Open Anyway**. Artemis registers itself for .embl, .gbk, .gff3
and .fasta files, so you can double-click those or drop them on the Dock icon.

The builds are made by the `desktop-apps` workflow (PyInstaller); to build
one yourself: `pip install ".[gui]" pyinstaller pillow && python packaging/make_icons.py
&& pyinstaller packaging/artemis.spec` (on macOS then
`packaging/make_dmg.sh Artemis.dmg`). On Linux with a pip install,
`artemis install-desktop` adds Artemis to the applications menu.

## Install as a Python package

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
conda create -n artemis -c local -c conda-forge -c bioconda artemis-genome blast
conda activate artemis
artemis genome.embl
```

Or get a development environment with everything, installed editable:

```bash
conda env create -f environment.yml
conda activate artemis-genome
```

BLAST+ is optional and comes from bioconda: `conda install -c bioconda blast`.

The `conda` GitHub Actions workflow builds the package on Linux, macOS and
Windows and uploads the `.conda` file as a build artifact. Publishing on
bioconda/conda-forge needs a public repository and a tagged release; the
recipe header explains the one-line source change for that.

## The desktop app

```bash
artemis genome.embl                    # like the original `art genome.embl`
artemis genome.fasta predictions.gff3  # sequence plus extra feature entries
artemis genome.fasta reads.bam calls.vcf.gz   # with read and variant tracks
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
* **Feature editor** (Option/Alt-double-click a feature, or Ctrl+E): key, location and qualifiers
  in EMBL syntax, with validation and a button to recompute `/translation`.
* **Navigator** (Ctrl+G): go to a base, a feature name or qualifier text,
  a base pattern (both strands) or an amino acid string (six frames).
* **Mouse and keys, as in Artemis**:
  * Click a frame line to select the codon under the pointer, or a DNA line
    to select one base. Shift-click extends the selection; dragging selects a
    codon-aligned range.
  * Option (Alt) or Control-click inside a CDS selects the codon there
    instead of the feature. The yellow selection line above the displays (and
    the hover tooltip) shows the codon, its amino acid, and its position in
    the CDS, e.g. `codon 4 (W) of 290 in CDS SPBC1215.01`.
  * Clicking an exon of a joined feature selects that exon ("exon no. 2").
    Dragging the end base of a selected feature's exon moves that end.
  * Double-click selects and centres a feature. Option-double-click edits it,
    or, on empty frame-line space, selects the open reading frame there.
  * Press `Z` to zoom to the selection. Source features are hidden unless you
    turn on View ▸ Show source features. The entry bar has a checkbox to
    show or hide each entry.
* **Undo / redo** (Edit ▸ Undo, Cmd/Ctrl+Z; Redo, Shift+Cmd/Ctrl+Z) for
  feature edits, deletions, new entries, copied or moved features and base
  insertions (30 levels).
* **ACT, the Artemis Comparison Tool** (File ▸ Open ACT comparison…, or
  `artemis act seq1.embl seq1_v_seq2.crunch seq2.embl [comparison seq3 …]`):
  * Genomes stacked with the matches between them: red for the same
    orientation, blue for inverted, shaded by % identity.
  * Comparison files can be MSPcrunch `.crunch` or BLAST tabular
    (`-outfmt 6`). A file made the other way round is turned round
    automatically. Leave the comparison empty and tick BLAST to make one with
    blastn.
  * Click a match to select the matched bases in both genomes; double-click
    to line the genomes up on it.
  * A score slider beside each comparison hides weaker matches. Right-click
    for View Selected Matches, Set Score / Percent ID Cutoffs, Lock
    Sequences, Colour reverse & forward the same, Ignore Self Matches and
    Save Comparison File. Each genome has "Edit in Artemis".
* **Circular plot, like DNAPlotter** (View ▸ Circular plot, or
  `artemis dnaplotter genome.embl`):
  * Rings for forward and reverse CDS, RNA genes and other features, plus
    GC content and GC skew rings, tick marks with numbers, and the name and
    length in the centre.
  * Options ▸ Track Manager chooses each ring's feature keys, strand, colour
    and width. Options ▸ Display as Circular Plot switches to a linear map.
    File ▸ Read In Entry on Separate Track adds a feature file as its own
    ring.
  * Click a feature to select it in Artemis. Save the picture as PNG, JPEG
    or SVG.
* **Course-style workflows** (as in the Artemis practicals):
  * Goto menu: start and end of the selection, of the selected feature and
    of the sequence, plus *Feature base…* and *Feature amino acid…* to jump
    to a position inside the selected feature. Right-click ▸ *Zoom to
    Selection*.
  * Navigator (Ctrl+G): go to a base, a gene name (`fts` finds ftsA, ftsZ…),
    a feature key (`tRNA`), a qualifier value (`pseudogene`), a base pattern
    (IUPAC codes allowed) or an amino acid string (`X` matches anything,
    all six frames). Press Goto again for the next match.
  * View ▸ *Selection (EMBL format)* and View ▸ *Feature plots* (Kyte-Doolittle
    hydrophobicity, Hopp-Woods hydrophilicity and Lupas coiled coils for a
    CDS).
  * Graph menu: tick any number of graphs (GC content, GC frame plot, GC and
    AT deviation). Each graph has a window-size scrollbar on its right and a
    right-click *Set the Window Size…*.
  * Run ▸ *NCBI BLAST in web browser* opens blastn, blastx, tblastx or blastp
    with the selection filled in (it is also copied to the clipboard). BLAST
    results show each hit's alignment, with identities and "+" for positives.
  * Edit ▸ *Subsequence (and Features)* opens the selected region in a new
    window with two "no name" entries (bases, and features). Create ▸ *New
    entry*, Edit ▸ *Copy / Move selected features to* an entry, and File ▸
    *Save an Entry As* to write any entry, for example as `spi2.tab` or a
    combined EMBL file. Right-click an entry in the entry bar to make it the
    default entry.
* **Extract the selection**: drag along a DNA line to select bases (on the
  reverse line you get the reverse complement), or click features. Then
  Edit ▸ Copy bases (Ctrl+C) / Copy amino acids (Ctrl+Shift+C), View ▸
  Bases / Amino acids of selection (a FASTA window with Copy and Save), or
  File ▸ Write ▸ bases, amino acids, upstream or downstream bases to a FASTA
  file. Features give their spliced bases or translation; the right-click
  menu has the same entries.
* **Create**: new feature from a dragged base range, mark open reading frames.
* **Edit**: delete or reverse-complement features, insert bases (features
  downstream shift, as in Artemis).
* **Read and variant tracks** (File ▸ Add BAM / VCF track, or list `.bam` /
  `.vcf.gz` files after the sequence on the command line), modelled on
  Artemis's BamView:
  * A coverage plot plus reads (forward blue, reverse purple, MAPQ 0 grey).
    Zoomed to base level, the reads are drawn as letters. Bases that differ
    from the reference are SNP marks (red, or red on yellow at base level).
    Insertions are purple ticks and deletions are lines.
  * Columns where at least 20% of reads differ from the reference are shaded
    red, so true SNPs stand out from scattered sequencing errors. Hover a
    read base to see its quality.
  * Click a read to select it (Shift-click adds more). Its bases become the
    selection, and the selection line shows its name, position, strand,
    MAPQ, CIGAR, flag, read group and mate. Its mate is outlined too.
  * Right-click for the BamView menu:
    * Views: Stack, Strand Stack, Paired Stack or Coverage.
    * Colour By: strand, mapping quality, read group, pair orientation or none.
    * Show: Orientation, SNP marks, Mark Insertions and SNP columns.
    * Analyse: List SNP columns, with depth and % of reads differing.
    * Read Groups…, Filter Reads… (MAPQ, duplicates, secondary, QC fail,
      proper pairs), Read Coverage Threshold… and List Reads…
  * VCF variants are coloured by base or type, with one row per sample (het
    light, hom-alt dark).
  * Both readers are pure Python. A BAM needs its `.bai` index for fast
    access, and CRAM and BCF are not supported yet.
    ([screenshot](docs/tracks.png))
* **BLAST** (Run ▸ BLAST, Ctrl+B): blastn/blastx/tblastx/blastp on selected
  features or bases against a local database or NCBI's servers
  (`-remote`), or search this genome with a pasted query (blastn, tblastn,
  tblastx). Hits become features in a new "BLAST" entry, mapped back onto
  the genome through exon joins, and are listed in a results table. You can
  also load existing tabular results (`-outfmt 6` / `-m 8`). Needs BLAST+ on
  `PATH` (`conda install -c bioconda blast`) or `BLAST_PATH` set.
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
artemis coverage  reads.bam chr1:10000-20000 -b 100   # mean depth per bin
artemis blast     genome.embl proteins.fa -p tblastn -o hits.gff3
```

BAM, VCF and BLAST are also available from Python:

```python
from artemis_genome.bam import BamFile
from artemis_genome.vcf import VcfFile
from artemis_genome.blast import run_blast, hits_to_features

with BamFile("reads.bam") as bam:
    for read in bam.fetch("chr1", 10_000, 10_500):
        print(read.name, read.start, read.cigar_string)
    depth = bam.coverage("chr1", 1, 50_000, bins=100)

snps = [v for v in VcfFile("calls.vcf.gz").fetch("chr1", 1, 50_000) if v.kind == "snp"]

hits = run_blast("tblastn", open("query.fa").read(), subject_fasta=f">chr1\n{entry.sequence}\n")
entry_features = hits_to_features(hits, side="subject")
```

## Status

Version 0.4 covers the core of Artemis (file formats, feature model, the
browsing/annotation window), BamView-style read and VCF tracks, and running
BLAST. Not yet ported: ACT (comparison view), CRAM and BCF, DNAPlotter, Chado
database access, other external programs, undo, and indexed FASTA/GFF for
very large genomes.

## Tests

```bash
pip install -e ".[test]"
QT_QPA_PLATFORM=offscreen pytest
```

The test data in `tests/data` comes from the original Artemis repository.

## License

GPL-3.0-or-later, the same as the original Artemis.
