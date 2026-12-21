# Annotating sequences: sequences_to_features

Annotates sequences in SBOL, GenBank, or FASTA target files using a feature library. Supports BWA, Minimap2, and BLASTN (DNA-level) and Prokka (protein-level) annotation methods. FlashText, the exact string matcher of SYNBICT 1, is available as `-flashtext` for comparison: it reads the same library sequences and part store as the aligners, but its trie is rebuilt in every run and costs ~360 bytes of memory per library base, and it cannot report overlapping or nested parts. The aligners with `-exact` cover exact matching without either limit.

---

## External tool requirements

Only needed for the corresponding alignment method:

| Tool | Required for |
|------|-------------|
| `bwa` | `-bwa` mode |
| `minimap2` | `-minimap2` mode |
| `blastn` | `-blastn` mode |
| `prokka` | `-prokka` mode |

`-flashtext` needs no external tool. `-bi` builds the BWA, Minimap2 and BLAST indexes in one go, so it needs all three of those tools.

---

## Running from the SYNBICT root directory

All commands below should be run from the SYNBICT root:

```bash
cd /path/to/SYNBICT
```

The tool is invoked as a Python module:

```bash
python -m sequences_to_features [arguments]
```

---

## Workflow

### Step 1 — Build the alignment index and part store

This pre-computes, from your feature library, everything annotation reads. Only needed once per library; rebuild it whenever the library changes.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -bi
```

This writes to the current directory:

| File | Contents |
|------|----------|
| `test.fasta` | every library DNA part, for the aligners |
| `test.*` | the BWA, BLAST and Minimap2 indexes built from `test.fasta` |
| `test_protein.fasta` | the translated CDS parts (`CDS_000001`, …), for Prokka |
| `test.parts.sqlite` | the part store: each part's sequence and metadata, plus its SBOL, one fragment per part (see [Part store](#part-store--annotate-without-loading-the-library)) |

`-bi` streams the library XML with lxml one element at a time instead of loading it into pySBOL2, so it needs little memory even for large libraries (a 100 MB library: 17 s and 88 MB, against 374 s and 2.5 GB when it was loaded into pySBOL2).

---

### Step 2 — Annotate a target file

#### BWA — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -np -o 11508_out.xml
```

#### BWA — exact match (100% identity)

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -exact -np -o 11508_out_exact.xml
```

#### Minimap2 — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -minimap2 -np -o 11508_out.xml
```

#### BLASTN — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -np -o 11508_out.xml
```

#### FlashText — exact match, as in SYNBICT 1

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -flashtext -np -o 11508_out_flashtext.xml
```

FlashText reports only exact matches that do not overlap, so it finds a subset of
what the aligners find with `-exact`.

#### Part store — annotate without loading the library

With `-f`, every run parses the whole library into pySBOL2 objects, which take
roughly 18× the XML in memory. Annotation only needs each part's sequence and
identity, plus the full SBOL of the few parts the aligner actually hits. Pass
`-ps test.parts.sqlite` instead of `-f` to annotate against the part store
written by `-bi`: the library is not loaded, and only the SBOL of the hit parts
(and the sequences and sub-parts they reference) is read from the store. The
output is the same as with `-f`.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -ps test.parts.sqlite \
    -t 11508_addgene_out.xml \
    -blastn -np -o 11508_out.xml
```

On the ten SeqImprove libraries (4 MB of XML), annotating one Addgene plasmid
with BLASTN peaks at 83 MiB with `-ps`, against 152 MiB with `-f` and 221 MiB
with the former FlashText path. The saving grows with the library: on a
100 MB library, 121 MB with `-ps` against 1.8 GB with `-f`.

* Use the store with the index built in the same `-bi` run; both describe the
  same parts.
* `-ps` needs an aligner (`-bwa`, `-minimap2`, `-blastn`, `-flashtext` or `-prokka`) and
  cannot be combined with `-e` (extending the library needs it loaded) or `-bi`.
* The store is one read-only SQLite file that can be cached and shared between
  processes or threads; use one `StoreFeatureLibrary` per annotation run.

#### Circular plasmid — annotate features that span the origin

Add `-cir` to any of the BWA / Minimap2 / BLASTN commands when the target is a
circular plasmid. SYNBICT extends the query past the origin before alignment, so
a feature that wraps from the end of the sequence back to the start is detected
and written as a single annotation with two `Range` locations. The annotated
target is also typed `SO_CIRCULAR`. A target already typed `SO_CIRCULAR` in the
input is treated as circular automatically, even without `-cir`.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -cir -np -o 11508_out.xml
```

#### Short-feature matching (9-13 bp)

Seed-based aligners cannot report matches shorter than ~14 bp against a
plasmid-length query. For every alignment method (BWA, Minimap2, BLASTN),
SYNBICT complements alignment with an exhaustive exact substring search (forward
and reverse complement) over library features shorter than 14 bp, merged into the
same annotation pass so the two methods jointly cover the full part-length range.

The pass covers features from the minimum feature length (`-M`) up to 13 bp, so it
only runs when `-M` is 13 or less. With the default `-M 40` no feature that short
is in play and the pass does nothing; lower `-M` to use it. When it would run,
pass `-nsf` / `--no_short_feature_matching` to turn it off.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -M 9 -np -o 11508_out.xml          # parts of 9 bp and longer, short-feature pass on

python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -M 9 -nsf -np -o 11508_out.xml     # short-feature pass disabled
```

#### Non-maximum suppression (NMS) — collapse overlaps to one part per locus

By default SYNBICT reports every matching part, including a shorter part nested
within a longer one, and including several different library parts that all match
the same locus. Pass `-nms` / `--nms` to collapse overlapping hits to the single
highest-scoring part at each locus: a hit that overlaps a higher-scoring one by
`>=50%` is dropped, while non-overlapping and equal-scoring parts are kept.

Hits are ranked by bitscore on the BLASTN path, and by number of identical bases
(or reference length, for exact matching) on the BWA and Minimap2 paths.

**NMS is off by default** — `-nms` is a switch that turns it *on*, there is no flag
to turn it off. Enable it when you want a clean, one-part-per-locus annotation;
leave it off (the default) for exhaustive annotation.

⚠️ NMS suppresses a hit that is *nested* inside a higher-scoring one, so it removes
the constituent parts of any composite entry in your library. If the library
contains whole cassettes (the Cello library has 21 `engineered_region` parts such as
`S3_SrpR` = RBS + ribozyme + CDS + terminator), NMS keeps the cassette and drops the
RBS, CDS and **terminator** inside it. That makes it unusable for circuit
reconstruction with such a library — see [Logic-gate layer](circuits.md#logic-gate-layer-gate-netlist--truth-table).

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -nms -np -o 11508_out.xml
```

#### DNA identity threshold — how close a match has to be

`-pid` / `--pid_threshold` sets the minimum **coverage-weighted** DNA identity a
hit must reach to be kept, as a percentage. Coverage-weighted means
identical bases divided by the *reference* (library part) length, not by the
alignment length -- so a hit that matches perfectly over only half the part
scores ~50%, not 100%. This keeps partial hits from passing as full-length parts.

The default is `95`. Lower it to recover diverged or partially covered parts;
raise it toward 100 to keep only near-exact matches. The threshold applies to
**BWA, Minimap2 and BLASTN**, and **only for similar (non-exact) matching** --
with `-exact` a hit must be 100% identical over the full reference length, so the
threshold is not consulted.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -pid 95 -np -o 11508_out.xml     # keep only hits at >=95% identity
```

---

## Protein Annotation (Prokka)

Prokka runs alongside any of the DNA alignment tools (BWA, Minimap2, or BLASTN) to add protein-level matches. It requires `prokka` on PATH and uses `test_protein.fasta`, written by `-bi`, as its protein database. Its hits are mapped back to library parts by CDS number (`CDS_000001`, …), which counts the library's CDS parts in file order; so with `-f`, pass the same feature files in the same order as for `-bi` (with `-ps` the store always matches).

#### BWA + Prokka

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -prokka -np -o 11508_out_protein.xml
```

#### Prokka mode

`-prokka_mode` controls which protein matches are kept (default: `exact`):

| Mode | Behavior |
|------|----------|
| `exact` | Keep only 100% protein identity matches |
| `similar` | Keep any identity, exclude hypothetical proteins |
| `all` | Keep all matches regardless of identity or product name |

```bash
# Example: BLASTN + Prokka with similar matches
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -prokka -prokka_mode similar -np -o 11508_out_protein.xml
```

---

## Python API example

```python
import glob
import sbol2
from sequences_to_features.sequences_to_features import build_indexes, main
from sequences_to_features.PartStore import PartStore, StoreFeatureLibrary

sbol2.setHomespace('http://mynamespace.org')

# Once per library: stream the library files (or bytes holding SBOL XML)
# into test.parts.sqlite, test.fasta, test_protein.fasta and the
# BWA / BLAST / Minimap2 indexes (test.*) in the current directory
build_indexes(glob.glob('example/jet_libs/CIDAR_MoClo_*.xml'))

# Annotate against the store
main(['-n', 'http://mynamespace.org', '-ps', 'test.parts.sqlite',
      '-t', 'my_construct.fasta', '-blastn', '-np', '-ni',
      '-o', 'my_construct_annotated.xml'])

# Look parts up without loading the library
library = StoreFeatureLibrary(PartStore('test.parts.sqlite'))
feature = library.get_feature('https://synbioks.org/public/CIDAR_MoClo_Toolkit_Densmore_Lab/R0040/1')
definition = library.get_definition(feature.identity)   # pySBOL2 ComponentDefinition
print(definition.displayId, len(feature.nucleotides))
```

`FeatureAnnotater` (the SYNBICT 1 annotator, which held the whole library in memory) has been removed. FlashText matching is `FlashTextMatcher`, which gives its matches to `FeatureAnnotatorSimple` like the aligners' mappers do.

Every command-line argument is listed in [arguments.md](arguments.md#sequences_to_featurespy).
