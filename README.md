# SYNBICT 2.0
Synthetic Biology Curation Tools

![SYNBICT architecture diagram](synbict_architecture_diagram.png)

## Installation instructions

This project depends on Python 3.

### Quick install

**Minimum install** (covers the `-bwa`, `-minimap2`, `-blastn` and `-flashtext` modes, and the logic-gate scripts):

```bash
# 1. Clone the repo
git clone https://github.com/SD2E/SYNBICT.git
cd SYNBICT

# 2. Create the conda env (Python 3.11 + minimap2, bwa, blast, emboss, yosys, and Python deps)
conda env create -f environment.yml
conda activate synbict_conda

# 3. Install SYNBICT in editable mode
pip install -e .
```

**Add Prokka** (only if you need `-prokka` protein annotation). SYNBICT runs the `prokka` it finds on `PATH`, and otherwise falls back to `./prokka-1.14.6/bin/prokka` (see [sequences_to_features/ProkkaAligner.py:8](sequences_to_features/ProkkaAligner.py#L8)); it was tested with Prokka 1.14.6. From the SYNBICT root with `synbict_conda` active:

```bash
# 4. Download and extract the Prokka 1.14.6 release tarball
wget https://github.com/tseemann/prokka/archive/refs/tags/v1.14.6.tar.gz
tar -xzf v1.14.6.tar.gz   # creates ./prokka-1.14.6/

# 5. Put Prokka on PATH (persists to ~/.bashrc)
export PROKKA_HOME="$PWD/prokka-1.14.6"
export PATH="$PATH:$PROKKA_HOME/bin"
echo "export PROKKA_HOME=\"$PWD/prokka-1.14.6\"" >> ~/.bashrc
echo 'export PATH="$PATH:$PROKKA_HOME/bin"' >> ~/.bashrc
source ~/.bashrc

# 6. Install Prokka's runtime deps into synbict_conda
conda install -c conda-forge -c bioconda \
    openjdk perl-bioperl perl-datetime perl-xml-simple perl-digest-md5 "gsl=2.5.*"

# 7. Build the Prokka BLAST database
prokka --setupdb
```

**Verify**

```bash
conda compare environment.yml          # active env matches the spec file
python -m sequences_to_features --help
prokka --version                       # only if you installed Prokka
```

The sections below explain each step in more detail.

### Create the conda environment (recommended)

The repo ships with [`environment.yml`](environment.yml), which provisions Python and the external tools SYNBICT shells out to (`minimap2`, `bwa`, `blast`, `emboss`, `yosys`) along with required Python packages. From the SYNBICT root:

```bash
conda env create -f environment.yml
conda activate synbict_conda
```

After activating the env, install SYNBICT itself in editable mode:

```bash
pip install -e .
```

To update the env later after editing `environment.yml`:

```bash
conda env update -f environment.yml --prune
```

To verify your active env matches the spec file:

```bash
conda compare environment.yml
```

Prokka is optional and not included in `environment.yml` (only some of its dependencies are). If you need protein-level annotation (`-prokka` mode), follow the steps in the next section.

### Install Prokka (optional, for `-prokka` mode)

Prokka enables protein-level annotation. Skip this section if you don't need `-prokka`. The steps below assume the `synbict_conda` env is active and you are in the SYNBICT root directory.

SYNBICT was tested with Prokka **1.14.6**. It runs the `prokka` found on `PATH`; if there is none, it falls back to `./prokka-1.14.6/bin/prokka` relative to the directory you run it from ([sequences_to_features/ProkkaAligner.py:8](sequences_to_features/ProkkaAligner.py#L8)). Use the release tarball, not `git clone`, so that the directory is named `prokka-1.14.6/` and the fallback also works.

**1. Download and extract the Prokka 1.14.6 release tarball**

```bash
wget https://github.com/tseemann/prokka/archive/refs/tags/v1.14.6.tar.gz
tar -xzf v1.14.6.tar.gz   # creates ./prokka-1.14.6/
```

**2. Add Prokka to PATH**

```bash
export PROKKA_HOME="$PWD/prokka-1.14.6"
export PATH="$PATH:$PROKKA_HOME/bin"

echo "export PROKKA_HOME=\"$PWD/prokka-1.14.6\"" >> ~/.bashrc
echo 'export PATH="$PATH:$PROKKA_HOME/bin"' >> ~/.bashrc
source ~/.bashrc
```

**3. Install Prokka's runtime dependencies into `synbict_conda`**

```bash
conda install -c conda-forge -c bioconda \
    openjdk \
    perl-bioperl \
    perl-datetime \
    perl-xml-simple \
    perl-digest-md5 \
    "gsl=2.5.*"
```

The versions confirmed working in `synbict_conda` are `gsl=2.5`, `perl-bioperl=1.6.924`, and `perl-xml-simple=2.22`.

**4. Build the Prokka BLAST database**

```bash
prokka --setupdb
```

Prokka now works with `-prokka` mode in `sequences_to_features.py`. See the [Protein Annotation (Prokka)](#protein-annotation-prokka) section below for usage.

### Manual installation (alternative)

To install without conda, run the command below after changing directories to SYNBICT. It installs SYNBICT and its Python dependencies (pySBOL2, Biopython, FlashText, lxml, pysam) from PyPI. The external tools are not installed this way: put `bwa`, `minimap2`, `blastn` (BLAST+), and `yosys` on your `PATH` yourself for the modes that need them.

```bash
pip install .
```

## sequences_to_features

Annotates sequences in SBOL, GenBank, or FASTA target files using a feature library. Supports BWA, Minimap2, and BLASTN (DNA-level) and Prokka (protein-level) annotation methods. FlashText, the exact string matcher of SYNBICT 1, is available as `-flashtext` for comparison: it reads the same library sequences and part store as the aligners, but its trie is rebuilt in every run and costs ~360 bytes of memory per library base, and it cannot report overlapping or nested parts. The aligners with `-exact` cover exact matching without either limit.

---

### External tool requirements

Only needed for the corresponding alignment method:

| Tool | Required for |
|------|-------------|
| `bwa` | `-bwa` mode |
| `minimap2` | `-minimap2` mode |
| `blastn` | `-blastn` mode |
| `prokka` | `-prokka` mode |

`-flashtext` needs no external tool. `-bi` builds the BWA, Minimap2 and BLAST indexes in one go, so it needs all three of those tools.

---

### Running from the SYNBICT root directory

All commands below should be run from the SYNBICT root:

```bash
cd /path/to/SYNBICT
```

The tool is invoked as a Python module:

```bash
python -m sequences_to_features [arguments]
```

---

### Workflow

#### Step 1 — Build the alignment index and part store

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

#### Step 2 — Annotate a target file

##### BWA — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -np -o 11508_out.xml
```

##### BWA — exact match (100% identity)

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -exact -np -o 11508_out_exact.xml
```

##### Minimap2 — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -minimap2 -np -o 11508_out.xml
```

##### BLASTN — similar match

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -np -o 11508_out.xml
```

##### FlashText — exact match, as in SYNBICT 1

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -flashtext -np -o 11508_out_flashtext.xml
```

FlashText reports only exact matches that do not overlap, so it finds a subset of
what the aligners find with `-exact`.

##### Part store — annotate without loading the library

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

##### Circular plasmid — annotate features that span the origin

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

##### Short-feature matching (9-13 bp)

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

##### Non-maximum suppression (NMS) — collapse overlaps to one part per locus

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
reconstruction with such a library — see [Logic-gate layer](#logic-gate-layer-gate-netlist--truth-table).

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -blastn -nms -np -o 11508_out.xml
```

##### DNA identity threshold — how close a match has to be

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

### Protein Annotation (Prokka)

Prokka runs alongside any of the DNA alignment tools (BWA, Minimap2, or BLASTN) to add protein-level matches. It requires `prokka` on PATH and uses `test_protein.fasta`, written by `-bi`, as its protein database. Its hits are mapped back to library parts by CDS number (`CDS_000001`, …), which counts the library's CDS parts in file order; so with `-f`, pass the same feature files in the same order as for `-bi` (with `-ps` the store always matches).

##### BWA + Prokka

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -t 11508_addgene_out.xml \
    -bwa -prokka -np -o 11508_out_protein.xml
```

##### Prokka mode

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

### sequences\_to\_features.py

sequences_to_features.py annotates sequences in target SBOL, GenBank, or FASTA files and can be used to prune existing annotations on these sequences as well.

#### Common arguments for sequences\_to\_features.py

Argument | Short Arg | Type | Description | Example
---- | --- | --- | --- | ---
`--namespace` | `-n` | `String` | **Required**. Namespace that you own or that you are reasonably certain is only used by you. | http://mynamespace.org
`--target_files` | `-t` | `String` | **Optional**. List of paths to input files or directories containing components to curate. Accepted file formats include SBOL XML, FASTA, and GenBank. If any paths to directories are provided, then all of their files of accepted formats are appended to the list. Default is an empty list. | targets1.xml targets2.fa target_directory
`--output_files` | `-o` | `String` | **Optional**. List of paths to output files. If its length is less than that of target_files, then the difference is populated with copies of the corresponding target file paths. If an output suffix is provided, then the copied target file paths are postfixed with this suffix. If no output suffix is provided, then the target files located by these paths will be overwritten. Alternatively, if output_files contains a single path to a directory, then the output list is formed by postfixing the target file names to this directory (with an output suffix if provided). | targets1_curated.xml targets2_curated.xml
`--output_suffix` | `-s` | `String` | **Optional**. Suffix for postfixing target file paths and names used to populate output_files. | curated
`--in_place` | `-p` | `Boolean` | **Optional**. If included, do not copy components prior to curation. Default is to curate copies of components. | -p
`--min_target_length` | `-m` | `Integer` | **Optional**. Minimum length that component must be to curate (annotate and/or prune). Default is 2000 bp. | 2000
`--minimal_output` | `-mo` | `Boolean` | **Optional**. If included, only output annotated components and none of their sub-components or sequences. | -mo
`--non_interactive` | `-ni` | `Boolean` | **Optional**. If included, do not ask user for additional input. Default is to ask user. | -ni
`--log_file` | `-l` | `String` | **Optional**. Log file to populate with more verbose curation history. Default is to not generate a log file. | curation.log
`--validate` | `-v` | `Boolean` | **Optional**. If included, output files will be checked against SBOL validation rules. Default is to not validate output files. | -v
`--sbh_URL` | `-U` | `String` | **Optional**. If included, SYNBICT will attempt to log into the specified SynBioHub instance | https://synbiohub.org
`--username` | `-u` | `String` | **Optional**. If included, SYNBICT will use as the username to log into the specified SynBioHub instance. | igemer217
`--password` | `-w` | `String` | **Optional**. If included, SYNBICT will use as the password to log into the specified SynBioHub instance. | w3j4d!d5adg6
`--target_URLs` | `-T` | `String` | **Optional**. List of URLs for SBOL objects. If included, SYNBICT will download these objects from the specified SynBioHub instance and curate them. Can be used in combination with the target_files argument. | https://synbiohub.org/public/igem/BBa_K731020/1 https://synbiohub.org/public/iGEMDistributions/iGEM2019Distribution_collection/1

#### Annotation arguments for sequences\_to\_features.py

Argument | Short Arg | Type | Description | Example
---- | --- | --- | --- | ---
`--feature_files` | `-f` | `String` | **Optional**. List of paths to input files or directories containing features to create library for annotating components. Default is an empty list. Accepted file format is SBOL XML. | features1.xml feature_directory
`--feature_URLs` | `-F` | `String` | **Optional**. List of URLs for SBOL objects. If included, SYNBICT will download these objects from the specified SynBioHub instance and use them to create a library for annotating components. Can be used in combination with the feature_files argument. | https://synbiohub.programmingbiology.org/public/Cello_Parts/Cello_Parts_collection/1
`--min_feature_length` | `-M` | `Integer` | **Optional**. Minimum length that feature must be to include in library for annotating components. Default is 40 bp. | 40
`--no_annotation` | `-na` | `Boolean` | **Optional**. If included, do not annotate components. Default is to annotate components. | -na
`--extend_features` | `-e` | `Boolean` | **Optional**. If included, attempt to extend feature library. Derives new features from previously existing annotations on components in target file if their names align to the names of library features and if the fraction mismatch between their aligned sequences is less than the extension threshold. Default is to not extend feature library. | -e
`--extension_suffix` | `-xs` | `String` | **Optional**. Suffix for postfixing extended feature files. If not provided, then the original feature files will be overwritten. | extended
`--extension_threshold` | `-x` | `Float` | **Optional**. Maximum fraction mismatch between sequences permitted to extend feature library with new features based on previously existing annotations on components in target file. | 0.05
`--complete_matches` | `-cm` | `Boolean` | **Optional**. If included, also annotate a library feature that matches a target over the target's whole length. Default is to skip such matches, so that a target is not annotated with itself. | -cm
`--strip_prefixes` | `-sp` | `String` | **Optional**. Used with `-e`. List of URI prefixes; properties whose URI starts with one of them are removed from the feature variants added to the library, in addition to the `dcterms` created, modified and creator properties that are always removed. Default is an empty list. | http://wiki.synbiohub.org/wiki/Terms/synbiohub#

#### Alignment tool arguments for sequences\_to\_features.py

Annotation needs one of the alignment methods below, and an index built with `-bi`. BWA, Minimap2, and BLAST perform DNA-level alignment; Prokka performs protein-level annotation and can be run alongside any of the DNA alignment tools.

Argument | Short Arg | Type | Description | Example
---- | --- | --- | --- | ---
`--bwa_mapping` | `-bwa` | `Boolean` | **Required (one of)**. Use BWA MEM for DNA alignment. Requires a pre-built BWA index. | `-bwa`
`--minimap2_mapping` | `-minimap2` | `Boolean` | **Required (one of)**. Use Minimap2 for DNA alignment. Requires a pre-built index. | `-minimap2`
`--blastn_mapping` | `-blastn` | `Boolean` | **Required (one of)**. Use BLASTN for DNA alignment. Requires a pre-built BLAST index. | `-blastn`
`--flashtext_mapping` | `-flashtext` | `Boolean` | **Required (one of)**. Match with a FlashText keyword trie, the matcher of SYNBICT 1. Exact matches only, and matches never overlap, so a part nested inside a longer part is not reported. Needs no external tool or index: the trie is built from the `test.fasta` that `-bi` writes, in every run, and takes a few hundred bytes of memory per library base. | `-flashtext`
`--exact_mapping` | `-exact` | `Boolean` | **Optional**. Require exact (100% identity) matches when using BWA, Minimap2, or BLASTN. Default is similar matching. | `-exact`
`--build_index` | `-bi` | `Boolean` | **Optional**. Build the alignment indexes, the library FASTA files and the part store (`test.parts.sqlite`) from the feature files, then exit without annotating. | `-bi`
`--part_store` | `-ps` | `String` | **Optional**. Annotate against a part store written by `-bi` instead of loading the feature files; only the SBOL of the hit parts is read. Needs an aligner; not with `-e` or `-bi`. | `-ps test.parts.sqlite`
`--circular` | `-cir` | `Boolean` | **Optional**. Treat target sequences as circular plasmids so that features spanning the origin are annotated. A target is also treated as circular if its `ComponentDefinition` is typed `SO_CIRCULAR` (`SO:0000988`). Applies to the BWA, Minimap2, and BLASTN methods. Origin-spanning matches are written as a single annotation with two `Range` locations, and the annotated target is typed `SO_CIRCULAR`. | `-cir`
`--no_short_feature_matching` | `-nsf` | `Boolean` | **Optional**. Turn off the exhaustive exact search that finds features of 9-13 bp, which the aligners cannot report. Default is to run it whenever `-M` is 13 or less. | `-nsf`
`--nms` | `-nms` | `Boolean` | **Optional**. Apply non-maximum suppression: where hits overlap, keep only the best-scoring one. Default is to keep every hit. | `-nms`
`--pid_threshold` | `-pid` | `Float` | **Optional**. Minimum coverage-weighted identity (identical bases / feature length, in percent) for a similar match. Ignored with `-exact`. Default is 95. | `-pid 90`
`--prokka_mapping` | `-prokka` | `Boolean` | **Optional**. Run Prokka protein annotation in addition to the selected DNA alignment method. Requires `prokka` on PATH and the `test_protein.fasta` written by `-bi`. | `-prokka`
`--prokka_mode` | `-prokka_mode` | `String` | **Optional**. Controls which Prokka protein matches are kept. `exact`: 100% protein identity only. `similar`: any identity, excludes hypothetical proteins. `all`: keep all matches regardless of identity or product name. Default is `exact`. | `-prokka_mode similar`

#### Annotation pruning arguments for sequences\_to\_features.py

Argument | Short Arg | Type | Description | Example
---- | --- | --- | --- | ---
`--cover_offset` | `-c` | `Integer` | **Optional**. Maximum distance between the start of one annotation and the start of another annotation (or the end of one annotation and the end of another annotation) to initiate pruning of overlapping annotations. Default is 14 bp. | 14
`--deletion_roles` | `-r` | `String` | **Optional**. List of URIs for Sequence Ontology roles. All annotations for sub-components with these roles will be removed from components in target file. Default is an empty list. | http://identifiers.org/so/SO:0000167 http://identifiers.org/so/SO:0000316
`--delete_flat` | `-d` | `Boolean` | **Optional**. If included, automatically delete annotations that do not refer to a sub-component. Default is no automatic deletion of these annotations. | -d
`--no_pruning` | `-np` | `Boolean` | **Optional**. If included, do not prune component annotations. Default is to prune newly made and previously existing annotations. | -np
`--auto_swap` | `-a` | `Boolean` | **Optional**. If included, automatically merge any overlapping pair of a flat annotation and a sub-component annotation that do not overlap with any other annotations. Default is to ask user if merger should take place. | -a

---

### Python API example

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

---

## features\_to\_circuits.py

features_to_circuits.py infers genetic circuits from annotated components in target SBOL files (one per file) by comparing their annotated DNA sequence features to DNA features with documented interactions in one or more sub-circuit library files (also SBOL).

### Common arguments for features\_to\_circuits.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`--namespace` | `-n` | `String` | **Required**. Namespace that you own or that you are reasonably certain is only used by you. | http://mynamespace.org
`--sub_circuit_files` | `-c` | `String` | **Required**. List of paths to input files or directories containing sub-circuits to create library for inferring composite circuits. | subcircuits1.xml subcircuits2.xml
`--no_build` | `-nb` | `Boolean` | **Optional**. If included, do not infer genetic circuits from annotated components in target files. Default is to infer genetic circuits. | -nb
`--log_file` | `-l` | `String` | **Optional**. Log file to populate with more verbose curation history. Default is to not generate a log file. | curation.log
`--validate` | `-v` | `Boolean` | **Optional**. If included, output files will be checked against SBOL validation rules. Default is to not validate output files. | -v

### Circuit inference arguments for features\_to\_circuits.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`--target_files` | `-t` | `String` | **Optional**. List of paths to input files or directories containing annotated components from which to infer genetic circuits. Accepted file format is SBOL XML. If any path to a directory is provided, then all of their XML files are appended to the list. | targets1.xml target_directory
`--circuit_IDs` | `-i` | `String` | **Optional**. List of IDs given to the inferred genetic circuits (one per target file). By default uses the names of the corresponding target files (postfixed with circuit_suffix if provided). | targets1_circuit targets2_circuit
`--circuit_suffix` | `-s` | `String` | **Optional**. Suffix for postfixing IDs of inferred genetic circuits. | circuit
`--circuit_version` | `-cv` | `String` | **Optional**. Version given to inferred genetic circuits. Default is 1. | 1
`--output_files` | `-o` | `String` | **Optional**. List of paths to output files. If its length is less than that of target_files, then the difference is populated with copies of the corresponding target file paths. If an output suffix is provided, then the copied target file paths are postfixed with this suffix. If no output suffix is provided, then the target files located by these paths will be overwritten. Alternatively, if output_files contains a single path to a directory, then the output list is formed by postfixing the target file names to this directory (with an output suffix if provided). | mytargets_1_annotated_circuit.xml mytargets_2_annotated_circuit.xml
`--output_suffix` | `-os` | `String` | **Optional**. Suffix for postfixing target file paths and names used to populate output_files. | curated
`--input_identities` | `-ii` | `String` | **Optional**. List of URIs identifying known input species. These species are labeled as inputs in any inferred circuits. Default is an empty list. |
`--output_identities` | `-oi` | `String` | **Optional**. List of URIs identifying known output species. These species are labeled as outputs in any inferred circuits. Default is an empty list. |
`--min_target_length` | `-m` | `Integer` | **Optional**. Minimum length that an annotated component must be to consider its features when inferring a genetic circuit. Default is 2000 bp. | 2000
`--infer_sensors` | `-is` | `Boolean` | **Optional**. If included, add library sub-circuits for non-covalent interactions between small molecules and proteins to the inferred composite circuit, and abstract them by deriving stimulation and inhibition interactions. Default is to not add them. | -is
`--strip_prefixes` | `-sp` | `String` | **Optional**. List of URI prefixes; properties whose URI starts with one of them are removed from copied sub-circuits, in addition to the `dcterms` created, modified and creator properties that are always removed. Default is an empty list. | http://wiki.synbiohub.org/wiki/Terms/synbiohub#
`--infer_devices` | `-iv` | `Boolean` | Accepted but currently has no effect: device inference is disabled in the code. | -iv
`--flanking_length` | `-f` | `Integer` | Used only by device inference, so currently has no effect. Default is 200 bp. | 200
`--tx_threshold` | `-d` | `Integer` | **Optional**. Maximum distance between an annotated promoter feature and an annotated CDS feature that is permitted to infer an interaction between them (an interaction not present in the sub-circuit library). Default is 200 bp. | 200
`--gate_netlist` | `-gn` | `Boolean` | **Optional**. Also assemble the inferred circuit into a logic-gate netlist, written next to the output file as `<output_base>_netlist.json`. Default is to not assemble a netlist. See [Logic-gate layer](#logic-gate-layer-gate-netlist--truth-table). | -gn
`--tu_definitions` | `-tu` | `Boolean` | **Optional**. Also write each transcriptional unit into the output SBOL as its own ComponentDefinition (DNA, `SO:0000804` engineered_region) with TU-local part annotations, placed on the construct. Units are split at terminators, the same way the gate netlist splits them. Default is to not write them. | -tu

### Sub-circuit library extension arguments for features\_to\_circuits.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`--extend_sub_circuits` | `-e` | `Boolean` | **Optional**. If included, attempt to extend the sub-circuit library. Derives new sub-circuits from DNA features in the sub-circuit files only if their names align to the names of other DNA features in the sub-circuit library and if the fraction mismatch between their aligned sequences is less than the extension threshold. Default is to not extend the sub-circuit library. | -e
`--extension_suffix` | `-xs` | `String` | **Optional**. Suffix for postfixing extended sub-circuit files. If not provided, then the original sub-circuit files will be overwritten. | circuit
`--extension_threshold` | `-x` | `Float` | **Optional**. Maximum fraction mismatch between sequences permitted to extend the sub-circuit library. New sub-circuits are derived from DNA features in the sub-circuit files that are not part of an existing sub-circuit but are similar to a DNA feature that is part of such a sub-circuit. | 0.05

### Example

```bash
python features_to_circuits/features_to_circuits.py \
    -n http://mynamespace.org \
    -c test_bundle/cello/library/cello_library.xml \
    -t 0xEA_annotated.xml \
    -o 0xEA_circuit.xml -m 1000
```

`0xEA_annotated.xml` is an annotated target written by `sequences_to_features`; the
next section shows the full run, including how to produce it.

## Logic-gate layer: gate netlist & truth table

`features_to_circuits.py` produces a *molecular* interaction graph (production, repression,
transcription). It does not say which parts form a gate, what type each gate is, or how the
gates wire together, so the circuit's function cannot be read off it. Three scripts close
that gap for Cello-style repressor circuits:

```
annotated SBOL ──features_to_circuits.py -gn──► circuit SBOL + *_circuit_netlist.json
                                                          │
                                     circuit_to_truth_table.py ──► truth table (Yosys)
                                     netlist_to_graphml.py ─────► *.graphml (Cytoscape)
```

The library and sequences used below ship with the repo in [test_bundle/](test_bundle/), so
this runs as-is from the SYNBICT root:

```bash
LIB=test_bundle/cello/library/cello_library.xml

# build the index and part store for the Cello library (overwrites test.* in this directory)
python -m sequences_to_features -n http://examples.org -f $LIB -bi

# annotate -> circuit + gate netlist -> truth table
python -m sequences_to_features -n http://examples.org -f $LIB \
    -t test_bundle/cello/sequences/0xEA.fasta -o 0xEA_annotated.xml \
    -blastn -m 1000 -M 40 -np -ni

python features_to_circuits/features_to_circuits.py -n http://examples.org \
    -c $LIB -t 0xEA_annotated.xml -o 0xEA_circuit.xml -m 1000 -gn

python circuits_to_truth_tables/circuit_to_truth_table.py 0xEA_circuit_netlist.json --yosys $(which yosys)
```

```
gates:
  g1   NOR    inputs=['pBAD', 'pTet'] cds=SrpR -> output=pSrpR
  g2   NOT    inputs=['pTac'] cds=AmtR -> output=pAmtR
  g3   OUTPUT inputs=['pSrpR', 'pAmtR'] cds=YFP -> output=YFP
wires: [['g1', 'g3'], ['g2', 'g3']]
output bitstring: 0x37 (00110111)
```

A gate is one transcriptional unit — `[promoter(s)] [RBS] [repressor CDS] [terminator]` —
whose inputs are the promoters in that unit and whose output is the promoter its repressor
represses; gates wire when one gate's output promoter is another's input promoter.
`circuit_to_truth_table.py` turns the netlist into structural Verilog and evaluates it with
Yosys (requires `yosys` on `PATH`).

Two things that will silently ruin the result:

* **Terminators must be annotated** — transcriptional units are split at terminators only.
  If a terminator is missed, units merge and the netlist develops combinational loops whose
  truth table is undefined (`x`). SYNBICT's `-blastn` already runs BLAST with `-task blastn`
  for this reason (the default megablast misses short terminators such as the 47 bp
  `L3S3P11`); keep `-M` at or below the length of the shortest terminator in your library.
* **Leave NMS off** — it is off by default, so just do not pass `-nms`. NMS drops any hit
  nested inside a higher-scoring one, and the Cello library's 21 `engineered_region` parts
  are whole cassettes (`S3_SrpR` = RBS + ribozyme + CDS + terminator), so NMS keeps the
  cassette and deletes the terminator inside it. On `0xEA`: 19 annotations → 3 gates and the
  right truth table without `-nms`; 9 annotations → 1 gate and a meaningless table with it.

Full documentation — gate model, netlist format, assumptions, troubleshooting:
[features_to_circuits/README.md](features_to_circuits/README.md).
Ready-to-run tests (a quick run over 6 published Cello circuits, or all 66 Cello circuits and 70 MD5 plasmids): [test_bundle/TESTING.md](test_bundle/TESTING.md).

## circuit\_to\_truth\_table.py

Computes a circuit's truth table from a gate netlist. The netlist is emitted as structural
Verilog and evaluated by **Yosys** over all 2^n assignments of the primary inputs; a
pure-Python evaluation runs alongside and is cross-checked against it (Yosys is the
authority, the Python pass catches a broken Yosys call).

Gate semantics — Cello repressor logic:

```
NOT / NOR gate : output_promoter = ~(OR of input promoters)
OUTPUT gate    : reporter        =  (OR of input promoters)
```

```bash
python circuits_to_truth_tables/circuit_to_truth_table.py 0xEA_circuit_netlist.json \
    --yosys $(which yosys) --verilog 0xEA.v
```

```
pBAD pTac pTet  |  YFP
----------------------
0 0 0  |  1
1 0 0  |  1
0 1 0  |  1
1 1 0  |  0
0 0 1  |  1
1 0 1  |  1
0 1 1  |  0
1 1 1  |  0

output bitstring: 0x37 (00110111)
```

### Arguments for circuit\_to\_truth\_table.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`netlist` | | `String` | **Required**, positional. Gate netlist JSON produced by `features_to_circuits.py -gn`. | 0xEA_circuit_netlist.json
`--yosys` | | `String` | **Optional**. Path to the `yosys` binary. Default is to find it on `PATH`. | /usr/bin/yosys
`--verilog` | | `String` | **Optional**. Also write the generated structural Verilog to this path, for inspection or for comparing against a reference Verilog. Default is to keep it in a temporary file. | 0xEA.v

Requires `yosys` (`conda install -c conda-forge yosys`).

Notes:

* An `x` in the table means Yosys could not resolve that value. This is almost always a
  **combinational loop** from a mis-segmented netlist (an unannotated terminator merged two
  transcriptional units), not a Yosys problem — check the annotation first.
* `output bitstring` is in the tool's own input order, so it is not the published Cello
  circuit *name*: `0xEA` above prints `0x37`. To check a circuit against the publication,
  compare the table itself. [test_bundle/check_results.py](test_bundle/check_results.py)
  does this row by row against Cello's own truth tables, matching rows by the state of each
  input promoter; see [test_bundle/TESTING.md](test_bundle/TESTING.md).

## netlist\_to\_graphml.py — Cytoscape visualization

Renders the **gate-level** graph — primary inputs → gates → primary outputs — as GraphML for
Cytoscape. This is the connected logic view.

```bash
python circuit_visualization/netlist_to_graphml.py 0xEA_circuit_netlist.json -o 0xEA_gates.graphml
```

In Cytoscape: **File → Import → Network from File…**, then style by the attributes below.

### Arguments for netlist\_to\_graphml.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`netlist` | | `String` | **Required**, positional. Gate netlist JSON produced by `features_to_circuits.py -gn`. | 0xEA_circuit_netlist.json
`--out` | `-o` | `String` | **Required**. Output `.graphml` path. | 0xEA_gates.graphml

### Attributes to style by

| | Attribute | Values |
|---|---|---|
| Node | `kind` | `input` (sensor promoter) / `gate` / `output` (reporter) |
| Node | `gate_type` | `NOR` / `NOT` / `OUTPUT` — colour or shape the gates by this |
| Node | `cds` | the repressor CDS in that gate (`SrpR`, `AmtR`, …) |
| Node | `label` | e.g. `g1: SrpR (NOR)` |
| Edge | `signal` | the promoter flowing along the edge (`pSrpR`, `pTet`, …) — use as edge label |
| Edge | `relation` | `input` (primary input → gate) / `wire` (gate → gate) / `output` (gate → reporter) |

A circuit that reads correctly looks like a tree from the three input nodes down to one
output node. **A cycle in this view means the netlist has a combinational loop** — the same
defect that shows up as `x` in the truth table, and the quickest way to see it.

## Tests

The unit tests cover annotation, annotation pruning and the FlashText matcher. The annotation
tests need `bwa`, `minimap2` and `blastn` on `PATH` and are skipped without them; none needs
Prokka or Yosys. From the SYNBICT root:

```bash
python -m unittest discover -s test
```

The end-to-end circuit tests (annotation → gate netlist → truth table, needs Yosys) are in
[test_bundle/](test_bundle/); see [test_bundle/TESTING.md](test_bundle/TESTING.md).
