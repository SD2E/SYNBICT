# SYNBICT 2.0
Synthetic Biology Curation Tools

![SYNBICT architecture diagram](synbict_architecture_diagram.png)

SYNBICT annotates DNA sequences with the parts of a feature library, infers the genetic
circuit those parts form, and computes the circuit's truth table.

| Module | What it does | Documentation |
|---|---|---|
| `sequences_to_features` | Annotates SBOL, GenBank or FASTA targets against a part library | [docs/annotation.md](docs/annotation.md) |
| `features_to_circuits` | Infers the circuit from the annotated parts; optionally assembles a logic-gate netlist | [docs/circuits.md](docs/circuits.md) |
| `circuits_to_truth_tables` | Computes the truth table from the gate netlist (Yosys) | [docs/circuits.md](docs/circuits.md#circuit_to_truth_tablepy) |
| `circuit_visualization` | Exports the gate netlist as GraphML for Cytoscape | [docs/circuits.md](docs/circuits.md#netlist_to_graphmlpy--cytoscape-visualization) |

Every command-line argument is listed in [docs/arguments.md](docs/arguments.md).

## SYNBICT 2 compared with SYNBICT 1

SYNBICT 2 replaces the in-memory library and FlashText matcher of SYNBICT 1 with an on-disk
part store and sequence aligners. Measured on 1,166 Addgene plasmids and a 4,889-part
library, it is:

- **More accurate.** It misses none of the 3,941 exactly matching parts in the benchmark,
  where SYNBICT 1 misses 104. It also finds similar parts, not only identical ones, which
  raises the sequence covered by annotations from 9.7 % to 28.1 % per plasmid (65.5 % with
  Prokka).
- **Faster.** Annotating one plasmid takes 0.13 s instead of 14.6 s (110× faster), and
  opening the library takes 2 ms per process instead of 28.6 s.
- **Lighter on memory.** One annotation run peaks at 88–151 MB instead of 1,507 MB
  (10–17× less), and the memory no longer grows with the size of the library.

![Annotation quality, speed and memory for SYNBICT 1 and SYNBICT 2](docs/images/figure_2_combined.png)

The pipeline diagram, the full tables and how each number was measured are in
[docs/benchmarks.md](docs/benchmarks.md).

## Installation

```bash
git clone https://github.com/SD2E/SYNBICT.git
cd SYNBICT

conda env create -f environment.yml    # Python 3.11, bwa, minimap2, blast, yosys and the Python packages
conda activate synbict_conda
pip install -e .

python -m sequences_to_features --help # check that it runs
```

Prokka (for `-prokka`) is optional and installed separately. See
[docs/installation.md](docs/installation.md) for Prokka and for installing without conda.

## Quick start

Run these from the SYNBICT root directory.

**1. Build the index and part store** — once per library; rebuild when the library changes.
It writes `test.parts.sqlite`, `test.fasta` and the aligner indexes (`test.*`) to the
current directory.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -f example/jet_libs/CIDAR_MoClo_*.xml \
    -bi
```

**2. Annotate a target** against the part store. Pass the store with `-ps`; this is the
recommended way to annotate.

```bash
python -m sequences_to_features \
    -n http://mynamespace.org \
    -ps test.parts.sqlite \
    -t 11508_addgene_out.xml \
    -blastn -np -o 11508_out.xml
```

The part store is not used by default: it is used only when you pass `-ps`. The other way
to name the library is `-f` with the library files, as in step 1:

| | `-ps test.parts.sqlite` (recommended) | `-f library.xml ...` |
|---|---|---|
| Library | not loaded; only the parts that match are read from the store | parsed into memory in every run |
| Memory | small, and does not grow with the library | roughly 18× the size of the library XML |
| Needs | the store and indexes from `-bi` | the indexes from `-bi`, and the same library files |
| Output | the same annotations | the same annotations |

Use `-f` when you extend the library with `-e`, which needs it loaded. Either way the
store and the indexes must come from the same `-bi` run.

Choose one matching method:

| Flag | Method | Matches |
|---|---|---|
| `-bwa` | BWA MEM | similar, or exact with `-exact` |
| `-minimap2` | Minimap2 | similar, or exact with `-exact` |
| `-blastn` | BLASTN | similar, or exact with `-exact` |
| `-flashtext` | FlashText keyword trie, the matcher of SYNBICT 1 | exact, non-overlapping only |
| `-prokka` | Prokka, added to any of the above | protein-level matches to library CDSs |

Circular plasmids (`-cir`), parts shorter than 14 bp, overlap suppression (`-nms`), the
identity threshold (`-pid`) and the Python API are covered in
[docs/annotation.md](docs/annotation.md).

**3. Infer the circuit and compute its truth table.** This example uses the Cello library
and a Cello circuit that ship with the repo; the first command overwrites the `test.*`
files from step 1.

```bash
LIB=test_bundle/cello/library/cello_library.xml

python -m sequences_to_features -n http://examples.org -f $LIB -bi

python -m sequences_to_features -n http://examples.org -ps test.parts.sqlite \
    -t test_bundle/cello/sequences/0xEA.fasta -o 0xEA_annotated.xml \
    -blastn -m 1000 -M 40 -np -ni

python features_to_circuits/features_to_circuits.py -n http://examples.org \
    -c $LIB -t 0xEA_annotated.xml -o 0xEA_circuit.xml -m 1000 -gn

python circuits_to_truth_tables/circuit_to_truth_table.py 0xEA_circuit_netlist.json
```

```
gates:
  g1   NOR    inputs=['pBAD', 'pTet'] cds=SrpR -> output=pSrpR
  g2   NOT    inputs=['pTac'] cds=AmtR -> output=pAmtR
  g3   OUTPUT inputs=['pSrpR', 'pAmtR'] cds=YFP -> output=YFP
wires: [['g1', 'g3'], ['g2', 'g3']]
output bitstring: 0x37 (00110111)
```

The gate model, the things that silently ruin a netlist, and the Cytoscape export are in
[docs/circuits.md](docs/circuits.md); the netlist format and its assumptions are in
[features_to_circuits/README.md](features_to_circuits/README.md).

## Tests

The unit tests cover annotation, annotation pruning and the FlashText matcher. The annotation
tests need `bwa`, `minimap2` and `blastn` on `PATH` and are skipped without them; none needs
Prokka or Yosys. From the SYNBICT root:

```bash
python -m unittest discover -s test
```

The end-to-end circuit tests (annotation → gate netlist → truth table, needs Yosys) are in
[test_bundle/](test_bundle/); see [test_bundle/TESTING.md](test_bundle/TESTING.md).
