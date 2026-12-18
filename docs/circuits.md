# Inferring circuits: features_to_circuits, gate netlist, truth table

features_to_circuits.py infers genetic circuits from annotated components in target SBOL files (one per file) by comparing their annotated DNA sequence features to DNA features with documented interactions in one or more sub-circuit library files (also SBOL).

Commands on this page are run from the SYNBICT root directory.

## Example

```bash
python features_to_circuits/features_to_circuits.py \
    -n http://mynamespace.org \
    -c test_bundle/cello/library/cello_library.xml \
    -t 0xEA_annotated.xml \
    -o 0xEA_circuit.xml -m 1000
```

`0xEA_annotated.xml` is an annotated target written by `sequences_to_features`; the
next section shows the full run, including how to produce it.

Every argument is listed in [arguments.md](arguments.md#features_to_circuitspy).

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

The library and sequences used below ship with the repo in [test_bundle/](../test_bundle/), so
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
[features_to_circuits/README.md](../features_to_circuits/README.md).
Ready-to-run tests (a quick run over 6 published Cello circuits, or all 66 Cello circuits and 70 MD5 plasmids): [test_bundle/TESTING.md](../test_bundle/TESTING.md).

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

Requires `yosys` (`conda install -c conda-forge yosys`).

Notes:

* An `x` in the table means Yosys could not resolve that value. This is almost always a
  **combinational loop** from a mis-segmented netlist (an unannotated terminator merged two
  transcriptional units), not a Yosys problem — check the annotation first.
* `output bitstring` is in the tool's own input order, so it is not the published Cello
  circuit *name*: `0xEA` above prints `0x37`. To check a circuit against the publication,
  compare the table itself. [test_bundle/check_results.py](../test_bundle/check_results.py)
  does this row by row against Cello's own truth tables, matching rows by the state of each
  input promoter; see [test_bundle/TESTING.md](../test_bundle/TESTING.md).

Arguments: [arguments.md](arguments.md#circuit_to_truth_tablepy).

## netlist\_to\_graphml.py — Cytoscape visualization

Renders the **gate-level** graph — primary inputs → gates → primary outputs — as GraphML for
Cytoscape. This is the connected logic view.

```bash
python circuit_visualization/netlist_to_graphml.py 0xEA_circuit_netlist.json -o 0xEA_gates.graphml
```

In Cytoscape: **File → Import → Network from File…**, then style by the attributes below.

Arguments: [arguments.md](arguments.md#netlist_to_graphmlpy).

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
