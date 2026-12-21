# Command-line arguments

Usage is described in [annotation.md](annotation.md) and [circuits.md](circuits.md).

## sequences\_to\_features.py

sequences_to_features.py annotates sequences in target SBOL, GenBank, or FASTA files and can be used to prune existing annotations on these sequences as well.

### Common arguments for sequences\_to\_features.py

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

### Annotation arguments for sequences\_to\_features.py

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

### Alignment tool arguments for sequences\_to\_features.py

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

### Annotation pruning arguments for sequences\_to\_features.py

Argument | Short Arg | Type | Description | Example
---- | --- | --- | --- | ---
`--cover_offset` | `-c` | `Integer` | **Optional**. Maximum distance between the start of one annotation and the start of another annotation (or the end of one annotation and the end of another annotation) to initiate pruning of overlapping annotations. Default is 14 bp. | 14
`--deletion_roles` | `-r` | `String` | **Optional**. List of URIs for Sequence Ontology roles. All annotations for sub-components with these roles will be removed from components in target file. Default is an empty list. | http://identifiers.org/so/SO:0000167 http://identifiers.org/so/SO:0000316
`--delete_flat` | `-d` | `Boolean` | **Optional**. If included, automatically delete annotations that do not refer to a sub-component. Default is no automatic deletion of these annotations. | -d
`--no_pruning` | `-np` | `Boolean` | **Optional**. If included, do not prune component annotations. Default is to prune newly made and previously existing annotations. | -np
`--auto_swap` | `-a` | `Boolean` | **Optional**. If included, automatically merge any overlapping pair of a flat annotation and a sub-component annotation that do not overlap with any other annotations. Default is to ask user if merger should take place. | -a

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
`--gate_netlist` | `-gn` | `Boolean` | **Optional**. Also assemble the inferred circuit into a logic-gate netlist, written next to the output file as `<output_base>_netlist.json`. Default is to not assemble a netlist. See [Logic-gate layer](circuits.md#logic-gate-layer-gate-netlist--truth-table). | -gn
`--tu_definitions` | `-tu` | `Boolean` | **Optional**. Also write each transcriptional unit into the output SBOL as its own ComponentDefinition (DNA, `SO:0000804` engineered_region) with TU-local part annotations, placed on the construct. Units are split at terminators, the same way the gate netlist splits them. Default is to not write them. | -tu

### Sub-circuit library extension arguments for features\_to\_circuits.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`--extend_sub_circuits` | `-e` | `Boolean` | **Optional**. If included, attempt to extend the sub-circuit library. Derives new sub-circuits from DNA features in the sub-circuit files only if their names align to the names of other DNA features in the sub-circuit library and if the fraction mismatch between their aligned sequences is less than the extension threshold. Default is to not extend the sub-circuit library. | -e
`--extension_suffix` | `-xs` | `String` | **Optional**. Suffix for postfixing extended sub-circuit files. If not provided, then the original sub-circuit files will be overwritten. | circuit
`--extension_threshold` | `-x` | `Float` | **Optional**. Maximum fraction mismatch between sequences permitted to extend the sub-circuit library. New sub-circuits are derived from DNA features in the sub-circuit files that are not part of an existing sub-circuit but are similar to a DNA feature that is part of such a sub-circuit. | 0.05

## circuit\_to\_truth\_table.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`netlist` | | `String` | **Required**, positional. Gate netlist JSON produced by `features_to_circuits.py -gn`. | 0xEA_circuit_netlist.json
`--yosys` | | `String` | **Optional**. Path to the `yosys` binary. Default is to find it on `PATH`. | /usr/bin/yosys
`--verilog` | | `String` | **Optional**. Also write the generated structural Verilog to this path, for inspection or for comparing against a reference Verilog. Default is to keep it in a temporary file. | 0xEA.v

## netlist\_to\_graphml.py

Argument | Short Arg | Type | Description | Example
--- | --- | --- | --- | ---
`netlist` | | `String` | **Required**, positional. Gate netlist JSON produced by `features_to_circuits.py -gn`. | 0xEA_circuit_netlist.json
`--out` | `-o` | `String` | **Required**. Output `.graphml` path. | 0xEA_gates.graphml
