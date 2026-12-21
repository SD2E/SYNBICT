# SYNBICT 2 compared with SYNBICT 1

SYNBICT 2 is **more accurate, faster and uses less memory** than SYNBICT 1. This page gives
the measurements behind each of the three claims.

| | SYNBICT 1 | SYNBICT 2 | Change |
|---|---|---|---|
| **Accuracy** — library parts missed, exact matching | 104 | **0** | no missed parts |
| **Accuracy** — sequence covered by annotations, median per plasmid | 9.7 % | **28.1 %** (65.5 % with Prokka) | 2.9× (6.8×) |
| **Speed** — time to annotate one plasmid, median | 14.6 s | **0.13 s** | 110× faster |
| **Speed** — time to make the library usable, per process | 28.6 s | **0.002 s** | 13,800× faster |
| **Memory** — peak for one annotation run | 1,507 MB | **88–151 MB** | 10–17× less |
| **Memory** — peak to make the library usable, per process | 1,092 MB | **1.2 MB** | 880× less |

SYNBICT 2 figures are for BLASTN unless a range is given; the sections below give BWA and
Minimap2 as well.

## What changed

![SYNBICT 1.0 and SYNBICT 2.0 pipelines](images/synbict2_schema.png)

SYNBICT 1 loaded the whole part library into memory in every run and matched it against the
target with a FlashText keyword trie, which finds exact, non-overlapping matches only.

SYNBICT 2 preprocesses the library once (`-bi`) into an on-disk part store, a DNA FASTA with
its aligner indexes, and a protein FASTA. Each annotation run then:

1. aligns the target to the library with BLASTN, BWA or Minimap2, for exact or similar
   matches, on linear or circular targets;
2. finds the parts too short for an aligner (9–13 bp) with an exhaustive exact search;
3. optionally predicts coding sequences with Prokka and matches them to library CDSs at the
   protein level;
4. reads only the matched parts from the part store and writes the annotations to SBOL.

## Results

![Annotation quality, speed and memory for SYNBICT 1 and SYNBICT 2](images/figure_2_combined.png)

**a–c** Annotation time, number of annotations and sequence coverage per plasmid on 1,166
Addgene plasmids. SYNBICT 1 (FlashText) is grey, the SYNBICT 2 aligners are blue; white
boxes are exact matching, light blue boxes similar matching; right of the dashed rule is
BLASTN with Prokka. **d** Peak memory of one annotation run. **e, f** Time and peak memory
to make a library usable, against library size. **g** Size of the library in memory
(SYNBICT 1) and of the part store and indexes on disk (SYNBICT 2). **h** Missed parts
(below zero) and extra annotations (above zero) for each method.

### More accurate

**It misses no parts.** Against a ground truth of 3,941 exactly matching parts, counted
down to 9 bp parts (panel h):

| Method | Missed, ≥ 40 bp | Missed, 14–39 bp | Missed, 9–13 bp | Missed, total |
|---|---|---|---|---|
| SYNBICT 1 (FlashText) | 99 | 5 | 0 | 104 |
| **SYNBICT 2, BLASTN + exhaustive search** | **0** | **0** | **0** | **0** |
| **SYNBICT 2, BWA + exhaustive search** | **0** | **0** | **0** | **0** |

FlashText keeps only the longest match at each position, so it drops any part that overlaps
or sits inside another one. The aligners report every match, and the exhaustive search adds
the 9–13 bp parts that an aligner cannot seed. No method reported a false positive in exact
mode. Minimap2 is the exception among the aligners: in this benchmark it missed every part
shorter than 40 bp, so use BLASTN or BWA when short parts matter.

**It finds parts that are similar, not only identical.** SYNBICT 1 has no similarity mode.
With similar matching SYNBICT 2 annotates three times as much of each plasmid (panels b, c;
medians over 1,166 plasmids):

| Method | Annotations per plasmid | Sequence covered |
|---|---|---|
| SYNBICT 1 (FlashText, exact) | 2 | 9.7 % |
| SYNBICT 2, BLASTN exact | 2 | 9.7 % |
| **SYNBICT 2, BLASTN similar** | **6** | **28.1 %** |
| **SYNBICT 2, BLASTN similar + Prokka** | **10** | **65.5 %** |

It also annotates parts that span the origin of a circular plasmid (`-cir`), which
SYNBICT 1 could not.

### Faster

**Annotating a plasmid is 54–110 times faster** (panel a; median over 1,166 plasmids, exact
matching against a 4,889-part library):

| Method | Time per plasmid | Speed-up |
|---|---|---|
| SYNBICT 1 (FlashText) | 14.6 s | 1× |
| **SYNBICT 2, BLASTN** | **0.13 s** | **110×** |
| SYNBICT 2, BWA | 0.27 s | 54× |
| SYNBICT 2, Minimap2 | 0.26 s | 56× |

Similar matching costs about the same (0.16 s for BLASTN). Adding Prokka brings a run to
3.0 s, still 5 times faster than SYNBICT 1. The SYNBICT 1 time is almost all spent
rebuilding its trie, which it does for every plasmid; SYNBICT 2 reads indexes that were
built once. Neither time includes loading the library.

**Loading the library is no longer a cost** (panel e). SYNBICT 1 loads the library and
builds its trie in every process: 28.6 s for 4,889 parts. SYNBICT 2 builds the part store
once per library (1.2 s) and then opens it in 2 ms per process, and that time stays flat as
the library grows to 30,000 parts.

### Less memory

**One annotation run needs 10–17 times less memory** (panel d; peak over the whole process
tree, including the aligner, same library and plasmids):

| Method | Peak memory | Compared with SYNBICT 1 |
|---|---|---|
| SYNBICT 1 (FlashText) | 1,507 MB | 1× |
| **SYNBICT 2, BWA** | **88 MB** | **17× less** |
| SYNBICT 2, Minimap2 | 134 MB | 11× less |
| SYNBICT 2, BLASTN | 151 MB | 10× less |

In SYNBICT 1 the memory goes to the library held as pySBOL2 objects and to the FlashText
trie. SYNBICT 2 holds neither: it reads the matched parts from the part store.

**Memory no longer grows with the library** (panels f, g). Making a 4,889-part library
usable takes 1,092 MB per process in SYNBICT 1 and 1.2 MB in SYNBICT 2; building the store
once takes 15 MB. At 30,000 parts the library is 1,270 MB in memory in SYNBICT 1, against a
101 MB part store and 9–32 MB of aligner indexes on disk in SYNBICT 2.

FlashText is still available in SYNBICT 2 as `-flashtext`, for comparison. It uses the part
store but still builds a trie, so it peaks at 933 MB and keeps FlashText's limit of
exact, non-overlapping matches; the aligners are the recommended methods.

## How these were measured

- **Plasmids and library**: 1,166 Addgene plasmids annotated against ten part libraries
  (4,889 DNA parts), with a minimum part length of 40 bp for panels a–c.
- **Time**: wall-clock time of the matching and annotation step for one plasmid, with the
  library already loaded (SYNBICT 1) or the indexes already built (SYNBICT 2).
- **Memory**: resident memory summed over the Python process and the tools it starts,
  averaged over eight plasmids of 3.9–6.7 kb; one process per run.
- **Missed parts**: exact matching with a minimum part length of 9 bp, against the union of
  BLASTN's matches of 14 bp and longer and an exhaustive search for 9–13 bp parts.

The data and the scripts that draw the figure are in
[synbict_paper_figures](https://github.com/cl117/synbict_paper_figures).
