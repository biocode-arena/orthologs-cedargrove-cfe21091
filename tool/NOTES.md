# CedarGrove 0.1.0

CedarGrove is a standalone C++17 CPU implementation for protein orthogroup inference. It uses sequence content and the genome boundaries in the archive. Protein identifiers and genome names have no biological interpretation in the program. No development memberships, protein identifiers, or sequence-specific exceptions are embedded in the implementation.

## Algorithm

### Homology search

`readtar` reads the uncompressed archive directly, without creating an extracted directory. Each regular member is one FASTA genome. The first FASTA header token is the output identifier. Sequences are uppercased, standard amino acids are encoded, and other alphabetic residues become X. Nonletters, including terminal stop characters, are ignored.

`collapse_identical` searches each distinct encoded sequence once. Hash collisions are checked with sequence equality. Exact copies retain their original identifiers and genome assignments. Similarity edges are expanded as representative-to-copy stars, rather than complete cliques. Empty or entirely unknown sequences are not collapsed.

The search has two word alphabets:

- Exact amino-acid words of length four.
- Length-six words over the reduced classes AG, RKH, DENQ, ILMV, FYW, ST, C, P, and X.

Words must contain at least three distinct symbols, and no symbol may occupy more than length minus two positions. For a repeated word, its first and last positions are retained. This is a simple seed-complexity screen, not a full low-complexity alignment correction.

The direct-address index has 725,922 possible word keys. A two-pass, optionally parallel counting construction stores packed protein/position postings. Up to 20,000 distinct sequences, the indexed-word cap is 100,000 per sequence; above that, it is 256. When sampling is necessary, words with the lowest deterministic word hashes are retained. A posting list is capped at 1,200 locations for small inputs or 256 above 20,000 distinct sequences. Frequent lists are sampled by a word-specific protein hash instead of being discarded.

Queries use all eligible words. Shared-word votes are weighted by inverse frequency, using `max(1, 12-floor(log2(frequency+1)))`, and divided by target length to the power 0.35. Queries retain at most 500 candidates below 3,000 distinct sequences or 192 otherwise. When truncated, approximately half the candidates are the closest proteins, one quarter are best remaining hits from different genomes, one eighth are genome landmarks, and one eighth are a query-specific deterministic reservoir of other candidates. Remaining slots are filled by score. The reservoir helps expose divergent paralogs when closer copies occur in many genomes.

For each candidate, up to eight seed diagonals undergo anchored ungapped extension with an X-drop of 20. At least two seed occurrences and an ungapped score of 40 are required. Strong secondary diagonals widen the alignment band. Candidate pairs discovered in both directions are combined before alignment.

`bandalign` implements local affine-gap dynamic programming with the BLOSUM62 matrix. The first gap residue costs 11 and each additional residue costs 1. The initial band half-width is 48; coherent secondary seeds and bidirectional evidence can widen it, normally up to 256. Distinct, widely separated bands can be evaluated separately. A nearly complete ungapped match can bypass dynamic programming when its normalized score exceeds 0.8, its span exceeds 95% of the longer sequence, and its identity exceeds 75%.

### Normalization and homology filters

For sequence i, `self(i)` is the sum of BLOSUM62 diagonal scores over its residues. The edge weight is:

```
normalized(i,j) = local_score(i,j) / sqrt(self(i)*self(j) + 1)
```

A homology edge requires normalized score at least 0.07. The raw score must also exceed both 55 and the database-size screen:

```
[ln(0.041 * total_input_residues * shorter_length) + ln(1000)] / 0.267
```

This is an approximate significance filter using conventional scoring parameters, not a calibrated or reported E-value. It omits effective-length and composition corrections. Normally at least 28% of one sequence must align. A match covering at least 20% is also retained if it has at least 60 alignment columns and at least 50% identity. There is no minimum coverage of the longer protein, which permits short fragments to join their complete homologs.

### Species root and orthogroup partition

`cluster` stores each protein's best normalized hit to each represented target genome in a compact sorted vector. Binary search replaces per-protein hash tables. Initial cores are connected components of cross-genome edges within 92% of both directional best hits. Same-genome edges join recent copies when their similarity reaches 92% of the stronger cross-genome best score. If neither protein has a cross-genome hit, a nearly complete within-genome match can join them using a conservative cutoff derived from the median cross-genome best score, with an absolute floor of 0.4.

`species_root` estimates the deepest species split. Genome-pair observations use near-reciprocal best matches (98% of both best scores), with at least 60% coverage of both sequences. A deterministic reservoir holds at most 128 observations per genome pair. Exact shared sequences contribute zero-distance observations. Identical-copy groups with the same genome-presence pattern are first reduced to their 128 lowest observation hashes; excluded hashes cannot enter any genome pair's bottom-128 reservoir. This avoids repeated quadratic expansion of conserved genes with the same presence pattern without changing the reservoir result. The genome distance is the median of `-ln(normalized score)`. Missing distances receive 1.2 times the 90th percentile of observed distances. Average-linkage agglomeration produces a hierarchy; its last two clusters define the estimated root split. Above 4,096 genomes a coarse nearest-neighbor-forest fallback avoids the dense species matrix.

Each protein core is marked with the side or sides of the estimated root that it represents. Up to four sparse attachment passes join partial cores to stronger ancestral cores. A partial core can attach through a hit within 80% of its strongest match to a genome absent from that core. It can also attach through a same-root-branch hit comparable to the target's cross-root score. A lone full-length copy from a genome already represented by the target core needs at least half the target's cross-root similarity; this guards against attaching an older paralog after differential gene loss. Short fragments are exempt from that full-length guard. Links are processed in decreasing similarity with deterministic ties. Once both components span the root, this attachment stage does not merge them.

This is a root-aware graph heuristic, not explicit gene-tree reconstruction or formal duplication/loss reconciliation. Initial core edges can still fuse ancient families, and missing homology evidence can split true groups.

### Scaling and determinism

There is no dense protein-by-protein matrix and no exhaustive alignment of every genome pair. Candidate and alignment counts are bounded by the per-protein candidate budget. Posting-list caps bound the work per query word. The index is freed before the alignment stage. Exact-copy stars avoid quadratic expansion of identical proteins.

Let N be protein count, U distinct-sequence count, R residue count, G genome count, T threads, K the candidate cap, and B band width. Major storage consists of sequences, up to the indexed-word cap times U postings before compression, thread-local arrays proportional to N*T, candidate jobs proportional to U*K, retained sparse edges, and species summaries. Root estimation has O(G^2) distance/heap storage and at most 128 observations per observed genome pair. Average-linkage heap work is O(G^2 log G). Alignment work is banded rather than quadratic in sequence length. Index construction, candidate search, and alignment each use at most the requested worker count; stages do not run their worker pools concurrently. Everything runs on the CPU. No GPU code is present.

Hashes and all score ties use deterministic integer orders. Output groups are numbered by their first encountered input member. The final implementation produced byte-identical output with one and eight threads on the supplied input.

## Workflow

### Files and invocation

- `cedar.cpp`: archive/FASTA parsing, identical-sequence reduction, seed indexing and candidate search, local alignment, species-root estimation, graph partitioning, and TSV output.
- `build.sh`: compiles `cedar.cpp` to `cedar` inside the tool directory using `g++ -O3 -DNDEBUG -std=c++17 -pthread`.
- `run.sh`: accepts exactly `proteomes.tar out.tsv threads`, locates the executable beside itself, and invokes it. It builds the executable if absent, although the benchmark should invoke `build.sh` beforehand.
- `tool.json`: CedarGrove's CPU/protein execution profile.
- `NOTES.md`: this report.

Build and run from `work/`:

```sh
orthologs/build.sh
orthologs/run.sh ../dev/mini/proteomes.tar orthogroups.tsv 8
```

The output is headerless, two-column TSV: `CG<number>` and the original protein ID. Every parsed protein is emitted once. Proteins with no accepted group connection are singletons. The program writes progress to stderr. It needs no network, installed bioinformatics program, Python package, or external data at execution time. Compiled binaries are build products, not submitted source artifacts.

### Development commands

All data checks used the supplied `../dev/mini/` archive and memberships, or panels/reorderings made only from that archive. Development outputs and helper programs were kept in `work/`, outside `orthologs/`. `../TASK.md` and `../score.py` were read before implementation.

The initial baseline was measured with:

```sh
orthologs/build.sh
CEDAR_HITS=baseline.hits /usr/bin/time -v orthologs/run.sh ../dev/mini/proteomes.tar baseline.tsv 8 >baseline.log 2>&1
```

During development, `python bench.py` ran this exact configuration list, each through `orthologs/run.sh ../dev/mini/proteomes.tar <name>.tsv 8`, using `time.perf_counter()` and `score_run`: `CEDAR_UNGAP=25`, `35`, `45`, `55`; `CEDAR_SEEDS=80`, `160`, `256`; and `CEDAR_CAND=32`, `64`. The helper was rerun at multiple source revisions. Additional exploratory commands included:

```sh
python explore.py
python explore_root.py
python root_ratios.py
python analyze.py
CEDAR_NORM=0.04 CEDAR_SCORE=80 python panels.py
CEDAR_UNGAP=45 python panels.py
```

Those helpers examined cached development alignments, family splits, reciprocal-score thresholds, and root attachment rules; they are development-only files. Lowering the normalized homology cutoff to 0.04 increased false joins on some reduced panels, so the final default remains 0.07. The ungapped cutoff 55 lost a family connection in an intermediate version; the final cutoff is 40. Candidate and seed caps are retained for large-input cost control despite their possible sensitivity cost.

Final measured commands were:

```sh
orthologs/build.sh
/usr/bin/time -v orthologs/run.sh ../dev/mini/proteomes.tar final.tsv 8 >final.log 2>&1
/usr/bin/time -v orthologs/run.sh ../dev/mini/proteomes.tar final-one.tsv 1 >final-one.log 2>&1
CEDAR_INDEX_THREADS=8 CEDAR_SEEDS=256 CEDAR_CAND=192 CEDAR_POST=256 /usr/bin/time -v orthologs/run.sh ../dev/mini/proteomes.tar final-sparse.tsv 8 >final-sparse.log 2>&1
```

The official self-score command, also used with the corresponding earlier output names, was:

```sh
python - <<'PY'
import runpy, json
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(json.dumps(score_run(dev, Path('final.tsv'), dev, None), indent=2))
PY
```

Warnings and memory/undefined-behavior checks used:

```sh
g++ -O2 -std=c++17 -pthread -Wall -Wextra -Wpedantic orthologs/cedar.cpp -o cedar-warnings 2>warnings.txt
g++ -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -std=c++17 -pthread orthologs/cedar.cpp -o cedar-asan
ASAN_OPTIONS=detect_leaks=1 CEDAR_INDEX_THREADS=8 CEDAR_SEEDS=256 CEDAR_CAND=192 CEDAR_POST=64 ./cedar-asan ../dev/mini/proteomes.tar asan-final.tsv 8 >asan-final.log 2>&1
```

A fresh source-only copy was built with `fresh-check/build.sh` and run with:

```sh
/usr/bin/time -v fresh-check/run.sh ../dev/mini/proteomes.tar fresh.tsv 8 >fresh.log 2>&1
```

The copy excluded the existing `cedar` executable. Its output was compared byte-for-byte with `final.tsv`. The development executable in `orthologs/` was removed before submission. An I/O check repacked the supplied members with `tarfile.PAX_FORMAT` and names longer than 140 characters, then ran:

```sh
orthologs/run.sh 'archive with spaces.tar' 'output with spaces.tsv' 8 >longnames.log 2>&1
```

### Reduced-panel and ordering checks

The command `python panels.py >panels-final.log` created the six panels and reversal listed below. The helper used only these operations: read the supplied tar members; write selected members unchanged into another tar; invoke `run.sh` with eight threads; restrict the supplied truth to the selected input IDs; call the supplied scorer module's `score(..., open_world=False)`. For `reverse`, both genome order and FASTA record order were reversed. It did not change sequences or create new memberships. The panel definitions, using zero-based original archive order, were exactly:

```python
panels = [
    ('p01', [0,1]), ('p04', [0,4]), ('p045', [0,4,5]),
    ('p0145', [0,1,4,5]), ('p023', [0,2,3]),
    ('p0123', [0,1,2,3]), ('reverse', list(range(5,-1,-1)))
]
```

The corresponding scorer call was:

```python
result = scorer['score'](
    {protein: family for protein, family in truth.items() if protein in selected_ids},
    predicted, defaultdict(set), open_world=False
)
```

### Optional diagnostic environment variables

No variable is required by the run contract. `CEDAR_SEEDS`, `CEDAR_POST`, `CEDAR_CAND`, `CEDAR_INDEX_THREADS`, `CEDAR_BAND`, `CEDAR_UNGAP`, `CEDAR_SCORE`, `CEDAR_COV`, `CEDAR_COVLONG`, `CEDAR_NORM`, and `CEDAR_RATIO` override the corresponding caps/thresholds described above. `CEDAR_HITS=<path>` writes retained edges plus `<path>.ids`; `CEDAR_ROOT=<path>` writes the estimated species-root sides. These were used for development and are unset in the default invocation.

## References

The implementation was written for this task. No external orthology, search, clustering, alignment, or tree executable/library was called, linked, vendored, or copied. Standard algorithms, substitution-score data, and published statistical parameters are used:

- Smith TF, Waterman MS (1981). *Identification of common molecular subsequences.* J Mol Biol 147:195–197. Local-alignment principle. https://pubmed.ncbi.nlm.nih.gov/7265238/
- Henikoff S, Henikoff JG (1992). *Amino acid substitution matrices from protein blocks.* PNAS 89:10915–10919. BLOSUM scoring. https://pubmed.ncbi.nlm.nih.gov/1438297/
- Karlin S, Altschul SF (1990). *Methods for assessing the statistical significance of molecular sequence features by using general scoring schemes.* PNAS 87:2264–2268. Statistical-screen form. https://pmc.ncbi.nlm.nih.gov/articles/PMC53667/
- NCBI scoring-parameter reference: the conventional BLOSUM62 gap 11/1 numerical values lambda=0.267 and K=0.041 were checked in the public parameter documentation. Only these numerical data were consulted; no implementation was reused. https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__stat_8c.html

No external proteome or benchmark truth was retrieved. Public research access was used only for the references above.

## Development results

The supplied mini set contains 626 proteins, 313,880 encoded residues, six genomes, and 100 reference families. Four sequences have exact copies, leaving 622 distinct sequences. The final official `score_run` result was:

- Weighted pair F1: **1.000000**.
- Weighted precision: **1.000000**; weighted recall: **1.000000**.
- Weighted TP 313; FP 0; FN 0.
- All 626 proteins present once; 100 predicted groups; all 100 scored families exact.

Timings below include shell startup, archive reading, index construction, inference, and output. Compilation is excluded. The archive was small and usually already in the filesystem cache. These are individual development measurements, not averages or hidden-benchmark results. Peak RSS is the external `/usr/bin/time -v` value.

| Implementation/configuration | Threads | Wall seconds | Peak RSS KiB | Weighted F1 |
|---|---:|---:|---:|---:|
| Initial reciprocal graph baseline | 8 | 1.30 | 43,840 | 0.9567494643 |
| Final default | 8 | 0.46 | 18,500 | 1.0000000000 |
| Final default | 1 | 2.54 | 17,500 | 1.0000000000 |
| Final, forced large-input caps and parallel index | 8 | 0.22 | 35,452 | 1.0000000000 |
| Fresh source-only rebuild, default | 8 | 0.48 | 20,296 | 1.0000000000 |

The forced sparse mode has fewer index postings but allocates eight per-worker counting arrays during construction, explaining its higher peak RSS on this tiny input. It retained 2,255 homology edges versus 2,278 in the default run, while producing the same partition. This does not establish equal accuracy on larger data, so the default retains denser indexing for small inputs.

Final reduced-panel results, scored only on their present proteins, were:

| Panel | Proteins | Wall seconds | Weighted F1 | Exact/scored families |
|---|---:|---:|---:|---:|
| p01 | 175 | 0.0696 | 1.0000000000 | 78/78 |
| p04 | 216 | 0.1006 | 1.0000000000 | 83/83 |
| p045 | 347 | 0.1896 | 1.0000000000 | 98/98 |
| p0145 | 438 | 0.2680 | 0.9977116705 | 99/100 |
| p023 | 272 | 0.1144 | 1.0000000000 | 96/96 |
| p0123 | 363 | 0.1800 | 1.0000000000 | 100/100 |
| Reversed full input | 626 | 0.4399 | 1.0000000000 | 100/100 |

The imperfect four-genome panel retains a split in a divergent family; no false joins were scored in these final panels. Singleton reference families are excluded by the scorer, which explains panel denominators below 100.

The per-genome score-storage change and identical-copy observation reduction preserved the development output byte-for-byte. One-thread and eight-thread default outputs were byte-identical. The fresh build output was also byte-identical. AddressSanitizer/UndefinedBehaviorSanitizer reported no errors, including with parallel index construction and a reduced posting cap. The final warning build emitted no warnings. Repacking the same proteins under long PAX-format genome filenames, and passing archive/output paths containing spaces, also produced byte-identical output.

No comparison-tool timings or accuracies were measured: those programs are unavailable and prohibited as dependencies. No full-proteome, hundreds-genome, hidden-set, or GPU performance measurement was made because only the supplied mini development data was used. The scaling discussion above describes the implementation, not an empirical throughput claim. Success on mini is not evidence of superiority over established tools on hidden sets.

## Limits

- Species rooting is inferred from sequence-score medians and average linkage. Strong rate variation, distant taxa, uneven genome sampling, horizontal transfer, or sparse shared genes can give the wrong root. The fallback above 4,096 genomes is particularly coarse and unmeasured.
- There are no explicit gene trees, substitution-model fitting, or duplication/loss likelihoods. Ancient paralogs with differential loss can be fused, and fast in-paralogs can remain split. Root-spanning initial cores are not subsequently subdivided.
- Seed, candidate, diagonal, and band limits trade sensitivity for bounded work. Very divergent proteins, large rearrangements, long insertions, repetitive proteins, and short fragments may have no useful hit. The large-input caps were exercised on mini but have not been validated on a genuinely large panel.
- Shared domains and fusion/fission events can mislead the graph. Normalization and reciprocal/root constraints reduce this risk but do not eliminate it. Alignment scores have no composition correction, and the significance screen is approximate.
- Exact encoded sequences are treated as indistinguishable, even when their true histories differ. Ambiguous residues lose information. A single-genome input is conservatively emitted as singletons; the intended use is multiple genomes.
- Memory grows with sequences, sparse hits, worker arrays, candidate jobs, and species-pair summaries. Index offsets are 32-bit: fewer than 2^32 sampled postings must be constructed before list compression. At the default large-input cap, that bounds the implementation to fewer than roughly 16 million distinct sequences; practical time/memory limits can be reached much earlier. No four-hour completion guarantee has been measured for extreme inputs.
- Only the CPU/protein execution profile is supported. There is no GPU implementation, nucleotide mode, species-name database, or external reference database.
