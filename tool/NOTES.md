# WeftRoute 1.0.0

## Algorithm

WeftRoute maps DNA reads in memory. It builds a fresh reference index on each invocation. There is no training stage, persistent cache or external aligner.

### Shared index

Encode A, C, G and T with two bits each. A non-ACGT symbol breaks the run. Maintain rolling forward and reverse-complement codes, and hash the smaller one. Keep the minimum-ranked word in each window of consecutive words, recording changes in its position. Index entries store a fingerprint, reference coordinate and strand. Reference blocks include the extra context for their last window. Threads partition hits by hash, then count, scatter and sort the entries in each bucket. Contig offsets and a page lookup translate global coordinates back to individual sequences.

| DNA input | Word length | Window in words | Above 200 million reference characters, including separators |
|---|---:|---:|---|
| Illumina | 15 | 8 | 17 and 7 |
| ONT | 13 | 8 | 15 and 9 |
| HiFi | 19 | 18 | 19 and 18 |

### Paired reads

Word hits yield an orientation and a proposed start after subtracting the oriented query offset. Group nearby starts and rank them by vote count and query span. Reduce expansion of frequent words when several lower-frequency words match. Use the median and spread of well-separated, inward-facing placements from up to 4,096 initial pairs to estimate insert size. A broad default applies if fewer than 48 pairs qualify.

Join opposite strands on the same contig within the expected fragment range. For compatible pairs, score both ends and add a squared, capped insert-size deviation. Isolated differences use a quality-weighted ungapped comparison. Clustered differences trigger semi-global affine-gap dynamic programming in a band of 32 diagonals. The AVX2 path computes rows of byte scores with saturating arithmetic and propagates deletion scores by prefix maxima. A scalar path handles boundaries, score overflow and CPUs without AVX2. Traceback produces M, I, D and terminal S operations. If needed, search the neighborhood predicted by a stronger mate with a local 7-mer vote and rescore rescued pairs. Separate placements remain possible.

Convert competing score differences to relative likelihoods. Sum the mass away from the chosen site for each mate. MAPQ is a bounded heuristic based on this mass and alignment support. The program can report low-confidence two-way ties, and leaves many diffuse multi-way ties unmapped.

### Resolving close repeat placements

When different copies of a repeat give nearly equal pair scores, defer the decision. Confidently placed fragments with other seed hits can span a boundary and supply information about which substitutions and gaps recur in a particular copy. Keep counts of those events and coverage in small tiles overlapping the deferred candidates. Estimate the value of agreement on reference bases from the observed frequency of recurrent differences. Reward shared differences, also accounting for conflicting calls and evidence for the reference allele.

Within each bounded group of deferred fragments, evaluate the alternatives against a fixed snapshot. Add only strongly supported choices between passes, relaxing the threshold in stages. Reassess each fragment with its own contribution removed. Exclude very large candidate sets from this procedure. Compress the inferred confidence to at most MAPQ 24 because observations across overlapping fragments are correlated. All evidence comes from the current library at runtime. It is discarded after the group is processed.

### Single long reads

Filter seed lists by frequency and spread the remaining hit budget across the query. Rank overlapping diagonal intervals by the number of distinct query regions represented. A bounded predecessor search chains collinear anchors on both strands. It rewards newly covered bases and penalizes changes in diagonal. Merge overlapping exact words on a common diagonal. For promising chains, use edit-distance wavefronts to connect anchors and extend outwards from the ends with free reference endpoints. The wavefront stores the furthest query coordinate per edit count and diagonal, together with traceback information. For difficult gaps beyond the edit budget, split the interval recursively, preferring a matching interior word. Large imbalances use an approximate alignment. Compare completed placements by edit cost and use the margin, seed support and edit fraction for confidence. ONT allows more drift and differences than HiFi.

## Workflow

Build offline on the target CPU with `./build.sh`. This compiles `main.cpp` as C++17 with OpenMP and native CPU instructions, linking the supplied zlib runtime for file input. The only build product is `weft` beside the scripts. `./run.sh ref.fa manifest.tsv out.sam 8` also builds if that executable is absent. Replace 8 with the requested number of CPU threads. The three separate profiles in `tool.json` are for one DNA technology at a time.

1. `main.cpp` reads the tab-separated sample, tech and files manifest. It resolves FASTQ paths relative to the manifest. Illumina uses R1,R2 in order. ONT and HiFi each use one input. `common.hpp` handles FASTA and four-line FASTQ, including gzip decompression, base conversion and contig lookup.
2. `index.hpp` builds and queries the reference index. `main.cpp` overlaps input of the next batch with mapping of the current batch, using the same CPU thread budget.
3. `short.hpp` finds placements, joins pairs and rescues mates. `align.hpp` contains short-read scoring, traceback and shared CIGAR utilities. `evidence.hpp` handles deferred repeat placements. `long.hpp` chains and compares single-read candidates, using `gaps.hpp` for gap and end alignment.
4. `common.hpp` formats plain SAM with a sequence dictionary, one primary per read, oriented SEQ and QUAL, one-based positions and mate fields. Unmapped records retain their sequence and quality. The output is unsorted. Deferred pairs are emitted later than immediately resolved pairs.

Input order determines batch boundaries. Index buckets and candidate lists use deterministic ordering. Evidence is counted with integer updates between passes, and worker completion order does not determine output order. No random seeds are needed.

## References

No research references or other mapping implementations were consulted. The supplied TASK.md and score.py defined the interface, validation and metrics. The implementation uses the standard C++ library, OpenMP, compiler intrinsics and the zlib file I/O ABI. No external sequence-analysis library is used.

## Development results

All checks used the supplied `../dev/mini` files or subsets of them. The reference has 17 contigs. The single manifest row contains 300,000 Illumina pairs of 100-base reads. All 600,000 reads were eligible. The supplied truth was used only for development measurements. Parameters were selected on this same data, so these are in-sample results.

### Smoke and component checks

I first used the first 2,048 pairs, the matching 4,096 truth rows and the full reference. From work, `python setup_checks.py` copied the first 8,192 decompressed lines of each FASTQ to smoke/a.fq and smoke/b.fq, wrote their two-line manifest and copied the first 4,097 lines of truth.tsv. I used `ln -s ../../dev/mini/ref.fa smoke/ref.fa` outside the submission. I ran `bash smoke.sh` with the following commands.

```sh
ulimit -v 4194304
mkdir -p test
cp -p mapper/* test/
timeout 90 test/build.sh
/usr/bin/time -f '%e s %M KiB' timeout 30 test/run.sh smoke/ref.fa smoke/manifest.tsv smoke.sam 8
timeout 60 python -c 'import sys; sys.path.insert(0,".."); import score; print(score.score_run("smoke","smoke.sam","smoke",0))'
```

The initial smoke test gave F1 0.969223. The final smoke test gave F1 0.978355 in 0.06 s with peak RSS 70,648 KiB and 1,000 sampled CIGAR replays. The small subset provides much less overlapping coverage for resolving repeats.

Additional helpers stayed in work and are excluded from the submission. `timeout 60 ./stats` inspected base disagreement by quality at supplied truth intervals. `timeout 60 python inspect_results.py gapped.sam` checked placement offsets and span differences. The truth spans differed from 100 bases for 123,137 reads.

`timeout 30 ./check_gap` compared the gap solver with an independent full edit-distance matrix using the 4,096 smoke reads and their reference intervals, both with fixed ends and with a free reference end. All 8,192 comparisons agreed on edit distance and query and reference consumption. `bash single.sh` ran `timeout 30 ./check_single "$i" > single.sam` for i equal to 0 and 1. It mapped each unchanged Illumina mate independently using the two single-read parameter settings and paired the records for the smoke scorer. Each passed 1,000 sampled replays. The respective F1 values on these short Illumina reads were 0.972751 and 0.949364. These checks do not measure long-read performance.

`bash sanitize.sh` built separate checks with `g++ -O1 -std=c++17 -march=native -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all -fopenmp` and the same zlib linkage. The paired smoke run and both independent-mate checks finished without diagnostics. The checked paired output matched the optimized smoke SAM byte for byte.

### Optimization measurements

Runs used the full supplied manifest and reference, from work, with eight threads and separate build copies. Inference time includes FASTA loading, index construction, FASTQ decompression and SAM writing. Compilation and scoring were separate. The commands for the full runs were as follows.

```sh
ulimit -v 8388608
cp -p mapper/* test/
timeout 120 test/build.sh
/usr/bin/time -f '%e seconds, %U user, %S sys, %M KiB' timeout 180 test/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
timeout 180 python -c 'import sys; sys.path.insert(0, ".."); import score; print(score.score_run("../dev/mini", "out.sam", "../dev/mini", 0))'
```

| Development stage | Wall seconds | Peak RSS KiB | F1 | F1 at MAPQ 20 | AP |
|---|---:|---:|---:|---:|---:|
| Initial diagonal voting | 0.79 | 83,496 | 0.967783 | 0.974187 | 0.967199 |
| Scalar gap alignment and pair scoring | 2.39 | 83,496 | 0.979485 | 0.977507 | 0.966853 |
| Early repeat inference | 1.00 | 135,552 | 0.985968 | 0.984537 | 0.983272 |
| Conflict-aware inference and selected seeds | 1.02 | 121,832 | 0.998699 | 0.996892 | 0.998519 |

The gap-aware version was initially slower. Cached traceback and vectorization reduced its wall time to 1.17 s. Overlapping input with mapping reduced that to 0.98 s with the same SAM as the vectorized pass. The first repeat inference pass was overconfident. The fraction of incorrect placements among MAPQ 30 and above reached 0.002766. I inspected the results by inference pass with `bash diag.sh` and `timeout 60 python dist.py`. Requiring agreement, considering contradicting bases and compressing confidence for inferred placements reduced that fraction to 0.000028. The paired smoke and full scorer checks did not report invalid output.

For development comparisons I also ran `bash quick.sh` and `bash tuneseeds.sh`. The latter varied the small-reference word and window lengths in a test-only copy via `K="${kw%-*}" W="${kw#*-}" bash bench.sh` for kw in 15-8, 15-10, 17-8, 17-6 and 13-7. The wrapper ran the timed inference command above. `timeout 30 ./dev_count out.sam` counted eligible placement F1 against the supplied truth without the Python scorer's extra replay checks. Wall seconds and F1 were 1.03 and 0.998699, 0.97 and 0.998041, 0.97 and 0.997335, 1.03 and 0.997982, and 1.38 and 0.998077 respectively. I chose 15 and 8. All timing numbers are individual observations and include normal machine variability.

### Clean build and final verification

I ran `bash final_check.sh` from work in a fresh copy with no prebuilt executable. The script ran the following commands. The comparison file calibrated.sam was a prior eight-thread run of the same selected algorithm.

```sh
ulimit -v 8388608
cp -R mapper clean
/usr/bin/time -f 'build %e s, %M KiB' timeout 120 clean/build.sh
timeout 30 clean/run.sh smoke/ref.fa smoke/manifest.tsv clean-smoke.sam 8
cmp smoke.sam clean-smoke.sam
for t in 8 8 4 1; do
    /usr/bin/time -f '%e seconds, %U user, %S sys, %M KiB' timeout 180 clean/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam "$t"
    cmp calibrated.sam out.sam
done
wc -lc out.sam
sha256sum out.sam
timeout 180 python -c 'import sys; sys.path.insert(0, ".."); import score; print(score.score_run("../dev/mini", "out.sam", "../dev/mini", 0))'
timeout 120 python audit.py
```

Compilation took 7.28 s, with 412,856 KiB peak RSS. Inference timings include the reference index and final file close.

| CPU threads | Wall seconds | User seconds | System seconds | Peak RSS KiB |
|---:|---:|---:|---:|---:|
| 8 | 1.02 | 5.24 | 0.36 | 120,736 |
| 8 | 1.02 | 5.23 | 0.37 | 121,460 |
| 4 | 1.53 | 4.66 | 0.31 | 120,416 |
| 1 | 4.52 | 4.12 | 0.25 | 120,560 |

All four SAM files were byte-identical. The output had 600,018 lines including 18 header lines and occupied 148,726,782 bytes. The scorer reported F1 0.998699, precision 0.998846, recall 0.998552, F1 at MAPQ 20 of 0.996892, AP 0.998519 and correct proper-pair fraction 0.998457. There were no duplicate or unknown primary records. All 1,000 sampled replays passed. Of 599,823 mapped reads, 599,131 passed the placement criterion. There were 692 incorrect placements and 177 unmapped reads.

The separate audit.py check matched every oriented SEQ and QUAL against the original FASTQs and checked reciprocal mate fields, strand flags and template lengths. It found 125,471 CIGARs with an insertion or deletion and 914 with soft clipping. It completed without assertion failures. Base-level optimality was not assessed on the whole dataset because the development truth specifies origin intervals, without per-base edit paths.

## Limits

- Only the paired Illumina development data were supplied. Actual ONT and HiFi quality and runtime, the very long gap fallback, large-reference memory and runtime, other machines, non-AVX2 throughput and performance on unseen datasets were not measured. No such test inputs or evaluation hardware were available for development. There was no comparison run against another mapper.
- The index and reference must fit in RAM. The packed coordinate permits fewer than 2^33 reference characters including separators. The index uses fewer than 2^32 minus one stored hits. Very repetitive references can use more memory than expected. Hash fingerprints can collide.
- The paired model expects synchronized inward-facing reads. It does not model arbitrary mate orientations, transcript splicing or chimeric alignments. Very short, ambiguous, error-rich or highly divergent reads may lack usable seeds. Search limits, the short alignment band, bounded long-read chaining, clipping and approximate large-gap handling can miss placements or give suboptimal edit paths.
- Inferring a repeat copy from other reads works best with overlapping coverage and differences shared across reads. Sparse coverage, mixed haplotypes, systematic errors and candidate truncation can mislead this procedure. MAPQ is heuristic. Higher scores do not guarantee a correct placement.
