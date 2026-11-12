# Read mapper — design notes

A seed-and-extend mapper for paired-end Illumina reads and single-end long reads
(ONT, PacBio HiFi), written from scratch in C++17 (no third-party code, no
bioinformatics libraries). CPU only; no GPU is used.

```
bash mapper/build.sh                          # ~15 s; builds bin/mapper_avx2 and bin/mapper_generic
mapper/run.sh ref.fa manifest.tsv out.sam 8
```

`build.sh` compiles `src/main.cpp` twice with g++ -O3: an x86-64-v3 (AVX2/BMI2)
binary and a generic x86-64 one. `run.sh` uses the AVX2 binary when
`/proc/cpuinfo` lists avx2 and bmi2, otherwise the generic one (same results,
scalar DP), and builds first if no binary exists. The mapper reads `tech` from
the manifest: `illumina` -> short-read pipeline (paired with two files,
single-end with one); `ont`, `hifi` (also `pacbio`, `nanopore`) -> long-read
pipeline. FASTQ(.gz) files are streamed through `gunzip.py` (Python zlib; one
child process per file; multi-member gzip and plain text supported), since zlib
headers are not available for C++.

Source layout (`src/`): `util.h` (hash, threads, env overrides), `ref.h` (FASTA,
1 byte/base, contigs concatenated), `index.h` (minimizer sketch + index),
`align.h` (banded affine DP, scalar, traceback), `simd_dp.h` (AVX2 DP kernels),
`sr.h` (short reads), `lr.h` (long reads), `fastq.h`, `main.cpp`.

## Index (both pipelines)

- (w,k)-minimizers of canonical k-mers hashed with an invertible 64-bit mixer;
  ties keep the leftmost k-mer; windows restart at N. Each minimizer stores its
  strand, so a hit gives strand and diagonal directly.
- The reference is cut into 4 Mb chunks (overlapping by w+k-2) sketched in
  parallel; minimizers are scattered into 256 groups by the top hash byte, each
  group is sorted in parallel, then stored as one array of 64-bit entries
  `(32 hash bits | position<<1 | strand)` plus a bucket table over the top B
  hash bits (B ~ log2(n/2)). A lookup is one bucket read and a short scan;
  occurrences of a k-mer are contiguous and position-sorted.
- Short reads: k=19, w=10. ONT: k=15, w=10. HiFi: k=19, w=15.
  Building the index for 150 Mb takes ~1-2 s on 8 threads (~1 GB peak RAM in total).

## Short reads

1. **Seeding**: read minimizers, used from the rarest up within a budget of
   30,000 hits per read (minimizers with <= 64 occurrences always). Minimizers
   with more than 2,000 occurrences are skipped unless the others cover less than
   half the read; then minimizers up to 20,000 occurrences may join.
2. **Candidate loci**: hits keyed (strand, diagonal = ref pos - read pos) are
   sorted (radix sort for large lists) and grouped while consecutive diagonals
   differ by <= 16. Cluster weight = read bases covered by its seeds; the
   dominant diagonal is the most frequent one. Up to 700 clusters with >= 3% of
   the best weight are evaluated. (Evaluating many loci was the largest single
   gain on TE-rich maize: about +0.009 F1 relative to 40 loci.)
3. **Scoring a candidate**, cheapest first:
   - clipped ungapped score on the dominant diagonal: AVX2 byte compares give the
     mismatch bitmask; the best clipped segment only changes at mismatches, so it
     is found from prefix sums of the match scores in O(#mismatches);
   - for clusters spanning two diagonals, the best one-indel split between them
     (prefix/suffix maxima, O(L));
   - an unclipped ungapped alignment on a single seed diagonal is final (an indel
     would split the seeds over two diagonals or force clipping);
   - otherwise banded affine-gap DP (band = seed diagonals +-8), if the candidate
     can come within reach of the best (an optimistic bound credits clipped bases
     as matches behind an indel). Single-diagonal candidates are scored 16 at a
     time by an AVX2 kernel with one int16 lane per candidate (targets stored
     transposed); others by a row-vectorised AVX2 DP (1-4 vectors of 16 lanes per
     band row, horizontal gaps by a log-step max-plus prefix scan). Both kernels
     were checked against the scalar DP on random cases (200k/170k, identical
     scores; the row kernel also identical end cells and CIGARs).
   - CIGARs come from a traceback only for alignments that are written.
4. **Quality-aware scores**: per Phred value, match score and mismatch penalty
   are 1.5 x the log-odds ln(4(1-p)) and -ln(4p/3), where p is the mismatch rate
   of bases with that quality, measured on confident unique pairs among the
   first 50k pairs (smoothed, isotonic in quality). Gap open 10, extend 2,
   end clip 8, N -1.
5. **Insert size**: median/MAD-trimmed mean and sd of confident unique FR pairs
   among the first 50k pairs (defaults 350/100 if too few).
6. **Mate rescue**: for the best alignments of each mate without a proper
   partner, the other mate is searched in the insert window (mean + 6 sd): 11-mer
   voting on diagonals inside the window, then banded DP around the best one.
7. **Pairing**: FR pairs within mean + 6 sd, found by binary search over the
   mate's position-sorted alignments, get log-likelihood lambda (S1 + S2) - z^2/2
   with lambda = 0.5 nat per score unit (tuned on test sets; slightly below the
   1/1.5 of the score scale); an unpaired model contributes e^-10
   times the product of both mates' single-end masses.
8. **MAPQ**: posterior of each mate's chosen placement, marginalised over all
   pair configurations (mass of configurations using it vs. all others), plus
   (a) clusters that could not be evaluated and are as good as the best, counted
   as equal placements, and (b) a "true locus not found" mass at 45% of the read's
   maximum score. MAPQ = -10 log10 P(wrong), capped at 60, so an exact 2-copy tie
   gets 3 and 3+ copies get 0-2. The proper-pair flag is set when the chosen mates
   form an FR pair inside the window.

## Long reads

1. **Anchors**: read minimizers, skipping the 0.02% most frequent reference
   minimizers; per read, minimizers are taken from the rarest up until about 0.5
   anchors per read base (maize-like TE reads: 79 s -> 10 s, same accuracy).
2. **Chaining**: per strand, anchors sorted by reference position; DP over up
   to 60 predecessors with gap <= 10 kb and diagonal drift <= 500, gain
   min(dq, dr, k), cost 0.01 k |dr-dq| + 0.5 log2|dr-dq|, same contig only.
   Chains are extracted best-first; collinear chains split by a repeat gap are
   merged into the best one so the primary spans the read.
3. **Alignment**: exact anchor blocks; gaps between them filled by global banded
   DP; read ends by extension DP with clipping (scoring 2/-4, gap 4+2l, clip 20).
4. **Primary and MAPQ**: best chain; rivals are chains over the same read
   region. MAPQ = 200 (1 - s2/s1), capped at 60 and scaled down for chains of
   fewer than 10 anchors. When rivals reach 90% of the
   best chain score, up to 5 are aligned as well, the best base-level alignment
   score becomes primary, and MAPQ is the posterior over those alignments
   (weights exp(0.5 x score difference); further chains within 98% of the best
   chain score weigh like the aligned rivals on average). Only primary records are written.

## Output

Plain SAM with @HD/@SQ/@PG header, one record per read (two per pair), SEQ/QUAL
as given (reverse-complemented for reverse-strand alignments; `*` if empty),
NM and AS tags (long reads: s1/s2 chain scores).

## Development results (8 threads)

Simulated sets were made with a simulator written for this project by a helper
sub-agent (`work/sim/simulate.py`, outside the tool: donor with SNPs/indels,
truth in reference coordinates) on public references; "dev-like" = 2% SNPs, 0.2% indels, errors 1% ->
4.5% along the read, fragment sd 90, as measured on dev/mini.

| set | F1 | wall |
|---|---|---|
| dev/mini (yeast, 300k x 100 bp) | 0.9792 | 1.5 s |
| yeast, 3% donor + dev-like errors, 200k x 150 bp | 0.9806 | 1.8 s |
| human chr21 (dev-like), 1M x 150 bp | 0.9649 | 28 s |
| maize B73 chr9 (dev-like), 1M x 100 bp | 0.9465 | 48 s |
| D. yakuba (dev-like), 1M x 150 bp | 0.9711 | 19 s |
| synthetic 150 Mb, 1,488 contigs, 2M x 150 bp (400 loci) | 0.9923 | 74 s |
| maize chr9 ONT / HiFi 1.5x | 0.9993 / 0.9997 | 9 s / 8 s |
| human chr21 ONT / HiFi 3x | 0.9838 / 0.9878 | 4 s / 3 s |
| D. yakuba ONT / HiFi 2x | 1.0000 / 1.0000 | 12 s / 9 s |

Peak RAM ~1.1 GB for a 160 Mb reference. Remaining errors are dominated by
exact repeats: most wrong reads at MAPQ >= 3 have the same edit distance at the
reported and at the true locus.

## Commands used

```
bash mapper/build.sh
mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv tmp/out.sam 8
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'tmp/out.sam', '../dev/mini', 0))"
# test data (simulator in work/sim; references from UCSC/Ensembl, used only locally)
python3 sim/simulate.py --ref ext/zm9/ref.fa --out ext/zm9/ill --tech illumina --n 1000000 --len 100 \
    --seed 13 --snp 0.02 --indel 0.002 --ill-err5 0.01 --ill-err3 0.045 --ins-sd 90
python3 sim/simulate.py --ref ext/zm9/ref.fa --out ext/zm9/ont --tech ont --depth 1.5 --seed 21
python3 sim/simulate.py --ref ext/hs21/ref.fa --out ext/hs21/hifi --tech hifi --depth 3 --seed 24
tools/bench.sh <dataset>...      # map + score short-read sets (F1, precision, recall, time, RAM)
tools/lrbench.sh <dataset>...    # same for long-read sets
tools/errcat.py <dataset> <sam> <minq> <n>   # tie / worse / better breakdown of wrong reads
```

Development-only overrides: numeric parameters can be changed through
`MAPPER_<NAME>` environment variables (e.g. `MAPPER_MAX_CAND=200`); defaults
are the values above.

## References consulted

Background only, no code copied: minimizers (Roberts et al. 2004), the
minimap2 paper's chaining cost (Li 2018), Gotoh affine-gap alignment, Farrar
and inter-sequence SIMD DP ideas, the BWA-MEM / Bowtie 2 / SNAP papers for
MAPQ and pairing concepts. Test references: UCSC hg38 chr21, Ensembl Plants
B73 chr9, UCSC droYak2 (only for local simulation; nothing from them is shipped).
