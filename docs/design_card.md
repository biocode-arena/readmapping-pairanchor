# Design card: pairanchor (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.433 | 0.406 |
| strobealign | 0.684 | 0.661 |
| minimap2 | 0.458 | 0.467 |
| snap-aligner | 0.550 | 0.456 |
| bwa-mem2 | 0.282 | 0.283 |
| lra | 0.374 | 0.267 |
| nextgenmap | 0.504 | 0.406 |
| dragmap | 0.410 | 0.367 |
| ngmlr | 0.488 | 0.406 |
| bowtie2 | 0.250 | 0.222 |

strobealign explains the largest share of this tool's components alone (0.661).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 8 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.242.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | Ordinary short-read seed hits form connected diagonal clusters ranked by union coverage of query seed intervals, with a most-supported representative diagonal. | No method fits literally: diagonal_clustering requires groups ranked by number of hits, whereas union coverage can rank them differently; colinear_chaining_dp requires a recurrence that is absent. The rescue vote-count mechanism is mapped to diagonal_clustering, but that does not extend the method definition to this coverage ranking. |
| candidate_selection | After occurrence filtering, long reads expand individual seed records in increasing-frequency order under a total hit budget while always allowing singleton matches. | No method fits the additional admission policy: a cumulative expansion budget on sorted seed records is not solely a per-key high-occurrence threshold, and prioritised_extension_order concerns alignment attempts with a stopping rule rather than anchor expansion. The budget value itself is not mapped. |
| candidate_selection | Short-read DP admission uses ranked clipped ungapped estimates, an estimate joining two extreme diagonals with one gap penalty, and additive score-margin or clipped-score upper-bound tests. | No method fits the composite screening rule: it is not a randomized-embedding Hamming prefilter, and its additive estimate margins are not the defined fractional seed-support or chain-score cutoff. The extraction does not establish that the evaluation order stops only when remaining candidates cannot improve the result. The separate fractional coverage gate and ungapped DP bypass are already mapped in their respective roles. |
| candidate_selection | After scored long-read chains exist, the top chain absorbs compatible before-and-after fragments on its contig and strand and adds their scores. | No method fits: greedy_collinear_merging assigns each seed match to the first accepting chain or starts a new one, whereas this step merges already-scored fragments into the top chain. It collects no denser seeds, does not pool independently confident read substrings and does not chain two mates as one fragment. |
| base_level_alignment | Long-read chain ends extend through capped query flanks by banded affine DP with free target ends and query-end clipping. | No method fits literally: seed_extension requires termination when score drops too far below the best, which the extraction does not describe; window_alignment requires no anchor constraint, whereas these extensions attach to chain ends. The length cap is not itself a component. |
| base_level_alignment | When internal long-read gap DP fails or exceeds its work bound, alignment bridges the gap by pairing the shorter length base-for-base and assigning the remaining length as an insertion or deletion. | No method fits this coarse gap-construction fallback: it is neither successful banded global gap alignment nor Hamming-based ungapped acceptance, and it does not compute bounded edit distance. It changes the base-level alignment, so it is more than output formatting or the work-limit parameter. |
| alignment_selection | Short-read placements are sorted by score and deterministic strand/coordinate tie breakers, then same-strand and same-contig placements overlapping more than half the shorter reference span are discarded. | No method fits: overlap_based_primary_marking compares read spans and marks competitors secondary, while this rule compares reference spans and discards them; ties are deterministic rather than pseudo-random. |
| alignment_selection | Single-end short reads retain the first surviving placement, while long reads retain the initial chain-derived alignment unless an attempted rival achieves a strictly higher base-alignment score, leaving ties with the earlier winner. | No method fits deterministic best-only selection: it neither randomizes ties, reports all accepted hits nor marks overlapping read-span alternatives secondary. Long-read overlap tests choose rivals to evaluate rather than create secondary alignments. The paired decision is already mapped as additive_pair_score. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 215 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
