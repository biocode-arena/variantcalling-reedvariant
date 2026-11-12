# Design card: reedvariant (variantcalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| bcftools | 0.523 | 0.667 |
| clair3 | 0.364 | 0.500 |
| deepvariant | 0.400 | 0.500 |
| gatk | 0.463 | 0.667 |
| freebayes | 0.500 | 0.500 |

bcftools and gatk explain the largest share of this tool's components alone (0.667).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.167.

The reference tools score 0.083 to 0.333 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: bcftools 0.083, clair3 0.286, deepvariant 0.083, gatk 0.292, freebayes 0.333. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_likelihood | Indel genotypes use a symmetric binary event-error likelihood with platform-specific fixed error, mapping-weighted normalized CIGAR-event support and reference support from uninterrupted alignment blocks spanning the anchor flanks. | No family/method fits: the only indel-error method requires error probabilities that depend on repeat context, whereas these errors depend on platform alone; the Phred base-error method and pair-HMM method also do not describe this binary event model. |
| variant_filtering | After posterior-quality filtering, position-sorted SNVs and indels compete greedily with the last retained call when their positions overlap its REF span, retaining the later candidate only if its QUAL is strictly greater. | No family/method fits: relative quality competition between overlapping calls is neither a fixed annotation threshold, a model-confidence cut-off, a bias test nor learned rescoring. It removes calls rather than merging their alleles into a composite or multi-allelic record. |

Slots in which the mapping found no component: local_haplotype_construction, phasing.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 125 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 baadd703ec48.
- Reference library: variantcalling_sota_v1 (bcftools, clair3, deepvariant, gatk, freebayes).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
