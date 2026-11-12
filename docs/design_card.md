# Design card: minimgraph (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.479 | 0.486 |
| metaflye | 0.319 | 0.361 |
| metaspades | 0.543 | 0.458 |
| myloasm | 0.346 | 0.417 |
| megahit | 0.636 | 0.500 |

megahit explains the largest share of this tool's components alone (0.500).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.200.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| graph_model | The long-read assembly graph uses oriented tuples of independently hash-threshold-selected markers, exact overlap of one fewer marker, increasing tuple sizes, and prior-unitig support subject to a direct-read-occurrence requirement. | The sparse de Bruijn family fits, but no method literally fits: minimizer_space_de_bruijn requires lists of minimizers, whereas these markers are selected independently by hash threshold, and minimizer_sampled_long_k_graph requires a base-space graph. An unlisted variant cannot replace a mismatching method. |
| read_error_handling | Long-read marker lists undergo distance-constrained deletion, substitution and insertion using an auxiliary graph of oriented pair-transition counts, without changing the raw read bases. | No listed method explicitly covers transition-count repair of sampled marker lists: there is no overlapping-read alignment or minimizer-space overlap consensus, no base-level spectrum rewrite, and no correction against paths of an assembled de Bruijn graph or confident contigs. Treating this auxiliary transition graph as assembly-guided read correction would broaden the method beyond the stated mechanism. |
| consensus_and_polishing | Long-read graph paths recover oriented raw-read intervals through progressively shorter marker-context matches, then concatenate interval consensuses; intervals without supporting slices contribute no sequence. | The path-to-sequence family fits, but its only method requires a minimizer-chain path reconstructed from the best matching reads for each chain; the extraction instead describes hash-threshold markers and context-selected interval collections. The interval voting itself is mapped once to pileup_majority_consensus; this entry records only the unmatched path-to-read-interval reconstruction choice. |

Slots in which the mapping found no component: sequence_overlap_detection, strain_and_variant_handling, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 289 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
