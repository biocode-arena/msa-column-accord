# Design card: column-accord (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.615 | 0.571 |
| famsa | 0.357 | 0.357 |
| mafft | 0.776 | 0.929 |
| clustalo | 0.390 | 0.429 |
| kalign | 0.500 | 0.500 |

mafft explains the largest share of this tool's components alone (0.929).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 7 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.292.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | On large default workloads, reduced-alphabet word overlap selects anchor-incident pairs and nearest-neighbor pairs for posterior computation; omitted pairs begin with empty posteriors and zero guide similarity. | No family/method fits pair-candidate selection in this role. kmer_fraction/reduced_alphabet describes the guide distance itself, whereas word overlap here selects which posterior similarities will be computed and is not used directly as the guide matrix. This changes examined candidates and is in scope under scope rule 4; it is not distance-vector embedding or medoid-tree construction. |
| gap_model | A default pair model sums over parallel ordinary-gap and long-gap state paths with different affine costs, and automatic model reduction can also activate a long-gap channel. | No family/method fits the marginal gap treatment literally. generalized_affine specifies the minimum of affine functions, but the code sums alternative path weights; a single affine does not describe that combined contribution. hmm_transition_gap_model instead requires transition probabilities with no separate penalty, whereas this calculation uses explicit scaled costs. Ordinary affine channels are mapped above; this entry records their additional partition-summed alternative mechanism. |
| alignment_algorithm | Large profiles automatically use a maximum-weight increasing chain of posterior-supported column pairs, with an opening charge on general predecessor transitions, free same-diagonal transitions, and deterministic filling of unmatched intervals. | No family/method fits this optimizer: it neither evaluates the full affine matrix nor fills a band or anchored region, and its nodes are posterior-supported profile columns rather than preselected ungapped local segments. The powered, consistency-adjusted scores, transition charges and deterministic interval filling also prevent a literal maximum_expected_accuracy mapping. It is methodologically different from a faster implementation of dense global_dp. |
| gap_model | The automatic sparse profile optimizer charges a general increasing-chain transition an opening cost while allowing a same-diagonal predecessor without that charge. | No family/method fits a charge on chain predecessor type rather than on actual gap-run lengths, profile positions, HMM transitions or evolutionary indel events. This is the gap-scoring role of the same sparse mechanism recorded under alignment_algorithm; the two entries document distinct slot roles, not two independent algorithms. |
| iterative_refinement | The finished alignment is split using saved non-singleton guide-tree child memberships, each side is stripped of all-gap columns, and the realigned profiles replace the previous alignment unconditionally. | No method fits literally: bipartition_realignment/tree_edge_cut matches the partition source, but its parent method requires keeping the result if the score improves. The extraction explicitly reports unconditional replacement without a previous-score acceptance check. unlisted cannot repair a mismatch with the method description, and there is no applicable stochastic acceptance rule. |
| iterative_refinement | After saved tree splits, refinement isolates successive individual sequences, realigns each against the other rows, and replaces the current alignment unconditionally when this phase is reached. | No method fits literally: single_sequence_removal describes this partition choice, but its bipartition_realignment parent also requires score-improvement acceptance, which the executed code lacks. This is a distinct partition policy within the default refinement schedule, not an optional flag. |
| iterative_refinement | When the default schedule reaches its random phase, pseudorandom bit partitions divide the rows into two nonempty groups whose realignment unconditionally replaces the current alignment. | No method fits literally: random_cut matches how groups are chosen, but bipartition_realignment requires score-improvement acceptance. stochastic_search also requires a fitness or acceptance rule and its listed variants require mechanisms absent here; a random partition alone does not establish simulated annealing or a genetic algorithm. |

Slots in which the mapping found no component: iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 325 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
