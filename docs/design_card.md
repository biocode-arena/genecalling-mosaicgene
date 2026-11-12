# Design card: mosaicgene (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.544 | 0.700 |
| pyrodigal-meta | 0.708 | 0.900 |
| pyrodigal | 0.684 | 1.000 |
| fraggenescan | 0.375 | 0.500 |
| prodigal | 0.636 | 0.900 |
| phanotate | 0.400 | 0.500 |
| glimmer3 | 0.592 | 0.600 |
| balrog | 0.448 | 0.600 |

pyrodigal explains the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.333.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | One-pass self-training uses length-ranked seed ORFs with bounded but nonzero overlap, counts in-frame coding hexamers and all-position background hexamers, and estimates GC-bin models by Gaussian pooling and background-directed smoothing. | No family/method fits the full training choice literally: self_training_on_input fits the source, but its nearest method, long_orf_training_set, requires non-overlapping ORFs, whereas the executed rule permits overlaps up to 45 nt. There is no generic self-training or pooled-count estimation method. cluster_then_retrain requires likely-organism groups and retraining, neither of which occurs; unlisted cannot relax a method-level requirement. |
| translation_initiation | Any occurrence of AGGA, GGAG or GAGG in a fixed upstream window produces one capped, fixed initiation bonus, regardless of its exact position or the number of matches. | No family/method fits literally: upstream_motif_models fits the role, but motif_bins_with_spacer requires log-likelihood weights learned from the input, and the shine_dalgarno_bins variant further describes spacer-distance classes. This code has an untrained presence bonus and only a permissible window. It also lacks a learned motif matrix, competing learned signal classes or a regional weight matrix. |
| genetic_code_and_errors | One input-wide stop rule is inferred by comparing greedy sums of ORF lengths under three stop sets and applying relative-coverage and GC-dependent internal-codon-crossing tests. | No family/method fits literally: translation_table_choice fits the stop-codon role, but score_selected_table requires running models for several tables and choosing the best model score. Here coverage and crossing heuristics choose a stop set before coding-model training, with a default fallback and ordered tests rather than a model-score maximum. The rule is inferred rather than declared, and it is shared across the input rather than detected block by block. |

Slots in which the mapping found no component: genetic_code_and_errors, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 132 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
