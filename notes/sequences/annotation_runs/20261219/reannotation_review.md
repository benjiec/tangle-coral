# Sequence cluster re-annotation

[Cluster audit](evidence.tsv) · [Baseline](pre_reannotation_20261219.tsv) · [Result](../../sequence_cluster_annotation.tsv) · [Rules](reannotate.py) · [Tests](test_reannotate.py)

This was a computational reassessment of 28,021 sequences in 4,394 clusters with targeted review of disagreements and specific families. It was not an independent expert review of 4,394 proteins. The 80% criterion is a judgment threshold. The rules do not yield calibrated posterior probabilities. Unverified possibilities belong in the annotation text. A blank field indicates insufficient support.

## Results

| Field | Clusters |
|---|---:|
| Codex Annotation | 4,394 |
| Codex Citation | 4,394 |
| Codex Curated Name | 758 |
| Receptor Signaling Role | 115 |
| Immune Pathway to Respond To | 72 |
| Involved in NFkB signaling | 19 |
| Involved in p38/JNK signaling | 8 |
| Involved in Apoptosis | 8 |
| Immune System Role | 8 |
| Human Curated Name | 1 |

- Of 671 earlier names, 32 were unchanged, 534 changed in wording or assignment, and 105 were withheld. Another 192 clusters gained names. The audit pairs old and new names by cluster. A wording change alone does not imply a functional disagreement.
- Of 758 names, 341 are human references, including 165 predicted XP records. The other 417 are nonhuman. There are 3,636 clusters without a confident name. All 3,723 former comment-only clusters now have evidence summaries. The comments were reassessed and consolidated rather than copied verbatim.
- Selected accessions changed for 107 clusters. All 4,053 clusters with nonhuman members use one. The manually curated TRAF6 label remains on XP_032221863.1. Two existing apoptotic labels were carried to the selected human member. The pro-inflammatory assignment in XP_068751234.1 was withheld because Toll-like architecture does not resolve response direction.
- Citations include local Pfam, KO, RefSeq and interface identifiers. 4,331 annotations include at least one of 46 PMIDs. These generally support the mechanism or comparator family. They are not evidence that each listed coral protein was experimentally characterized. No negative pathway calls were inferred from missing evidence.

## Interpretation and exceptions

- **XP_058970169.1** has a death domain followed by PF00656. All 24 members pass K07369. The [CBM evolution study](https://pubmed.ncbi.nlm.nih.gov/29881386/) supports the MALT1-like hypothesis. The death-domain profile alone favors MyD88. The substrate, catalytic competence and specific pathway remain unresolved.
- **XP_020899322.1** has a FADD-like recruitment module and a kinase. The selected protein retains aligned K299, HRD393 and DFG414. The related XP_020609384.1 has HKD at the corresponding loop. Model 99f8567e concerns member XP_048575654.1, not every member. [Human DISC comparison](https://pubmed.ncbi.nlm.nih.gov/40465623/).
- **XP_028400162.1** includes 28 K04441 calls among 99 members and several competing KOs. Check kinase phylogeny before propagating a p38 label. XP_067047194.1 instead has K04440 in 59/59 members, a TPY motif and a human JNK comparator. [Stress MAPK reference](https://pubmed.ncbi.nlm.nih.gov/7535770/).
- **XP_015764277.1 and XP_022788181.1** retain candidate β2 lysines K85 and K91. A missing β3 lysine alone would be misleading for [WNK kinases](https://pubmed.ncbi.nlm.nih.gov/15242606/).
- **XP_044174410.1** has two kinase hits flanking I-set. No death domain is supported by the current Pfam table despite the earlier [working hypothesis](../../Speculation). Verify the C-terminal gene model.
- For the TRAF6 motif screen, [peptide recognition](https://pubmed.ncbi.nlm.nih.gov/12140561/) provides a sequence hypothesis. Exact motif recurrence is not positional conservation. Check aligned flanks, topology and surface accessibility. The [local interface tables](../../../af/interactome/) contributed 53 distinct intercluster models across 36 clusters, limited to High, chemically feasible, canonical patches. Predictions remain speculative.

## Data checks and limits

1. Rebuilt unique FASTA records from the 14 source directories in [assembly order](../../notes). Exact sequence matching resolved 32,857 accession labels to 28,021 sequences. Compared the [cluster inventory](../../sequence_cluster.tsv) with FASTA and verified motif substrings after converting zero-based half-open motif coordinates to one-based inclusive positions. Six Trinity sequences lack metadata in [sequences.tsv](../../sequences.tsv). Four lengths disagree with FASTA in XP_020901899.1. These ten records were excluded from architecture comparisons. No selected member was affected.
2. Overlapping Pfam models were resolved by bit score and complementary kinase segments merged when they progressed along the same model. Overlap and model-span cutoffs in the script are heuristics. Review unusual fusions against transcript boundaries. Of 1,636 selected proteins with partial kinase model coverage, 140 have a more complete nonhuman comparison sequence identified in the same cluster. The [pseudokinase review](https://pubmed.ncbi.nlm.nih.gov/28620027/) motivates treating active-site substitutions as flags.
3. Rank-one KO calls require the recorded model threshold. Counts are member counts, including isoforms. Species counts are separate. Profile ranks refer to retained scores, which are already filtered in the source data, including [KinBase](../../../pk/notes). A human median is conditional on available hits. The [domain comparisons](evidence.tsv) use local BLOSUM62 alignment of up to six distinct human candidates per domain cluster shortlisted by shared tripeptides. Coverage is paired positions divided by the longer domain length.
4. As a consistency check, 146 of 152 nonhuman–human kinase domain pairs with ≥60% identity, ≥85% longer-domain coverage, ≥160 paired positions and passing KOs on both sides agreed on KO. This is a selected, correlated subset. It does not measure annotation accuracy. The weakest inference is transferring function from local domain evidence to a full protein or a heterogeneous cluster. For calibration, withhold characterized ortholog groups and their labels, then measure precision separately for family, role and each pathway. Singletons (2,201) cannot provide within-cluster replication.
5. The [cnidarian pathway study](https://pubmed.ncbi.nlm.nih.gov/29080785/) supports a TLR–NF-κB mechanism. Individual pathway assignments require additional evidence. The principal sources for individual decisions are in the corresponding Codex Citation rows and the [evidence audit](evidence.tsv).

## Reproduction

Run from coral/notes/sequences using the repository's venv-coral interpreter with Biopython 1.87.

```sh
../../../venv-coral/bin/python -Werror annotation_runs/20261219/reannotate.py
../../../venv-coral/bin/python -Werror -m unittest discover -s annotation_runs/20261219
cmp annotation_runs/20261219/reannotated.tsv sequence_cluster_annotation.tsv
```

The builder writes a staging TSV and regenerates evidence.tsv. The original baseline is read-only. Two final runs with different hash seeds produced identical TSV and audit hashes.

| File | SHA-256 |
|---|---|
| Baseline | 109922e9800e15eed82d85516765e94488fd8cc8a4d53f2a89d0700da9745fe4 |
| Result | 268fdaeedea5f39fe689942a42bf56a16b0f246a74f6d619754bcf8dabae7b3c |
| Audit | 1df0e28638e1d6d462e55d0497ba05ac021a6632a47f4524c097687c970d6c32 |
