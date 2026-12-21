# What the domain trees added

**Keep the trees for copy identity and context checks. Do not use support to transfer a binding partner.** The clearest gain was in CAH3144373.1, where two TIR copies belong to separate supported branches. For predicting other domains on a protein, the tree gave no general improvement over the domain clusters.

## What changed in the annotation

The [annotation audit](tree_effect.tsv) records the exact text added after the sequence and domain cluster pass. Of 4,394 selected proteins, 913 mapped to at least one supported branch. The review added context to 39 annotations. The other 874 gained no assignment. The code deliberately gives tree evidence no independent authority to change controlled fields. Zero automatic name or role changes is a design choice, not a test of the value of phylogeny.

| Evidence | Selected proteins | Interpretation |
|---|---:|---|
| TIR copy identity | 1 | All 24 members of CAH3144373.1 have two nonoverlapping PF13676 hits. Copy 1 maps to N3feb86 and copy 2 to N30dc64 across 18 species. Compare homologous copies separately. |
| DD and TIR together | 5 | N632a22 and N44666c recur together, including the unusual ECH-bearing KAJ7371306.1. Human MyD88 NP_001166039.2 shares the TIR branch but its DD is elsewhere. |
| Mixed CARD contexts | 20 | N47af66 includes human BCL10 and proteins carrying PDZ or C14 domains. Do not transfer a BCL10 role to the whole branch. |
| DED context | 13 | Both leaves in N53811 include NHL-bearing proteins. Both in Nefe7a include TRADD-like_N contexts. The larger leaves account for most proteins. |

[Branch membership](../../domain_tree_members.tsv) · [Support](../../domain_tree_nodes.tsv) · [Protein coordinates](../../protein_pfam.tsv) · [Resolved context](evidence.tsv)

## Held-out comparison

For each eligible domain cluster and nonhuman sequence cluster, hide the entire sequence cluster. Predict the set of other Pfam families from either the original domain cluster or the smallest supported branch containing it. Score the prediction against the hidden cluster's observed context. The unit is a domain cluster × sequence cluster combination, so a protein family may contribute more than once. These descriptive counts are not independent trials.

Each training sequence cluster gets one vote for its strict majority context after resolving overlapping hits. Ties abstain. A prediction requires at least two votes and a strict majority of votes cast. Context ignores copy count and order, removes the focal domain models and requires a resolved focal hit. “Alone” means no other Pfam family was retained. No human proteins contribute. [All predictions](tree_holdout.tsv) · [Calculation](trees.py)

| Domain | Supported branches | Both predicted | Correct using cluster | Correct using tree |
|---|---:|---:|---:|---:|
| DD | 29 | 597 | 356 | 355 |
| CARD | 12 | 49 | 37 | 37 |
| DED | 6 | 10 | 5 | 5 |
| TIR | 10 | 8 | 7 | 7 |
| Total | 57 | 664 | 405 (61.0%) | 404 (60.8%) |

Across 1,257 eligible combinations, the domain method made 678 predictions and the tree made 966. Of the 302 predictions available only from the tree, 160 matched, **all for “alone.”** Among 259 paired predictions where an additional domain was observed, only three cluster predictions and zero tree predictions matched the complete partner set. Excluding “alone” from the original context votes before choosing a training majority leaves only eight paired predictions on partner-bearing targets, none correct. The exact-set criterion is stringent and the votes are sparse.

**Sensitivity to the displayed root matters.** DD node Nb01c03 covers 156 of 158 leaves. Removing cases assigned to this broad node gives 202 correct out of 339 paired predictions for each method. The comparison tests pooling under this rule, not every possible use of a tree. An expanded tree containing individual copies could resolve heterogeneity within a large cluster. The current representative trees cannot.

Use [branch summaries](branches.tsv) for denominators. Counts collapse identical sequences to the accession in sequences_all_unique.faa. The [IQ-TREE support guidance](https://iqtree.github.io/doc/Frequently-Asked-Questions) informed the joint SH-aLRT ≥80 and UFBoot ≥95 screen. The best independent validation would be held-out characterized functions in different species. Same-protein domain context cannot validate physical interaction.
