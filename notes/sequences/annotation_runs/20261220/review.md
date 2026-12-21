# Sequence cluster reannotation · 2026-12-20

[Published annotation](../../sequence_cluster_annotation.tsv) · [Previous version](pre_reannotation_20261220.tsv) · [Controlled field and name changes](changes.tsv) · [Pathway reconstruction](pathways.md) · [Phylogeny evaluation](phylogeny.md)

## Scope

Reassessed 28,021 unique proteins in 4,394 sequence clusters by computation, with targeted review of conflicts and pathway candidates. This is not an independent manual assessment of every protein. All 4,053 clusters with a nonhuman member use one. The remaining 341 use human comparators. The existing human-curated TRAF6 name remains on XP_032221863.1 in cluster XP_068674252.1.

| Field | Before | After |
|---|---:|---:|
| Codex Annotation and Codex Citation, each | 4,394 | 4,394 |
| Codex Curated Name | 758 | 759 |
| Receptor Signaling Role | 115 | 114 |
| Immune Pathway to Respond To | 72 | 72 |
| NFkB / p38-JNK / apoptosis Yes | 19 / 8 / 8 | 19 / 8 / 8 |

The [evidence audit](evidence.tsv) records selected members, resolved domain order, KO counts, alignments, motifs and categorical assignments. Thirty names were added, 29 withheld and one broadened. Five receptor assignments lost sufficient family support in this comparison. Check their topology independently before restoring a receptor role. Four gained Adaptor/Bridge. CAB4036736.1 combines DD–TIR, K04729 and a MyD88-leading DD profile but remains a singleton with uncertain receptor specificity. CAB4025088.1, CAH3179400.1 and XP_032220711.1 combine CARD, NB-ARC, APAF1_C and K02084 evidence. None received an apoptosis call on that basis.

## Interpretation

[Pathway review](pathway_review.tsv) assigns a primary review topic for navigation. A topic is a question to investigate. It does not establish participation or preclude additional routes. Of 4,053 nonhuman representatives, 775 received a specific topic and 3,278 remain unplaced. Some unplaced proteins have supported biochemical roles. An absent pathway row means insufficient support. No negative calls were inferred from missing observations.

The 80% threshold in [Annotation_Instructions](../../Annotation_Instructions) is a judgment standard. The 35–70% estimates for proposed roles are heuristic review bands, shared by evidence patterns. They express uncertainty about a hypothesis, not measured probabilities, binding scores or independent per-protein calibrations. Lower bands mainly reflect a motif or domain clue, higher bands require more coherent architecture or family evidence. A candidate percentage does not qualify a separate supported field. Most proteins without a defensible specific hypothesis are simply unresolved.

## Methods and limitations

* The [local evidence code](reannotate.py) adapts the previous run. It uses only records under sequences/ and reconstructs domain segments from resolved local Pfam spans. Exact protein duplicates map to the unique FASTA accession. Alias mapping can lose species-specific detail. Four length discrepancies are excluded from Pfam and KO evidence. Subdomain profile scores have no coral-specific gathering threshold.
* Human comparisons use local alignments after a same-domain-cluster tripeptide shortlist and add kinase comparators with the same passing KO. These are comparator searches. KO and comparator selection can depend on the same evidence. Changes reflect revised clusters, domain boundaries and selection rules. Human names are reference labels, including predicted isoforms. Specific paralog identities remain vulnerable to incomplete models.
* Earlier external interface models are excluded by the current file boundary. The baseline preserves their text. Historical literature citations describe a family or comparator unless accession-specific evidence is stated. New mechanistic interpretation is qualified in the [pathway report](pathways.md). Literature references were selectively checked, not systematically revalidated for every inherited line.
* [Input hashes](inputs.tsv) cover the local tables, sequences, notes and prior snapshot. Use the dated copy of the prior annotation as the baseline. Run from this directory in the existing coral Python environment with Biopython. The pipeline stages its output here. It leaves the live file unchanged on reruns.

```sh
python -B -Werror run.py
python -B -Werror -m unittest test_run
```

## Publication checks

Twenty-two tests passed. The complete table contains 9,777 data rows. Relative to the snapshot, 4,292 narrative fields and 1,600 citation fields changed. Narrative revisions include wording and revised evidence provenance. They do not count as 4,292 new functional discoveries. [Staged result](reannotated.tsv) · [Tests](test_run.py)
