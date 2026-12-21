# Coral immune signaling · pathway reconstruction

[Run summary](review.md) · [All cluster assessments](pathway_review.tsv) · [Evidence audit](evidence.tsv) · [Tree assessment](phylogeny.md) · [Published annotations](../../sequence_cluster_annotation.tsv)

**The clearest unresolved step is recruitment upstream of TRAF6.** The current species and motif filters return the same candidates for MyD88 and TNFR. Keep a shared review list until independent evidence separates the two inputs. The strongest new finding for review is conserved sequence around the motif in XP_058960502.1. Its upstream partner remains unresolved.

Names below identify selected protein accessions unless explicitly called cluster IDs. Proposed routes organize questions. No edge is established by co-occurrence. Human comparators, other anthozoans and coral proteins have different evidentiary weight. The [pathway table](pathway_review.tsv) contains the review estimates for individual hypotheses.

## Components, gaps and discriminating evidence

| Question | Current evidence | Unresolved link and next computational check |
|---|---|---|
| Which input recruits MyD88? | XP_068751234.1 has LRR and TIR regions. XP_073236312.1 has DD–TIR and 28/28 passing K04729 assignments. CAB4036736.1 is a singleton with independent DD profile and KO support for an adaptor role. | Ligand specificity and endogenous receptor–adaptor pairing remain open. Compare receptor topology and species-matched TIR orthologs. The [Orbicella study](https://pubmed.ncbi.nlm.nih.gov/29080785/) tested the coral TIR with **human** MyD88. |
| What connects MyD88 to TRAF6? | Human [MyD88–IRAK4–IRAK2 structure](https://www.rcsb.org/structure/3MOP) supplies a comparator. The local human IRAK4 NP_001107654.1 has kinase hits but no resolved DD. | A missing Pfam hit cannot exclude a protein. Review family assignment independently of short motifs, and allow separate recruitment and docking proteins. |
| What connects TNFR to signaling? | 45 receptor assignments in the TNFR review group. Of 31 nonhuman representatives with TRADD-like_N, 13 also have a DD and 14 carry DED. These sets can overlap. XP_073254454.1 has TRADD-like_N–DD across a two-member cluster. | No strict screened motif in either of those two DD proteins. XP_073228553.1 adds HEPN_DZIP3 and two motif carriers among five DD proteins, restricted to one species. Check domain order and positional conservation before proposing a shared route. See [TRADD-N diversity](https://elifesciences.org/articles/70394). |
| Is there a common inflammatory and apoptotic platform? | Three DED–DD–kinase clusters and a separate kinase–DD example are detailed below. | No supported RIPK platform or temporal switch emerged. Distinguish DD homology from kinase family and activation state. Compare the same domain copy across full-length models. |
| How is ubiquitin signaling regulated? | XP_032221863.1 retains the human-curated TRAF6 name. Its cluster XP_068674252.1 has 82 K03175 calls among 132 members. KAK2553203.1 has DD–OTU–DD in the representative. | Treat substrate identity, chain preference, catalytic competence and direction as separate gaps. Eight of 18 comparable KAK2553203.1 members differ in architecture. The motif result below does not establish negative feedback. |
| Can ubiquitin signaling feed both outputs? | TAB1-like KAJ7340171.1, TAB2/3-like XP_031553120.1 and TAK1-like XP_020912174.1 and XP_046850787.1 are family-level anchors. The latter two clusters pass K04427 in 25/25 and 7/7 members. | Compare TAB-binding regions, member coverage and species overlap before proposing a specific complex. A common TRAF6 dependency remains unresolved. |
| What supports NF-κB signaling? | IKK-like XP_032238098.2 and XP_067053022.1, IκB-family XP_073256375.1 and XP_020903771.1, precursor XP_027038010.1 and Rel protein XP_028414852.1. Coral IKK-dependent precursor processing has [experimental precedent](https://pubmed.ncbi.nlm.nih.gov/29080785/). | Compare precursor processing regions separately from IκB turnover. Do not transfer a direct connection to every paralog. BCL10-like XP_031561870.1 and XP_046859254.1 with MALT1-like XP_058970169.1 provide an alternative [comparative model](https://pubmed.ncbi.nlm.nih.gov/29881386/). |
| What supports p38/JNK signaling? | MKK7-like XP_028394827.1 and JNK-like XP_067047194.1 are candidates for adjacent roles. XP_028410836.1 is a p38-like region with incomplete coverage. | No direct kinase pair inferred. Resolve paralogy and missing segments. XP_028400162.1 is a mixed cluster despite 28 K04441 members. |
| What could initiate apoptosis? | XP_031561863.1 has tandem DED and a caspase-like domain. Three CARD–NB-ARC–APAF1_C scaffolds gained broad adaptor assignments. | Compare protease specificity and processing regions against [characterized coral caspases](https://pubmed.ncbi.nlm.nih.gov/32788218/). Recruitment alone leaves the downstream response open. |
| What might sense an intracellular stimulus? | XP_020896362.1 and XP_046850443.1 have RNA helicase, recognition and CARD regions. XP_067040617.1 has DD–NACHT–LRR. | Separate RNA recognition from CARD recruitment. Resolve overlapping nucleotide-binding models and domain order before assigning a ligand or immune outcome. [NLR comparison](https://pubmed.ncbi.nlm.nih.gov/21183612/) |
| What distinguishes symbiont recognition from rejection? | 36 selected recognition–kinase architectures, including 20 with SRCR. Examples include XP_022801378.1 and lectin-bearing CAH3182247.1. | Check membrane orientation and general adhesion alternatives. No compatible versus incompatible strain data here distinguish uptake from retention or loss. The sequence set also misses many proteins lacking the screened domains. [Scavenger receptor survey](https://pubmed.ncbi.nlm.nih.gov/27896028/) and [symbiont expulsion study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7611106/) |

## Why the two upstream routes remain indistinguishable

[DD screen](bridge_screen.tsv) · [Method](gaps.py) · [Original motif records](../../sequence_motifs.tsv)

Among 753 clusters containing a nonhuman DD protein, 253 have a strict TRAF6-pattern carrier with a DD on the same protein outside the resolved domain spans. Available DeepTMHMM records must place the pattern inside. Missing topology leaves the protein eligible and exposure unresolved. All counts use distinct protein accessions within a cluster. These are records from a selected inventory, not proteome prevalence.

For each cluster, intersect the species of these carriers with those containing a K03175 MATH protein. This leaves 238 clusters. Requiring a K04729 DD–TIR protein or a TNFR-repeat protein with a single membrane span, external repeats and internal DD gives **identical species sets for every cluster**. Co-presence cannot decide the route. The result also includes the ankyrin-like scaffold XP_022786301.1, a useful warning against transferring an immune role from motif counts.

## Motif recurrence versus conserved sequence context

[Cross-species comparisons](flanks.tsv) · [Method](flanks.py) · [Genome pattern groups](../../traf6_conserved_death_60.tsv)

For 154 DD or DED clusters with an eligible reported site and comparable proteins in other species, score 12 residues on each side, excluding the motif itself. Use the best weaker flank per species, then total matches. A species with a comparable domain but no eligible motif counts as a miss. This tests fixed offsets and can miss indels. It favors species with more isoforms. It is a descriptive sensitivity check with no calibrated binding threshold. See [TRAF6 recognition mechanism](https://pubmed.ncbi.nlm.nih.gov/12140561/).

| Cluster | Reference word | Other species | ≥4 per flank | ≥6 | ≥8 |
|---|---|---:|---:|---:|---:|
| XP_058960502.1 | PSERIF | 12 | 9 | 9 | 9 |
| XP_027043735.1 | PTELLF | 7 | 7 | 5 | 3 |
| XP_058965386.2 | PTEDLF | 8 | 4 | 4 | 1 |
| XP_068760236.1 | PDEETF | 10 | 6 | 2 | 0 |
| XP_058960490.1 | PLEVSE in XP_073233646.1 | 11 | 3 | 1 | 1 |
| XP_032227307.1 | PFEIRE | 7 | 0 | 0 | 0 |
| KAK2553203.1 | PTEDLF | 9 | 1 | 1 | 1 |
| XP_022799607.1 | PVEMSY | 8 | 5 | 3 | 3 |

For the **first comparative review**, inspect XP_058960502.1 across Acropora, Pocillopora, Porites and Stylophora. The site at 383–388 has conserved flanks even with variation inside the word. Its RIP1 DD profile is only 26 bits, near the fourth percentile of reported matches. Compare conservation against neighboring sequence and unrelated conserved regions before inferring motif-specific selection. The accession XP_05860502 in [Speculation](../../Speculation) has no exact cluster match. Do not silently equate it with XP_058960502.1.

The PTE..F pattern in KAK2553203.1 occurs in 12/12 sampled genomes, yet only 1/9 other species clears the six-residue flank criterion. The tables use different units and sites. A shared degenerate word can occur in different sequence contexts. Check a full-length alignment before claiming the same ancestral site.

## DD–kinase review

The [member-level table](dd_kinase.tsv) contains 101 nonhuman proteins in 16 clusters with both regions. Fifty-five carry a strict screened motif. A profile hit is recorded without assuming a gathering cutoff.

* XP_020609384.1, XP_020899322.1 and XP_022790772.1 together contain 33 DED–DD–kinase proteins. Of these, 31 pass K02373, 29 have a STE11 profile hit and 18 carry a motif. The adaptor call describes only the recruitment module. The kinase and the downstream outcome require independent assessment.
* XP_028405064.1 has a RIP1-leading DD profile but a STE-leading kinase profile and HGD in the HRD region. CAB4006900.1 adds ZU5. Neither passes a KO threshold. The first reported motif has poor flank agreement. Do not assign RIPK, MAPK3 or MAP3K on this evidence.
* XP_044174410.1 lacks a resolved DD. Four members have kinase–I-set ×2–kinase–DD. The three motif carriers are all Nematostella vectensis. Multiple accessions do not give independent species replication.
* XP_022799607.1 has DED–kinase–C14. Its representative lacks the strict catalytic cysteine word and has noncanonical kinase sites. The absence of one word does not settle catalysis. Neither signaling direction nor time ordering is established.
