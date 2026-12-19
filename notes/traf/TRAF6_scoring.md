# TRAF6 motif scoring

Run from the tangle workspace with venv-sieve active.

```sh
python coral/notes/traf/traf6_score_motif.py PQEINF
python coral/notes/traf/traf6_score_motif.py --file motifs.txt
python sieve/scripts/traf6_extract_motif.py --fasta proteins.faa detections.tsv |
  python coral/notes/traf/traf6_score_motif.py --file -
```

Use one six- or nine-residue motif per line. Both commands write TSV to stdout.
The file reader accepts gzip or stdin (-). Use --no-references to omit the S3 panel.

Extraction selects only traf6_binding_strict and preserves query_accession,
query_start and query_end as Protein Accession, Consensus Start and Consensus End.
Coordinates are zero-based, end-exclusive. The strict scanner and interface
matcher use `P[^P]E[^P][^P][FYWDE]`, excluding P at +1 through +5 and H at +5.
Extraction trusts the stored label. Regenerate the motif detections before
extraction to apply the new rule to previously scanned proteins.
The paper's consensus P.E..[FYWHDE] includes it. To check H manually use the scorer.
Supply unique FASTA accessions with the same sequences used for detection.
Missing accessions, invalid intervals or a conflicting target_model stop extraction.

Flanks default to --upstream 3 --downstream 0. Actual lengths are clipped at
termini. The scorer uses at most the three nearest upstream residues and the
six-residue consensus. Extra flanks remain available in the extraction TSV.

## Reading the results

- Proline (+1 to +5), Charge (K/R at +3 to +5) and Bulk (QHILFYW at +3)
  are binary warnings. Unfavorable Count sums the three warnings.
- Favorable Count counts observed N at -2, E at +1, D at +4 and W at +5.
  A six-mer can score at most three. A nine-mer can score four.
- PSSM Raw and PSSM Normalized reproduce the nine-residue S4 scoring scale.
  PSSM Core uses only the variable sites +1, +3, +4 and +5, scaled from
  the minimum to maximum possible sum over the S4-supported core alphabet.
  Compare core to core only. This is a derived measure.
- Blank scores mean insufficient context, nonstandard residues or a sequence
  outside the S4 consensus. Nonstandard cores have blank flags. Nonstandard
  flanks are discarded. Score Status identifies these cases.
- Halpin/Keating rows retain the Verified or Candidate classification in S3.
  Scores describe screen preferences. They do not estimate binding probability
  or establish conservation of specificity in coral.

## Reproducing the model

[Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9597381/) and
[Tables S3 and S4](https://github.com/jacksonh1/TRAF6_screen/tree/main/supplementary_data_files).

Run `python traf6_recover_pssm.py Supplementary_Table_S4.xlsx` with numpy and
openpyxl from this directory. The additive fit uses an intercept and 119
independent contrasts. Each site's minimum is set to zero, with the shift
absorbed into the intercept. Individual absolute site offsets are arbitrary.
The script checks all S4 scores and flags and the rounded S3 scores before
writing the JSON model. Run `python -m unittest test_traf6_score_motif` for CLI tests.

## Experimental reference table

From this directory, use the authors' [binder list](https://raw.githubusercontent.com/jacksonh1/TRAF6_screen/main/supplementary_data_files/final_binder_list.txt)
and [nonbinder CSV](https://raw.githubusercontent.com/jacksonh1/TRAF6_screen/main/supplementary_data_files/nonbinder_readcounts-processed.csv).

```sh
python traf6_score_motif.py --reference-table final_binder_list.txt nonbinder_readcounts-processed.csv > traf6_reference.tsv
```

Screen names use one-based row numbers within each source file, excluding the CSV
header. Experimental Binder records the authors' screen classification (True or
False). For Table S3, Verified is True and Candidate is blank. Input rows remain
unlabeled even when their sequences match a reference. Experimental Method
distinguishes the screen from prior validation. The S3 label does not specify
a common assay. Both output tables contain the same 12 S3 rows. When combining
them, take only Source = Input from traf6_scores.tsv.

### Retention by filter

The input counts below and the saved `traf6_scores.tsv` reflect the earlier
`P.E..[FYWDE]` scan, which allowed P at +1, +3 and +4.

| Group | Total | Unfavorable Count < 2 | With normalized score, before filtering | Count < 2 and score ≥ 0.01 | Count < 2 and score ≥ 0.05 |
|---|---:|---:|---:|---:|---:|
| Screen Binder | 236 | 236 | 228 | 228 | 228 |
| Screen Nonbinder | 1200 | 989 | 250 | 226 | 196 |
| Verified | 9 | 9 | 9 | 9 | 9 |
| Candidate | 3 | 3 | 3 | 3 | 3 |
| Input | 10026 | 9184 | 9999 | 9163 | 8669 |

The last two columns count only rows with scores. The S4 matrix supports
D, E, F, H, W and Y at +5. Other screen sequences retain their experimental
labels and unfavorable flags. Missing scores are unknown. In the input table
four nonstandard cores also lack unfavorable counts.

The authors used these screening groups to derive the PSSM. These comparisons
measure training-set retention. They cannot validate a cutoff in coral.

## Biological relevance and limitations

**Use these scores to prioritize motifs for review. The available data cannot
tell us how likely a motif is to bind TRAF6 in its native protein.** A motif
can pass both filters and still fail to bind in the screening assay.

### What the screen measured

[Halpin et al. (Figure 7 and Discussion)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9597381/)
found that higher PSSM scores correlated with stronger apparent binding to human
TRAF6 for selected peptides displayed on bacterial cells. The authors also
found that the PSSM performed poorly at identifying endogenous TRAF6 motifs.
The nine verified human motifs in [Table S3](https://github.com/jacksonh1/TRAF6_screen/blob/main/supplementary_data_files/Supplementary_Information.pdf)
span normalized scores from 0.082 (CD40) to 0.591 (TICAM1). CD40 also triggers
the bulk warning at +3.

**Hypothesis.** Regulated signaling may favor reversible interactions over
maximal affinity, as the authors discuss. A score above 0.6 exceeds the range
of this small verified panel. It does not establish persistent binding or
biological disadvantage. Testing the persistence hypothesis would require
dissociation rates for the relevant complexes. Figure 7 reports apparent
affinity, which alone cannot determine how long a complex stays bound.

### Why the human data cannot establish a binding cutoff

[Table S4](https://github.com/jacksonh1/TRAF6_screen/blob/main/supplementary_data_files/Supplementary_Table_S4.xlsx)
lists 10,451 human motif matches. It provides no set of experimentally confirmed
endogenous negatives. Treat matches without site-specific evidence as unlabeled.
Even in a known TRAF6 partner, another match could be functional. Table S3 lists
three verified sites in IRAK1. Conversely, a reported protein interaction does
not establish which motif mediates it. RNF103, LEPR and RIPK1 remain candidates
in Table S3.

The 1,200 screen nonbinders answer a different question about binding under
the display assay conditions. The same screen supplied the data used to build
the PSSM. Estimating an endogenous false-positive rate or calibrating binding
probabilities would require an independent, representative set of sites with
both positive and negative binding measurements in the relevant protein context.

### How much the filters remove

In the [experimental reference table](traf6_reference.tsv), an unfavorable
count of two or more occurred in 211 of 1,200 screen nonbinders and none of
236 screen binders. This makes multiple warnings worth investigating. Passing
the filters offers little reassurance. Among peptides with a normalized score,
a count below two and a score of at least 0.05 retained all 228 binders and
196 of 250 nonbinders (78.4%). The other 950 nonbinders lack scores, so this
percentage applies only to the scorable subset.

Among the 9,999 fully scored [input motifs](traf6_scores.tsv), a count below
two retained 9,163 (91.6%). Adding a minimum score of 0.01 removed no further
motifs. Raising it to 0.05 retained 8,669 (86.7%). These figures cover all
input species after the strict consensus scan. They measure how much the
candidate list shrinks, not how accurately the filters identify binders.

### Interpretation for coral

**Working hypothesis.** A conserved TRAF6 binding cleft could preserve the
peptide preferences described in [Figures 5–6](https://pmc.ncbi.nlm.nih.gov/articles/PMC9597381/).
The weakest assumption is that conserved contact residues preserve the local
geometry and chemistry closely enough for human preferences to transfer.
Compare the cleft, motif accessibility and modeled contacts across species
as separate lines of evidence. Keep the individual warnings and scores visible
without assigning binder labels or excluding motifs solely on a PSSM cutoff.
