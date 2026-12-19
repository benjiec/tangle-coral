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
Coordinates are zero-based, end-exclusive. The scanner excludes H at +5.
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
