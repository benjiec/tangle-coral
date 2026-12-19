"""Rebuild traf6_pssm.json from Halpin/Keating Supplementary_Table_S4.xlsx.

Source: https://github.com/jacksonh1/TRAF6_screen/tree/main/supplementary_data_files
Only rebuilding requires numpy and openpyxl. No source spreadsheet needed at runtime.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import openpyxl

from traf6_score_motif import features, PANEL, scores


def recover(rows):
    # Reserve every other unique peptide and all S3 peptides for validation.
    panel = {seq for _, _, seq, _ in PANEL}
    sequences = [r[3] for r in rows]
    train = set(sorted(set(sequences) - panel)[::2])
    mask = np.array([seq in train for seq in sequences])
    raw = np.array([r[6] for r in rows])
    normalized = np.array([r[7] for r in rows])
    # Fixed anchors P0/E2 contribute to the intercept. Use one reference
    # amino acid per variable site so that the design has full column rank.
    sites = (0, 1, 2, 4, 6, 7, 8)
    alphabet = {i: sorted({s[i] for s in sequences}) for i in sites}
    terms = [(i, aa) for i in sites for aa in alphabet[i][1:]]
    design = np.array([[1] + [s[i] == aa for i, aa in terms] for s in sequences], float)
    coef, _, rank, _ = np.linalg.lstsq(design[mask], raw[mask], rcond=None)
    if rank != len(terms) + 1 or rank != 120:
        raise ValueError(f'Unexpected matrix rank {rank}')
    slope, offset = np.polyfit(raw[mask], normalized[mask], 1)
    # Shift each column to a minimum of zero. This preserves full scores
    # and allows the four variable core sites to be scaled independently.
    weights = [{alphabet[i][0]: 0.0} for i in sites]
    for (i, aa), value in zip(terms, coef[1:]):
        weights[sites.index(i)][aa] = float(value)
    baseline = float(coef[0])
    for column in weights:
        low = min(column.values())
        baseline += low
        for aa in column:
            column[aa] = round(column[aa] - low, 9)
    model = dict(sites=sites, weights=weights, baseline=round(baseline, 9),
                 slope=float(slope), offset=float(offset))
    predicted = []
    for row in rows:
        seq = row[3]
        proline, charge, bulk, favorable = features(seq)
        if (bulk, charge, proline, favorable) != row[13:17]:
            raise ValueError(f'Feature mismatch for {seq}')
        predicted.append(scores(seq, model)[1:])
    error = np.abs(np.array(predicted) - np.column_stack((raw, normalized)))
    print('Training rows', mask.sum(), 'held out', (~mask).sum(),
          'max held-out errors', error[~mask].max(axis=0))
    if np.any(error > [1e-8, 1e-10]):
        raise ValueError('Failed to reproduce S4 scores')
    for _, name, seq, expected in PANEL:
        if round(scores(seq, model)[2], 3) != expected:
            raise ValueError(f'S3 mismatch for {name} {seq}')
    return model


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('xlsx')
    args = parser.parse_args()
    book = openpyxl.load_workbook(args.xlsx, read_only=True, data_only=True)
    rows = list(book['master_table'].iter_rows(min_row=31, values_only=True))
    model = recover(rows)
    Path(__file__).with_name('traf6_pssm.json').write_text(json.dumps(model, indent=2) + '\n')
