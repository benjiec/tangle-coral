import csv
import gzip
import io
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

import traf6_score_motif as tool


def run(*args, stdin=''):
    output = io.StringIO()
    with patch('sys.stdin', io.StringIO(stdin)), redirect_stdout(output):
        tool.main(list(args))
    return list(csv.DictReader(io.StringIO(output.getvalue()), delimiter='\t'))


class ScoringTest(unittest.TestCase):
    def test_panel(self):
        rows = run('pqeinf')
        self.assertEqual(len(rows), 13)
        self.assertEqual(rows[0]['PSSM Core'], rows[2]['PSSM Core'])
        self.assertEqual(rows[0]['PSSM Normalized'], '')
        self.assertEqual(rows[2]['Bulk'], '1')
        for row, (status, name, seq, expected) in zip(rows[1:], tool.PANEL):
            self.assertEqual(row['Source'], 'Halpin/Keating')
            self.assertEqual(row['Reference Status'], status)
            self.assertFalse(any(row[k] for k in tool.KEYS))
            self.assertEqual(row['Motif'], seq)
            self.assertEqual(round(float(row['PSSM Normalized']), 3), expected)

    def test_filters(self):
        for i in range(6):
            for aa in tool.AMINO_ACIDS:
                seq = 'AAAAAA'[:i] + aa + 'AAAAAA'[i+1:]
                self.assertEqual(tool.features(seq)[:3],
                                 (aa == 'P' and i > 0, aa in 'KR' and i >= 3,
                                  aa in 'QHILFYW' and i == 3))
        self.assertEqual(tool.features('ANAPEESDW')[-1], 4)
        self.assertEqual(tool.features('PPEQRW')[:3], (True, True, True))

    def test_streams(self):
        data = 'PQEINF\n\nPQEINH\nPQEINA\nPXEINF\n'
        rows = run('-', '--no-references', stdin=data)
        self.assertEqual([row['Consensus Match'] for row in rows], ['1','1','0',''])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'list.gz'
            with gzip.open(path, 'wt') as stream:
                stream.write(data)
            self.assertEqual(run('--file', str(path), '--no-references'), rows)

    def test_extracted(self):
        data = ('Protein Accession\tConsensus Start\tConsensus End\tMotif\tUpstream\tDownstream\n'
                'A\t4\t10\tAKQEPQEINFYY\t4\t2\nB\t1\t7\tEPQEINF\t1\t0\n'
                'C\t3\t9\tXQEPQEINF\t3\t0\n')
        a, b, c = run('--file', '-', '--no-references', stdin=data)
        self.assertEqual(tuple(a[k] for k in tool.KEYS), ('A','4','10'))
        self.assertAlmostEqual(float(a['PSSM Raw']), -2.302699)
        for row in (b, c):
            self.assertEqual(row['PSSM Core'], a['PSSM Core'])
            self.assertFalse(row['PSSM Raw'])

    def test_bad_motifs(self):
        for seq in ('', 'PQEIN', 'PQEINF*', 'PQEIN1', 'PQEINFAAAQ'):
            with self.subTest(seq=seq), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                run(seq)

    def test_reference_table(self):
        path = Path(tool.__file__).with_name('traf6_reference.tsv')
        with path.open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(len(rows), 1448)
        self.assertEqual(len({r['Motif'] for r in rows}), 1448)
        self.assertTrue(all(not any(r[k] for k in tool.KEYS) for r in rows))
        self.assertEqual(rows[-12:], run('-', stdin=''))
        self.assertEqual([r['Experimental Binder'] for r in rows[-12:]], ['True']*9 + ['']*3)
        for group, label, flags, covered, retained in (
            (rows[:236], 'True', [0, 2, 4, 6], 228, [228, 228]),
            (rows[236:-12], 'False', [386, 287, 396, 851], 250, [226, 196]),
        ):
            self.assertTrue(all(r['Experimental Binder'] == label for r in group))
            totals = [sum(int(r[k]) > 0 for r in group)
                      for k in ('Proline', 'Charge', 'Bulk', 'Unfavorable Count')]
            self.assertEqual(totals, flags)
            scored = [r for r in group if r['PSSM Normalized']]
            self.assertEqual(len(scored), covered)
            self.assertEqual([sum(int(r['Unfavorable Count']) < 2 and
                                  float(r['PSSM Normalized']) >= cutoff for r in scored)
                              for cutoff in (.01, .05)], retained)
        with tempfile.TemporaryDirectory() as directory:
            negative = Path(directory) / 'nonbinders.csv'
            negative.write_text('AA_seq\n' + ''.join(r['Motif']+'\n' for r in rows[236:-12]))
            positive = ''.join(r['Motif']+'\n' for r in rows[:236])
            self.assertEqual(run('--reference-table', '-', str(negative), stdin=positive), rows)

    def test_invalid_screen(self):
        positive = ['SNTPEETDD'] * 236
        negatives = 'AA_seq\n' + 'KQEPQEINF\n'*1200
        for lines, csv_text, expected in [
                (positive, 'bad\n', 'AA_seq'), ([], negatives, 'expected 236'),
                (positive, 'AA_seq\n', 'expected 1200'), (positive, negatives, 'duplicate'),
                (['AAAAXEAAX'] + positive[1:], negatives, 'invalid'),
                (['AAAAPEAAY'] + positive[1:], negatives, 'invalid'),
                (['PQEINF'] + positive[1:], negatives, 'invalid')]:
            with self.subTest(expected=expected), self.assertRaisesRegex(ValueError, expected):
                tool.screen_rows(lines, io.StringIO(csv_text))
        for args in [('-', '-'), ('-', 'file', '--no-references')]:
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                run('--reference-table', *args)

    def test_experimental_labels_unknown_for_inputs(self):
        for row in run('-', '--no-references', stdin='SNTPEETDD\nPXEINF\n'):
            self.assertEqual(row['Experimental Binder'], '')
            self.assertEqual(row['Experimental Method'], '')
