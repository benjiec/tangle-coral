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
