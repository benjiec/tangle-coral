"""Score TRAF6 motifs with the Halpin/Keating model (PMC9597381, Tables 2, S3, S4)."""
import argparse
import csv
import json
from pathlib import Path
import sys

# S3 labels and normalized scores, retained for independent validation.
PANEL = (
    ('Verified', 'IRAK2', 'SNTPEETDD', .555),
    ('Verified', 'CD40', 'KQEPQEINF', .082),
    ('Verified', 'IRAK1', 'PPSPQENSY', .094),
    ('Verified', 'IRAK1', 'PNQPVESDE', .469),
    ('Verified', 'IRAK1', 'RQGPEESDE', .391),
    ('Verified', 'MAVS', 'CHGPEENEY', .279),
    ('Verified', 'TICAM1', 'CQEPEEMSW', .591),
    ('Verified', 'TIFA', 'SSSPTEMDE', .198),
    ('Verified', 'IRAK3', 'PSIPVEDDE', .208),
    ('Candidate', 'RNF103', 'QNFPVESDW', .850),
    ('Candidate', 'RIPK1', 'GMGPVEESW', .455),
    ('Candidate', 'LEPR', 'GNFPEENND', .487),
)
KEYS = ('Protein Accession', 'Consensus Start', 'Consensus End')
HEADER = ('Source', 'Name', 'Reference Status', *KEYS, 'Motif', 'Consensus',
          'Consensus Match', 'Proline', 'Charge', 'Bulk', 'Unfavorable Count',
          'Favorable Count', 'PSSM Core', 'PSSM Raw', 'PSSM Normalized',
          'Experimental Binder', 'Experimental Method', 'Score Status')
AMINO_ACIDS = frozenset('ACDEFGHIKLMNPQRSTVWY')
EXPERIMENTS = {
    'Screen Binder': (True, 'Cell-surface display'),
    'Screen Nonbinder': (False, 'Cell-surface display'),
    'Verified': (True, 'Prior validation (Table S3)'),
    'Candidate': ('', ''),
    '': ('', ''),
}


def screen_rows(binders, nonbinders):
    """Read the authors' final binder list and processed nonbinder CSV in file order."""
    reader = csv.DictReader(nonbinders)
    if 'AA_seq' not in (reader.fieldnames or ()):
        raise ValueError('missing AA_seq in nonbinder CSV')
    groups = (
        ('Screen Binder', 236, [line.strip() for line in binders if line.strip()]),
        ('Screen Nonbinder', 1200, [row['AA_seq'] for row in reader]),
    )
    seen = set()
    rows = []
    for status, expected, sequences in groups:
        if len(sequences) != expected:
            raise ValueError(f'{status}: expected {expected} sequences, got {len(sequences)}')
    for status, _, sequences in groups:
        for i, seq in enumerate(sequences, 1):
            if not seq or len(seq) != 9 or seq[3:6:2] != 'PE' or set(seq) - AMINO_ACIDS:
                raise ValueError(f'{status} row {i}: invalid xxxPxExxx sequence {seq!r}')
            if seq in seen:
                raise ValueError(f'duplicate screen sequence {seq}')
            seen.add(seq)
            rows.append((status, f'{status} {i}', seq))
    return rows


def features(seq):
    core = seq[-6:]
    favorable = (core[1] == 'E') + (core[4] == 'D') + (core[5] == 'W')
    if len(seq) >= 8:
        favorable += seq[-8] == 'N'
    return ('P' in core[1:], bool(set(core[3:]) & set('KR')),
            core[3] in 'QHILFYW', favorable)


def scores(seq, model):
    """Core is min-max scaled over S4-supported six-mers, independently of S4 normalization."""
    core = seq[-6:]
    if core[0] != 'P' or core[2] != 'E' or core[5] not in 'FYWHDE':
        return None, None, None
    columns = model['weights']
    value = sum(col[core[i - 3]] for i, col in zip(model['sites'], columns) if i >= 3)
    scaled = value / sum(max(col.values()) for col in columns[3:])
    if len(seq) < 9:
        return scaled, None, None
    raw = model['baseline'] + value + sum(col[seq[i]] for i, col in enumerate(columns[:3]))
    return scaled, raw, raw * model['slope'] + model['offset']


def inputs(stream):
    reader = csv.reader(stream, delimiter='\t')
    header = None
    for row in reader:
        if not row or (len(row) == 1 and not row[0].strip()):
            continue
        if header is None:
            if 'Motif' in row:
                if not set(KEYS).issubset(row):
                    raise ValueError('missing extraction join columns')
                header = row
                continue
            header = []
        if len(row) != (len(header) or 1):
            raise ValueError(f'line {reader.line_num} has an unexpected column count')
        if not header:
            yield str(reader.line_num), ('', '', ''), row[0], False
            continue
        record = dict(zip(header, row))
        motif = record['Motif']
        # The extractor reports actual flank lengths after clipping at termini.
        up = int(record.get('Upstream', len(motif) - 6))
        down = int(record.get('Downstream', 0))
        if min(up, down) < 0 or len(motif) != up + 6 + down:
            raise ValueError(f'invalid flank lengths on line {reader.line_num}')
        yield '', tuple(record[k] for k in KEYS), motif[max(0, up-3):up+6], True


def main(argv=None):
    from tangle import open_file_to_read

    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('motif', nargs='?', help='six or nine residues, or - for stdin')
    group.add_argument('--file', help='one motif per line or extraction TSV, - for stdin')
    group.add_argument('--reference-table', nargs=2, metavar=('BINDERS_TXT', 'NONBINDERS_CSV'),
                       help='score the two published screening lists and append Table S3')
    parser.add_argument('--no-references', action='store_true')
    args = parser.parse_args(argv)
    if args.reference_table and (args.no_references or args.reference_table == ['-', '-']):
        parser.error('--reference-table requires the panel and at most one stdin input')
    if args.reference_table:
        try:
            with open_file_to_read(args.reference_table[0]) as positive, \
                    open_file_to_read(args.reference_table[1]) as negative:
                screen = screen_rows(positive, negative)
        except (ValueError, OSError, csv.Error) as exc:
            parser.error(str(exc))
    model = json.loads(Path(__file__).with_name('traf6_pssm.json').read_text())
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(HEADER)

    def emit(name, keys, motif, extracted=False, status=''):
        seq = motif.strip().upper()
        if len(seq) not in ((6, 7, 8, 9) if extracted else (6, 9)) or not seq.isascii() or not seq.isalpha():
            raise ValueError(f'{name or keys}: expected 6 or 9 standard amino acids, got {motif!r}')
        prefix = ('Halpin/Keating' if status else 'Input', name, status, *keys, seq, seq[-6:])
        experiment = EXPERIMENTS[status]
        if set(seq[-6:]) - AMINO_ACIDS:
            writer.writerow((*prefix, *([''] * 9), *experiment, 'Nonstandard core'))
            return
        ambiguous = bool(set(seq[:-6]) - AMINO_ACIDS)
        observed = seq[-6:] if ambiguous else seq
        p, c, b, f = features(observed)
        values = scores(observed, model)
        if values[0] is None:
            reason = 'Outside consensus'
        elif ambiguous:
            reason = 'Nonstandard flank'
        elif len(seq) < 9:
            reason = 'Incomplete flank'
        else:
            reason = 'Complete'
        writer.writerow((*prefix, int(values[0] is not None), int(p), int(c), int(b),
                         p+c+b, f, *('' if v is None else f'{v:.9f}' for v in values),
                         *experiment, reason))

    try:
        if args.reference_table:
            for status, name, motif in screen:
                emit(name, ('', '', ''), motif, status=status)
        elif args.file is not None or args.motif == '-':
            with open_file_to_read(args.file or '-') as stream:
                for item in inputs(stream):
                    emit(*item)
        else:
            emit('1', ('', '', ''), args.motif)
        if not args.no_references:
            for status, name, motif, _ in PANEL:
                emit(name, ('', '', ''), motif, status=status)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
