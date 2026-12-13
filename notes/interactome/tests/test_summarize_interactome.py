import csv
from io import StringIO
from itertools import product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).with_name("summarize_interactome.py")
INTERACTION_HEADER = (
    "fold_id", "sequence_id", "patch_id", "sequence_index", "chain", "sequence name",
    "confidence", "chemical feasibility", "interface", "interface_family",
)
SEQUENCE_HEADER = ("Sequence Name", "Protein Accession", "Domain Type", "Domain Accession", "Feature")
OUTPUT_HEADER = (
    "fold_id", "sequence_id", "patch_id", "sequence_index", "chain", "sequence_name",
    "confidence", "chemical feasibility", "interface", "protein accession", "feature",
    "domain type", "composite_rank", "interface_family",
)
RANK_RULES = {
    "Likely": {
        ("High", "true", "Canonical"),
        ("High", "true", "Variant"),
    },
    "Maybe": {
        ("High", "false", "Canonical"),
        ("High", "false", "Variant"),
        ("Medium", "true", "Canonical"),
    },
    "Stretch": {
        ("High", "false", None),
        ("High", "false", "Atypical"),
        ("High", "true", None),
        ("High", "true", "Atypical"),
        ("Low", "true", None),
        ("Low", "true", "Atypical"),
        ("Low", "true", "Canonical"),
        ("Low", "true", "Variant"),
        ("Medium", "false", "Canonical"),
        ("Medium", "false", "Variant"),
        ("Medium", "true", None),
        ("Medium", "true", "Atypical"),
        ("Medium", "true", "Variant"),
    },
}


def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    return path


def run_summary(interactions, sequences):
    result = subprocess.run(
        [sys.executable, SCRIPT, "--interactome-tsv", *interactions, "--sequence-tsv", *sequences],
        capture_output=True, text=True,
    )
    if result.returncode:
        raise AssertionError(result.stderr)
    return csv.DictReader(StringIO(result.stdout), delimiter="\t")


class SummarizeInteractomeTest(unittest.TestCase):
    def test_all_rank_combinations(self):
        combinations = list(product(
            ("High", "Medium", "Low", "Reject", None),
            ("true", "false", "NULL", None),
            ("Canonical", "Variant", "Atypical", "Unknown", None),
        ))
        expected = {combination: rank for rank, rules in RANK_RULES.items() for combination in rules}
        with TemporaryDirectory() as directory:
            root = Path(directory)
            interactions = write_tsv(
                root / "interactome.tsv", INTERACTION_HEADER,
                [(str(i), "seq", "patch", "1", "A", "name", *values, "family")
                 for i, values in enumerate(combinations)],
            )
            sequences = write_tsv(root / "sequence.tsv", SEQUENCE_HEADER, [("name", "acc", "type", "id", "feature")])
            result = {int(row["fold_id"]): row["composite_rank"] for row in run_summary([interactions], [sequences])}

        self.assertEqual(len(result), len(combinations))
        for i, values in enumerate(combinations):
            with self.subTest(values=values):
                self.assertEqual(result[i], expected.get(values, "Other"))

    def test_union_by_name_and_left_join(self):
        repeated = ("001", "02", "003", "04", "A", "many", "High", "True", "Variant")
        single = ("single", "seq", "patch", "1", "A", "once", "Low", "true", "Canonical")
        unmatched = ("missing", "seq", "patch", "1", "A", "unmatched", "High", "false", "Canonical")
        with TemporaryDirectory() as directory:
            root = Path(directory)
            first = write_tsv(root / "first.tsv", INTERACTION_HEADER, [
                (*repeated, "first family"), (*single, "single family"),
            ])
            second = write_tsv(
                root / "second.tsv", (*reversed(INTERACTION_HEADER), "ignored"),
                [(*reversed(row), "ignored") for row in ((*repeated, "second family"), (*unmatched, ""))],
            )
            sequences = write_tsv(root / "seq 1.tsv", SEQUENCE_HEADER, [
                ("many", "acc1", "type1", "id1", "contains\ta tab"),
                ("once", "acc3", "type3", "id3"),
                ("Unmatched", "acc4", "type4", "id4", "wrong case"),
            ])
            more_sequences = write_tsv(root / "seq 2.tsv", SEQUENCE_HEADER, [
                ("many", "acc2", "type2", "id2", "second"),
            ])
            reader = run_summary([first, second], [sequences, more_sequences])
            self.assertEqual(tuple(reader.fieldnames), OUTPUT_HEADER)
            rows = [tuple(row.values()) for row in reader]

        self.assertCountEqual(rows, [
            (*repeated, "acc1", "contains\ta tab", "type1", "Likely", "first family"),
            (*repeated, "acc2", "second", "type2", "Likely", "first family"),
            (*repeated, "acc1", "contains\ta tab", "type1", "Likely", "second family"),
            (*repeated, "acc2", "second", "type2", "Likely", "second family"),
            (*single, "acc3", "", "type3", "Stretch", "single family"),
            (*unmatched, "", "", "", "Maybe", ""),
        ])


if __name__ == "__main__":
    unittest.main()
