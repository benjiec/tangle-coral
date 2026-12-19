import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from extend_pk import extend, fasta, read_hits


class ExtensionTests(unittest.TestCase):
    protein = "ACDEFGHIKLMNPQRSTVWY" * 30
    key = "P_PF00069_1_4_domain_1"

    def test_boundaries(self):
        for start, end, first, last, left, right in [
            (51, 310, 1, 260, 26, 335),
            (51, 310, 1, 262, 26, 333),
            (51, 270, 11, 240, 16, 315),
            (2, 40, 96, 134, 1, 191),
            (400, 580, 1, 181, 375, 600),
            (1, 600, 1, 260, 1, 600),
        ]:
            with self.subTest(start=start, last=last):
                old = {self.key: self.protein[start-1:end]}
                hits = {"P": {(start, end): (first, last)}}
                result = extend({"P": self.protein}, old, hits)
                self.assertEqual(result[self.key], ("P", self.protein[left-1:right]))

    def test_order_and_membership(self):
        second = self.key[:-1] + "2"
        hits = {"P": {(301, 560): (1, 260), (1, 260): (1, 260)}}
        result = extend({"P": self.protein}, {second: self.protein[300:560]}, hits)
        self.assertEqual(result, {second: ("P", self.protein[275:585])})

    def test_bad_hits(self):
        for regions in [{}, {(0, 2): (1, 2)}, {(1, 2): (1, 2)}, {(1, 601): (1, 260)}]:
            with self.assertRaises(ValueError):
                extend({"P": self.protein}, {self.key: "XX"}, {"P": regions})

    def test_duplicates(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "input"
            path.write_text(">P\nAC\nD\n>P\nACD\n")
            self.assertEqual(fasta(path), {"P": "ACD"})
            with path.open("a") as out:
                out.write(">P\nAAA\n")
            with self.assertRaises(ValueError):
                fasta(path)
            header = "query_accession\ttarget_accession\tquery_start\tquery_end\ttarget_start\ttarget_end\n"
            row = "P\tPF00069.32\t1\t3\t1\t3\n"
            path.write_text(header + row * 2)
            self.assertEqual(read_hits(path, {"P"}), {"P": {(1, 3): (1, 3)}})
            path.write_text(header + row + row[:-2] + "4\n")
            with self.assertRaises(ValueError):
                read_hits(path, {"P"})
