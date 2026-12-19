"""Find maximal conserved TRAF6 motif groups within protein sequence clusters.

Run with --fraction 0.8 --death-domains-only for 80% genome support in
clusters carrying exactly one of DD, CARD, DED. Output is TSV on stdout.
Hamming distance is measured from a possibly unobserved reference. B and X
are compared literally. Sites need not occupy aligned protein positions.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

VARIABLE = (1, 3, 4, 5)
DOMAINS = {"DD", "CARD", "DED"}
STRICT = re.compile("P[^P]E[^P][^P][FYWDE]")
HEADER = ("Cluster Repr", "Domain Types", "Reference", "Invariant Pattern",
          "Conserved Positions", "Motifs", "Cluster Genomes", "Matching Genomes",
          "Genome Fraction", "Matching Proteins", "Genome Accessions", "Protein Accessions")


def maximal_groups(motifs):
    """Map each inclusion-maximal motif set to one deterministic reference."""
    motifs = set(motifs)
    residues = {i: {m[i] for m in motifs} for i in VARIABLE}
    support = defaultdict(set)
    for m in motifs:
        support[m].add(m)
        # An unobserved residue in a reference column would spend every
        # member's mismatch there. Replacing it with an observed one suffices.
        for i in VARIABLE:
            for aa in residues[i] - {m[i]}:
                support[m[:i] + aa + m[i+1:]].add(m)

    candidates = {}
    for ref, members in support.items():
        if len(members) == 1 and ref not in members:
            continue
        # A shared non-reference residue would force all other positions
        # to match the reference, hence only one distinct motif.
        for i in VARIABLE:
            group = frozenset(m for m in members if m[i] == ref[i])
            if group:
                old = candidates.get(group)
                if old is None or (ref not in group, ref) < (old not in group, old):
                    candidates[group] = ref
            if len(group) == len(members):
                break

    # Larger groups are processed first. Only supersets containing the
    # least frequent member need to be checked.
    maximal = {}
    containing = defaultdict(list)
    for group in sorted(candidates, key=len, reverse=True):
        possible = min((containing[m] for m in group), key=len)
        if any(group < other for other in possible):
            continue
        maximal[group] = candidates[group]
        for m in group:
            containing[m].append(group)
    return maximal


def pairs(directory, name, key, value, strict=False):
    with (directory / (name + ".tsv")).open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        required = {key, value} | ({"target_accession"} if strict else set())
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{name}: missing columns {sorted(missing)}")
        for row in reader:
            if strict and row["target_accession"] != "traf6_binding_strict":
                continue
            if not row[key] or not row[value]:
                raise ValueError(f"{name}:{reader.line_num}: missing accession or value")
            if strict and not STRICT.fullmatch(row[value]):
                raise ValueError(f"{name}:{reader.line_num}: invalid strict motif {row[value]}")
            yield row[key], row[value]


def report(directory, fraction, death_domains_only, min_genomes=1):
    if min_genomes < 1:
        raise ValueError("--min-genomes must be at least 1")
    genomes = defaultdict(set)
    clusters = defaultdict(set)
    domains = defaultdict(set)
    hits = defaultdict(set)
    for p, g in pairs(directory, "sequences", "sequence_accession", "sequence_database"):
        genomes[p].add(g)
    for cluster, p in pairs(directory, "sequence_cluster", "Cluster Repr", "Cluster Member"):
        clusters[cluster].add(p)
    for p, d in pairs(directory, "domain_cluster", "Protein Accession", "Domain Type"):
        if d in DOMAINS:
            domains[p].add(d)
    for p, m in pairs(directory, "sequence_motifs", "query_accession", "target_model", True):
        hits[p].add(m)

    for cluster, proteins in sorted(clusters.items()):
        types = {d for p in proteins for d in domains.get(p, ())}
        if death_domains_only and len(types) != 1:
            continue
        missing = {p for p in proteins if p not in genomes}
        if missing:
            print(f"{cluster}: skipping {len(missing)} proteins without genome mappings",
                  file=sys.stderr)
        mapped = proteins - missing
        total = len({g for p in mapped for g in genomes[p]})
        if total < min_genomes:
            continue
        by_motif = defaultdict(set)
        for p in mapped:
            for m in hits.get(p, ()):
                by_motif[m].add(p)
        if not by_motif:
            continue
        groups = maximal_groups(by_motif)
        for group, ref in sorted(groups.items(), key=lambda item: sorted(item[0])):
            matching = {p for m in group for p in by_motif[m]}
            supporting = {g for p in matching for g in genomes[p]}
            coverage = Fraction(len(supporting), total)
            if coverage < fraction:
                continue
            pattern = "".join(col[0] if len(set(col)) == 1 else "." for col in zip(*group))
            yield (cluster, ",".join(sorted(types)), ref, pattern, 6 - pattern.count("."),
                   ",".join(sorted(group)), total, len(supporting), float(coverage),
                   len(matching), ",".join(sorted(supporting)), ",".join(sorted(matching)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--fraction", required=True, help="Inclusive fraction from 0 to 1")
    parser.add_argument("--death-domains-only", action="store_true")
    parser.add_argument("--min-genomes", type=int, default=1,
                        help="Minimum distinct genomes in the cluster (default 1)")
    args = parser.parse_args()
    try:
        threshold = Fraction(args.fraction)
    except (ValueError, ZeroDivisionError):
        parser.error("invalid fraction")
    if not 0 <= threshold <= 1:
        parser.error("fraction must be between 0 and 1")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    try:
        if args.min_genomes < 1:
            parser.error("--min-genomes must be at least 1")
        writer.writerow(HEADER)
        writer.writerows(report(args.data_dir, threshold, args.death_domains_only,
                                args.min_genomes))
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
