"""Extend pk.faa hits to estimated PF00069 positions 1–260 plus 25 aa per side."""

from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PFAM = HERE.parents[2] / "play/assets/protein_pfam.tsv"
FLANK = 25


def fasta(path):
    records = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith(">"):
                key = line[1:].split()[0]
                parts = []
                records.setdefault(key, []).append(parts)
            elif line.strip():
                parts.append(line.strip())
    unique = {}
    for key, copies in records.items():
        sequences = {"".join(parts) for parts in copies}
        if len(sequences) != 1 or "" in sequences:
            raise ValueError(f"Conflicting or empty sequences in {path}: {key}")
        unique[key] = sequences.pop()
    return unique


def read_hits(path, proteins):
    hits = defaultdict(dict)
    with path.open() as stream:
        columns = next(stream).rstrip("\n").split("\t")
        for line in stream:
            if "\tPF00069." not in line and "\tPF00069\t" not in line:
                continue
            row = dict(zip(columns, line.split("\t")))
            protein = row["query_accession"]
            if protein not in proteins or row["target_accession"].split(".")[0] != "PF00069":
                continue
            query = int(row["query_start"]), int(row["query_end"])
            model = int(row["target_start"]), int(row["target_end"])
            if hits[protein].setdefault(query, model) != model:
                raise ValueError(f"Conflicting model coordinates for {protein} {query}")
    return hits


def extend(proteins, originals, hits):
    result = {}
    for protein, regions in hits.items():
        sequence = proteins[protein]
        for index, ((start, end), (first, last)) in enumerate(sorted(regions.items()), 1):
            old = f"{protein}_PF00069_1_4_domain_{index}"
            if old not in originals:
                continue
            if not (1 <= start <= end <= len(sequence) and 1 <= first <= last):
                raise ValueError(f"Invalid coordinates for {old}")
            if sequence[start - 1:end] != originals[old]:
                raise ValueError(f"Original sequence mismatch for {old}")
            # Approximate missing model positions one residue at a time.
            # Convert 1-based inclusive coordinates to a Python slice.
            left = max(0, start - first - FLANK)
            right = min(len(sequence), end + (260 - last) + FLANK)
            if right <= left:
                raise ValueError(f"Empty extension for {old}")
            result[old] = protein, sequence[left:right]
    missing = originals.keys() - result.keys()
    if missing:
        raise ValueError(f"{len(missing)} missing domains, including {min(missing)}")
    return result


def main():
    proteins = fasta(HERE / "sequences_all.faa")
    originals = fasta(HERE / "pk.faa")
    result = extend(proteins, originals, read_hits(PFAM, proteins))
    with (HERE / "pk.extended.faa").open("w") as faa, (HERE / "pk.extended.tsv").open("w") as tsv:
        tsv.write("protein_accession\textended_domain_accession\toriginal_domain_accession"
                  "\toriginal_length\textended_length\n")
        for old in originals:
            protein, sequence = result[old]
            new = old + "_extended"
            faa.write(f">{new}\n{sequence}\n")
            tsv.write(f"{protein}\t{new}\t{old}\t{len(originals[old])}\t{len(sequence)}\n")
    print(f"Wrote {len(result)} domains")


if __name__ == "__main__":
    main()
