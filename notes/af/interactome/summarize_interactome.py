#!/usr/bin/env python3

import argparse
import csv
import sys

import duckdb


SUMMARY_SQL = """
WITH interactions AS (
    SELECT
        fold_id, sequence_id, patch_id, sequence_index, chain,
        "sequence name" AS sequence_name,
        confidence, "chemical feasibility", interface, interface_family,
        lower("chemical feasibility") AS feasibility
    FROM read_csv(?, delim = '\t', header = true, union_by_name = true, all_varchar = true)
), sequences AS (
    SELECT "Sequence Name", "Protein Accession", "Feature", "Domain Type"
    FROM read_csv(?, delim = '\t', header = true, union_by_name = true,
                  all_varchar = true, null_padding = true)
)
SELECT
    i.fold_id, i.sequence_id, i.patch_id, i.sequence_index, i.chain,
    i.sequence_name, i.confidence, i."chemical feasibility", i.interface,
    s."Protein Accession" AS "protein accession",
    s."Feature" AS feature,
    s."Domain Type" AS "domain type",
    CASE
        WHEN i.confidence = 'High' AND i.feasibility = 'true'
            AND i.interface IN ('Canonical', 'Variant') THEN 'Likely'
        WHEN i.confidence = 'High' AND i.feasibility = 'false'
            AND i.interface IN ('Canonical', 'Variant') THEN 'Maybe'
        WHEN i.confidence = 'Medium' AND i.feasibility = 'true'
            AND i.interface = 'Canonical' THEN 'Maybe'
        WHEN i.confidence = 'High' AND i.feasibility IN ('true', 'false')
            AND (i.interface = 'Atypical' OR i.interface IS NULL) THEN 'Stretch'
        WHEN i.confidence = 'Low' AND i.feasibility = 'true'
            AND (i.interface IN ('Canonical', 'Variant', 'Atypical')
                 OR i.interface IS NULL) THEN 'Stretch'
        WHEN i.confidence = 'Medium' AND i.feasibility = 'false'
            AND i.interface IN ('Canonical', 'Variant') THEN 'Stretch'
        WHEN i.confidence = 'Medium' AND i.feasibility = 'true'
            AND (i.interface IN ('Variant', 'Atypical') OR i.interface IS NULL) THEN 'Stretch'
        ELSE 'Other'
    END AS composite_rank,
    i.interface_family
FROM interactions AS i
LEFT JOIN sequences AS s ON i.sequence_name = s."Sequence Name"
"""


def main():
    parser = argparse.ArgumentParser(description="Join interactome and sequence TSVs and write a ranked TSV to stdout.")
    parser.add_argument("--interactome-tsv", nargs="+", required=True, metavar="PATH", help="Interactome TSV paths")
    parser.add_argument("--sequence-tsv", nargs="+", required=True, metavar="PATH", help="Sequence TSV paths")
    args = parser.parse_args()

    with duckdb.connect() as connection:
        result = connection.execute(SUMMARY_SQL, [args.interactome_tsv, args.sequence_tsv])
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(column[0] for column in result.description)
        while rows := result.fetchmany(8192):
            writer.writerows(rows)


if __name__ == "__main__":
    main()
