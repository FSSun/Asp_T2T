#!/usr/bin/env python3
"""Rebuild the 364 x 26 DIAMOND hit-count matrix from the hit-level audit."""

import argparse
import csv
from collections import Counter
from pathlib import Path


def read_tsv(path):
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    panel_dir = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", default=str(panel_dir / "input_data/DIAMOND_identity70_coverage_audit.tsv"))
    parser.add_argument("--label-map", default=str(panel_dir / "input_data/Af293_364_protein_label_map.tsv"))
    parser.add_argument("--summary", default=str(panel_dir / "input_data/DIAMOND_coverage_summary.tsv"))
    parser.add_argument("--output", default=str(panel_dir / "output/DIAMOND_70identity_70dualcoverage_protein_matrix_rebuilt.tsv"))
    args = parser.parse_args()

    label_map = read_tsv(args.label_map)
    protein_ids = [row["Af293_protein_ID"] for row in label_map]
    if len(protein_ids) != 364 or len(set(protein_ids)) != 364:
        raise ValueError("The label map must contain 364 unique Af293 protein IDs.")

    audit = read_tsv(args.audit)
    required = {
        "isolate", "subject", "identity", "query_coverage_pct",
        "subject_coverage_pct", "status"
    }
    if not audit or not required.issubset(audit[0]):
        raise ValueError(f"Audit table is missing required columns: {sorted(required)}")

    strains = sorted({row["isolate"].split("_")[0] for row in audit})
    if len(strains) != 26:
        raise ValueError(f"Expected 26 isolate IDs, found {len(strains)}.")
    known_proteins = set(protein_ids)
    counts = Counter()
    status_counts = Counter()
    for row in audit:
        identity = float(row["identity"])
        query_cov = row["query_coverage_pct"]
        subject_cov = row["subject_coverage_pct"]
        status = row["status"]
        status_counts[status] += 1
        if identity < 70:
            raise ValueError("Audit contains a DIAMOND hit below 70% identity.")
        if row["subject"] not in known_proteins:
            raise ValueError(f"Unexpected Af293 protein ID: {row['subject']}")
        if status == "pass":
            if query_cov == "NA" or subject_cov == "NA":
                raise ValueError("A passing hit has an unassessable coverage value.")
            if min(float(query_cov), float(subject_cov)) < 70:
                raise ValueError("A passing hit does not meet both 70% coverage cutoffs.")
            strain = row["isolate"].split("_")[0]
            counts[(row["subject"], strain)] += 1
        elif status == "fail":
            if query_cov == "NA" or subject_cov == "NA":
                raise ValueError("A failed hit has an unassessable coverage value.")
            if min(float(query_cov), float(subject_cov)) >= 70:
                raise ValueError("A failed hit meets both 70% coverage cutoffs.")
        else:
            raise ValueError(f"Unexpected audit status: {status}")

    if status_counts != Counter({"pass": 6286, "fail": 586}):
        raise ValueError(f"Unexpected audit counts: {dict(status_counts)}")

    summary = read_tsv(args.summary)
    total_rows = [row for row in summary if row.get("isolate") == "Total"]
    if len(total_rows) != 1:
        raise ValueError("Summary must contain exactly one Total row.")
    total = total_rows[0]
    totals = (
        int(total["identity70"].replace(",", "")),
        int(total["retained"].replace(",", "")),
        int(total["excluded"].replace(",", "")),
        int(total["unassessable"].replace(",", "")),
    )
    if totals != (6872, 6286, 586, 0):
        raise ValueError(f"Coverage summary does not match expected totals: {totals}")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["Af293_protein_ID", *strains])
        for protein in protein_ids:
            writer.writerow([protein, *(counts[(protein, strain)] for strain in strains)])

    totals_by_protein = {
        protein: sum(counts[(protein, strain)] for strain in strains)
        for protein in protein_ids
    }
    present = sum(value > 0 for value in totals_by_protein.values())
    print(f"Wrote {output}")
    print(f"Matrix: {len(protein_ids)} proteins x {len(strains)} isolates")
    print(f"DIAMOND hits retained: {status_counts['pass']}; excluded: {status_counts['fail']}")
    print(f"Proteins with >=1 retained hit: {present}; all-zero proteins: {len(protein_ids) - present}")


if __name__ == "__main__":
    main()
