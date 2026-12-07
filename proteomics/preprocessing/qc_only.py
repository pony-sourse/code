"""Stream the original matrix to audit Supplementary Table 8, without KNN.

Missingness denominators are always the ORIGINAL participant/assay counts.
Participant identifiers and per-person measurements are not written out.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protein-csv", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Choose a new output JSON; no overwriting allowed")
    assays = None
    missing_per_assay = None
    sample_counts = []
    ids_seen = set()
    infinite = 0
    for chunk in pd.read_csv(args.protein_csv, encoding="utf-8-sig", chunksize=512):
        if assays is None:
            if chunk.columns[0] != "eid":
                raise ValueError("First column must be eid")
            assays = chunk.columns[1:].tolist()
            missing_per_assay = np.zeros(len(assays), dtype=np.int64)
        elif chunk.columns[1:].tolist() != assays:
            raise ValueError("Assay order changed across chunks")
        for identifier in chunk.eid:
            if identifier in ids_seen:
                raise ValueError("Duplicate participant identifier")
            ids_seen.add(identifier)
        matrix = chunk.iloc[:, 1:].to_numpy(dtype=np.float64)
        missing = np.isnan(matrix)
        missing_per_assay += missing.sum(axis=0)
        sample_counts.extend(missing.sum(axis=1).tolist())
        infinite += int(np.isinf(matrix).sum())
    if not sample_counts:
        raise ValueError("Empty source matrix")
    n = len(sample_counts)
    p = len(assays)
    sample_counts = np.asarray(sample_counts, dtype=np.int64)
    protein_pct = 100 * missing_per_assay / n
    sample_pct = 100 * sample_counts / p
    h = hashlib.sha256()
    with args.protein_csv.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    record = dict(raw_n=n, raw_p=p, missing_measurements=int(missing_per_assay.sum()),
                  protein_assays_with_missing=int((missing_per_assay > 0).sum()),
                  protein_assays_without_missing=int((missing_per_assay == 0).sum()),
                  proteins_missing_gt20=int((missing_per_assay / n > .2).sum()),
                  samples_missing_gt30=int((sample_counts / p > .3).sum()),
                  samples_without_missing=int((sample_counts == 0).sum()),
                  qc_n=int((sample_counts / p <= .3).sum()),
                  qc_p=int((missing_per_assay / n <= .2).sum()),
                  protein_missing_percent=dict(median=float(np.median(protein_pct)), min=float(protein_pct.min()), max=float(protein_pct.max())),
                  sample_missing_percent=dict(median=float(np.median(sample_pct)), min=float(sample_pct.min()), max=float(sample_pct.max())),
                  infinite_measurements=infinite, additional_distribution_outlier_filter_applied=False,
                  raw_source_sha256=h.hexdigest(), KNN_executed=False,
                  note="np.isnan denotes all parsed missing values; it is not a separate count of literal CSV NaN tokens")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2), encoding="utf8")
    print(json.dumps(record))


if __name__ == "__main__":
    main()
