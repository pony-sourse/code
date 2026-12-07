"""Optional original-method preprocessing, separate from the R principal analysis.

No outcome or TWFC information enters KNN. Both missingness denominators refer
to the original 53,014 x 2,923 matrix. Exact all-donor KNN can take many hours.
Writes a NEW study-shaped directory; never modifies an input or old output.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.impute import KNNImputer


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protein-csv", type=Path, required=True)
    parser.add_argument("--clinical-xlsx", type=Path, required=True)
    parser.add_argument("--sheet", default="横断面数据")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--batch-rows", type=int, default=256)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Choose a new output directory; no overwriting allowed")
    if args.batch_rows < 1:
        raise ValueError("--batch-rows must be positive")
    raw = pd.read_csv(args.protein_csv, encoding="utf-8-sig")
    if raw.columns[0] != "eid" or raw.eid.duplicated().any():
        raise ValueError("First column must be unique participant eid")
    original = raw.iloc[:, 1:].to_numpy(dtype=np.float64)
    if not np.isfinite(original[~np.isnan(original)]).all():
        raise ValueError("Infinite raw values are not allowed")
    missing = np.isnan(original)
    protein_missing = missing.mean(axis=0)
    sample_missing = missing.mean(axis=1)
    keep_p = protein_missing <= 0.20
    keep_n = sample_missing <= 0.30
    proteins = raw.columns[1:][keep_p].tolist()
    ids = raw.eid.to_numpy()[keep_n]
    qc = original[keep_n][:, keep_p]
    clinical = pd.read_excel(args.clinical_xlsx, sheet_name=args.sheet)
    if clinical.eid.duplicated().any():
        raise ValueError("Duplicate clinical eid")
    clinical.loc[(clinical.TWFC == 0) & clinical["pack"].isna(), "pack"] = 0
    if clinical.isna().any().any():
        raise ValueError("Clinical table must already be imputed; this script does not run MICE")
    if set(clinical.TWFC.unique()) != {0, 1, 2, 3} or set(clinical.MASLD.unique()) != {0, 1}:
        raise ValueError("Unexpected TWFC/MASLD coding")
    matched = clinical.merge(pd.DataFrame({"eid": ids, "qc_row": np.arange(len(ids))}),
                             on="eid", how="inner", validate="one_to_one")
    matched = matched.sort_values("qc_row").reset_index(drop=True)
    if len(matched) == 0:
        raise ValueError("No clinical/QC participant overlap")
    print("QC:", qc.shape, "clinical overlap:", len(matched), flush=True)
    imputer = KNNImputer(n_neighbors=10, weights="uniform", metric="nan_euclidean", copy=True)
    imputer.fit(qc)  # All QC participants, no pre-imputation scaling.
    filled = np.empty_like(qc)
    for first in range(0, len(qc), args.batch_rows):
        last = min(first + args.batch_rows, len(qc))
        filled[first:last] = imputer.transform(qc[first:last])
        print("Imputed", last, "/", len(qc), flush=True)
    if not np.isfinite(filled).all():
        raise ValueError("Nonfinite KNN result or all-missing protein")
    observed = ~np.isnan(qc)
    if not np.array_equal(filled[observed], qc[observed]):
        raise ValueError("Observed abundance was changed during imputation")
    mean = filled.mean(axis=0)
    sd = filled.std(axis=0, ddof=1)
    if not (np.isfinite(sd).all() and (sd > 0).all()):
        raise ValueError("Protein SD is zero or nonfinite")
    z = (filled[matched.qc_row.to_numpy()] - mean) / sd
    data_dir = args.output / "data" / "processed"
    qc_dir = args.output / "results" / "shared_preprocessing"
    data_dir.mkdir(parents=True)
    qc_dir.mkdir(parents=True)
    np.asarray(z.T, dtype="<f8", order="C").tofile(data_dir / "analysis_z_columns.bin")
    matched.to_csv(data_dir / "analysis_epidemiology.csv", index=False)
    pd.DataFrame({"protein": proteins}).to_csv(data_dir / "proteins.csv", index=False)
    pd.DataFrame({"eid": ids}).to_csv(data_dir / "qc_samples.csv", index=False)
    pd.DataFrame({"protein": proteins, "mean": mean, "sd": sd}).to_csv(qc_dir / "normalization.csv", index=False)
    pd.DataFrame({"protein": raw.columns[1:], "missing_fraction": protein_missing,
                  "kept": keep_p}).to_csv(qc_dir / "protein_qc.csv", index=False)
    pd.DataFrame({"eid": raw.eid, "missing_fraction": sample_missing,
                  "kept": keep_n}).to_csv(qc_dir / "sample_qc.csv", index=False)
    record = {"raw_n": len(raw), "raw_p": original.shape[1], "qc_n": len(qc),
              "qc_p": len(proteins), "analysis_n": len(matched),
              "cases": int(matched.MASLD.sum()), "normalization_population": "all QC participants",
              "ddof": 1, "extra_outlier_exclusions": 0, "knn_neighbors": 10,
              "numpy": np.__version__, "pandas": pd.__version__, "sklearn": sklearn.__version__,
              "inputs": [{"role": role, "sha256": sha256(path)} for role, path in
                         [("protein_csv", args.protein_csv), ("clinical_xlsx", args.clinical_xlsx)]],
              "note": "Participant-level outputs are controlled-access data, never public code assets"}
    (qc_dir / "preprocess_summary.json").write_text(json.dumps(record, indent=2), encoding="utf8")


if __name__ == "__main__":
    main()
