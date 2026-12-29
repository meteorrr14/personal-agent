"""MTBLS79: same animals, unbalanced technical repeats. Exploratory, not a biological claim."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from examples.mtbls79 import read_table
from scripts.metabolomics import contrast, log_areas, pca, repeated_contrast


def main(book, out):
    area, m = read_table(book)
    out.mkdir(parents=True, exist_ok=False)
    # Unimputed filtered intensities, on the log2 scale. Do not select by observed effect.
    study = m[m.role == "sample"]
    x, _ = log_areas(area[study.index], "none")
    print("Samples / profiles:", study.donor.nunique(), len(study))
    counts = study.groupby(["batch","condition"]).donor.nunique().unstack()
    counts.to_csv(out/"coverage.csv")
    full = [2, 3]
    estimates = {}
    for b in full:
        g = study[study.batch == b]
        if set(g.donor) != set(study.donor) or not g.donor.is_unique:
            raise ValueError("A complete reference batch is no longer complete")
        # Same animals in both runs. Sensitivity analyses, never independent replications.
        estimates[b] = contrast(x[g.index], g, "Cow", "Sheep")
        estimates[b].to_csv(out / f"batch{b}.csv")
    all_runs = repeated_contrast(x, study, "Cow", "Sheep")
    all_runs.to_csv(out / "repeated.csv")
    check = all_runs[["status","n_reference","n_test","observations","effect"]].copy()
    for b in full:
        check[f"batch{b}_effect"] = estimates[b].effect.where(estimates[b].status.eq("tested"))
    check.to_csv(out / "effect_check.csv")
    print("REML fit status:",all_runs.status.value_counts().to_dict())

    # A separate exploratory plot: include QC without manufacturing missing measurements.
    sub = m[m.batch == full[0]]
    x_all, _ = log_areas(area[sub.index], "none")
    fit = sub.index[sub.role == "sample"]
    _, w0, v0 = pca(x_all[fit], "pareto")
    projected, w, v = pca(x_all, "pareto", fit_ids=fit, missing="common")
    sub.join(projected).to_csv(out / "qc_projection.csv")
    w.to_csv(out/"qc_loadings.csv")
    print("Study-only vs common peaks, PC1:",len(w0),len(w),round(v0.PC1,4),round(v.PC1,4))
    (out / "interpretation.txt").write_text(
        "MTBLS79 Dataset 7. Sheep minus cow on log2 intensity. Batch 2 and 3 are sensitivity "
        "views of the same animals. All-batch fit uses a fixed batch effect and a random donor "
        "intercept. Exploratory Wald inference only. BH uses all input peaks per table. "
        "For review_fit, any finite coefficient is diagnostic only; no interval or P value. "
        "No drift correction, imputation, or identification of compounds. Check fit status, "
        "quality and missingness before interpretation. QC projection uses refitted common features.",
        encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('workbook', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    main(args.workbook,args.output)
