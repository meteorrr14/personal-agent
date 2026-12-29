"""Explore technical repeatability in MetaboLights MTBLS79, Dataset07__SFPM.xlsx."""
from argparse import ArgumentParser
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import figure_panels as fp
from scripts.metabolomics import log_areas, pca, peak_quality


def read_table(path):
    with pd.ExcelFile(path, engine="openpyxl") as book:
        raw = pd.read_excel(book, "data", index_col=0).drop(index="mean intensity")
        m = pd.read_excel(book, "meta", usecols=["Batch", "Class", "Class2"])
    m = m[m.Batch != "mean intensity"].copy()
    m.index = raw.index.rename("sample_id")
    # This release uses the same row order. Check it against batch01_C05, etc.
    name = m.index.to_series().str.extract(r"(?i)^batch0*(\d+)_(QC|C|S)0*(\d+)$")
    if not ((name[0].astype(int) == m.Batch) & (name[1] + name[2] == m.Class2)).all():
        raise ValueError("Data and metadata rows do not match")
    meta = pd.DataFrame({
        "batch": m.Batch.astype(int), "role": m.Class.map({"QC": "qc", "C": "sample", "S": "sample"}),
        "condition": m.Class.map({"C": "Cow", "S": "Sheep"}),
        "donor": m.Class2.where(m.Class != "QC"),
    })
    # Zero codes a non-detect in this specific release.
    return raw.mask(raw == 0).T.rename_axis("feature_id"), meta


def plot(scores, explained, summary, out):
    styles = {"Cow": (fp.BLUE, "o"), "Sheep": (fp.ORANGE, "^")}
    with plt.rc_context(fp.paper_style()):
        fig, axes = plt.subplots(1, 3, figsize=(183*fp.MM, 68*fp.MM), width_ratios=(1, 1, .77))
        fig.subplots_adjust(left=.081, right=.98, top=.87, bottom=.18, wspace=.35)
        limit = scores[["PC1", "PC2"]].abs().max().max() * 1.1
        for ax, batch, label in zip(axes[:2], (2, 3), ("fit", "projection")):
            sub = scores[scores.batch == batch]
            fp.pca_scores(ax, sub, explained, sub.condition, styles)
            ax.set_aspect("equal", adjustable="box")
            ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
            ax.set_title(f"Batch {batch} ({label})", loc="left", pad=6)
        axes[0].legend(loc="upper right", borderaxespad=.05)
        axes[1].set_ylabel("")
        axes[1].set_xlabel("PC1 (batch 2 axes)")
        ax = axes[2]
        ax.hlines(summary.index, summary.q25, summary.q75, color=fp.NEUTRAL, lw=1)
        ax.scatter(summary["median"], summary.index, c=fp.INK, s=12, zorder=3)
        ax.set_yticks(summary.index, [f"{b} ({n})" for b, n in summary.n_qc.items()])
        ax.set(xlabel="Within-batch CV (%)", ylabel="Batch (no. of QC profiles)", ylim=(8.6, .4))
        ax.set_xlim(left=0)
        ax.set_title("Pooled QC", loc="left", pad=6)
        for ax, letter in zip(axes, "abc"):
            fp.panel_label(ax, letter)
        for issue in fp.layout_issues(fig, rows=[axes]):
            print(issue)
        fig.savefig(out / "mtbls79.pdf")
        fig.savefig(out / "mtbls79.svg")
        plt.close(fig)


def main(path, out):
    area, m = read_table(path)
    q = pd.concat({b: peak_quality(area[g.index], g)
                   for b, g in m.groupby("batch")}, names=["batch", "feature_id"])
    # Use the same peaks for all eight distributions. Do not filter the PCA by CV.
    common = area[m.index[m.role == "qc"]].dropna().index
    cv = q.qc_cv_pct.unstack("feature_id")[common]
    summary = cv.quantile([.25, .5, .75], axis=1).T
    summary.columns = ["q25", "median", "q75"]
    summary["n_qc"] = m[m.role == "qc"].groupby("batch").size()
    # Both batches cover all 20 animals. Select jointly observed peaks for this paired display.
    bio = m[m.role == "sample"]
    both = bio[bio.batch.isin([2, 3])]
    pairs = pd.crosstab(both.donor, both.batch)
    if pairs.shape != (20, 2) or not pairs.eq(1).all().all():
        raise ValueError("Expected one profile per animal in each complete batch")
    x, _ = log_areas(area[both.index], "none")
    scores, weights, explained = pca(x, "pareto", fit_ids=both.index[both.batch == 2], missing="common")
    scores = both.join(scores)
    out.mkdir(parents=True, exist_ok=False)
    for name, data in {"samples": m, "peak_quality": q, "cv_summary": summary,
                       "scores": scores, "weights": weights, "explained": explained}.items():
        data.to_csv(out / (name + ".csv"))
    plot(scores, explained, summary, out)
    legend = (
        "Repeat measurements of cardiac tissue extracts in MTBLS79 (Kirwan et al., 2014, Dataset 7). "
        "a,b, One point per animal, with some overlap. The same ten cows and ten sheep in the two batches with complete animal coverage. "
        f"Log2 signals for {len(weights):,} peaks observed in all 40 profiles, without imputation or drift correction. "
        "Pareto scaling, PCA axes and variance fractions were fitted on batch 2 alone and reused for batch 3. "
        "c, Median and interquartile range of within-batch coefficients of variation across "
        f"{len(common):,} peaks detected in all {summary.n_qc.sum()} pooled QC profiles "
        "(sample SD divided by mean linear intensity, expressed as a percentage). "
        "Profile counts in parentheses. Descriptive comparison, not an independent validation cohort.\n"
    )
    (out / "legend.txt").write_text(legend, encoding="utf-8")
    print(legend)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.workbook, args.output)
