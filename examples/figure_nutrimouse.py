"""Nutrimouse example: separate the ratio from its two components (percent of total)."""
import argparse
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import figure_panels as fp
from scripts.metabolomics import contrast

DIETS = {'ref': 'Reference', 'coc': 'Coconut', 'sun': 'Sunflower', 'lin': 'Linseed', 'fish': 'Fish'}
STYLES = {'wt': ('Wild type', fp.BLUE, 'o'), 'ppar': ('PPARα knockout', fp.ORANGE, '^')}


def read_study(folder):
    # These three files share row order in the public mvlearn release. No animal IDs are provided.
    d = pd.concat([pd.read_csv(folder / (k + '.csv')) for k in ('genotype', 'diet', 'lipid')], axis=1)
    counts = d.groupby(['genotype', 'diet']).size()
    if len(d) != 40 or len(counts) != 10 or not counts.eq(4).all():
        raise ValueError("Expected 40 mice with four in each genotype-diet combination")
    d.index = pd.Index([f'row_{i + 1:02}' for i in range(len(d))], name='source_row')
    d = d[['genotype', 'diet', 'C22.6n.3', 'C20.4n.6']].copy()
    d.columns = ['genotype', 'diet', 'DHA', 'AA']
    if not (d[['DHA', 'AA']] > 0).all().all():
        raise ValueError("Both fatty acids must have positive relative abundances")
    d['DHA/AA'] = d.DHA / d.AA
    return d


def estimates(d):
    frames = {}
    for genotype in STYLES:
        rows = d[(d.genotype == genotype) & d.diet.isin(['ref', 'fish'])]
        meta = pd.DataFrame({'condition': rows.diet, 'donor': rows.index})
        log = np.log2(rows[['DHA/AA', 'DHA', 'AA']]).T
        frames[genotype] = contrast(log, meta, 'ref', 'fish')
    return pd.concat(frames, names=['genotype', 'measurement'])


def draw(d, results):
    fig = plt.figure(figsize=(183 * fp.MM, 76 * fp.MM), dpi=180)
    grid = fig.add_gridspec(1, 2, left=.079, right=.974, top=.81, bottom=.182,
                            width_ratios=[1.53, 1], wspace=.35)
    a, b = (fig.add_subplot(cell) for cell in grid)
    fp.panel_label(a, 'a', dx=-34, dy=23)
    fp.panel_label(b, 'b', dx=-39, dy=23)
    a.set_title('Hepatic fatty acid balance', loc='left', fontweight='bold', pad=23)
    b.set_title('Fish oil versus reference diet', loc='left', fontweight='bold', pad=23)
    a.axhline(0, color=fp.NEUTRAL, ls='--', lw=.65, zorder=0)
    fp.grouped_observations(a, d.assign(log_ratio=np.log2(d['DHA/AA'])),
                            'diet', 'genotype', 'log_ratio', DIETS, STYLES)
    for i, (genotype, (_, color, marker)) in enumerate(STYLES.items()):
        fp.intervals(b, results.loc[genotype], marker=marker, color=color, offset=(i-.5)*.34,
                     null=0 if i == 0 else None)
    a.set(xlim=(-.6, len(DIETS)-.4), ylim=(-3, 3.6), ylabel='log₂(DHA / AA)', xlabel='Dietary oil')
    a.legend(loc='lower left', bbox_to_anchor=(0, 1.01), borderaxespad=0, ncols=2,
             handlelength=1.1, handletextpad=.45, columnspacing=1.7)
    b.tick_params(axis='y', length=0, pad=5)
    b.spines['left'].set_visible(False)
    b.set(xlabel='log₂ fold change (95% CI)', xlim=(-3.3, 4.15))
    b.set_xticks(np.arange(-3, 5))
    b.text(0, 1.06, 'Lower with fish oil', color=fp.NEUTRAL, transform=b.transAxes, size=6.5)
    b.text(1, 1.06, 'Higher with fish oil', color=fp.NEUTRAL, ha='right', transform=b.transAxes, size=6.5)
    for message in fp.layout_issues(fig, rows=[(a, b)]):
        print('Review:', message)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path, help='Original mvlearn genotype.csv, diet.csv, lipid.csv')
    parser.add_argument('out', type=Path, help='New output directory')
    args = parser.parse_args()
    d = read_study(args.data)
    results = estimates(d)
    args.out.mkdir()
    d.to_csv(args.out / 'samples.csv')
    results.to_csv(args.out / 'effects.csv')
    with mpl.rc_context(fp.paper_style()):
        fig = draw(d, results)
        for kind in ['pdf', 'svg', 'png']:
            fig.savefig(args.out / ('nutrimouse.' + kind), dpi=300)
        plt.close(fig)
    (args.out / 'legend.txt').write_text(
        "Hepatic DHA relative to arachidonic acid across dietary oils. "
        "a, Each point denotes one mouse (n = 4 per diet and genotype), with the mean "
        "log2 ratio shown by the horizontal bar. DHA, docosahexaenoic acid. "
        "AA, arachidonic acid. Both are measured as percentages of hepatic fatty acids. "
        "b, Fish oil versus the reference oil within each genotype. Points indicate "
        "differences in mean log2 values (log2 ratios of geometric means). Lines show "
        "two-sided, unadjusted 95% Welch confidence intervals. The ratio was computed "
        "within each mouse. These descriptive comparisons do not test interaction. "
        "Source: Nutrimouse, Martin et al. (2007), via the mvlearn public example.\n",
        encoding='utf-8')
    print(results[['n_reference', 'n_test', 'effect', 'low95', 'high95']].round(3))


if __name__ == '__main__':
    main()
