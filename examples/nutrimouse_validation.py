"""Teaching exercise: predict genotype from the 21 relative fatty acids in Nutrimouse."""
from argparse import ArgumentParser
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from examples.figure_nutrimouse import DIETS, STYLES, read_study
from scripts.model_eval import nested_binary


def validation_figure(data, oof, grouped, out):
    """Why does perfect within-fold ranking not imply accurate probabilities?"""
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    from scripts import figure_panels as fp

    points = data.join(grouped[['outcome', 'probability']])
    errors = pd.DataFrame({
        'Mouse': (oof.outcome - oof.probability)**2,
        'Diet': (grouped.outcome - grouped.probability)**2,
        'Baseline': (grouped.outcome - grouped.baseline)**2,
    })
    scores = errors.groupby(data.diet).mean().loc[list(DIETS)]
    scores.loc['All'] = errors.mean()
    scores.to_csv(out/'brier_by_diet.csv')
    with mpl.rc_context(fp.paper_style()):
        fig, (a,b) = plt.subplots(1,2, figsize=(183*fp.MM, 72*fp.MM), dpi=180,
                                  gridspec_kw={'width_ratios':[1.38, 1]})
        fig.subplots_adjust(left=.082, right=.977, bottom=.20, top=.837, wspace=.34)
        fp.panel_label(a,'a',dx=-35,dy=7)
        fp.panel_label(b,'b',dx=-48,dy=7)
        fp.grouped_observations(a, points, 'diet', 'genotype', 'probability', DIETS, STYLES)
        a.axhline(.5, color=fp.NEUTRAL, lw=.55, ls='--', zorder=0)
        a.set(ylim=(-.04,1.04), xlim=(-.5,4.5), yticks=[0,.25,.5,.75,1],
              xlabel='Held-out dietary oil', ylabel='Predicted probability of knockout')
        a.legend(loc='lower left', bbox_to_anchor=(0,1.03), ncols=2, borderaxespad=0,
                 handlelength=1.1, handletextpad=.4, columnspacing=1.6)
        pos = np.array([0,1,2,3,4,5.45])
        for y, left, right in zip(pos,scores.Mouse,scores.Diet,strict=True):
            b.plot([left,right],[y-.115,y+.115],lw=.75,color='#A5AAB2',zorder=1)
        b.axvline(.25, color=fp.NEUTRAL, lw=.55, ls='--', zorder=0)
        for col,shape,fill,dy in [('Mouse','o','white',-.115),('Diet','s',fp.INK,.115)]:
            b.scatter(scores[col],pos+dy,marker=shape,color=fill,edgecolor=fp.INK,
                      linewidth=.7,s=13,label=f'{col} held out',zorder=2)
        b.set_yticks(pos,[*DIETS.values(),'All mice'])
        b.tick_params(axis='y',length=0,pad=3)
        b.spines['left'].set_visible(False)
        b.set(ylim=(6,-.55), xlim=(-.018,.53), xticks=np.linspace(0,.5,6),
              xlabel='Brier score (lower is better)')
        b.legend(loc='lower left', bbox_to_anchor=(0,1.03), ncols=2, borderaxespad=0,
                 handlelength=1, handletextpad=.4, columnspacing=1.4)
        for issue in fp.layout_issues(fig, rows=[(a,b)]):
            print('Review:',issue)
        for suffix in ['pdf','svg','png']:
            fig.savefig(out/f'validation.{suffix}',dpi=300)
        plt.close(fig)
    (out/'legend.txt').write_text(
        "Within-diet ranking and probability error answer different questions. "
        "a, Predicted knockout probability for each mouse with its entire diet excluded "
        "from training and tuning. Points distinguish observed genotype (four mice per "
        "genotype and diet); bars mark means. b, Mean squared probability error (Brier "
        "score) within each observed diet (eight mice) and across the same 40 mice. "
        "Open circles: stratified five-fold mouse holdout. Filled squares: leave one "
        "diet out. The dashed lines show a constant probability of 0.5 and its Brier "
        "score of 0.25. Both designs use the same feature set and search grid, with "
        "design-specific inner splits. This is a within-study comparison, not an "
        "independent validation. Source: Nutrimouse via mvlearn.\n",encoding='utf-8')


def main(source,out):
    data = read_study(source)
    x = pd.read_csv(source/'lipid.csv')
    if x.shape != (40,21):
        raise ValueError("Use the 40-by-21 Nutrimouse lipid file in original release order")
    x.index = data.index
    m = pd.DataFrame(dict(donor=data.index, outcome=data.genotype))
    oof, folds, cal = nested_binary(x,m,"ppar",outer=5,inner=3,seed=42)
    out.mkdir(parents=True,exist_ok=False)
    oof.join(data.diet).to_csv(out/'oof.csv')
    folds.to_csv(out/'folds.csv')
    cal.to_csv(out/'calibration.csv')
    print(folds.round(3))
    # Only the splitting rule changes. The diet column never enters the predictors.
    grouped, by_diet, bins = nested_binary(x, m.join(data.diet), "ppar",
                                           outer="diet", inner="diet")
    grouped.join(data.diet).to_csv(out/'diet_oof.csv')
    by_diet.to_csv(out/'diet_folds.csv')
    bins.to_csv(out/'diet_calibration.csv')
    validation_figure(data,oof,grouped,out)
    print(by_diet.round(3))
    print("Within-study demonstration only. Each mouse held out once per design. "
          "The second design holds out whole diets, not an external cohort.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    main(args.data,args.output)
