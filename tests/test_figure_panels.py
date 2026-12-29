"""Exercise final-size figures, including errors an editor can see."""
import unittest
from io import BytesIO

from importlib.util import find_spec

AVAILABLE = all(find_spec(k) for k in ("matplotlib", "pandas", "numpy"))
if AVAILABLE:
    import matplotlib as mpl
    mpl.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from scripts import figure_panels as fp


@unittest.skipUnless(AVAILABLE, "requires the omics environment")
class Panels(unittest.TestCase):
    def setUp(self):
        self.style = mpl.rc_context(fp.paper_style())
        self.style.__enter__()
        self.addCleanup(self.style.__exit__, None, None, None)
        self.addCleanup(plt.close, 'all')

    def test_overlay_tracks_names_with_reordered_and_absent_rows(self):
        fig, ax = plt.subplots()
        def table(pairs):
            x = pd.Series(pairs, dtype=float)
            return pd.DataFrame(dict(effect=x, low95=x-.2, high95=x+.2))
        a = table({'DHA/AA': 2.8, 'DHA': 1.3, 'AA': -1.5})
        b = table({'AA': -.5, 'DHA/AA': 3.3, 'extra': .4})
        fp.intervals(ax, a, offset=-.1)
        fp.intervals(ax, b, offset=.1, null=None)
        fig.canvas.draw()
        self.assertEqual([t.get_text() for t in ax.get_yticklabels()], ['DHA/AA','DHA','AA','extra'])
        for i, (expected, locs) in enumerate([(a, [-.1, .9, 1.9]), (b, [2.1, .1, 3.1])]):
            np.testing.assert_allclose(ax.collections[i*2+1].get_offsets(),
                                       np.column_stack((expected.effect, locs)))
            for y, seg in zip(locs, ax.collections[i*2].get_segments(), strict=True):
                np.testing.assert_allclose(seg[:,1], y)
        with self.assertRaises(ValueError):
            fp.intervals(ax, a.rename(index={'AA':'DHA'}))

    def test_grouped_points_count_only_observations_and_keep_gaps(self):
        _, ax = plt.subplots()
        d = pd.DataFrame({'diet': ['f','f','s','f'], 'strain': ['a','a','a','b'],
                          'ratio': [1.,3.,np.nan,2.]})
        count = fp.grouped_observations(ax,d,'diet','strain','ratio',
            {'f':'Fish', 's':'Soy'},{'a':('A',fp.BLUE,'o'), 'b':('B',fp.ORANGE,'^')})
        self.assertEqual(count[('s','a')],0)
        self.assertEqual(sum(count.values()),3)
        np.testing.assert_allclose(ax.collections[1].get_segments()[0][:,1], 2.)

    def test_volcano_tiny_values_use_explicit_display_limit(self):
        _, ax = plt.subplots()
        q = pd.Series([1e-235,0,.2, .001, np.nan])
        report = fp.volcano(ax, pd.Series([-2,1,1,4,3]), q, max_logp=6)
        self.assertEqual((report['truncated'],report['zeros'],report['omitted']),(2,1,1))
        self.assertEqual(q[0], 1e-235)
        self.assertLess(ax.get_ylim()[1],8)

    @unittest.skipUnless(find_spec("adjustText"), "needs adjustText for nominated labels")
    def test_volcano_labels_use_feature_ids_and_exclude_untested(self):
        _, ax = plt.subplots(figsize=(3.6,2.8))
        x = pd.Series(dict(p1=-2.,p2=2.1,p3=2.2,p4=0.))
        q = pd.Series(dict(p4=np.nan,p3=1.e-50,p2=1.e-40,p1=.1))
        result = fp.volcano(ax,x,q,max_logp=8,labels={'p3':'third','p2':'second','p4':'fourth'})
        self.assertEqual(result['unlabeled'],['p4'])
        self.assertEqual(result['truncated'],2)
        self.assertEqual({t.get_text() for t in ax.texts},{'third','second'})
        self.assertTrue(all(t.get_position()[0]>0 for t in ax.texts))

    def test_panel_label_baselines_are_checked_separately(self):
        fig,(left,right) = plt.subplots(1,2)
        fp.panel_label(left,'a')
        fp.panel_label(right,'b',dy=13)
        self.assertTrue(any("panel label" in s for s in fp.layout_issues(fig,rows=[(left,right)])))

    def test_paired_lines_use_ids(self):
        fig, ax = plt.subplots()
        fp.observations(ax, {'pre': pd.Series([1,2,3], index=list('abc')),
                             'post': pd.Series([5,4,np.nan], index=list('bac'))},
                        {'pre':fp.BLUE,'post':fp.ORANGE}, paired=True)
        self.assertEqual([list(line.get_ydata()) for line in ax.lines], [[1,4],[2,5]])

    def test_two_people_with_identical_values_remain_visible(self):
        _, ax = plt.subplots()
        fp.observations(ax, {'pre': pd.Series({'a': 1, 'b': 2}),
                             'post': pd.Series({'b': 3, 'a': 3})},
                        {'pre':fp.BLUE,'post':fp.ORANGE}, paired=True)
        before, after = ax.collections[0].get_offsets(), ax.collections[1].get_offsets()
        self.assertNotEqual(after[0, 0], after[1, 0])
        np.testing.assert_allclose(ax.lines[0].get_xydata(), [before[0], after[1]])

    def test_shuffled_heatmap_keeps_missing_and_zero_distinct(self):
        fig, axs = plt.subplots(1,3)
        one = pd.DataFrame([[1.,2.],[3.,4.]], index=['a','b'], columns=['x','y'])
        two = one.copy()
        two.loc['a','x'] = np.nan
        two.loc['b','y'] = 1.
        delta, ims = fp.paired_heatmaps(axs,one,two.iloc[::-1,::-1])
        self.assertTrue(ims[2].get_array().mask[0,0])
        self.assertEqual(delta.loc['b','y'], -3)
        self.assertEqual(delta.loc['a','y'], 0)
        self.assertIs(ims[0].norm,ims[1].norm)
        self.assertNotEqual(ims[2].to_rgba(np.nan), ims[2].to_rgba(0.))
        with self.assertRaises(ValueError):
            fp.paired_heatmaps(axs,one,two.rename(columns={'x':'z'}))

    def test_volcano_omits_untested_and_marks_truncation(self):
        _, ax = plt.subplots()
        result = fp.volcano(ax, pd.Series([-1.,0.,1.,2.]), pd.Series([np.nan,.2,.05,0.]))
        self.assertEqual((result['omitted'],result['zeros']),(1,1))
        self.assertGreater(result['cap'], -np.log10(.05))
        self.assertEqual(sum(len(x.get_offsets()) for x in ax.collections),3)

    def test_nutrimouse_redraw_keeps_comparison_on_axis_and_prose_in_legend_file(self):
        from examples.figure_nutrimouse import draw
        x = pd.DataFrame({"diet":["ref","fish"]*2, "genotype":["wt","wt","ppar","ppar"],
                          "DHA/AA":[1.,2.,2.,3.]})
        table = pd.DataFrame({"effect":[1.,.5], "low95":[.8,.3], "high95":[1.2,.7]},
                             index=pd.MultiIndex.from_product([["wt","ppar"],["DHA/AA"]]))
        fig = draw(x, table)
        a, b = fig.axes
        for ax in (a, b):
            self.assertFalse(any(ax.get_title(loc=loc) for loc in ("left", "center", "right")))
        self.assertEqual([t.get_text() for ax in (a,b) for t in ax.texts], ["a", "b"])
        self.assertIn("fish", b.get_xlabel().lower())
        self.assertIn("reference", b.get_xlabel().lower())
        self.assertEqual(fp.layout_issues(fig, rows=[(a,b)]), [])

    def test_layout_finds_real_errors_without_forcing_equal_width(self):
        fig = plt.figure(figsize=(183*fp.MM, 75*fp.MM))
        a = fig.add_axes([.1, .2, .42, .61])
        b = fig.add_axes([.66, .2, .29, .61])
        fp.panel_label(a,'a')
        fp.panel_label(b,'b')
        tbl = pd.DataFrame({'effect':[1.1], 'low95':[.9], 'high95':[1.3]},index=['B/A'])
        fp.intervals(b,tbl,null=1)
        self.assertEqual(fp.layout_issues(fig,rows=[(a,b)]),[])
        a.text(.5,.5,'copy')
        a.text(.5,.5,'clash')
        fig.text(1.,.5,'outside')
        b.set_position([.66,.25,.29,.56])
        issues = fp.layout_issues(fig,rows=[(a,b)])
        self.assertEqual({s.split(':')[0] for s in issues},{'outside','overlap','alignment'})

    def test_scores_use_ids_and_editable_labels(self):
        fig, ax = plt.subplots(figsize=(89*fp.MM, 75*fp.MM))
        d = pd.DataFrame({'PC1':[2.,4.,3.],'PC2':[2.,3.,1.]}, index=list('abc'))
        fp.pca_scores(ax,d,{'PC1':.51,'PC2':.34},pd.Series(['q','s','s'], index=list('cab')),
                      {'s': (fp.BLUE,'o'), 'q': (fp.ORANGE,'^')})
        np.testing.assert_allclose(ax.collections[1].get_offsets(),[[3.,1.]])
        data = BytesIO()
        fig.savefig(data, format='svg')
        self.assertIn(b'<text',data.getvalue())
        self.assertIn(b'PC1 (51.0%)',data.getvalue())
