"""Small Matplotlib components. Choose the comparison and the layout in the project."""
from itertools import combinations

import numpy as np
from matplotlib import colormaps, font_manager
from matplotlib.colors import TwoSlopeNorm
from matplotlib.text import Text

MM = 1 / 25.4
BLUE, ORANGE, INK = '#176699', '#BA4D18', '#202833'
NEUTRAL = '#687787'


def paper_style():
    """Pass to matplotlib.rc_context before creating a figure at its final size."""
    installed = set(font_manager.get_font_names())
    family = [x for x in ('Arial', 'DejaVu Sans', 'Microsoft YaHei', 'Noto Sans CJK SC')
              if x in installed]
    return {
        'font.family': family, 'font.size': 7, 'axes.titlesize': 7, 'axes.labelsize': 7,
        'axes.spines.right': False, 'axes.spines.top': False, 'axes.linewidth': .6,
        'axes.labelcolor': INK, 'axes.edgecolor': INK, 'text.color': INK,
        'xtick.color': INK, 'ytick.color': INK, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
        'xtick.major.width': .55, 'ytick.major.width': .55,
        'xtick.major.size': 2.4, 'ytick.major.size': 2.4,
        'legend.fontsize': 6.5, 'legend.frameon': False,
        'pdf.fonttype': 42, 'svg.fonttype': 'none', 'savefig.bbox': None,
        'figure.facecolor': 'white', 'savefig.transparent': False,
    }


def panel_label(ax, letter, *, dx=-22, dy=6):
    """Offset from the top left spine, in points."""
    return ax.annotate(letter, (0, 1), xycoords='axes fraction', xytext=(dx, dy),
                       textcoords='offset points', fontsize=8, fontweight='bold',
                       ha='left', va='baseline', gid=f'panel-letter-{letter}', annotation_clip=False)


def observations(ax, groups, colors, *, paired=False):
    """One Series per group. Pair only observations carrying the same subject ID."""
    names = list(groups)
    series = [groups[k].dropna() for k in names]
    if paired and len(names) != 2:
        raise ValueError("Paired lines need two groups")
    positions = []
    for j, (name, values) in enumerate(zip(names, series)):
        if paired:
            if not values.index.is_unique or values.index.hasnans:
                raise ValueError("Use one observation per subject and condition")
            # Spread exact ties horizontally, and end the lines on those same points.
            n = values.groupby(values).transform('size')
            ranks = values.groupby(values).cumcount()
            pos = j + (ranks - (n - 1) / 2) * .22 / (n - 1).clip(lower=1)
            positions.append(pos)
        else:
            pos = j + (np.linspace(-.12, .12, len(values)) if len(values) > 1 else np.zeros(len(values)))
        ax.scatter(pos, values.to_numpy(float), s=12, c=colors[name], edgecolors='white', lw=.35, zorder=2)
    if paired:
        left, right = series
        for key in left.index.intersection(right.index):
            ax.plot([p.at[key] for p in positions], [left.at[key], right.at[key]],
                    color='#9EACB6', lw=.65, zorder=1)
    ax.set_xticks(range(len(names)), names)
    ax.set_xlim(-.45, len(names)-.55)


def grouped_observations(ax, data, category, group, value, categories, styles):
    """One row per independent observation. Return displayed n per category and group."""
    if not data[category].isin(categories).all() or not data[group].isin(styles).all():
        raise ValueError("Name all categories and groups before plotting")
    counts = {}
    width = .68 / len(styles)
    for i, (key, (name, color, marker)) in enumerate(styles.items()):
        shift = (i - (len(styles)-1) / 2) * width
        label = name
        subset = data[data[group] == key]
        for j, k in enumerate(categories):
            points = subset.loc[subset[category] == k, value].dropna().to_numpy(float)
            counts[k, key] = len(points)
            if not len(points):
                continue
            mid = j + shift
            span = width * .105 / .34 if len(points) > 1 else 0.
            half = .145 * width / .34
            ax.scatter(mid + np.linspace(-span, span, len(points)), points, color=color,
                       marker=marker, label=label, edgecolor="white", s=13, lw=.4, zorder=3)
            label = None
            ax.hlines(points.mean(), mid-half, mid+half, color=INK, lw=.8, zorder=2)
    ax.set_xticks(np.arange(len(categories)), categories.values())
    return counts


def intervals(ax, table, *, null=0, color=BLUE, marker='o', offset=0):
    """Keep a shared category axis across overlays. Ratios use null=1 and a log axis."""
    labels = table.index.map(str)
    if not labels.is_unique or any(not k.strip() for k in labels) or table.index.to_frame(index=False).isna().any().any():
        raise ValueError("Use one row per distinct, named effect")
    if table.empty:
        return
    # Matplotlib's categorical axis keeps existing positions and appends unseen names.
    ax.yaxis.update_units(labels.to_numpy())
    y = np.asarray(ax.yaxis.convert_units(labels.to_numpy()), dtype=float)
    if null is not None:
        ax.axvline(null, ls='--', lw=.65, color=NEUTRAL, zorder=0)
    ax.hlines(y + offset, table.low95, table.high95, color=color, lw=1.05)
    ax.scatter(table.effect, y + offset, c=color, marker=marker, s=15, zorder=3)
    ax.set_ylim(len(ax.get_yticks())-.45, -.55)


def pca_scores(ax, scores, explained, groups, styles):
    """Use the scores' sample IDs. Axis labels take fractions, not percentages."""
    assigned = groups.loc[scores.index]
    if not assigned.isin(styles).all():
        raise ValueError("Provide one plotting style per observed group")
    for group, (color, marker) in styles.items():
        sub = scores.loc[assigned == group]
        if not sub.empty:
            ax.scatter(sub.PC1, sub.PC2, c=color, marker=marker, label=group, s=14,
                       lw=.35, edgecolors='white')
    ax.set(xlabel=f"PC1 ({explained['PC1']:.1%})", ylabel=f"PC2 ({explained['PC2']:.1%})")
    ax.set_aspect('equal', adjustable='datalim')


def volcano(ax, effect, adjusted, *, cutoff=.05, max_logp=None, labels=None):
    """Display finite adjusted values. Underflow is shown at a disclosed display floor."""
    if not effect.index.is_unique or not adjusted.index.is_unique:
        raise ValueError("Use one row per feature")
    q = adjusted.loc[effect.index].astype(float)
    if not 0 < cutoff < 1 or (q.dropna() < 0).any() or (q.dropna() > 1).any():
        raise ValueError("Expected adjusted probabilities in [0, 1] and cutoff in (0, 1)")
    keep = np.isfinite(effect) & q.notna()
    x, q = effect[keep], q[keep]
    positive = q[q > 0]
    if not len(q) or (positive.empty and max_logp is None):
        raise ValueError("Need plottable rows and a positive probability or explicit display cap")
    cap = max(-np.log10(cutoff), -np.log10(positive.min())) + .5
    if max_logp is not None:
        if not np.isfinite(max_logp) or max_logp <= -np.log10(cutoff):
            raise ValueError("Display limit must be above the significance threshold")
        cap = float(max_logp)
    y = -np.log10(q.where(q > 0))
    truncated = (q == 0) | (y > cap)
    y = y.clip(upper=cap).fillna(cap)
    color = np.where(q > cutoff, '#A4AEB7', np.where(x > 0, ORANGE, BLUE))
    ax.axhline(-np.log10(cutoff), lw=.6, ls='--', color=NEUTRAL)
    ax.axvline(0, lw=.5, color=NEUTRAL)
    for mask, marker in ((~truncated, 'o'), (truncated, '^')):
        ax.scatter(x[mask], y[mask], c=color[mask], s=7, marker=marker, lw=0,
                   rasterized=len(q) > 2000)
    ax.set(xlabel='Effect', ylabel='−log₁₀(adjusted P)')
    info = {'omitted': int((~keep).sum()), 'zeros': int((q == 0).sum()),
            'truncated': int(truncated.sum()), 'cap': cap}
    if labels:
        from adjustText import adjust_text
        info['unlabeled'] = [k for k in labels if k not in x.index]
        keys = [k for k in labels if k in x.index]
        if keys:
            # Start towards the outer margins. Attach leaders to the plotted (possibly capped) point.
            tx, ty = x.loc[keys].to_numpy(), y.loc[keys].to_numpy()
            left, right = ax.get_xlim()
            inset = .16 * (right-left)
            start = np.where(tx < 0, left + inset, right - inset)
            texts = [ax.text(px, py, labels[k], ha='center', va='center', fontsize=6)
                     for k, px, py in zip(keys, start, ty)]
            guide = np.linspace(left, right, 80)
            adjust_text(texts, x=np.r_[x, guide, np.zeros(len(guide))],
                        y=np.r_[y, np.full(len(guide), -np.log10(cutoff)),
                                np.linspace(*ax.get_ylim(), len(guide))], target_x=tx, target_y=ty,
                        ax=ax, iter_lim=140, force_pull=(0, .01),
                        force_explode=(0, .2), expand=(1.2, 1.4),
                        arrowprops=dict(arrowstyle='-', color=NEUTRAL, lw=.5))
    return info


def paired_heatmaps(axes, left, right):
    """Same measurement on the same two axes. Differences are right minus left."""
    from matplotlib.colors import Normalize

    for a, b in ((left.index, right.index), (left.columns, right.columns)):
        if not a.is_unique or not b.is_unique or set(a) != set(b):
            raise ValueError("Align both axes by unique IDs before comparing")
    right = right.loc[left.index, left.columns]
    delta = right - left
    raw = np.stack([left.to_numpy(float), right.to_numpy(float)])
    if not np.isfinite(delta.to_numpy(float)).any():
        raise ValueError("No observed pairs")
    norm = Normalize(np.nanmin(raw), np.nanmax(raw))
    bound = np.nanmax(np.abs(delta.to_numpy(float)))
    dn = TwoSlopeNorm(0, -bound, bound) if bound else Normalize(-1, 1)
    images = []
    for ax, data, scale, palette in zip(axes, (left, right, delta), (norm, norm, dn),
                                        ('viridis', 'viridis', 'RdBu_r'), strict=True):
        cmap = colormaps[palette].with_extremes(bad='#C1C5CA')
        images.append(ax.imshow(data.to_numpy(float), cmap=cmap, norm=scale,
                                interpolation='nearest', aspect='auto'))
        ax.set_xticks(range(len(data.columns)), data.columns, rotation=90)
        ax.set_yticks(range(len(data.index)), data.index)
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
    return delta, images


def layout_issues(fig, *, rows=(), columns=(), tolerance_pt=.6):
    """Find likely text collisions, clipping and misaligned designated spines."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    tol = tolerance_pt * fig.dpi / 72
    issues, labels = [], []
    # Locators often create ticks just beyond the visible axis limits.
    hidden = set()
    for ax in fig.axes:
        if not ax.get_visible():
            hidden.update(ax.findobj(Text))
            continue
        for axis in (ax.xaxis, ax.yaxis):
            if not ax.axison or not axis.get_visible():
                hidden.update(axis.findobj(Text))
                continue
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not tick.get_visible() or not lo <= tick.get_loc() <= hi:
                    hidden.update((tick.label1, tick.label2))
    for item in fig.findobj(Text):
        if item in hidden or not item.get_visible() or not item.get_text().strip():
            continue
        box = item.get_window_extent(renderer)
        if box.width <= 0 or box.height <= 0:
            continue
        name = item.get_text()[:56]
        if (box.x0 < -tol or box.y0 < -tol or box.x1 > fig.bbox.x1 + tol or
                box.y1 > fig.bbox.y1 + tol):
            issues.append(f'outside: {name}')
        labels.append((name, box))
    for (a, x), (b, y) in combinations(labels, 2):
        w = min(x.x1, y.x1) - max(x.x0, y.x0)
        h = min(x.y1, y.y1) - max(x.y0, y.y0)
        if w > tol and h > tol:
            issues.append(f'overlap: {a} / {b}')
    for sets, edges in ((rows, ('y0', 'y1')), (columns, ('x0', 'x1'))):
        for i, axes in enumerate(sets):
            coord = 'y0' if edges[0] == 'y0' else 'x0'
            letters = [getattr(t.get_window_extent(renderer), coord)
                       for ax in axes for t in ax.texts if t.get_visible()
                       and (t.get_gid() or '').startswith('panel-letter-')]
            if len(letters) > 1 and np.ptp(letters) > tol:
                issues.append(f'alignment: panel label {coord} in group {i + 1}')
            for edge in edges:
                if np.ptp([getattr(ax.bbox, edge) for ax in axes]) > tol:
                    issues.append(f'alignment: {edge} in group {i + 1}')
    return issues
