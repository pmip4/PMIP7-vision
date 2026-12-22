"""
Carpet diagram (portrait plot) of model-vs-reconstruction temperature RMSE.

An update of IPCC AR5 WG1 Fig. 9.12 for a single variable (annual-mean
temperature). Columns = models, rows = (period, reconstruction compilation),
cells coloured by RMSE in degrees C.

Reads every `output/rmse_long_<period>.csv` produced by the benchmarking
notebook, so adding further periods (midHolocene, lgm, midPliocene-eoi400)
later makes new rows appear automatically — no edits needed here.

Run with the `my-cli-py` conda env, from the carpet_diagram/ directory.
"""

import os
import glob
import re
import textwrap

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, LinearSegmentedColormap

import ipccwg1plot as ip

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(SCRIPT_DIR, 'output')


def better_worse_cmap():
    """Diverging colormap for RMSE relative to the reference column.

    Better than the reference (lower RMSE) → blue; worse → orange; the reference
    itself sits on an exactly white centre. Each half is one sequential ramp
    (Blues, Oranges) with its inner end faded to pure white, so the two meet at
    white rather than at the pale seam the raw colormaps would give.

    Blue/orange rather than the obvious green/red because green/red is exactly
    the pair red-green colour blindness collapses. Simulating dichromatic vision
    (Viénot/Brettel) on the two schemes, the distance between the better and
    worse cell at matched distance from the centre is:

                        normal   deuteranope
        Greens/Reds      0.487      0.115      <- 76% of the signal lost
        Blues/Oranges    0.618      0.482

    measured at the saturated ends (±0.50), i.e. precisely where the strongest
    results sit. Blue/orange also stays separable for protanopes (0.432).
    """
    n = 128
    better = plt.get_cmap('Blues')(np.linspace(1.0, 0.0, n))   # dark blue → pale (best → centre)
    worse = plt.get_cmap('Oranges')(np.linspace(0.0, 1.0, n))  # pale → dark orange (centre → worst)


    white = np.array([1.0, 1.0, 1.0, 1.0])
    k = n // 5                                   # fade the innermost fifth to white
    t = np.linspace(0.0, 1.0, k)[:, None]
    better[n - k:] = better[n - k:] * (1 - t) + white * t
    worse[:k] = white * (1 - t) + worse[:k] * t

    return LinearSegmentedColormap.from_list('better_worse', np.vstack([better, worse]))

# Rows run in chronological order, youngest period at the top. Within each
# period the proxy compilations come first, then the post-2021 reconstruction
# datasets, then the data assimilation products. A (period, compilation) present
# in the data but not listed here is appended after its period's listed rows (or
# after every listed period, if the period itself is new) and logged, never
# silently dropped.
ROW_ORDER = {
    'midHolocene':        ['Bartlein', 'Temp12k', 'P2F', 'Erb'],
    'lgm':                ['Bartlein', 'P2F', 'Jonkers', 'Cleator', 'Osman', 'Annan'],
    'lig127k':            ['Hoffman', 'Capron'],
    'midPliocene-eoi400': ['Foley-Dowsett', 'Tierney'],
}

# Period names as they appear in the other synthesis figures (scatter plot legend).
PERIOD_NAMES = {
    'midHolocene':        'mid-Holocene (6 ka)',
    'lgm':                'Last Glacial Maximum',
    'lig127k':            'Last Interglacial (127 ka)',
    'midPliocene-eoi400': 'mid-Pliocene',
}

# Gridded data assimilation products, set in italics in the row labels. Cleator
# is one too: it assimilates the Bartlein 21 ka pollen synthesis into PMIP output,
# so its row is not independent of lgm Bartlein.
DA_PRODUCTS = {
    ('midHolocene', 'Erb'),
    ('lgm', 'Cleator'),
    ('lgm', 'Osman'),
    ('lgm', 'Annan'),
    ('midPliocene-eoi400', 'Tierney'),
}

# Cells backed by fewer than this many proxy points are flagged (small samples
# give noisy RMSE — e.g. the Capron lig127k subset has only ~7 points).
MIN_POINTS = 10

# The CMIP6-era PMIP models, from the PMIP data holdings table at
# https://pcmdi.llnl.gov/CMIP6/ArchiveStatistics/esgf_data_holdings/PMIP/index.html
# (EC-Earth3-Veg and EC-Earth3-Veg-LR are listed there but have no CVDP output).
CMIP6_PMIP_MODELS = [
    'ACCESS-ESM1-5', 'AWI-ESM-1-1-LR', 'CESM2', 'CESM2-FV2', 'CESM2-WACCM-FV2',
    'CNRM-CM6-1', 'EC-Earth3', 'EC-Earth3-LR', 'EC-Earth3-Veg', 'EC-Earth3-Veg-LR',
    'FGOALS-f3-L', 'FGOALS-g3', 'GISS-E2-1-G', 'HadGEM3-GC31-LL', 'INM-CM4-8',
    'IPSL-CM6A-LR', 'MIROC-ES2L', 'MPI-ESM1-2-LR', 'MRI-ESM2-0', 'NESM3',
    'NorESM1-F', 'NorESM2-LM',
]
# Kept as their own columns in the collapsed figure; everything else is averaged.
KEEP_MODELS = frozenset(CMIP6_PMIP_MODELS) | {'UofT-CCSM-4'}

# Ensemble-mean summary columns, in the order they are pinned to the right-hand
# edge. PMIP4 averages the CMIP6 archive models only — UofT-CCSM-4 keeps its own
# column and is deliberately *not* folded in, since it is not in the CMIP6
# holdings. Move it into the PMIP4 membership test below if you want it counted.
COMPOSITE_LABELS = ['PMIP4', 'PMIP3']


def composite_membership(df):
    """Map each summary column label -> the models it averages, for this data."""
    have = set(df.model.unique())
    return {
        'PMIP4': sorted(have & set(CMIP6_PMIP_MODELS)),
        'PMIP3': sorted(have - KEEP_MODELS),
    }


def add_group_means(df, labels=COMPOSITE_LABELS, keep_only=True):
    """Append the requested ensemble-mean columns, optionally dropping old models.

    `labels` selects which of COMPOSITE_LABELS to build; `keep_only` restricts the
    individual columns to KEEP_MODELS (the reduced figure) rather than showing
    every model (the all-models figure). Membership is always worked out from the
    full table, so PMIP4 averages the same models either way.

    Each summary is the plain mean of its members' RMSE within a row — not the
    RMSE of their ensemble-mean anomaly field, which would be lower because model
    errors partly cancel. `n_points` is carried through as the median so the
    small-sample '*' flag still behaves.
    """
    members = composite_membership(df)
    frames = [df[df.model.isin(KEEP_MODELS)].copy() if keep_only else df.copy()]
    # Every per-model value column is averaged the same way; `model_mean` (the
    # regional figure's annotation) rides along with `rmse` when it is present.
    value_cols = [c for c in ('rmse', 'model_mean', 'bias') if c in df.columns]
    for label in labels:
        sub = df[df.model.isin(members[label])]
        if sub.empty:
            continue
        agg = {c: (c, 'mean') for c in value_cols}
        agg['n_points'] = ('n_points', 'median')
        agg = sub.groupby(['period', 'compilation']).agg(**agg).reset_index()
        agg['model'] = label
        frames.append(agg)
    return pd.concat(frames, ignore_index=True), {k: members[k] for k in labels}


def load_rmse_tables(rmse_dir=None):
    """Concatenate every rmse_long_<period>.csv into one tidy frame.

    `rmse_dir` defaults to output/; pass a subdirectory to draw the same figure
    from a subsetted table (see carpet_regional.py), which keeps those files out
    of the glob that builds the headline figure.
    """
    rmse_dir = rmse_dir or OUT_DIR
    rows = []
    for f in sorted(glob.glob(os.path.join(rmse_dir, 'rmse_long_*.csv'))):
        period = re.match(r'rmse_long_(.+)\.csv', os.path.basename(f)).group(1)
        df = pd.read_csv(f)
        df['period'] = period
        rows.append(df)
    if not rows:
        raise FileNotFoundError(f'no rmse_long_*.csv in {rmse_dir}')
    return pd.concat(rows, ignore_index=True)


def order_rows(df):
    """Return the (period, compilation) rows in df, in chronological order."""
    present = set(map(tuple, df[['period', 'compilation']].drop_duplicates().values))
    periods = list(ROW_ORDER) + sorted({p for p, _ in present} - set(ROW_ORDER))
    row_keys, extra = [], []
    for p in periods:
        listed = [(p, c) for c in ROW_ORDER.get(p, []) if (p, c) in present]
        unlisted = sorted(k for k in present if k[0] == p and k not in listed)
        row_keys += listed + unlisted
        extra += unlisted
    if extra:
        print('note: rows not in ROW_ORDER, appended after their period:', extra)
    return row_keys


def make_figure(out_name='carpet_diagram.png', labels=COMPOSITE_LABELS,
                keep_only=True, title=None, rmse_dir=None, note=None,
                value_col='rmse', value_label=None, recon_col=False):
    """Draw the carpet diagram.

    `value_col` chooses what the printed cell numbers are; the colour is always
    the RMSE relative to the reference column, whatever is printed. The regional
    figure prints `model_mean` (the weighted mean model anomaly over that row's
    reconstruction points) instead of the RMSE. `recon_col` adds a column at the
    right-hand edge holding the matching weighted mean of the reconstructions,
    which is a property of the row rather than of any model.

    The figure carries no explanatory notes: those live in CAPTION.md. `note` and
    `value_label` are still accepted (carpet_regional.py passes them) but are not
    drawn.
    """
    df = load_rmse_tables(rmse_dir)
    if value_col not in df.columns:
        raise KeyError(f'{value_col!r} is not a column of the rmse_long tables '
                       f'(have: {", ".join(df.columns)})')
    recon_by_row = (df.groupby(['period', 'compilation'])['recon_mean'].first()
                    if recon_col else None)
    if recon_col and recon_by_row is None:
        raise KeyError('recon_col=True needs a recon_mean column')

    df, members = add_group_means(df, labels=labels, keep_only=keep_only)
    composites = [c for c in COMPOSITE_LABELS if c in set(df.model)]

    row_keys = order_rows(df)

    rmse = df.pivot_table(index=['period', 'compilation'], columns='model', values='rmse')
    npts = df.pivot_table(index=['period', 'compilation'], columns='model', values='n_points')
    vals = (rmse if value_col == 'rmse' else
            df.pivot_table(index=['period', 'compilation'], columns='model', values=value_col))
    rmse = rmse.reindex(index=row_keys)
    vals = vals.reindex(index=row_keys)

    # Per-row normalisation: each cell is its signed deviation from a reference RMSE,
    # scaled by the row's largest absolute deviation so the most extreme column reaches
    # ±1. Below the reference (better) is negative → green; above (worse) is
    # positive → red; the reference itself is the white centre. This shows
    # model ranking regardless of each row's absolute RMSE. Cells keep absolute °C.
    #
    # The reference is the PMIP4 ensemble mean where that column exists, so every cell
    # reads directly as "better or worse than the CMIP6 multi-model mean" and PMIP4 is
    # white by definition. The all-models figure has no PMIP4 column and falls back to
    # the row mean. The scale spans every column including the summaries, so nothing
    # clips even when PMIP3 is the most extreme value in a row.
    individual = [m for m in rmse.columns if m not in composites]
    reference = 'PMIP4' if 'PMIP4' in rmse.columns else None

    def relative_to_reference(r):
        centre = r['PMIP4'] if reference else r[individual].mean()
        if not np.isfinite(centre):
            return r * np.nan
        dev = r - centre
        scale = np.nanmax(np.abs(dev))
        return dev / scale if np.isfinite(scale) and scale > 0 else dev * 0.0

    rel = rmse.apply(relative_to_reference, axis=1)
    # Columns: the summary columns first, at the left-hand edge in COMPOSITE_LABELS
    # order, then the individual models alphabetically.
    model_order = composites + sorted(individual)
    rmse = rmse.reindex(columns=model_order)
    rel = rel.reindex(columns=model_order)
    vals = vals.reindex(columns=model_order)
    npts = npts.reindex(index=row_keys, columns=model_order)

    M = vals.values
    Mn = rel.values
    nrows, ncols = M.shape

    # IPCC AR7 WGI style: 180 mm wide, Arial / Arial Narrow, black text. Importing
    # ipccwg1plot restyles matplotlib globally, so the caller's rcParams are put
    # back at the end (carpet_regional.py draws several figures in one session).
    _rc = plt.rcParams.copy()
    ip.apply_style()
    narrow = ip.style.active_fonts['narrow']
    black = ip.colors.BLACK

    # Cell text shrinks with the cell width so the all-models figure still fits.
    width_mm = 180.0
    cell_mm = (width_mm - 60.0) / (ncols + bool(recon_col))
    cell_fs = float(np.clip(1.25 * cell_mm, 4.5, 7.0))

    # Height: the cells (about 5.5 mm a row), the rotated model names,
    # and a headline if there is one.
    height_mm = 5.5 * nrows + 30.0 + (8.0 if title else 0.0)
    fig, ax = ip.make_figure('full_page', height_mm=height_mm)
    if title:
        fig.suptitle(title, x=0.0, ha='left', fontsize=10, fontweight='bold', color=black)

    norm = Normalize(vmin=-1.0, vmax=1.0)
    cmap = better_worse_cmap()
    cmap.set_bad(ip.colors.NO_DATA)

    im = ax.imshow(Mn, aspect='auto', cmap=cmap, norm=norm)

    # Cell annotations: the printed value (RMSE by default, the mean model anomaly
    # in the regional figure), with a '*' where the sample is small. A true minus.
    for i in range(nrows):
        for j in range(ncols):
            v = M[i, j]
            if np.isnan(v):
                continue
            n = npts.values[i, j]
            txt = f'{v:.1f}'.replace('-', '\u2212') + ('*' if np.isfinite(n) and n < MIN_POINTS else '')
            # White text on saturated (far-from-reference) cells, black near the pale centre.
            color = ip.colors.WHITE if abs(Mn[i, j]) > 0.6 else black
            ax.text(j, i, txt, ha='center', va='center', fontsize=cell_fs,
                    fontfamily=narrow, color=color)

    # The reconstruction's own weighted mean, in a column past the right edge of
    # the heatmap. It is a property of the row, not of any model, so it gets no
    # cell colour: it is the target the model numbers are aiming at.
    if recon_col:
        for i, key in enumerate(row_keys):
            v = recon_by_row.get(key, np.nan)
            if np.isfinite(v):
                ax.text(ncols, i, f'{v:.1f}'.replace('-', '\u2212'), ha='center', va='center',
                        fontsize=cell_fs, fontfamily=narrow, color=black, fontweight='bold')
        ax.set_xlim(-0.5, ncols + 0.5)

    # Axes / ticks. Model names along the top would collide with nothing, but the
    # bottom keeps the colour bar clear of them.
    ax.set_xticks(range(ncols + bool(recon_col)))
    ax.set_xticklabels(model_order + (['Reconstruction'] if recon_col else []),
                       rotation=60, ha='right', rotation_mode='anchor',
                       fontsize=7, fontfamily=narrow, color=black)
    ax.set_yticks(range(nrows))
    ax.set_yticklabels([c for _p, c in row_keys], fontsize=7, fontfamily=narrow, color=black)
    for lab, key in zip(ax.get_yticklabels(), row_keys):
        if key in DA_PRODUCTS:
            lab.set_fontstyle('italic')
    ax.set_xticks(np.arange(-.5, ncols, 1), minor=True)  # gridlines on the heatmap only
    ax.set_yticks(np.arange(-.5, nrows, 1), minor=True)
    ax.grid(False, which='major')
    ax.grid(which='minor', color=ip.colors.WHITE, linewidth=0.8)
    ax.tick_params(which='both', length=0, pad=2)
    for s in ax.spines.values():
        s.set_visible(False)

    # Wider white gaps (not rules) between periods, after the summary columns
    # and before the reconstruction column.
    gap = dict(color=ip.colors.WHITE, linewidth=3.0, zorder=5)
    periods = [p for p, _c in row_keys]
    for i in range(1, nrows):
        if periods[i] != periods[i - 1]:
            ax.axhline(i - 0.5, **gap)
    if composites:
        ax.axvline(len(composites) - 0.5, **gap)
    # The reference column is white by definition, so outline it faintly to keep
    # its numbers from reading as part of the row labels.
    if reference:
        j = model_order.index(reference)
        ax.add_patch(Rectangle((j - 0.5, -0.5), 1, nrows, fill=False, zorder=6,
                               edgecolor=ip.colors.GRIDLINE, linewidth=ip.sizes.mm_to_points(0.2)))
    if recon_col:
        ax.axvline(ncols - 0.5, **gap)

    # Period names to the left of the compilation names, centred on each block.
    fig.canvas.draw()
    label_w = max(t.get_window_extent().width for t in ax.get_yticklabels()) * 72 / fig.dpi
    ytrans = transforms.blended_transform_factory(ax.transAxes, ax.transData)
    i0 = 0
    for i in range(1, nrows + 1):
        if i == nrows or periods[i] != periods[i0]:
            name = PERIOD_NAMES.get(periods[i0], periods[i0])
            ax.annotate(textwrap.fill(name, 14), xy=(0, (i0 + i - 1) / 2), xycoords=ytrans,
                        xytext=(-label_w - 8, 0), textcoords='offset points',
                        ha='right', va='center', fontsize=7, fontweight='bold', color=black,
                        linespacing=1.1)
            i0 = i

    cbar = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01, aspect=25, ticks=[-1, 0, 1])
    cbar.outline.set_visible(False)
    cbar.set_label(f'RMSE relative to {reference} mean' if reference else 'RMSE relative to row mean',
                   fontsize=7, fontweight='bold', color=black)
    cbar.ax.set_yticklabels(['Better', reference or 'Mean', 'Worse'])
    cbar.ax.tick_params(labelsize=7, length=0, labelcolor=black)
    for t in cbar.ax.get_yticklabels():
        t.set_fontfamily(narrow)

    # SVG for the TSU, PNG to view. Saved directly: ip.save_figure only warns
    # when there is no headline.
    base = os.path.join(OUT_DIR, os.path.splitext(out_name)[0])
    for ext in ('svg', 'png'):
        fig.savefig(f'{base}.{ext}', dpi=300, bbox_inches=None)
    print('Saved →', base + '.{svg,png}')
    plt.close(fig)
    plt.rcParams.update(_rc)


if __name__ == '__main__':
    # The headline figure is the reduced one: a column per CMIP6-era PMIP model
    # (plus UofT-CCSM-4), with PMIP4 and PMIP3 ensemble-mean columns on the left.
    make_figure(out_name='carpet_diagram.png')
    # The every-model version keeps the PMIP4 reference column so its colours are
    # centred the same way; PMIP3 is left off because all of its members are
    # already shown as their own columns. Add 'PMIP3' to labels if you want it.
    make_figure(out_name='carpet_diagram_all_models.png',
                labels=['PMIP4'], keep_only=False)
