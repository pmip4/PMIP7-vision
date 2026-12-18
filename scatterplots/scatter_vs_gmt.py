"""
Scatter plots of climate-mode / precipitation responses against global-mean
temperature change, one point per simulation.

Reads `tidy_numbers_cvdp6.1.csv` (produced by compile_tidy_numbers.ncl, one row
per model_experiment CVDP file; the `cvdp5.2` file alongside it is the previous
CVDP release, kept for comparison). Every quantity is converted to an anomaly
from that same model's piControl:

  - global-mean precipitation  -> percentage change, (exp-pi)/pi*100
  - all variability modes       -> plain difference,  exp-pi
  - x-axis (global-mean temp)   -> plain difference,  exp-pi   (degrees C)

Six panels: precipitation (with a 2 %/degC reference line), ENSO (Nino3.4
s.d.), Atlantic Nino (ATL3 s.d.), NAO, IOD and AMM (s.d.). Points are coloured by
experiment. Each panel gets one regression line through the past-climate
simulations only (CO2 runs not fitted), forced through the origin (both axes are anomalies) and
drawn only where significant (p < 0.05). Significance and the 95 % band come from
a bootstrap that resamples whole models; the label gives the slope only.
Styled with ipccwg1plot (IPCC AR7 WGI): 180 mm wide, a)-f) panel
titles in a 3 x 2 grid, Arial / Arial Narrow, no headline; written as SVG and PNG.

Run with the `my-cli-py` conda env, from the scatterplots/ directory.
"""

import os

import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import ipccwg1plot as ip   # IPCC AR7 WGI style; importing it applies the style to matplotlib

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CSV = os.path.join(SCRIPT_DIR, 'tidy_numbers_cvdp6.1.csv')
OUT_DIR = os.path.join(SCRIPT_DIR, 'output')

# NCL writes missing data as one of these fill sentinels; anything this large
# is not a physical value.
FILL_THRESH = 1e15

# Experiments to plot (paleo periods + the idealised CO2 cases), each paired
# with its model's piControl. The `-cal-adj` variants are deliberately excluded
# to avoid double-counting.
#
# (colour, label, filled). The paleo periods are drawn as filled dots; the
# idealised future runs (1pctCO2, abrupt4xCO2) as open circles, so the two
# families of experiment are distinguishable independently of colour.
# Paleo colours match PERIOD_COLOURS in
# synthesis_figure/precip_signal_comparison.ipynb; keep the two in step.
# Labels spell out every acronym (IPCC style guide) and match the synthesis map's legend.
EXP_STYLE = {
    'midPliocene-eoi400': ('#b2182b', 'mid-Pliocene',                  True),
    'lig127k':            ('#e8a33d', 'Last Interglacial (127 ka)',    True),
    'midHolocene':        ('#2a9d8f', 'mid-Holocene (6 ka)',           True),
    'lgm':                ('#3b5ba5', 'Last Glacial Maximum',          True),
    '1pctCO2':            ('#762a83', '1% CO$_2$ increase per year',   False),
    'abrupt4xCO2':        ('#a40e4C', 'Abrupt CO$_2$ quadrupling',     False),
}

# Panels: (column, panel title, y-axis label, y-axis detail line, mode). mode 'pct' -> percentage
# change, 'diff' -> exp minus piControl. Acronyms are spelled out (IPCC style guide).
PANELS = [
    ('global_mean_precipitation', 'Global-mean precipitation',    'Annual-mean Precipitation Change',
                                  '(%)', 'pct'),
    ('Nino34 stddev',             'El Niño–Southern Oscillation', 'Change in ENSO amplitude',
                                  'Niño 3.4 standard deviation (°C)', 'diff'),
    ('AtlNino stddev',            'Atlantic Niño',                'Change in amplitude of mode',
                                  'ATL3 standard deviation (°C)', 'diff'),
    ('NAO DJF',                   'North Atlantic Oscillation',   'Change in winter variability',
                                  'spatial standard deviation of EOF (hPa)', 'diff'),
    ('IOD stddev',                'Indian Ocean Dipole',          'Change in IOD Amplitude',
                                  'Dipole Mode Index standard deviation (°C)', 'diff'),
    ('AMM stddev',                'Atlantic Meridional Mode',     'Change in amplitude of mode',
                                  'AMM index standard deviation (°C)', 'diff'),
]

# Regression of each response on global-mean temperature change, through the past-climate
# simulations only (the four paleo periods pooled); the CO2 runs are shown as points for comparison
# but not fitted. Drawn only where the slope is significant at this level.
REGRESSION_P = 0.05
# Model bootstrap: resample whole models with replacement (each keeping all of its past-climate runs),
# refit, repeat. Accounts for one model's runs sharing its errors. Fixed seed, so reruns match.
N_BOOT = 10000
BOOT_SEED = 20261218
FIT_EXPERIMENTS = ['midPliocene-eoi400', 'lig127k', 'midHolocene', 'lgm']
# Where each panel's slope label goes: left end of its baseline, in axes fractions. Placed by hand
# (in Inkscape, 18 Dec 2026) to sit clear of the points; a panel missing here gets no label.
SLOPE_LABEL_AT = {
    'global_mean_precipitation': (0.029, 0.931),   # top left
    'AtlNino stddev':            (0.020, 0.038),   # bottom left
    'NAO DJF':                   (0.582, 0.029),   # bottom right
    'AMM stddev':                (0.572, 0.896),   # top right
}

PRECIP_COL = 'global_mean_precipitation'
GMT_COL = 'GMTemp'


def load_clean():
    """Load the CSV, masking fill sentinels and physically absurd precip."""
    df = pd.read_csv(CSV)
    numeric = df.columns.difference(['model', 'experiment'])
    df[numeric] = df[numeric].apply(pd.to_numeric, errors='coerce')
    df[numeric] = df[numeric].mask(df[numeric].abs() >= FILL_THRESH)
    # A couple of rows carry a garbage precip value (e.g. 2.6e5) that is below
    # the fill threshold; global-mean precip is ~2-4 mm/day, so clip anything
    # outside a generous physical range.
    df[PRECIP_COL] = df[PRECIP_COL].where(df[PRECIP_COL].between(0, 100))
    return df


def anomalies(df):
    """Return a long frame of (model, experiment, dGMT, panel anomalies)."""
    pi = df[df.experiment == 'piControl'].drop_duplicates('model').set_index('model')
    records = []
    for _, row in df[df.experiment.isin(EXP_STYLE)].iterrows():
        model = row['model']
        if model not in pi.index:
            continue
        ctrl = pi.loc[model]
        dgmt = row[GMT_COL] - ctrl[GMT_COL]
        if not np.isfinite(dgmt):
            continue
        rec = {'model': model, 'experiment': row['experiment'], 'dGMT': dgmt}
        for col, _title, _ylab, _ydetail, mode in PANELS:
            e, c = row[col], ctrl[col]
            if not (np.isfinite(e) and np.isfinite(c)):
                rec[col] = np.nan
            elif mode == 'pct':
                rec[col] = (e - c) / c * 100.0 if c != 0 else np.nan
            else:
                rec[col] = e - c
        records.append(rec)
    return pd.DataFrame.from_records(records)


def origin_slope(x, y):
    """Least-squares slope of y = b x, forced through the origin: both axes are anomalies from the
    same model's piControl, so no temperature change must mean no change in the response."""
    return np.sum(x * y) / np.sum(x * x)


def bootstrap_fit(d, col, xs):
    """Model bootstrap of the through-origin regression of d[col] on d['dGMT'].

    Returns the 2.5-97.5 % range of the slope, a two-sided p-value (twice the smaller fraction of
    resampled slopes on either side of zero) and the 2.5-97.5 % band of the fitted line at xs.
    """
    rng = np.random.default_rng(BOOT_SEED)
    groups = [g[['dGMT', col]].to_numpy() for _, g in d.groupby('model')]
    slopes = np.empty(N_BOOT)
    for b in range(N_BOOT):
        pts = np.vstack([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        slopes[b] = origin_slope(pts[:, 0], pts[:, 1])
    lines = slopes[:, None] * xs[None, :]
    return {'slope_lo': np.percentile(slopes, 2.5), 'slope_hi': np.percentile(slopes, 97.5),
            'p': 2 * min((slopes <= 0).mean(), (slopes >= 0).mean()),
            'band_lo': np.percentile(lines, 2.5, axis=0), 'band_hi': np.percentile(lines, 97.5, axis=0)}


def make_figure():
    df = load_clean()
    an = anomalies(df)

    # IPCC AR7 WGI full-page width (180 mm). No headline: the figure goes into a document with its own caption.
    # Two columns, not three: at 180 mm, three panels per row is too narrow for the 10 pt panel titles.
    fig, axes = ip.make_figure('full_page', panels=(3, 2), height_mm=200)
    ip.add_panel_titles(axes, [title for _col, title, _ylab, _ydetail, _mode in PANELS])
    xlim = (np.floor(an['dGMT'].min()) - 0.5, np.ceil(an['dGMT'].max()) + 0.5)   # same x range in every panel
    ref_line = dict(color=ip.colors.AXIS_GREY_ON_WHITE, linewidth=ip.sizes.mm_to_points(0.2), zorder=1)

    for k, (ax, (col, _title, ylab, ydetail, mode)) in enumerate(zip(axes, PANELS)):
        ax.axhline(0, **ref_line)
        ax.axvline(0, **ref_line)

        for exp, (color, _label, filled) in EXP_STYLE.items():
            sub = an[an.experiment == exp]
            if filled:
                ax.scatter(sub['dGMT'], sub[col], s=14, facecolor=color,
                           edgecolor='white', linewidth=0.3, alpha=0.9, zorder=3)
            else:
                ax.scatter(sub['dGMT'], sub[col], s=14, facecolor='none',
                           edgecolor=color, linewidth=0.8, alpha=0.9, zorder=3)

        # 2 %/degC reference line on the precipitation panel, labelled directly rather than in a legend.
        if mode == 'pct':
            xs = np.array(xlim)
            line, = ax.plot(xs, 2.0 * xs, color=ip.colors.BLACK, ls='--', lw=0.8, zorder=2)
            note = ip.annotate(ax, '2 % per °C', xy=(5.8, 12.35))   # top right, beside the end of the line
            note.set_in_layout(False)   # it reaches the panel edge: don't let the layout shrink the panel for it
            note.set_rotation(32.5)          # angled up alongside the line,
            note.set_rotation_mode('anchor')   # pivoting on its bottom-left corner, which stays at xy
        ax.set_xlim(xlim)

        # Past-climate regression line, labelled at SLOPE_LABEL_AT ('Paleo-slope'). The line is the
        # least-squares fit through every past-climate run, forced through the origin (both axes are
        # anomalies); its significance and 95 % band come from the model bootstrap.
        d = an.loc[an.experiment.isin(FIT_EXPERIMENTS), ['model', 'dGMT', col]].dropna()
        slope = origin_slope(d['dGMT'].to_numpy(), d[col].to_numpy())
        xs = np.linspace(d['dGMT'].min(), d['dGMT'].max(), 100)
        boot = bootstrap_fit(d, col, xs)
        if boot['p'] < REGRESSION_P:
            yfit = slope * xs
            ax.fill_between(xs, boot['band_lo'], boot['band_hi'], color=ip.colors.BLACK, alpha=0.15,
                            linewidth=0, zorder=2.5)
            ax.plot(xs, yfit, color=ip.colors.BLACK, lw=1.0, zorder=4)
            unit = re.search(r'\(([^()]*)\)\s*$', ydetail).group(1)
            fmt = '{:+.2f}' if abs(slope) >= 0.1 else '{:+.3f}'
            value = fmt.format(slope).replace('-', '\u2212')   # true minus sign, as on the tick labels
            text = f'Paleo-slope: {value} {unit} per °C'
            x_frac, y_frac = SLOPE_LABEL_AT[col]
            ax.text(x_frac, y_frac, text, transform=ax.transAxes, ha='left', va='baseline', fontsize=7,
                    fontfamily=ip.style.active_fonts['narrow'], color=ip.colors.BLACK, zorder=5)
        print(f'{col:28s} n={len(d):3d} models={d.model.nunique():2d} slope={slope:+.4f} '
              f'bootstrap 95% {boot["slope_lo"]:+.4f}..{boot["slope_hi"]:+.4f} p={boot["p"]:.2g}'
              f'{"" if boot["p"] < REGRESSION_P else "  (not significant: no line)"}')

        # x-axis label on the bottom row only (the x range is shared)
        bottom_row = k >= len(PANELS) - 2
        ip.set_axis_labels(ax, x='Global-mean temperature change' if bottom_row else None,
                           x_detail='(°C)' if bottom_row else None, y=ylab, y_detail=ydetail)

    # Shared experiment legend along the bottom (Arial Narrow 7 pt, as ip.add_legend)
    handles = [plt.Line2D([0], [0], marker='o', ls='', ms=4.5, label=label,
                          mfc=color if filled else 'none',
                          mec='white' if filled else color,
                          mew=0.3 if filled else 0.8)
               for color, label, filled in EXP_STYLE.values()]
    fig.legend(handles=handles, loc='outside lower center', ncol=len(EXP_STYLE) // 2, frameon=False,
               prop={'family': ip.style.active_fonts['narrow'], 'size': 7}, labelcolor=ip.colors.BLACK,
               handletextpad=0.3, columnspacing=1.2)

    # Saved directly: ip.save_figure would only warn that there is no headline. SVG for the TSU, PNG to view.
    os.makedirs(OUT_DIR, exist_ok=True)
    for ext in ('svg', 'png'):
        out_path = os.path.join(OUT_DIR, f'scatter_vs_gmt.{ext}')
        fig.savefig(out_path, bbox_inches=None)
        print('Saved ->', out_path)


if __name__ == '__main__':
    make_figure()
