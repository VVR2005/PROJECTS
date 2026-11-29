#!/usr/bin/env python3
"""
make_report.py - build a PDF summary from the analysis outputs.

Reads whatever analyses exist in an output folder and writes a short report:

    page 1   title
    page 2+  one page per analysis:
                 title
                 figure
                 summary line
                 table of the 5 highest and 5 lowest values
                 a plain-language note on what the number does and does not mean

This summarises measurements. It does not claim convergence, binding affinity,
or mechanism, because a single number cannot establish any of those.

Usage:
    python make_report.py <analysis_folder> [--out report.pdf] [--title "..."]
"""
import argparse
import csv
import os
import re
import sys
from datetime import datetime

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

try:
    import cairosvg
except ImportError:  # fail once, clearly, not once per page
    cairosvg = None

import mdcore as C
import indicator
import config as RC

import tempfile
import textwrap

try:
    from pypdf import PdfReader, PdfWriter, Transformation
except ImportError:
    PdfReader = PdfWriter = Transformation = None

try:
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.colors import HexColor
    from reportlab.pdfgen import canvas
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.graphics import renderPDF
    from reportlab.lib.utils import simpleSplit
    from svglib.svglib import svg2rlg
    _RL_OK = True
except ImportError:
    _RL_OK = False

if _RL_OK:
    pdfmetrics.registerFont(TTFont('DV', '/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf'))
    pdfmetrics.registerFont(TTFont('DVB', '/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman_Bold.ttf'))

PAGE_W, PAGE_H = 8.27, 11.69
BLK = {
    'title':    (0.06, 0.955, 0.88, 0.030),
    'rule':     (0.06, 0.945, 0.88, 0.000),
    'figure':   (0.06, 0.475, 0.88, 0.440),
    'stat':     (0.06, 0.440, 0.88, 0.025),
    'table':    (0.06, 0.080, 0.40, 0.330),
    'note_lbl': (0.52, 0.395, 0.42, 0.020),
    'note':     (0.52, 0.080, 0.42, 0.310),
    'indicator':(0.06, 0.030, 0.60, 0.025),
}
M = 0.06
COL2 = 0.54
TOP = 0.90
FIG_BOTTOM, FIG_H = 0.46, 0.42
STAT_Y = 0.42
TBL_TOP, TBL_BOT = 0.36, 0.08
TXT, MUTED, RULE, DATA = '#202124', '#6B7280', '#D9DEE5', '#285F8F'
TYPE = dict(title=15, head=7.5, body=8.5, note=8, small=7)

# name -> (folder, figure, csv, value column, unit, higher_is, what it means)
# `what it means` states only what was measured. Interpretive lines ("a low
# value is a weak interaction") were removed: they were inference, not data.
PANELS = [
    ('rmsd', 'RMSD', 'rmsd.svg', 'rmsd.csv', 'rmsd_A', C.ANG, None,
     None),
    ('rmsf', 'RMSF', 'rmsf.svg', 'rmsf.csv', 'rmsf_A', C.ANG, None,
     "Per-residue C-alpha fluctuation about the mean structure."),
    ('rg', 'Radius of Gyration', 'rg.svg', 'rg.csv', 'rg_A', C.ANG, None,
     "Mass-weighted radius of gyration of the protein over the sampled frames."),
    ('ligand_rmsd', 'Ligand RMSD', 'ligand_rmsd.svg', 'ligand_rmsd.csv',
     'ligand_rmsd_A', C.ANG, None,
     "Ligand heavy-atom RMSD in the protein frame; combines translation, "
     "rotation and internal change."),
    ('ligand_rmsd_internal', 'Ligand Internal RMSD', 'ligand_internal_rmsd.svg',
     'ligand_internal_rmsd.csv', 'internal_rmsd_A', C.ANG, None,
     "Ligand heavy-atom RMSD after fitting each frame onto the ligand itself, "
     "so translation and rotation are removed."),
    ('hbond', 'Hydrogen Bonds', 'hbond.svg', 'hbond.csv', 'occupancy_pct',
     '%', True,
     "Protein-ligand hydrogen bonds. Occupancy is the fraction of analysed "
     "frames in which the donor-acceptor criterion holds."),
    ('contact', 'Contacts', 'contact.svg', 'contact.csv', 'occupancy_pct',
     '%', True,
     "Protein residues with a heavy atom within the contact cutoff of the "
     "ligand, as a fraction of analysed frames."),
    ('sasa', 'SASA', 'sasa.svg', 'sasa.csv', 'sasa_nm2', 'nm^2', None,
     "Solvent-accessible surface area, a geometric quantity computed over the "
     "sampled frames."),
    ('density', 'Density', 'density.svg', 'density.csv', 'density_g_cm3',
     'g/cm^3', None,
     "Total mass per unit volume of the box over the sampled frames. "
     "Reference line at 0.997 g/cm³ (experimental water, 25 °C) is for scale only."),
    ('pca', 'PCA', 'pca.svg', 'pca_eigenvalues.csv', 'variance_pct', '%', True,
     "Variance explained by each principal component, over the frames actually "
     "sampled."),
]


def read_csv(path):
    if not os.path.exists(path):
        return None
    try:
        with open(path) as f:
            return list(csv.DictReader(f))
    except Exception:
        return None


def find_dir(root, folder, figfile=None):
    """Locate the directory holding an analysis.

    Analyses normally live in <root>/<folder>/, with <root> itself as a
    fallback. The figure filename is checked rather than assuming it matches
    the folder name: ligand_rmsd_internal writes ligand_internal_rmsd.svg, and
    assuming otherwise silently dropped that page from the report.
    """
    probes = [figfile] if figfile else [folder + '.svg']
    for cand in (os.path.join(root, folder), root):
        for probe in probes:
            if probe and os.path.exists(os.path.join(cand, probe)):
                return cand
    return None



def svg_aspect(path):
    """Width/height ratio of an SVG, from its width/height attributes.

    The lookbehind stops the pattern matching inside "stroke-width=" or
    "marker-width=", whose value is unrelated to the canvas size and gave a
    wrong aspect ratio whenever such an attribute appeared first.
    """
    try:
        head = open(path, 'r', errors='ignore').read(4000)
        w = re.search(r'(?<![-\w])width="([\d.]+)(pt|mm|cm|in)?"', head)
        h = re.search(r'(?<![-\w])height="([\d.]+)(pt|mm|cm|in)?"', head)
        if not (w and h):
            vb = re.search(r'viewBox="[\d.-]+ [\d.-]+ ([\d.]+) ([\d.]+)"', head)
            if not vb:
                return None
            return float(vb.group(1)) / float(vb.group(2))
        unit = {'pt': 1.0, 'mm': 2.8346, 'cm': 28.346, 'in': 72.0}
        fw = float(w.group(1)) * unit.get(w.group(2) or 'pt', 1.0)
        fh = float(h.group(1)) * unit.get(h.group(2) or 'pt', 1.0)
        return fw / fh if fh else None
    except Exception as e:
        print(f'  ! svg_aspect: could not read {os.path.basename(path)} '
              f'({type(e).__name__}); using a default aspect ratio')
        return None

def stat_line(values, col, folder=None):
    """One summary line for an analysis page.

    Precision follows mdcore.fmt_value (magnitude and spread), so a small but
    real change is not rounded away. For an occupancy table the mean is over
    residues or pairs, NOT over frames, and it is labelled that way: the old
    "mean 4.33" on the H-bond page read as "4.33 H-bonds per frame" when it is
    really the mean occupancy of the 15 detected pairs.
    """
    import numpy as np
    v = np.asarray(values, float)
    if v.size == 0:
        return 'no data'
    if folder == 'pca' or col == 'variance_pct':
        return (f"PC1 {v[0]:.1f}%   PC1-{v.size} {v.sum():.1f}%   "
                f"shares of one total, not independent measurements")
    s = C.summary(v, 'x', scale=1.0)
    if s['n'] == 0:
        return 'no data'
    scale = max(abs(s['max']), abs(s['min']), 1e-12)
    spread = s['max'] - s['min']
    f = lambda x: C.fmt_value(x, scale, spread)
    if folder in ('hbond', 'contact'):
        kind = 'pairs' if folder == 'hbond' else 'residues'
        return (f"top 10 of {v.size} {kind}: "
                f"mean {f(s['mean'])} · SD {f(s['sd'])} · "
                f"min {f(s['min'])} · max {f(s['max'])}")
    return (f"mean {f(s['mean'])} · SD {f(s['sd'])} · min {f(s['min'])} · "
            f"max {f(s['max'])} · independent frames {s['ess']:.0f} of {s['n']}")


def _same_number(a, b):
    """True when two cells are the same number (index vs residue number)."""
    try:
        return abs(float(a) - float(b)) < 1e-9
    except (TypeError, ValueError):
        return str(a) == str(b)


def extreme_table(rows, col, label_col, unit, n=5, is_timeseries=False,
                  header=None):
    """Head and tail of a table, as a compact two-column listing.

    For a per-entity table (residues, pairs, components) this is the 5 highest
    and 5 lowest values. For a time series there is no meaningful "highest
    residue", so the first 5 and last 5 frames are shown instead.

    The unit is stated once in the header, not on every row. A cumulative index
    is shown only when it differs from the residue number: for a single chain,
    or the first chain, the two are equal and the index added nothing.
    """
    name_col = 'resname' if rows and 'resname' in rows[0] else None
    idx_col = 'index' if rows and 'index' in rows[0] else None
    chain_col = 'chain' if rows and 'chain' in rows[0] else None
    multi_chain = bool(chain_col) and len({r.get(chain_col) for r in rows}) > 1
    is_component = (label_col == 'component')
    pairs = []
    for r in rows:
        try:
            if is_component:
                # Match the figure, which labels these PC1..PC4, not 1..4.
                lab = f"PC{r[label_col]}"
            elif name_col:
                lab = f"{r.get(name_col, '')}{r[label_col]}"
            else:
                lab = r[label_col]
            if multi_chain:
                lab = f"{r.get(chain_col, '?')}:{lab}"
            idx = r.get(idx_col) if idx_col else None
            if idx_col and not _same_number(idx, r.get(label_col)):
                lab = f"{lab} (idx {idx})"
            pairs.append((lab, float(r[col])))
        except (KeyError, TypeError, ValueError):
            continue
    if not pairs:
        return None

    vv = [v for _, v in pairs]
    scale = max(abs(min(vv)), abs(max(vv)), 1e-12)
    spread = max(vv) - min(vv)
    fv = lambda x: C.fmt_value(x, scale, spread)
    first = {'time_ns': 'time', 'step': 'frame', 'pair': 'pair',
             'component': 'component'}.get(label_col, 'residue')
    lines = [(first, header or f'value ({unit})')]

    if is_timeseries:
        total = len(pairs)
        for name, v in pairs[:n]:
            lines.append((f'{float(name):.2f} ns', fv(v)))
        lines.append(('_RULE_', ''))
        for name, v in pairs[-n:]:
            lines.append((f'{float(name):.2f} ns', fv(v)))
        return lines

    pairs.sort(key=lambda x: x[1])
    if len(pairs) <= 2 * n:
        lines.append((f'ALL {len(pairs)} (high to low)', ''))
        for name, v in pairs[::-1]:
            lines.append((str(name)[:34], fv(v)))
        return lines
    lines.append((f'LOWEST {n}', ''))
    for name, v in pairs[:n]:
        lines.append((str(name)[:34], fv(v)))
    lines.append((f'HIGHEST {n}', ''))
    for name, v in pairs[-n:][::-1]:
        lines.append((str(name)[:34], fv(v)))
    return lines


def _isnum(s):
    """True for a cell that should be right-aligned (a number)."""
    try:
        float(str(s).replace('*', ''))
        return True
    except (TypeError, ValueError):
        return False


def draw_table(ax, lines, x=0.0, y=0.5, fontsize=7.8, gap=0.42):
    """Draw a compact two-column table: label left, number right.

    The column pitch is computed from the content, not guessed: matplotlib
    places text in POINTS but the table sits in axes fractions, so a fixed
    fraction only works for one figure size, font size and label length. The
    header row is bold; every other row, including the LOWEST/HIGHEST block
    labels, is regular. Numeric cells are right-aligned, labels left-aligned.
    """
    n = len(lines)
    if not n:
        return 0
    ncol = max(len(r) for r in lines)
    widths = [0] * ncol
    for r in lines:
        for j, cell in enumerate(r):
            widths[j] = max(widths[j], len(str(cell)))
    xs, acc = [], 0
    for j in range(ncol):
        xs.append(acc)
        acc += widths[j] + 2          # a small gap between columns
    total = max(acc, 1)
    xs = [v / total for v in xs]

    bbox = ax.get_position()
    axes_h_in = bbox.height * ax.figure.get_figheight()
    if axes_h_in <= 0:
        axes_h_in = 1.0
    row_h_in = (fontsize * (1.0 + gap)) / 72.0
    row_h = row_h_in / axes_h_in

    y0 = 1.0 - row_h / 2
    for i, row in enumerate(lines):
        yy = y0 - i * row_h
        if yy < -row_h:
            break                      # ran out of room; drop the rest
        head = (i == 0)
        # A rule row is rendered as a thin horizontal line, not text.
        if row and str(row[0]) == '_RULE_':
            ax.plot([x, x + 1.0], [yy, yy], color=RULE, lw=0.4,
                    transform=ax.transAxes, clip_on=False)
            continue
        for j, cell in enumerate(row):
            if not str(cell):
                continue
            if _isnum(cell):
                ax.text(x + xs[j] + widths[j] / total, yy, str(cell),
                        fontsize=fontsize, family='monospace',
                        weight='normal',
                        color=TXT if head else MUTED,
                        va='center', ha='right')
            else:
                ax.text(x + xs[j], yy, str(cell), fontsize=fontsize,
                        family='sans-serif',
                        weight='normal',
                        color=TXT if head else MUTED,
                        va='center', ha='left')
    return n



# Frame 0 is dropped from EVERY time series, not only the RMSD family. The RMSD
# family uses frame 0 as the superposition reference (its value is zero by
# construction); for Rg, SASA, density and the PC1 projection it is the initial
# frame. Excluding it uniformly keeps the same frame count on every timeline
# page, which the earlier split (100 here, 99 there) did not.
REFERENCE_RMSD = {'rmsd', 'ligand_rmsd', 'ligand_rmsd_internal'}
TIME_COLS = ('time_ns', 'step')


def _first_frame_is_zero(rows):
    """True when the first row carries time/step 0, i.e. frame 0 is present."""
    if not rows:
        return False
    for c in TIME_COLS:
        if c in rows[0]:
            try:
                return float(rows[0][c]) == 0.0
            except (TypeError, ValueError):
                return False
    return False

# Thresholds for the head/tail comparison, in units of the WHOLE-series SD.
# Defined once and read by series_status(), overview_rows(), trend_note() and
# the overview legend, so the four can never drift apart. Overridable on the
# command line (--flat-sd / --trend-sd) and the window on --window.
FLAT_SD = float(RC.get('report.flat_sd'))    # |tail-head| < this SD -> plateaued
TREND_SD = float(RC.get('report.trend_sd'))  # |tail-head| >= this SD -> rising/falling
WINDOW = float(RC.get('report.window'))      # head/tail window as a fraction
MIN_WINDOW_FRAMES = 10   # below this, a "20% window" is under two frames
DEFAULT_ASPECT = 1.6     # used when an SVG has no readable size
PAGE_W, PAGE_H = 8.27, 11.69   # A4 portrait, inches
MARGIN = 0.075                 # equal left/right margin (fraction of page width)


def _unit_suffix(unit):
    """Suffix that puts the unit on a bare number (' A', 'nm^2', '%')."""
    if not unit:
        return ''
    return '%' if unit == '%' else f' {unit}'


def _wrap(text, width, max_lines=None):
    """Wrap to `width` characters; optionally cap the number of lines."""
    import textwrap
    lines = textwrap.wrap(text, width) or ['']
    if max_lines and len(lines) > max_lines:
        lines = lines[:max_lines]
        lines[-1] = lines[-1].rstrip(' .,;') + ' ...'
    return '\n'.join(lines)


def _block(fig, x, y_top, text, width, fontsize, color, max_lines=None,
           linespacing=1.45):
    """Draw wrapped text top-down; return the y JUST BELOW the last line.

    The height is derived from the number of wrapped lines, so the next block is
    placed under this one without guessing how tall it turned out to be.
    """
    body = _wrap(text, width, max_lines)
    n = body.count('\n') + 1
    fig.text(x, y_top, body, fontsize=fontsize, color=color,
             family=C.FONT['family'], va='top', linespacing=linespacing)
    return y_top - n * fontsize * linespacing / 72.0 / PAGE_H


def _values(rows, col, folder):
    """Numeric values for one analysis, with frame 0 dropped from time series."""
    vals = []
    for r in rows or []:
        try:
            vals.append(float(r[col]))
        except (KeyError, TypeError, ValueError):
            pass
    # One rule for every timeline: frame 0 is excluded. For the RMSD family it is
    # the reference (zero by construction); elsewhere it is the initial frame.
    if vals and _first_frame_is_zero(rows):
        vals = vals[1:]
    elif folder in REFERENCE_RMSD and vals and vals[0] == 0.0:
        vals = vals[1:]
    return vals


def _series_rows(rows, col, folder):
    """Rows for a time series, dropping frame 0 exactly as _values does."""
    if rows and _first_frame_is_zero(rows):
        return rows[1:]
    if folder in REFERENCE_RMSD and rows:
        try:
            if float(rows[0][col]) == 0.0:
                return rows[1:]
        except (KeyError, TypeError, ValueError):
            pass
    return rows


def series_status(vals, window=WINDOW, flat_sd=FLAT_SD, trend_sd=TREND_SD,
                  min_n=MIN_WINDOW_FRAMES):
    """Head/tail description of one time series, in a single place.

    head and tail are the means of the first and last `window` fraction of the
    run. `status` is `plateaued` (|diff| < flat_sd SD), `small shift` (between)
    or `rising`/`falling` (|diff| >= trend_sd SD), judged against the
    whole-series SD.

    Returns None when there are fewer than `min_n` frames: with a single frame
    in each window there is no window to average, and a status would be noise.
    The arrays handed in are in time order (the analyses write them in frame
    order), so first and last are the start and end of the run.
    """
    import numpy as np
    v = np.asarray(vals, float)
    v = v[np.isfinite(v)]
    n = v.size
    if n < max(min_n, 2):
        return None
    mean = float(v.mean())
    sd = float(v.std(ddof=1))
    k = max(1, int(round(n * window)))
    head = float(v[:k].mean())
    tail = float(v[-k:].mean())
    delta = tail - head
    scale = max(abs(float(v.min())), abs(float(v.max())), 1e-12)
    if sd <= 0 or abs(delta) < flat_sd * sd:
        status = 'plateaued'
    elif abs(delta) >= trend_sd * sd:
        status = 'rising' if delta > 0 else 'falling'
    else:
        status = 'small shift'
    mult = abs(delta) / sd if sd > 0 else 0.0
    # How many frames in each window are actually independent. The window holds
    # ~20% of the frames, but on a correlated trajectory only a few of those
    # carry new information, so a status built from ~20 frames can rest on a
    # handful of samples. This is reported, not hidden.
    # Rounded to whole frames, because that is what the note and the overview
    # print. Judging the flag on the unrounded value let a window of 4.6 frames
    # read as "5" yet still be marked weak, so the flag contradicted its own
    # stated rule ("under 5").
    ess_head = int(round(C.ess_tau(v[:k])[0]))
    ess_tail = int(round(C.ess_tau(v[-k:])[0]))
    weak = min(ess_head, ess_tail) < 5
    # Whether |delta| sits close to a decision boundary, so a small change in
    # the input could flip the status. Density is the usual case: 0.0005 against
    # an SD of 0.0016 is 0.31 SD, just past the 0.30 cut.
    near = (abs(mult - flat_sd) < 0.1) or (abs(mult - trend_sd) < 0.1)
    return dict(mean=mean, sd=sd, head=head, tail=tail, delta=delta,
                status=status, scale=scale, n=n, k=k, mult=mult,
                ess_head=ess_head, ess_tail=ess_tail, weak=weak, near=near)


def _fmt(x, scale, spread=None):
    """Decimal places set by the size and spread of the series."""
    return C.fmt_value(x, scale, spread)


def _pca_projection(d):
    """PC1 projection series from pca_projection.csv, in Angstrom, or None.

    The CSV stores PC1_nm (nm). pca.py plots proj*10 in Angstrom, so it is
    converted here too: the overview and the PCA figure then quote the same
    number in the same unit. The eigenvalue table is a set of shares with no
    time axis, but PC1 itself is a projection along the run and can drift.
    """
    proj = read_csv(os.path.join(d, 'pca_projection.csv')) if d else None
    if not proj or 'PC1_nm' not in proj[0]:
        return None
    if _first_frame_is_zero(proj):
        proj = proj[1:]                    # same frame-0 rule as every series
    try:
        return [float(r['PC1_nm']) * 10.0 for r in proj
                if r.get('PC1_nm') not in (None, '')]
    except (KeyError, TypeError, ValueError):
        return None


def overview_rows(found, window=WINDOW, flat_sd=FLAT_SD, trend_sd=TREND_SD):
    """One row per analysis.

    Time-series rows use series_status(), the same window and thresholds the
    analysis page uses, so the two pages cannot disagree.
    """
    out = []
    for folder, label, figpath, rows, col, unit, higher, note, d in found:
        vals = _values(rows, col, folder)
        if len(vals) < 2:
            out.append((label, '-', '-', 'not computed', ''))
            continue
        scale = max(abs(min(vals)), abs(max(vals)))
        spread = max(vals) - min(vals)
        is_ts = bool(rows) and ('time_ns' in rows[0] or 'step' in rows[0])

        # Principal-component variances are shares of one total, not
        # independent measurements; a mean and SD of them is meaningless. Show
        # the PC1 share, and give PCA a head-to-tail status from the PC1
        # projection when that time series exists.
        if folder == 'pca':
            pc1 = vals[0]
            pv = _pca_projection(d)
            st = series_status(pv, window, flat_sd, trend_sd) if pv else None
            if st is not None:
                h = C.fmt_value(st['head'], st['scale'])
                t = C.fmt_value(st['tail'], st['scale'])
                chg = f"PC1 {pc1:.1f}%; proj {h} -> {t} {C.ANG}"
                flags = [n for n, on in (('weak', st['weak']),
                                         ('near', st['near'])) if on]
                status = st['status'] + (
                    f" ({', '.join(flags)})" if flags else '')
                out.append((label, '-', '-', chg, status))
            else:
                out.append((label, '-', '-', f'PC1 {pc1:.1f}% of variance',
                            'per-entity'))
            continue

        if is_ts:
            st = series_status(vals, window, flat_sd, trend_sd)
            if st is None:
                out.append((label, '-', '-',
                            f'{_fmt(min(vals), scale, spread)} .. '
                            f'{_fmt(max(vals), scale, spread)}', 'too few frames'))
                continue
            change = f"{_fmt(st['head'], scale, spread)} -> {_fmt(st['tail'], scale, spread)}"
            flags = []
            if st['weak']:
                flags.append('weak')
            if st['near']:
                flags.append('near')
            status = st['status'] + (f" ({', '.join(flags)})" if flags else '')
            out.append((label, _fmt(st['mean'], scale, spread),
                        _fmt(st['sd'], scale, spread), change, status))
        else:
            change = f"{_fmt(min(vals), scale, spread)} .. {_fmt(max(vals), scale, spread)}"
            out.append((label, '-', '-', change, 'per-entity'))
    return out


def svg_to_pdf_page(svg_path):
    """Convert an SVG to a one-page vector PDF and return its page object."""
    import re
    txt = open(svg_path).read()
    # Drop the figure's own (white) background so the overlay does not hide
    # the page underneath it.
    txt = re.sub(r'<g id="patch_1">.*?</g>\s*', '', txt, count=1, flags=re.DOTALL)
    txt = re.sub(r'<g id="patch_2">.*?</g>\s*', '', txt, count=1, flags=re.DOTALL)
    svg_tmp = tempfile.NamedTemporaryFile(suffix='.svg', delete=False, mode='w')
    svg_tmp.write(txt)
    svg_tmp.close()
    pdf_tmp = svg_tmp.name.replace('.svg', '.pdf')
    cairosvg.svg2pdf(url=svg_tmp.name, write_to=pdf_tmp)
    os.unlink(svg_tmp.name)
    return pdf_tmp, PdfReader(pdf_tmp).pages[0]


def draw_analysis_page_rl(out_path, label, svg_path, stat, table_lines, note, indicator,
                         page_num=None, total_pages=None, run_info=None):
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.colors import HexColor
    from reportlab.pdfgen import canvas
    from reportlab.graphics import renderPDF
    from reportlab.lib.utils import simpleSplit
    from svglib.svglib import svg2rlg

    TXT = HexColor('#222222'); MUTED = HexColor('#777777'); RULE = HexColor('#BBBBBB')
    W, H = A4

    c = canvas.Canvas(out_path, pagesize=A4)
    M = 0.075
    x0, full = M * W, (1 - 2 * M) * W

    c.setFillColor(TXT); c.setFont('DVB', 15)
    if page_num:
        c.setFillColor(HexColor('#285F8F')); c.setFont('DV', 9)
        c.drawString(x0, 0.955 * H - 15, f'{page_num:02d}  \u2014')
        tw = c.stringWidth(f'{page_num:02d}  \u2014  ', 'DV', 9)
        c.setFillColor(TXT); c.setFont('DVB', 15)
        c.drawString(x0 + tw, 0.955 * H - 15, label.upper())
    else:
        c.drawString(x0, 0.955 * H - 15, label.upper())
    c.setStrokeColor(HexColor('#285F8F')); c.setLineWidth(0.6)
    c.line(x0, 0.935 * H, x0 + full, 0.935 * H)

    # run info line
    if run_info:
        c.setFont('DV', 7); c.setFillColor(MUTED)
        c.drawString(x0, 0.920 * H, run_info)

    d = svg2rlg(svg_path)
    box_w, box_h = 0.92 * W, 0.45 * H
    sc = min(box_w / d.width, box_h / d.height)
    d.scale(sc, sc)
    fx = (W - box_w) / 2 + (box_w - d.width * sc) / 2
    fy = 0.420 * H + (box_h - d.height * sc) / 2
    c.setStrokeColor(HexColor('#D9DEE5')); c.setLineWidth(0.5)
    c.rect((W - box_w) / 2, 0.420 * H, box_w, box_h, stroke=1, fill=0)
    renderPDF.draw(d, c, fx, fy)

    c.setFillColor(TXT); c.setFont('DVB', 8.0)
    c.drawString(x0, 0.410 * H, stat)

    tx_w = 0.40 * W
    row = 16.0
    top = 0.330 * H
    for i, (a, b) in enumerate(table_lines):
        y = top - i * row
        if y < 0.085 * H:
            break
        if str(a) == '_RULE_':
            c.setStrokeColor(RULE); c.setLineWidth(0.4)
            c.line(x0, y + 4, x0 + tx_w, y + 4)
            continue
        bold = (i == 0)
        c.setFont('DVB' if bold else 'DV', 7.8)
        c.setFillColor(TXT if bold else MUTED)
        c.drawString(x0, y, str(a))
        c.drawRightString(x0 + tx_w, y, str(b))

    nx = 0.535 * W
    c.setFont('DV', 7.5); c.setFillColor(HexColor('#285F8F'))
    c.drawString(nx, 0.330 * H, 'WHAT THIS MEANS')
    c.setFont('DV', 8.5); c.setFillColor(HexColor('#202124'))
    lines = simpleSplit(note, 'DV', 8.5, (1 - M) * W - nx)
    for i, ln in enumerate(lines):
        c.drawString(nx, 0.315 * H - i * 14.4, ln)

    c.setFont('DV', 7); c.setFillColor(MUTED)
    c.drawString(x0, 0.040 * H, indicator)
    c.drawRightString(x0 + full, 0.040 * H,
                      f'Page {page_num} of {total_pages}' if page_num and total_pages else '')
    c.showPage()
    c.save()
    return out_path

    c.save()
    return out_path


def draw_contact_sheet(out_path, found):
    """One page with all figures in a 2-column grid."""
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.colors import HexColor
    from reportlab.pdfgen import canvas
    from reportlab.graphics import renderPDF
    from svglib.svglib import svg2rlg

    TXT = HexColor('#202124'); MUTED = HexColor('#6B7280'); RULE = HexColor('#D9DEE5')
    W, H = A4
    M = 0.06
    x0, full = M * W, (1 - 2 * M) * W

    c = canvas.Canvas(out_path, pagesize=A4)
    c.setFillColor(TXT); c.setFont('DVB', 15)
    c.drawString(x0, 0.955 * H - 15, 'FIGURE OVERVIEW')
    # (no rule line — keeps the overview page clean)

    cols, rows = 2, 6
    cell_w = full / cols
    cell_h = 0.94 * H / rows
    gap = 1

    for idx, (folder, label, figpath, *_rest) in enumerate(found):
        col = idx % cols
        row = idx // cols
        cx = x0 + col * cell_w
        top_y = 0.93 * H - row * cell_h
        box_w = cell_w - 2 * gap
        box_h = cell_h - 2 * gap - 10
        c.setStrokeColor(HexColor('#D9DEE5')); c.setLineWidth(0.4)
        c.rect(cx + gap, top_y - cell_h + gap + 10, box_w, box_h, stroke=1, fill=0)
        try:
            d = svg2rlg(figpath)
            sc = min(box_w / d.width, box_h / d.height)
            d.scale(sc, sc)
            fx = cx + (cell_w - d.width * sc) / 2
            fy = (top_y - cell_h + gap) + (box_h - d.height * sc) / 2 + 10
            renderPDF.draw(d, c, fx, fy)
        except Exception:
            pass
        c.setFont('DV', 7); c.setFillColor(MUTED)
        c.drawCentredString(cx + cell_w / 2, top_y - cell_h + 3, label)

    c.showPage()
    c.save()
    return out_path


def build_report(root, out_pdf, title=None, trajectory=None, topology=None,
                 meta_lines=None, window=WINDOW, flat_sd=FLAT_SD, trend_sd=TREND_SD,
                 indicator_style=indicator.DEFAULT_STYLE, ligand=None, stride=None):
    found = []
    for folder, label, fig, csvname, col, unit, higher, note in PANELS:
        d = find_dir(root, folder, fig)
        if d is None:
            continue
        figpath = os.path.join(d, fig)
        if not os.path.exists(figpath):
            continue
        rows = read_csv(os.path.join(d, csvname))
        found.append((folder, label, figpath, rows, col, unit, higher, note, d))

    # One missing list, computed once, reused by the cover and the overview.
    missing = [lab for folder, lab, fig, *_ in PANELS
               if folder not in {f[0] for f in found}]
    if missing:
        print('  not computed:')
        for m in missing:
            print(f'    · {m}')
    if not found:
        print('  ! no analysis outputs found in', root, '- no PDF written')
        return None
    if cairosvg is None:
        raise SystemExit('  x cairosvg is required to embed the SVG figures.\n'
                         '    install it into the same environment, e.g.\n'
                         '    pip install cairosvg')

    # One timestamp for the whole report, fixed at the start, so every page and
    # the cover agree. Using datetime.now() per page let the pages differ by a
    # minute on a long report.
    stamp = datetime.now().strftime('%Y-%m-%d %H:%M')

    ACCENT = C.ACCENT
    PAGE_W, PAGE_H = 8.27, 11.69
    M = 0.06                      # side margin

    def rule(fig, y, x0=M, x1=1 - M, color=None, lw=0.9):
        fig.lines.append(plt.Line2D([x0, x1], [y, y], transform=fig.transFigure,
                                    color=color or C.THEME['grid'], lw=lw))

    def panel(fig, rect, face):
        ax = fig.add_axes(rect)
        ax.set_facecolor(face)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        return ax

    with PdfPages(out_pdf) as pdf:
        # ---------------------------------------------------- cover
        fig = plt.figure(figsize=(PAGE_W, PAGE_H))
        fig.patch.set_facecolor(C.THEME['bg'])

        fig.text(0.5, 0.80, 'MOLECULAR DYNAMICS', ha='center', va='center',
                 fontsize=25, weight='bold', color=C.THEME['fg'],
                 family='sans-serif')
        fig.text(0.5, 0.755, 'POST-SIMULATION ANALYSIS', ha='center',
                 va='center', fontsize=12, color=C.THEME['secondary'],
                 family='sans-serif')
        rule(fig, 0.715, 0.36, 0.64, ACCENT, 1.2)

        info = []
        if title:
            info.append(('title', title))
        if trajectory:
            info.append(('trajectory', os.path.basename(trajectory)))
        if topology:
            info.append(('topology', os.path.basename(topology)))
        if ligand:
            info.append(('ligand', ligand))
        ts = next((f[3] for f in found if f[3] and 'time_ns' in f[3][0]), None)
        if ts:
            ts = _series_rows(ts, 'time_ns', '')   # one rule: frame 0 dropped
            try:
                t0 = float(ts[0]['time_ns'])
                t1 = float(ts[-1]['time_ns'])
                info.append(('frames', f"{len(ts)}  ({t0:.2f}-{t1:.2f} ns)"))
            except (KeyError, TypeError, ValueError):
                info.append(('frames', str(len(ts))))
        info.append(('frame 0', 'excluded from every time series'))
        if stride:
            info.append(('stride', str(stride)))
        info.append(('window', f"first / last {window * 100:.0f}%"))
        info.append(('thresholds', f"flat < {flat_sd:g} SD, trend >= {trend_sd:g} SD"))
        info.append(('analyses', str(len(found))))
        info.append(('generated', stamp))
        if missing:
            info.append(('missing', ', '.join(missing)))
        for line in (meta_lines or []):
            info.append(('', line))

        ax = panel(fig, [M, 0.42, 1 - 2 * M, 0.235], C.THEME['plot'])
        pitch = 0.90 / max(len(info), 1)
        for i, (k, v) in enumerate(info):
            yy = 0.90 - i * pitch
            if k:
                ax.text(0.04, yy, k, fontsize=8, family='sans-serif',
                        color=C.THEME['secondary'], va='center',
                        weight='bold')
                ax.text(0.30, yy, v, fontsize=8, family='sans-serif',
                        color=C.THEME['fg'], va='center')
            else:
                ax.text(0.04, yy, v, fontsize=8, family='sans-serif',
                        color=C.THEME['fg'], va='center')

        fig.text(0.5, 0.16,
                 'Measurements only. This report does not establish equilibration,\n'
                 'binding affinity, or biological mechanism.',
                 ha='center', fontsize=8, style='italic',
                 color=C.THEME['secondary'], linespacing=1.7)
        pdf.savefig(fig, facecolor=C.THEME['bg']); plt.close(fig)

        # ---------------------------------------------------- overview
        ov = overview_rows(found, window, flat_sd, trend_sd)

        # Cross-analysis note: ligand RMSD vs internal RMSD. Both are present
        # for a ligand run, and together they say whether the motion is the
        # whole ligand in the protein frame or a change of shape.
        cross = None
        lr = next((f for f in found if f[0] == 'ligand_rmsd'), None)
        li = next((f for f in found if f[0] == 'ligand_rmsd_internal'), None)
        if lr and li:
            a = _values(lr[3], lr[4], 'ligand_rmsd')
            b = _values(li[3], li[4], 'ligand_rmsd_internal')
            if a and b:
                am, bm = sum(a) / len(a), sum(b) / len(b)
                sa = max(abs(max(a)), abs(min(a)))
                sb = max(abs(max(b)), abs(min(b)))
                cross = (f"Ligand RMSD mean {C.fmt_value(am, sa)} {C.ANG}; ligand "
                         f"internal RMSD mean {C.fmt_value(bm, sb)} {C.ANG}.")

        fig = plt.figure(figsize=(PAGE_W, PAGE_H))
        fig.patch.set_facecolor(C.THEME['bg'])
        fig.text(M, 0.96, 'OVERVIEW', fontsize=17, weight='bold',
                 color=C.THEME['fg'], va='top', family='sans-serif')
        rule(fig, 0.938, M, 1 - M, ACCENT, 1.2)

        intro = (
            f"One row per analysis. Head and tail are the mean of the first and "
            f"last {window * 100:.0f}% of the run, the same window the analysis "
            f"pages use. A change of at least {trend_sd:g} whole-series SD is "
            f"rising or falling, under {flat_sd:g} SD is plateaued, and between "
            f"the two is a small shift. Frame 0 is excluded from every time "
            f"series (it is the reference for the RMSD family and the initial "
            f"frame for the others). ESS (effective sample size) is the "
            f"independent-frame count after correcting for autocorrelation. A "
            f"status describes the sampled window only; it is not evidence of "
            f"equilibration.")
        fig.text(M, 0.925, _wrap(intro, 96), fontsize=7.5,
                 color=C.THEME['secondary'], va='top', linespacing=1.45)

        ax = fig.add_axes([M, 0.13, 1 - 2 * M, 0.69])
        ax.axis('off')
        hdr = ['analysis', 'mean', 'SD', 'head -> tail', 'status']
        widths = [0.24, 0.09, 0.09, 0.34, 0.24]
        xs = [sum(widths[:j]) for j in range(len(widths))]
        for h, x in zip(hdr, xs):
            ax.text(x, 1.0, h.upper(), transform=ax.transAxes, fontsize=7.5,
                    family='sans-serif', weight='bold', color=C.THEME['fg'],
                    va='top')
        row_h = min(0.055, 0.86 / max(len(ov) + 1, 1))
        for i, row in enumerate(ov):
            y = 0.93 - i * row_h
            if y < 0.24:
                break
            # thin row separator
            ax.plot([0, 1], [y - row_h * 0.5, y - row_h * 0.5],
                    transform=ax.transAxes, color=C.THEME['grid'],
                    linewidth=0.4, clip_on=False)
            for j, cell in enumerate(row):
                col = TXT
                if cell.startswith(('rising', 'falling')):
                    col = TXT
                elif cell == 'plateaued':
                    col = '#3F7D5A'
                elif 'weak' in cell:
                    col = '#B07A2B'
                elif cell.startswith(('not computed', 'per-entity', 'small shift',
                                      'too few frames')):
                    col = MUTED
                fam = 'monospace' if _isnum(cell) else 'sans-serif'
                ax.text(xs[j], y, str(cell), transform=ax.transAxes,
                        fontsize=8, family=fam, color=col, va='top')

        key_lines = [
            'Trend: >=1 SD = rising/falling; <0.3 SD = plateaued; otherwise small shift.',
            'Weak: <5 independent frames per window.',
            'Per-entity: distribution rather than a time trend; PCA uses its PC1 projection as a time series.',
            'Drift: |head - tail| / SD.',
        ]
        ax.text(0.0, 0.205, 'KEY', transform=ax.transAxes, fontsize=7.5,
                weight='bold', color=C.ACCENT, va='bottom')
        for i, txt in enumerate(key_lines):
            ax.text(0.0, 0.205 - 0.035 * (i + 1), txt,
                    transform=ax.transAxes, fontsize=7,
                    color=C.THEME['secondary'], va='top')
        if cross:
            ax.text(0.0, 0.030, cross, transform=ax.transAxes, fontsize=6.9,
                    family='sans-serif', color=C.THEME['secondary'], va='bottom')
        if missing:
            ax.text(0.0, -0.045, 'Not computed: ' + ', '.join(missing) + '.',
                    transform=ax.transAxes, fontsize=6.9, family='sans-serif',
                    color=C.THEME['secondary'], va='top', style='italic')
        fig.text(M, 0.015, 'Measurements only. This report does not establish '
                 'equilibration, binding affinity, or biological mechanism.',
                 fontsize=7.5, style='italic', color=C.THEME['secondary'],
                 ha='left')

        pdf.savefig(fig, facecolor=C.THEME['bg']); plt.close(fig)

    # ---------------------------------------------------- analysis pages
    # Written with ReportLab so the vector figure and the text share one
    # content stream (no Form XObject), keeping the text layer intact.
    # contact sheet: all figures in a grid, placed after the overview
    contact_pdf = os.path.join(tempfile.gettempdir(), 'contact_sheet.pdf')
    draw_contact_sheet(contact_pdf, found)

    analysis_pdfs = []
    for i, (folder, label, figpath, rows, col, unit, higher, note, d) in enumerate(found):
        vals = _values(rows, col, folder)
        label_col = None
        for cand in ('pair', 'protein', 'residue', 'resnum', 'index',
                     'time_ns', 'component', 'step'):
            if rows and cand in rows[0]:
                label_col = cand
                break
        table_lines = None
        if rows and label_col:
            is_ts = label_col in ('time_ns', 'step')
            trows = _series_rows(rows, col, folder) if is_ts else rows
            tbl_head = 'variance (%)' if folder == 'pca' else None
            table_lines = extreme_table(trows, col, label_col, unit,
                                        is_timeseries=is_ts, header=tbl_head)
        if table_lines is None:
            table_lines = []
        tn = trend_note(col, rows, folder, label_col, window, flat_sd,
                        trend_sd, d)
        tn = f'{note} {tn}' if (note and tn) else (tn or note)
        if tn is None:
            tn = ''
        ind = indicator_for(folder, rows, vals, window, flat_sd, trend_sd)
        indicator_text = ind[1] if ind else ''
        stat = stat_line(vals, col, folder) if vals else ''
        ts = next((f[3] for f in found if f[3] and 'time_ns' in f[3][0]), None)
        frames_str = ''
        if ts:
            try:
                t0 = float(ts[0]['time_ns'])
                t1 = float(ts[-1]['time_ns'])
                frames_str = f'{len(ts)} frames  \u00b7  {t0:.2f}\u2013{t1:.2f} ns'
            except (KeyError, TypeError, ValueError):
                frames_str = f'{len(ts)} frames'
        run_info = '  \u00b7  '.join(x for x in (title or 'analysis', os.path.basename(trajectory or ''), ligand or '', frames_str) if x)
        tmp_pdf = os.path.join(tempfile.gettempdir(),
                               f'analysis_{folder}.pdf')
        draw_analysis_page_rl(tmp_pdf, label, figpath, stat, table_lines,
                              tn, indicator_text,
                              page_num=i + 4,
                              total_pages=len(found) + 3,
                              run_info=run_info)
        analysis_pdfs.append(tmp_pdf)

    # ---- merge cover+overview (matplotlib) + contact sheet + analysis pages (ReportLab) ----
    from pypdf import PdfWriter
    writer = PdfWriter()
    # cover+overview are the first two pages of out_pdf (already written)
    writer.append(out_pdf)
    writer.append(contact_pdf)
    for ap in analysis_pdfs:
        writer.append(ap)
    # rewrite out_pdf with merged result
    merged_path = out_pdf + '.merged'
    with open(merged_path, 'wb') as f:
        writer.write(f)
    writer.close()
    os.replace(merged_path, out_pdf)
    for ap in analysis_pdfs:
        os.unlink(ap)
    os.unlink(contact_pdf)

    print(f'  > wrote {out_pdf} ({len(found)} analyses, {len(found) + 3} pages)')
    return out_pdf



def rmsf_note(rows):
    """A data-driven note for the RMSF page.

    Reports WHERE the largest peak is and nothing more. An earlier version said
    the peak was at a chain terminus where motion "is usually structural
    fraying" - that is inference. The note now states the position (which
    residue, which chain, and whether it sits at a chain boundary) and leaves
    the interpretation out. Aggregating over the top few peaks also hid the case
    where the very largest one is at a boundary, so the peak itself is located.
    """
    try:
        vals = [float(r['rmsf_A']) for r in rows]
        chains = [r.get('chain', '') for r in rows]
        resnum = [str(r.get('resnum', r.get('index', i + 1)))
                  for i, r in enumerate(rows)]
    except (KeyError, TypeError, ValueError):
        return None
    n = len(vals)
    if n < 5:
        return None
    scale = max(abs(min(vals)), abs(max(vals)))
    i = max(range(n), key=lambda k: vals[k])

    first = (i == 0 or chains[i - 1] != chains[i])
    last = (i == n - 1 or chains[i + 1] != chains[i])
    if first and last:
        pos = f"the only residue of chain {chains[i]}"
    elif first:
        pos = f"the first residue of chain {chains[i]}"
    elif last:
        pos = f"the last residue of chain {chains[i]}"
    else:
        near = any(0 <= j < n and
                   (j == 0 or chains[j - 1] != chains[j]
                    or j == n - 1 or chains[j + 1] != chains[j])
                   for j in (i - 2, i - 1, i + 1, i + 2))
        pos = 'within two residues of a chain boundary' if near else 'chain interior'
    multi = len(set(chains)) > 1
    where = f"chain {chains[i]} residue {resnum[i]}" if multi else f"residue {resnum[i]}"
    return (f"The largest fluctuation is {C.fmt_value(vals[i], scale)} {C.ANG} "
            f"on C-alpha, at {where} ({pos}). RMSF reports motion about the mean "
            "structure; it is not an energy.")


def pca_note(d, window=WINDOW, flat_sd=FLAT_SD, trend_sd=TREND_SD):
    """Drift of the PC1 projection, in Angstrom, for the PCA page.

    The eigenvalue table is a set of shares with no time axis, so the page used
    to carry only the static note. The projection is the coordinate along PC1,
    quoted in Angstrom to match the figure (pca.py plots proj*10), and the
    overview repeats the same number.
    """
    pv = _pca_projection(d)
    if not pv or len(pv) < 2:
        return None
    st = series_status(pv, window, flat_sd, trend_sd)
    if st is None:
        return None
    scale = st['scale']
    h = C.fmt_value(st['head'], scale).replace('-', '−')
    t = C.fmt_value(st['tail'], scale).replace('-', '−')
    lo = C.fmt_value(min(pv), scale).replace('-', '−')
    hi = C.fmt_value(max(pv), scale).replace('-', '−')
    return (f"PC1 projection ({C.ANG}, the same quantity the figure plots) moves "
            f"from {h} to {t} between the first and last {window * 100:.0f}% of "
            f"the run (range {lo} to {hi}; {st['status']}). The projection is a "
            f"coordinate, not a distance, and a component's sign is a "
            f"convention, so the direction is not physical. Window: about "
            f"{st['ess_head']} and "
            f"{st['ess_tail']} independent frames"
            + (", so this status rests on few independent samples." if st['weak']
               else "."))


def trend_note(col, rows, folder, label_col, window=WINDOW, flat_sd=FLAT_SD,
               trend_sd=TREND_SD, d=None):
    """One sentence describing what the time series actually did.

    The wording is chosen from series_status(), the same function the overview
    table uses, so the two pages describe the run the same way. A series inside
    the noise is never described as having "risen", the head-to-tail change is
    given in whole-series SD, and no relative percentage is quoted (on a
    baseline near zero a +700% describes a change smaller than the spread).
    """
    if folder == 'rmsf':
        return rmsf_note(rows)
    if folder == 'pca':
        return pca_note(d, window, flat_sd, trend_sd)
    vals = _values(rows, col, folder)
    if len(vals) < 2:
        return None
    is_ts = bool(rows) and (label_col in ('time_ns', 'step'))
    if not is_ts:
        return None      # per-entity analyses keep their panel-specific note

    st = series_status(vals, window, flat_sd, trend_sd)
    if st is None:
        return (f"Fewer than {MIN_WINDOW_FRAMES} frames: too short for a "
                "head/tail comparison, so no trend is reported.")
    scale, spread = st['scale'], max(vals) - min(vals)
    h = _fmt(st['head'], scale, spread)
    t = _fmt(st['tail'], scale, spread)
    lo = _fmt(min(vals), scale, spread)
    hi = _fmt(max(vals), scale, spread)
    rng = f"range {lo} to {hi}"
    # Every trend sentence carries the independent-frame count of each window,
    # because ~20 correlated frames are not ~20 samples.
    ess = (f"Window: about {st['ess_head']:.0f} (first) and "
           f"{st['ess_tail']:.0f} (last) independent frames")
    if st['weak']:
        ess += ", so this status rests on few independent samples"
    ess += "."
    if st['status'] == 'plateaued':
        return (f"The mean level did not change between the first and last "
                f"{window * 100:.0f}% of the run ({h} -> {t}; {rng}). Individual "
                f"frames still fluctuate about that level. {ess}")
    if st['status'] == 'small shift':
        return (f"Small change in the mean level between the first and last "
                f"{window * 100:.0f}% of the run ({h} -> {t}; {rng}), about "
                f"{st['mult']:.1f} whole-series SD. {ess}")
    word = 'Rose' if st['status'] == 'rising' else 'Fell'
    return (f"{word} from {h} to {t} between the first and last "
            f"{window * 100:.0f}% of the run ({rng}); about {st['mult']:.1f} "
            f"whole-series SD. {ess}")


# ======================================================================
# status indicator
# ----------------------------------------------------------------------
# The coloured bar, gauge and pill styles are gone. The report keeps the
# measured caption as one line of plain text at the foot of each page; the
# drawing module (indicator.py) stays in the package for figures elsewhere.
# indicator_for() still decides WHAT that caption says, from one measured
# number per panel, and is a presentational heuristic, not a convergence,
# affinity or mechanism test.
def draw_indicator(fig, score, caption, M=0.075, style=indicator.DEFAULT_STYLE):
    """Draw the indicator via indicator.py (see its docstring for the styles)."""
    return indicator.draw(fig, score, caption, M=M, style=style)


DRIFT_PANELS = {
    # Time-series panels: the marker follows the mean-level drift from the
    # start to the end of the run, in whole-series SD. Smaller drift is greener.
    'rmsd': 'stability',
    'rg': 'compactness',
    'sasa': 'surface',
    'density': 'box',
    'ligand_rmsd': 'ligand displacement',
    'ligand_rmsd_internal': 'ligand shape',
}


def indicator_for(folder, rows, vals, window, flat_sd, trend_sd):
    """(score, caption) for a panel, or None if the panel has no basis.

    Each panel maps ONE stated, measured quantity onto a 0..1 score and names
    that quantity and its value in the caption. The report prints the caption as
    plain text at the foot of the page; the coloured chip and bar were removed.
    The score is a presentational heuristic, not a convergence, affinity or
    mechanism test. The directions:

      time series (rmsd, rg, sasa, density, ligand rmsd, internal rmsd)
          mean-level drift in whole-series SD. Green below 1.5 SD, red above
          3 SD, equal thirds in between.
      hbond, contact
          occupancy of the top pair / residue, as a fraction of frames.
      pca
          PC1 share of the sampled variance (60% or more is treated as green).
      rmsf
          fraction of residues below 1.0 {ang} RMSF (rigid fraction).
    """.format(ang=C.ANG)
    if not vals:
        return None

    if folder in DRIFT_PANELS:
        st = series_status(vals, window, flat_sd, trend_sd)
        if st is None:
            return None
        score = max(0.0, min(1.0, 1.0 - st['mult'] / 4.5))
        return score, f"{DRIFT_PANELS[folder]}: drift {st['mult']:.1f} SD"

    if folder in ('hbond', 'contact'):
        top = max(vals)
        score = max(0.0, min(1.0, top / 100.0))
        what = 'top H-bond pair' if folder == 'hbond' else 'top residue'
        return score, f"persistence: {what} {top:.0f}% of frames"

    if folder == 'pca':
        share = vals[0]
        score = max(0.0, min(1.0, share / 60.0))
        return score, f"dominant motion: PC1 {share:.1f}% of variance"

    if folder == 'rmsf':
        rigid = sum(1 for v in vals if v < 1.0) / len(vals)
        score = max(0.0, min(1.0, rigid))
        return score, f"rigidity: {rigid * 100:.0f}% of residues below 1.0 {C.ANG}"

    return None


def main():
    p = argparse.ArgumentParser(description='Build a PDF report from analysis outputs.')
    p.add_argument('folder', help='analysis output root')
    p.add_argument('--out', default=None, help='PDF path (default <folder>/report.pdf)')
    p.add_argument('--title', default=None)
    p.add_argument('--trajectory', default=None)
    p.add_argument('--topology', default=None)
    p.add_argument('--ligand', default=None, help='ligand name, shown on the cover')
    p.add_argument('--stride', type=int, default=None,
                   help='frame stride used, shown on the cover')
    p.add_argument('--meta', action='append', default=None, metavar='KEY=VALUE',
                   help='free-text line on the cover (repeatable)')
    p.add_argument('--window', type=float, default=WINDOW,
                   help=f'head/tail window as a fraction of the run (default {WINDOW})')
    p.add_argument('--flat-sd', type=float, default=FLAT_SD, dest='flat_sd',
                   help=f'|tail-head| below this many SD is plateaued (default {FLAT_SD})')
    p.add_argument('--trend-sd', type=float, default=TREND_SD, dest='trend_sd',
                   help=f'|tail-head| at or above this many SD is rising/falling '
                        f'(default {TREND_SD})')
    p.add_argument('--indicator-style', default=indicator.DEFAULT_STYLE,
                   dest='indicator_style', choices=indicator.STYLE_NAMES,
                   help='status-indicator style at the foot of each page '
                        f'(default {indicator.DEFAULT_STYLE})')
    a = p.parse_args()

    if not 0 < a.window < 0.5:
        p.error('--window must be a fraction between 0 and 0.5')
    if a.flat_sd >= a.trend_sd:
        p.error('--flat-sd must be smaller than --trend-sd')

    meta = [m for m in (a.meta or []) if m]
    out = a.out or os.path.join(a.folder, 'report.pdf')
    r = build_report(a.folder, out, a.title, a.trajectory, a.topology, meta,
                     a.window, a.flat_sd, a.trend_sd, a.indicator_style,
                     ligand=a.ligand, stride=a.stride)
    sys.exit(0 if r else 1)


if __name__ == '__main__':
    main()