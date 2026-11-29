#!/usr/bin/env python3
"""
indicator.py - status-indicator styles for the report footer.

Every style maps ONE measured quantity onto a red -> amber -> green scale:

    CHECK    (red)    lowest third
    NEUTRAL  (amber)  middle third
    OK       (green)  highest third

It is a presentational summary: the caption names the quantity and prints its
value, so the bar never replaces the number, and it is not a convergence,
affinity or mechanism test.

Fifteen styles are available so the look can be chosen. Pick one with
`make_report.py --indicator-style <name>` (or `report.indicator_style` in
config.toml):

    capsule  segmented  minimal  rail-dot  ticks   slider  chips   blocks
    gauge    arc-dot    ring     thermo    needle  metro   hatch

`ticks` is the default. `gauge`, `arc-dot` and `ring` are square and read best
at a larger size than a page foot.
"""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch, Wedge, Circle, Rectangle

import mdcore as C

IND_AMBER = '#E3A008'
IND_TRACK = '#E9EBEE'
IND_LINE = '#CDD0D4'
OK_CMAP = LinearSegmentedColormap.from_list(
    'ok', [C.C['red'], IND_AMBER, C.C['emerald']])

# 'ticks' is the default; the rest are alternatives.
DEFAULT_STYLE = 'ticks'


def band_word(score):
    """Words for the three equal bands."""
    return 'OK' if score >= 2 / 3 else ('NEUTRAL' if score >= 1 / 3 else 'CHECK')


def band_colour(score):
    return (C.C['emerald'] if score >= 2 / 3 else
            IND_AMBER if score >= 1 / 3 else C.C['red'])


# ----------------------------------------------------------------------
# small drawing helpers
# ----------------------------------------------------------------------
def _axes(fig, rect, xlim=(-0.02, 1.02), ylim=(-0.02, 1.02)):
    ax = fig.add_axes(rect)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.axis('off')
    return ax


def _sq_axes(fig, rect, half=False):
    """An equal-aspect axes for the round styles."""
    ax = fig.add_axes(rect)
    ax.set_xlim(-1.08, 1.08)
    ax.set_ylim(-1.08, 1.08) if half else None
    if not half:
        ax.set_ylim(-1.08, 1.08)
    ax.set_aspect('equal')
    ax.axis('off')
    return ax


def _round(ax, x0, y0, w, h, r=0.45, **kw):
    p = FancyBboxPatch((x0, y0), max(w, 1e-6), max(h, 1e-6),
                       boxstyle=f'round,pad=0,rounding_size={r}',
                       transform=ax.transData,
                       facecolor=kw.pop('facecolor', 'none'),
                       edgecolor=kw.pop('edgecolor', 'none'),
                       linewidth=kw.pop('linewidth', 0.0), **kw)
    ax.add_patch(p)
    return p


def _grad(ax, x0, y0, w, h, r=0.45, alpha=1.0, zorder=2):
    """A red -> amber -> green gradient clipped to a rounded box."""
    g = np.linspace(0, 1, 512).reshape(1, -1)
    im = ax.imshow(g, extent=[x0, x0 + max(w, 1e-6), y0, y0 + h],
                   aspect='auto', cmap=OK_CMAP, zorder=zorder, origin='lower')
    im.set_alpha(alpha)
    im.set_clip_path(_round(ax, x0, y0, max(w, 1e-6), h, r=r,
                            facecolor='none', edgecolor='none', fill=False))
    return im


def _dot(ax, x, y, colour, s=49, fc='#FFFFFF', lw=1.7, zorder=6):
    ax.scatter([x], [y], s=s, facecolor=fc, edgecolor=colour, linewidth=lw,
               zorder=zorder, clip_on=False)


# ----------------------------------------------------------------------
# the fifteen styles
# ----------------------------------------------------------------------
def _capsule(fig, rect, s):
    ax = _axes(fig, rect)
    _grad(ax, 0, 0, 1, 1, r=0.5)
    for xx in (1 / 3, 2 / 3):
        ax.plot([xx, xx], [0, 1], color='#FFFFFF', lw=0.8, alpha=0.5, zorder=3)
    _round(ax, 0, 0, 1, 1, r=0.5, facecolor='none', edgecolor=IND_LINE,
           linewidth=0.8, zorder=4)
    _dot(ax, s, 0.5, band_colour(s), s=52, lw=1.9)


def _segmented(fig, rect, s):
    ax = _axes(fig, rect)
    cols = [C.C['red'], IND_AMBER, C.C['emerald']]
    active = min(2, int(s * 3))
    gap = 0.018
    for i in range(3):
        x0 = i / 3 + gap / 2
        x1 = (i + 1) / 3 - gap / 2
        _round(ax, x0, 0.06, x1 - x0, 0.72, r=0.16, facecolor=cols[i],
               alpha=1.0 if i == active else 0.20, zorder=2)
    ax.plot([s, s], [0.80, 0.94], color=band_colour(s), lw=1.3, zorder=5,
            clip_on=False)
    _dot(ax, s, 0.99, band_colour(s), s=34, lw=1.5)


def _minimal(fig, rect, s):
    ax = _axes(fig, rect)
    _round(ax, 0, 0.30, 1, 0.40, r=0.20, facecolor=IND_TRACK, zorder=1)
    if s > 1e-3:
        _grad(ax, 0, 0.30, s, 0.40, r=min(0.20, s / 2), zorder=2)
    _dot(ax, s, 0.5, band_colour(s), s=46, lw=1.8)


def _raildot(fig, rect, s):
    ax = _axes(fig, rect)
    _round(ax, 0, 0.36, 1, 0.28, r=0.14, facecolor=IND_TRACK, zorder=1)
    _dot(ax, s, 0.5, band_colour(s), s=70, lw=2.1)


def _ticks(fig, rect, s):
    ax = _axes(fig, rect)
    _grad(ax, 0, 0.34, 1, 0.32, r=0.16, zorder=2)
    for xx in (1 / 3, 2 / 3):
        ax.plot([xx, xx], [0.34, 0.66], color='#FFFFFF', lw=0.9, alpha=0.8,
                zorder=3)
    _round(ax, 0, 0.34, 1, 0.32, r=0.16, facecolor='none', edgecolor=IND_LINE,
           linewidth=0.7, zorder=4)
    ax.plot([s, s], [0.66, 0.84], color=C.THEME['fg'], lw=1.1, zorder=4,
            clip_on=False)
    ax.scatter([s], [0.93], marker='v', s=26, color=C.THEME['fg'], zorder=5,
               clip_on=False)


def _slider(fig, rect, s):
    ax = _axes(fig, rect)
    col = band_colour(s)
    _round(ax, 0, 0.30, 1, 0.40, r=0.20, facecolor=IND_TRACK, zorder=1)
    if s > 1e-3:
        _round(ax, 0, 0.30, s, 0.40, r=min(0.20, s / 2), facecolor=col,
               alpha=0.90, zorder=2)
    hw = 0.034
    _round(ax, s - hw / 2, 0.10, hw, 0.80, r=0.016, facecolor='#FFFFFF',
           edgecolor='#9AA0A6', linewidth=1.0, zorder=5)


def _chips(fig, rect, s):
    ax = _axes(fig, rect)
    labels = [('check', C.C['red']), ('neutral', IND_AMBER),
              ('ok', C.C['emerald'])]
    active = min(2, int(s * 3))
    for i, (lab, col) in enumerate(labels):
        on = (i == active)
        x0 = i / 3 + 0.010
        w = 1 / 3 - 0.020
        _round(ax, x0, 0.14, w, 0.72, r=0.30,
               facecolor=col if on else '#FFFFFF', edgecolor=col,
               linewidth=1.0, alpha=1.0 if on else 0.45, zorder=2)
        ax.text(x0 + w / 2, 0.5, lab, ha='center', va='center', fontsize=6.0,
                weight='bold' if on else 'normal',
                color='#FFFFFF' if on else col, zorder=3, family='sans-serif')


def _blocks(fig, rect, s):
    ax = _axes(fig, rect)
    cols = [C.C['red'], C.C['red_light'], IND_AMBER, C.C['emerald_light'],
            C.C['emerald']]
    active = min(4, int(s * 5))
    gap = 0.018
    for i in range(5):
        x0 = i / 5 + gap / 2
        w = 1 / 5 - gap
        _round(ax, x0, 0.14, w, 0.72, r=0.12, facecolor=cols[i],
               alpha=1.0 if i == active else 0.18, zorder=2)


def _gauge(fig, rect, s):
    ax = _sq_axes(fig, rect)
    ax.add_patch(Wedge((0, 0), 1.0, 0, 180, width=0.22, facecolor=IND_TRACK,
                       edgecolor='none', zorder=1))
    n = 90
    for i in range(n):
        a0, a1 = 180 * i / n, 180 * (i + 1) / n
        frac = 1 - (a0 + a1) / 2 / 180
        ax.add_patch(Wedge((0, 0), 1.0, a0, a1, width=0.22,
                           facecolor=OK_CMAP(frac), edgecolor='none', zorder=2))
    ang = np.pi * (1 - s)
    ax.plot([0, 0.9 * np.cos(ang)], [0, 0.9 * np.sin(ang)],
            color=C.THEME['fg'], lw=1.8, zorder=5, solid_capstyle='round')
    ax.add_patch(Circle((0, 0), 0.08, facecolor=C.THEME['fg'], zorder=6))


def _arcdot(fig, rect, s):
    ax = _sq_axes(fig, rect)
    ax.add_patch(Wedge((0, 0), 1.0, 0, 180, width=0.10, facecolor=IND_TRACK,
                       edgecolor='none', zorder=1))
    m = 70
    sweep = 180 * s
    for i in range(m):
        a0 = 180 - sweep * i / m
        a1 = 180 - sweep * (i + 1) / m
        ax.add_patch(Wedge((0, 0), 1.0, a1, a0, width=0.10,
                           facecolor=OK_CMAP(i / m), edgecolor='none',
                           zorder=2))
    ang = np.pi * (1 - s)
    ax.add_patch(Circle((np.cos(ang), np.sin(ang)), 0.11, facecolor='#FFFFFF',
                        edgecolor=band_colour(s), linewidth=1.6, zorder=5))


def _ring(fig, rect, s):
    ax = _sq_axes(fig, rect)
    ax.add_patch(Wedge((0, 0), 1.0, 0, 360, width=0.26, facecolor=IND_TRACK,
                       edgecolor='none', zorder=1))
    t1 = 90 - 360 * s
    if s > 1e-3:
        ax.add_patch(Wedge((0, 0), 1.0, t1, 90, width=0.26,
                           facecolor=band_colour(s), edgecolor='none', zorder=2))
    ang = np.radians(t1)
    ax.add_patch(Circle((np.cos(ang), np.sin(ang)), 0.12, facecolor='#FFFFFF',
                        edgecolor=band_colour(s), linewidth=1.5, zorder=5))


def _thermo(fig, rect, s):
    ax = _axes(fig, rect)
    col = band_colour(s)
    _round(ax, 0.07, 0.32, 0.93, 0.36, r=0.18, facecolor=IND_TRACK,
           edgecolor=IND_LINE, linewidth=0.7, zorder=1)
    if s > 1e-3:
        _round(ax, 0.07, 0.32, 0.93 * s, 0.36, r=min(0.18, 0.93 * s / 2),
               facecolor=col, zorder=2)
    ax.scatter([0.04], [0.5], s=150, facecolor=col, edgecolor=IND_LINE,
               linewidth=0.8, zorder=3, clip_on=False)


def _needle(fig, rect, s):
    ax = _axes(fig, rect)
    ax.plot([0, 1], [0.30, 0.30], color=IND_LINE, lw=1.0, zorder=1)
    for xx in (0, 0.25, 0.5, 0.75, 1.0):
        ax.plot([xx, xx], [0.30, 0.42], color='#B7BCC2', lw=1.0, zorder=2)
    ax.plot([s, s], [0.30, 0.96], color=band_colour(s), lw=2.2, zorder=3,
            solid_capstyle='round')
    ax.scatter([s], [0.30], s=30, facecolor='#FFFFFF',
               edgecolor=band_colour(s), linewidth=1.4, zorder=4)
    for xx, lab in ((0, '0'), (0.5, '50'), (1, '100')):
        ax.text(xx, 0.10, lab, ha='center', va='center', fontsize=5.4,
                color=C.THEME['secondary'], family='monospace')


def _metro(fig, rect, s):
    ax = _axes(fig, rect)
    col = band_colour(s)
    ax.plot([0, 1], [0.5, 0.5], color=IND_TRACK, lw=3.0, zorder=1,
            solid_capstyle='round')
    for x in (0, 0.25, 0.5, 0.75, 1.0):
        on = x <= s + 1e-9
        ax.scatter([x], [0.5], s=32, facecolor=col if on else '#FFFFFF',
                   edgecolor=col if on else '#C4C9CE', linewidth=1.4, zorder=3)
    ax.scatter([s], [0.5], s=95, facecolor=col, edgecolor='#FFFFFF',
               linewidth=1.7, zorder=4)


def _hatch(fig, rect, s):
    ax = _axes(fig, rect)
    _grad(ax, 0, 0.30, 1, 0.40, r=0.20, zorder=2)
    ax.add_patch(Rectangle((0, 0.30), 1 / 3, 0.40, facecolor='none',
                           edgecolor='#FFFFFF', hatch='////', linewidth=0.0,
                           alpha=0.75, zorder=3))
    _round(ax, 0, 0.30, 1, 0.40, r=0.20, facecolor='none', edgecolor=IND_LINE,
           linewidth=0.7, zorder=4)
    ax.plot([s, s], [0.16, 0.84], color=C.THEME['fg'], lw=1.5, zorder=5)
    _dot(ax, s, 0.5, band_colour(s), s=34, lw=1.6, zorder=6)


STYLES = [
    ('capsule', _capsule), ('segmented', _segmented), ('minimal', _minimal),
    ('rail-dot', _raildot), ('ticks', _ticks), ('slider', _slider),
    ('chips', _chips), ('blocks', _blocks), ('gauge', _gauge),
    ('arc-dot', _arcdot), ('ring', _ring), ('thermo', _thermo),
    ('needle', _needle), ('metro', _metro), ('hatch', _hatch),
]
STYLE_NAMES = [n for n, _ in STYLES]
_FUNCS = dict(STYLES)


def draw_chip(fig, x, y, w, h, word, colour, fontsize=6.6):
    """A fixed-width rounded verdict chip (keeps the caption aligned)."""
    ax = fig.add_axes([x, y, w, h])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    ax.add_patch(FancyBboxPatch((0.02, 0.06), 0.96, 0.88,
                                boxstyle='round,pad=0,rounding_size=0.42',
                                transform=ax.transAxes, facecolor=colour,
                                edgecolor='none', lw=0, zorder=1))
    ax.text(0.5, 0.5, word, ha='center', va='center', color='#FFFFFF',
            fontsize=fontsize, weight='bold', family='sans-serif', zorder=2)
    return ax


def draw(fig, score, caption, M=0.075, y=0.044, w=0.20, h=0.011,
         style=DEFAULT_STYLE, fontsize=6.8, chip=True):
    """Draw one style with a marker at `score` (0 = red, 1 = green).

    `caption` is the measurement line ("stability: drift 2.5 SD"); the verdict
    word is shown in a fixed-width chip before it so the caption lines up on
    every page.
    """
    if score is None:
        return None
    if style not in _FUNCS:
        raise ValueError(f'unknown indicator style {style!r}; '
                         f'choose from {", ".join(STYLE_NAMES)}')
    s = max(0.0, min(1.0, float(score)))
    rect = [M, y, w, h]
    if style in ('gauge', 'arc-dot', 'ring'):
        fw, fh = fig.get_figwidth(), fig.get_figheight()
        side = min(w * fw, h * fh)
        sw, sh = side / fw, side / fh
        rect = [M, y + (h - sh) / 2, sw, sh]
    _FUNCS[style](fig, rect, s)
    chip_x = rect[0] + rect[2] + 0.012
    if chip:
        draw_chip(fig, chip_x, y - 0.0025, 0.058, h + 0.005,
                  band_word(s), band_colour(s), fontsize=fontsize - 0.3)
        chip_x += 0.058 + 0.012
    fig.text(chip_x, y + h / 2, caption, fontsize=fontsize,
             family='sans-serif', color=C.THEME['secondary'], va='center')
    return s
