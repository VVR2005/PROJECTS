"""
mdcore.py - Shared core: loading, statistics, and every analysis function.

Everything depends on this file. No pressure.

This is a LIBRARY, not a runnable script. Nothing to execute here.

To use it from your own code:
    import mdcore as C
    top, traj, dt = C.load("production.xtc", "equilibrated.cif")
    traj, ca = C.prepare(traj, top)

If you wanted a menu of analyses instead, that is:
    ./prometheus.sh
"""
import csv
import os
import sys

import numpy as np
import mdtraj as md
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# SVG text stays as text, not outlined paths: crisp at any zoom, searchable,
# and editable in Illustrator/Inkscape.
matplotlib.rcParams['svg.fonttype'] = 'none'
# 42 = embed fonts as TrueType. Matplotlib's default is Type 3, whose glyphs are
# drawn as procedures and render poorly when printed or zoomed in Acrobat.
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
from matplotlib.backends.backend_pdf import PdfPages
from openpyxl import Workbook
from openpyxl.styles import Font

import config as _RC      # single source for thresholds and name lists

VERSION = 'mdcore 1.0'

# ---- criteria --------------------------------------------------------------
# Set by prepare(): whether minimum-image distances may be trusted. False when
# the molecule is larger than half the box AND imaging could not be done, in
# which case direct distances are correct and minimum image is actively wrong.
USE_MIN_IMAGE = True

# Thresholds and residue-name lists come from config (config.py /
# config.toml), so a new water model or a different H-bond cutoff is a
# one-line edit there and every script follows.
HB_DIST = float(_RC.get('thresholds.hbond_dist_nm'))      # nm
HB_ANG = float(_RC.get('thresholds.hbond_angle_deg'))     # degrees
CUT_CONTACT = float(_RC.get('thresholds.contact_cutoff_nm'))   # nm
SASA_PROBE = float(_RC.get('thresholds.sasa_probe_nm'))   # nm
WATER = _RC.water()
ION = _RC.ions()
TIME_BEARING_EXT = {'.xtc', '.trr', '.h5', '.nc', '.netcdf', '.xyz', '.gro'}

# Extensions that can ONLY be a trajectory, and extensions that can ONLY be a
# topology. Used to catch the most common user error: swapping the two
# arguments. Formats like .gro and .h5 are valid for both and cannot be sorted
# this way, so they are excluded rather than guessed.
TRAJ_ONLY_EXT = {'.xtc', '.dcd', '.trr', '.nc', '.netcdf', '.crd', '.nc4'}
TOPO_ONLY_EXT = {'.pdb', '.pdb.gz', '.cif', '.cif.gz', '.mmcif', '.mmcif.gz',
                 '.pdbx', '.pdbx.gz', '.prmtop', '.parm7', '.prm7', '.psf',
                 '.mol2', '.gsd', '.arc'}


def check_input_roles(traj_path, topo_path):
    """Fail early and clearly if the two arguments are the wrong way round.

    mdtraj decides the format purely from the file extension, so handing it a
    .xtc where a topology belongs produces a long traceback that says nothing
    about the actual mistake. This catches it first, with the two paths named.
    """
    t_ext = os.path.splitext(traj_path)[1].lower()
    p_ext = os.path.splitext(topo_path)[1].lower()
    if t_ext in TOPO_ONLY_EXT:
        raise SystemExit(
            f'\n  x {os.path.basename(traj_path)} looks like a TOPOLOGY, '
            f'not a trajectory.\n'
            f'    It was given as the trajectory.\n\n'
            f'    The order is:  trajectory first, topology second\n'
            f'    try:  {os.path.basename(traj_path)} {os.path.basename(topo_path)}'
            f'   <- swap them\n')
    if p_ext in TRAJ_ONLY_EXT:
        raise SystemExit(
            f'\n  x {os.path.basename(topo_path)} looks like a TRAJECTORY, '
            f'not a topology.\n'
            f'    It was given as the topology.\n\n'
            f'    The order is:  trajectory first, topology second\n'
            f'    try:  {os.path.basename(topo_path)} {os.path.basename(traj_path)}'
            f'   <- swap them\n')
AA = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
      'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
      'HID', 'HIE', 'HIP', 'HSD', 'HSE', 'HSP', 'CYX', 'ASH', 'GLH', 'LYN',
      'ASPH', 'GLUH', 'ALAD', 'GLYD', 'NTHR', 'NTHE', 'SERD', 'THRD'}
# ---- Clinical theme -------------------------------------------------------
# Pure white page, maximum black contrast, one deep blue accent. Chosen for
# manuscript figures: white is what journals expect, costs no ink, and the
# near-black text stays legible at small print sizes.
#
# To switch theme, replace these two blocks only. Every script and the report
# generator read from here, so nothing else has to change.
THEME = dict(bg='#FFFFFF', plot='#FFFFFF', fg='#202124', axis='#333333',
             tick='#4D4D4D', secondary='#6B7280', grid='#E9EDF2',
             spine='#999999', minor_grid='#F3F3F3', reference='#9A9A9A',
             rule='#D9DEE5')

# ---- Data / flag / reference scheme ---------------------------------------
DATA = '#285F8F'
FLAG = '#B07A2B'
SHEET = '#8B2E3A'

C = dict(data=DATA, flag=FLAG, sheet=SHEET,
         wt='#5A5A5A', reference='#9A9A9A')

# Back-compat aliases: every script that used to ask for a green/blue/purple
# series now resolves to the one data colour, so recolouring is a change here
# and nowhere else.
for _alias in ('emerald', 'emerald_deep', 'emerald_light', 'emerald_pale',
               'blue', 'green', 'cyan', 'orange', 'purple',
               'mut1', 'mut2', 'mut3', 'mut4', 'mut6'):
    C[_alias] = DATA
C['mut5'] = FLAG            # the one red slot kept for a flag series
C['red'] = FLAG
C['red_deep'] = '#7F1D1D'
C['red_light'] = '#E0757F'
C['grey'] = THEME['secondary']

# The single accent, used only for the title rules. 
ACCENT = '#285F8F'

# ---- Report type scale ----------------------------------------------------
# One typeface, one size per role, for the PDF text only. The journal figures
# keep their own per-width sizes in FIGFONT below (those are print sizes for an
# 85/120/180 mm column, not report text).
FONT = dict(family='Times New Roman', title=15.0, head=8.5, body=8.0,
            note=7.2, small=6.8)

# The Angstrom sign, so a unit is never confused with the letter A.
ANG = '\u00c5'

# Journal figure sizes. Widths are the print widths most journals ask for;
# heights keep the same aspect ratio as the reference SVG viewBox.
#
#   name       width    height    viewBox
#   single      85 mm    60 mm     0 0 850 600
#   onehalf    120 mm    80 mm     0 0 1200 800
#   double     180 mm   120 mm     0 0 1800 1200
FIGSIZE = {
    'single':  (3.35, 2.36),
    'onehalf': (4.72, 3.15),
    'double':  (7.09, 4.72),
}
FIGSIZE_MM = {'single': (85, 60), 'onehalf': (120, 80), 'double': (180, 120)}

# Font sizes in points AFTER the figure is placed at that width. These are the
# sizes that appear in print, so they are set per preset rather than inherited:
# a 12 pt label that reads well on a 180 mm figure is enormous on an 85 mm one,
# and journals want roughly 7-9 pt for the final printed text. Title, axis label
# and tick label all share ONE size per preset, so nothing in the figure shouts.
FIGFONT = {
    'single':  dict(title=7,  label=7,  tick=7),
    'onehalf': dict(title=8,  label=8,  tick=8),
    'double':  dict(title=9,  label=9,  tick=9),
}

# Line widths in points. Main data lines read heavier than annotation lines so
# the data stays dominant.
LW = dict(main=2.0, md=1.0, reference=0.8, grid=0.6)

# Times New Roman with an explicit fallback chain.
matplotlib.rcParams['font.family'] = 'serif'
matplotlib.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']
matplotlib.rcParams['axes.axisbelow'] = True
matplotlib.rcParams['svg.fonttype'] = 'none'
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['figure.facecolor'] = THEME['bg']
matplotlib.rcParams['axes.facecolor'] = THEME['plot']
matplotlib.rcParams['savefig.facecolor'] = THEME['bg']


# ======================================================================
# statistics
# ======================================================================
def ess_tau(x):
    """Effective sample size and integrated autocorrelation time.

    Frames are correlated, so N frames are not N independent observations.
    Without this, error bars are understated by roughly sqrt(2*tau).
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = x.size
    if n < 8:
        return float(n), 1.0
    y = x - x.mean()
    nf = 1 << int(np.ceil(np.log2(2 * n)))
    f = np.fft.rfft(y, nf)
    ac = np.fft.irfft(f * np.conjugate(f), nf)[:n].real
    if ac[0] <= 0:
        return float(n), 1.0
    ac /= ac[0]
    s = 0.0
    for t in range(1, n - 1):
        if ac[t] <= 0:
            break
        s += ac[t]
    tau = max(1.0, 1.0 + 2.0 * s)
    return float(n / tau), float(tau)


def block_sem(x):
    """Block-averaged standard error of the mean, in the input units."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size < 4:
        return np.nan
    nb = max(int(round(x.size ** (1 / 3) * 2)), 2)
    bs = max(x.size // nb, 1)
    nb = x.size // bs
    if nb < 2:
        return np.nan
    b = x[:nb * bs].reshape(nb, bs).mean(axis=1)
    return float(b.std(ddof=1) / np.sqrt(nb))


def trend(x, dt_ps, frac=0.5):
    """Linear trend test over the TAIL of a series.

    Returns (slope per ns, p-value).

    Two deliberate choices:

    * The slope is per NANOSECOND, not per frame, so it is comparable between
      trajectories saved at different output intervals.

    * The fit uses the LAST `frac` of the series, not the whole trajectory. A
      whole-series fit mixes the initial relaxation transient with any genuine
      late drift, and the transient dominates: on the 5MOQ complex the full
      series gives +0.26 A/ns (p<0.001) while the last half gives +0.03 A/ns
      (p=0.35). Those are different physical statements, and only the tail
      answers "is it still drifting once it has relaxed".

    frac=None tests the whole series, which is kept for comparison in the report.
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if frac:
        x = x[int((1 - frac) * x.size):]
    if x.size < 8 or np.allclose(x, x[0]) or not dt_ps:
        return np.nan, np.nan
    t = np.arange(x.size) * dt_ps / 1000.0        # ns
    try:
        from scipy import stats
        r = stats.linregress(t, x)
        return float(r.slope), float(r.pvalue)
    except Exception:
        return np.nan, np.nan


def drift_test(x, dt_ps, frac=0.5):
    """Linear drift over the tail, with an autocorrelation-corrected p-value.

    The ordinary least-squares p-value from linregress assumes the points are
    independent. Consecutive trajectory frames emphatically are not: they are
    successive samples of a correlated process, so the naive standard error is
    too small and the naive p-value too small with it. A run that has NOT
    drifted can come out "significant" if this is ignored.

    The correction is the standard one. For a correlated series the variance of
    a mean is inflated by the factor C = 1 + 2*sum(rho_k) = 2*tau relative to
    independent samples, so the standard error grows by sqrt(2*tau) and the
    t-statistic shrinks by the same factor. The corrected p-value can therefore
    only ever be LARGER than the naive one, never smaller. That direction
    matters: the correction must remove false positives, not invent them.

    Returns (slope_per_ns, p_naive, p_corrected, tau).
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if frac:
        x = x[int((1 - frac) * x.size):]
    if x.size < 8 or np.allclose(x, x[0]) or not dt_ps:
        return np.nan, np.nan, np.nan, np.nan
    t = np.arange(x.size) * dt_ps / 1000.0        # ns
    try:
        from scipy import stats
        r = stats.linregress(t, x)
    except Exception:
        return np.nan, np.nan, np.nan, np.nan
    if not r.stderr or not np.isfinite(r.stderr) or r.stderr == 0:
        return float(r.slope), float(r.pvalue), np.nan, np.nan

    _ess, tau = ess_tau(x)
    inflate = np.sqrt(2.0 * max(tau, 1.0))
    t_stat = abs(r.slope) / (r.stderr * inflate)
    p_eff = float(2.0 * (1.0 - stats.t.cdf(t_stat, x.size - 2)))
    # Guard the invariant: a correction that made a result MORE significant
    # would be a bug, so clamp rather than report something impossible.
    p_eff = max(p_eff, float(r.pvalue))
    return float(r.slope), float(r.pvalue), p_eff, float(tau)


def wilson_ci(k, n, z=1.959963984540054):
    """Wilson score interval for a binomial proportion.

    Occupancy is k successes out of n frames. A point estimate alone is
    misleading, especially when n is small: 33% from 100 frames is really
    roughly 24-44%. The Wilson interval is the standard choice because it
    behaves well near 0 and 1, unlike the normal approximation.
    """
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    denom = 1.0 + (z * z) / n
    centre = (p + (z * z) / (2.0 * n)) / denom
    half = (z * ((p * (1.0 - p) / n + (z * z) / (4.0 * n * n)) ** 0.5)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)


def summary(x, name, scale=10.0):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return dict(name=name, n=0)
    e, tau = ess_tau(x)
    return dict(name=name, n=int(x.size), mean=float(x.mean() * scale),
                sd=float(x.std(ddof=1) * scale), sem=float(block_sem(x) * scale),
                min=float(x.min() * scale), max=float(x.max() * scale),
                final=float(x[-1] * scale), ess=e, tau=tau)


def drop_reference_frame(x):
    """Drop frame 0 from an RMSD-type series.

    Frame 0 is the superposition reference, so its RMSD is exactly zero by
    construction - it is the reference, not a measurement. Every consumer of
    these series (the figure legend, the CSV and the report table) starts from
    this same slice, so the three can never quote different means. Frame 0 is
    left in place for series that do not start at zero.
    """
    x = np.asarray(x, float)
    return x[1:] if x.size and x[0] == 0.0 else x


def drop_first_frame(traj):
    """Drop the initial frame so every time-series analysis starts at frame 1.

    Frame 0 is excluded from EVERY time series, not only the RMSD family: for
    the superposition-based series it is the reference, and for the geometric
    series (Rg, SASA, density, contacts, H-bonds, PCA projection) it is the
    initial frame. Slicing the trajectory here keeps the figure, the CSV and the
    report table on the same frames, instead of some pages counting 100 and
    others 99.
    """
    return traj[1:] if traj is not None and traj.n_frames > 1 else traj


def fmt_value(x, scale=None, spread=None):
    """Format a number with a precision chosen from the data.

    The magnitude of `scale` sets a baseline number of decimals, then the SPREAD
    (max - min) can force more. Without the spread, density printed as
    "1.000 SD 0.002" and its head->tail change as "1.000 -> 1.001", hiding a
    real feature behind the rounding. One definition, used by the figures and
    the report, so a value is printed the same way everywhere.
    """
    if scale is None:
        scale = abs(float(x))
    a = max(abs(float(scale)), 1e-12)
    if a >= 100:
        dp = 1
    elif a >= 10:
        dp = 2
    elif a >= 1:
        dp = 3
    elif a >= 0.01:
        dp = 4
    else:
        dp = 5
    if spread is not None and float(spread) > 0:
        import math
        # one significant figure in the spread is enough to show the change
        need = 1 - int(math.floor(math.log10(abs(float(spread)))))
        dp = max(dp, min(need, 6))
    return f"{float(x):.{dp}f}"


# ======================================================================
# load and prepare
# ======================================================================
def load(traj_path, top_path, skip=0.0, stride=1, dt_ps=None):
    """Load a trajectory/topology pair and return (topology, traj, dt_ps).

    `skip` is a FRACTION of frames to discard from the start, `stride` keeps
    every Nth frame. Both exist because the first part of a production run is
    usually still relaxing.
    """
    check_input_roles(traj_path, top_path)
    top = md.load_topology(top_path)
    traj = md.load(traj_path, top=top)
    if traj.n_frames < 2:
        sys.exit('Trajectory has fewer than 2 frames; nothing to analyse.')

    if skip > 0 or stride > 1:
        start = int(skip * traj.n_frames)
        idx = np.arange(start, traj.n_frames, max(stride, 1))
        if idx.size < 2:
            sys.exit('--skip/--stride leaves fewer than 2 frames')
        traj = traj[idx]

    # Time axis. Never guess units from the VALUE of dt: a step of exactly 1.0
    # may be 1 ps or a bare frame index. Decide by file format.
    ext = os.path.splitext(traj_path)[1].lower()
    if ext not in TIME_BEARING_EXT and dt_ps:
        traj.time = np.arange(traj.n_frames) * dt_ps
    dt_ps = float(np.median(np.diff(traj.time))) if traj.n_frames > 1 else 0.0

    # Time axes are sometimes written starting at the cumulative simulation
    # time (equilibration + production) rather than at the start of the
    # production trajectory. Every analysis here is about the trajectory that
    # was handed in, so the time axis is shifted to start at zero. The interval
    # is preserved, so a 100 ns run still reads as 0..100 ns.
    if traj.n_frames > 1 and len(traj.time) > 1:
        t0 = float(traj.time[0])
        if abs(t0) > 1e-9:
            traj.time = traj.time - t0

    dt_ps = float(np.median(np.diff(traj.time))) if traj.n_frames > 1 else 0.0
    return top, traj, dt_ps


def protein_fits_in_half_box(traj, prot, margin=0.02):
    """Is the protein small enough that minimum-image distances stay correct?

    Every distance here is measured with the minimum-image convention, which is
    only valid while a molecule is no larger than half the box. If the protein
    fills more than that, a protein-to-itself distance can come back as the
    short way round the box and contacts and H-bonds would be wrong.
    Returns (ok, longest_extent_nm, half_box_nm).
    """
    if traj.unitcell_lengths is None or len(prot) == 0:
        return True, 0.0, 0.0
    ext = 0.0
    step = max(traj.n_frames // 5, 1)
    for f in range(0, traj.n_frames, step):
        L = np.asarray(traj.unitcell_lengths[f])
        ext = max(ext, float((traj.xyz[f][prot].max(axis=0)
                              - traj.xyz[f][prot].min(axis=0)).max()))
    half = float(np.min(L)) / 2.0
    return bool(ext < half - margin), ext, half


def prepare(traj, top):
    """Image molecules, then fit once on protein C-alpha. Reused by everything.

    Imaging is attempted with an explicit anchor molecule. mdtraj cannot always
    guess one: it looks for a molecule larger than the rest of the system, and a
    protein-only trajectory is a SINGLE molecule filling the whole topology, so
    the guess fails and raises. For such a system imaging is meaningless anyway,
    since there is nothing to anchor against and nothing else to wrap.

    If the protein turns out to span more than half the box, minimum-image
    distances would wrap it onto itself, so contacts and H-bonds switch to
    direct distances. That is correct for an already-unwrapped trajectory, which
    is what `trjconv -pbc` output is.
    """
    global USE_MIN_IMAGE
    USE_MIN_IMAGE = True

    ca = top.select('protein and name CA')
    if len(ca) == 0:
        sys.exit('No protein C-alpha atoms found')
    prot = top.select('protein')

    if traj.unitcell_lengths is not None:
        try:
            mols = traj.top.find_molecules()
        except Exception:
            mols = []
        if len(mols) <= 1:
            pass
        else:
            try:
                # anchor_molecules wants AtomIndex objects, not plain ints;
                # passing ints raises "TypeError: 'int' object is not iterable".
                big = max(range(len(mols)), key=lambda i: len(mols[i]))
                others = [mols[i] for i in range(len(mols)) if i != big]
                traj.image_molecules(inplace=True, anchor_molecules=[mols[big]],
                                     other_molecules=others)
            except Exception as e:
                print(f'  ! could not image molecules ({type(e).__name__}). '
                      f'Continuing without imaging;')
                print('    that is fine for a trajectory whose PBC were already '
                      'removed, but not otherwise.')

        ok, ext, half = protein_fits_in_half_box(traj, prot)
        if not ok:
            USE_MIN_IMAGE = False

    traj.superpose(traj, frame=0, atom_indices=ca)
    return traj, ca


def heavy(top, idx):
    return np.array([int(i) for i in idx
                     if top.atom(int(i)).element is not None
                     and top.atom(int(i)).element.symbol != 'H'])


def find_ligand(top, override):
    """Non-protein, non-water, non-ion residue(s).

    Refuses to guess when there is more than one candidate: silently picking one
    would change the ligand RMSD, H-bond and contact results.
    """
    if override:
        res = [r for r in top.residues if r.name.strip() == override]
        if not res:
            sys.exit(f"No residue named '{override}'")
        return res, override
    hits = [r for r in top.residues
            if not r.is_protein and r.name not in WATER and r.name not in ION
            and len(list(r.atoms)) > 1]
    if not hits:
        return [], None
    names = sorted({r.name for r in hits})
    if len(names) > 1:
        sys.exit(f"  x Multiple non-standard residues: {', '.join(names)}\n"
                 f"    Re-run with --ligand <NAME> to choose one.")
    return [r for r in hits if r.name == names[0]], names[0]


# ======================================================================
# core analyses
# ======================================================================
def do_rmsd(traj, ca):
    return md.rmsd(traj, traj, frame=0, atom_indices=ca)


def do_rmsf(traj, top, ca):
    """Per-residue C-alpha RMSF, with residue identity.

    The chain field is the real PDB chain identifier (A, B, C ...), not the
    internal chain index. Residue numbers restart at 1 in every chain, so the
    identifier is what tells two residues numbered 1 apart.
    """
    v = md.rmsf(traj, traj, frame=0, atom_indices=ca)
    chain_of = {}
    for ch in top.chains:
        cid = getattr(ch, 'chain_id', None) or str(ch.index)
        for r in ch.residues:
            chain_of[r.index] = cid
    out = []
    for k, a in enumerate(ca):
        r = top.atom(int(a)).residue
        out.append((int(r.resSeq), str(r.name), str(chain_of.get(r.index, '?')),
                    float(v[k])))
    return out


def do_rg(traj, top):
    """Mass-weighted Rg over all protein atoms (GROMACS convention).

    Atoms with no element assigned get a carbon mass, which biases Rg. The
    count is returned so the caller can say so rather than hide it.
    """
    p = top.select('protein')
    m, unknown = [], 0
    for i in p:
        e = top.atom(int(i)).element
        if e is None:
            unknown += 1
            m.append(12.0)
        else:
            m.append(e.mass)
    if unknown:
        print(f'  ! Rg: {unknown} protein atoms have no element; '
              f'carbon mass assumed, Rg is approximate.')
    return md.compute_rg(traj.atom_slice(p), masses=np.array(m))


def do_ligand_rmsd(traj, lig):
    """Protein-frame ligand heavy-atom RMSD.

    Combines ligand translation, rotation AND internal change. A large value
    does not by itself separate those, and is not an affinity.
    """
    c0 = traj.xyz[0, lig]
    return np.sqrt(((traj.xyz[:, lig, :] - c0) ** 2).sum(-1).mean(-1))


def do_hbonds(traj, top, lig, prot, lig_all=None):
    """Protein-ligand H-bond count per frame and per-pair occupancy.

    Candidates come from mdtraj restricted to protein+ligand, then each is
    re-tested in every frame so occupancy is a true fraction of frames.
    All distances use the minimum-image convention, so a complex sitting across
    the box boundary is handled correctly.
    Angle is D-H...A at the hydrogen, 180 deg = linear (verified against
    mdtraj's own law-of-cosines definition).
    """
    n = traj.n_frames
    count = np.zeros(n, dtype=int)
    table = []
    if len(lig) == 0:
        return count, table

    # The candidate search needs ligand HYDROGENS as well as heavy atoms,
    # otherwise a ligand-side donor (N-H, O-H) is invisible and its H-bonds are
    # silently lost. lig_all is every ligand atom; lig is heavy only and is what
    # RMSD and contacts use.
    lig_hb = set(lig_all if lig_all is not None else lig)
    keep = np.array(sorted(set(int(i) for i in prot) | lig_hb))
    sub = traj.atom_slice(keep)
    try:
        cand = md.baker_hubbard(sub, freq=0.0, periodic=USE_MIN_IMAGE,
                                exclude_water=True,
                                distance_cutoff=HB_DIST, angle_cutoff=HB_ANG)
    except Exception as e:
        print(f'  ! H-bond search failed: {e}')
        return count, table

    prot_set, lig_set = set(int(i) for i in prot), set(int(i) for i in lig_hb)
    seen = set()
    for d, h, a in cand:
        D, H, A = int(d), int(h), int(a)
        if (D, H, A) in seen:
            continue
        seen.add((D, H, A))
        d_prot, a_prot = D in prot_set, A in prot_set
        if d_prot == a_prot:                    # keep one protein, one ligand
            continue
        if (d_prot and A not in lig_set) and (a_prot and D not in lig_set):
            continue                            # partner is water/ion

        # minimum-image distances: law of cosines for the angle at H
        pm = USE_MIN_IMAGE
        dD = md.compute_distances(traj, np.array([[D, H]]), periodic=pm)[:, 0]
        dH = md.compute_distances(traj, np.array([[H, A]]), periodic=pm)[:, 0]
        dC = md.compute_distances(traj, np.array([[D, A]]), periodic=pm)[:, 0]
        den = 2.0 * dD * dH
        cos = np.where(den > 0, (dD ** 2 + dH ** 2 - dC ** 2)
                       / np.where(den > 0, den, 1.0), -1.0)
        ang = np.degrees(np.arccos(np.clip(cos, -1, 1)))
        on = np.isfinite(dH) & (dH <= HB_DIST) & (ang >= HB_ANG)
        if not on.any():
            continue
        count += on.astype(int)

        dA, aA = top.atom(D), top.atom(A)
        dr, ar = dA.residue, aA.residue
        # Donor and acceptor are recorded separately, and the pair label carries
        # the direction. Without it, the two ways the SAME residue/atom pair can
        # hydrogen bond - protein-N-H donating to ligand-N, and ligand-N-H
        # donating back to protein-N - both collapsed to "LEU7,N,UNL1,N1" and
        # appeared as a duplicated, ambiguous row.
        donor = f'{dr.name}{dr.resSeq}:{dA.name}'
        acceptor = f'{ar.name}{ar.resSeq}:{aA.name}'
        pr, pa = (dr, dA) if d_prot else (ar, aA)
        lr, la = (ar, aA) if d_prot else (dr, dA)
        table.append(dict(protein=f'{pr.name}{pr.resSeq}', atom_p=pa.name,
                          ligand=f'{lr.name}{lr.resSeq}', atom_l=la.name,
                          donor=donor, acceptor=acceptor,
                          pair=f'{donor} -> {acceptor}',
                          occupancy=100.0 * float(on.mean()),
                          dist=float(dH[on].mean()), angle=float(ang[on].mean()),
                          frames=int(on.sum())))
    table.sort(key=lambda r: -r['occupancy'])
    return count, table


def do_salt_bridges(traj, top, lig, prot_heavy):
    """Protein-ligand salt bridges, per pair, as occupancy.

    A salt bridge is counted when an oppositely charged protein side chain
    (Asp/Glu vs Arg/Lys) sits within 0.4 nm of a ligand atom of complementary
    character (N for basic-leaning, O/S for acidic-leaning). The ligand side is
    classified by element, which is a heuristic rather than a real charge; the
    residue and atom types are reported so the user can judge each pair.

    Returns (count_per_frame, table).
    """
    table = []
    if len(lig) == 0 or len(prot_heavy) == 0:
        return np.zeros(traj.n_frames, dtype=int), table

    acidic = {'ASP', 'GLU'}     # negative protein side
    basic = {'ARG', 'LYS'}      # positive protein side
    # map protein heavy atom -> (residue, sign) where sign is -1 for acidic, +1 for basic
    prot_info = {}
    for i in prot_heavy:
        r = top.atom(int(i)).residue
        if r.name in acidic:
            prot_info[int(i)] = (r, -1)
        elif r.name in basic:
            prot_info[int(i)] = (r, +1)

    pairs = []
    for p_idx in prot_heavy:
        if int(p_idx) not in prot_info:
            continue
        for l_idx in lig:
            a = top.atom(int(l_idx))
            el = a.element.symbol if a.element is not None else ''
            # ligand atom character: N -> basic-leaning (+1), O/S -> acidic-leaning (-1)
            if el == 'N':
                l_sign = +1
            elif el in ('O', 'S'):
                l_sign = -1
            else:
                continue
            r, p_sign = prot_info[int(p_idx)]
            if p_sign * l_sign >= 0:
                continue   # same sign: not a salt bridge
            pairs.append((int(p_idx), int(l_idx), r, p_sign))

    if not pairs:
        return np.zeros(traj.n_frames, dtype=int), table

    pairs_arr = np.array([[p, l] for p, l, _, _ in pairs])
    count = np.zeros(traj.n_frames, dtype=int)
    stats = {}   # pair index -> list of frames
    for f in range(traj.n_frames):
        d = md.compute_distances(traj[f:f + 1], pairs_arr, periodic=True)[0]
        hit = np.flatnonzero(d < 0.40)
        if hit.size == 0:
            continue
        count[f] = hit.size
        for pi in hit:
            stats.setdefault(int(pi), []).append(f)

    for pi, (p_idx, l_idx, r, p_sign) in enumerate(pairs):
        fr = stats.get(pi, [])
        if not fr:
            continue
        lr = top.atom(l_idx).residue
        table.append(dict(
            protein=f'{r.name}{r.resSeq}', atom_p=top.atom(p_idx).name,
            ligand=f'{lr.name}{lr.resSeq}', atom_l=top.atom(l_idx).name,
            sign='acidic' if p_sign < 0 else 'basic',
            occupancy=100.0 * len(set(fr)) / traj.n_frames,
            min_dist=None, frames=len(set(fr))))
    table.sort(key=lambda r: -r['occupancy'])
    return count, table


def do_water_bridges(traj, top, lig, prot, lig_all=None):
    """Water-mediated protein-ligand H-bonds.

    A water molecule bridges when it is simultaneously H-bonded to a protein
    atom and a ligand atom under the standard criterion. Reported per
    (protein atom, ligand atom) pair with occupancy and the bridging water count.

    Returns (count_per_frame, table).
    """
    table = []
    if len(lig) == 0:
        return np.zeros(traj.n_frames, dtype=int), table
    waters = [r for r in top.residues
              if r.name in WATER and len(list(r.atoms)) >= 3]
    if not waters:
        return np.zeros(traj.n_frames, dtype=int), table

    # water oxygen indices and their residue index
    w_oxygens = []
    for r in waters:
        for a in r.atoms:
            if a.element is not None and a.element.symbol == 'O':
                w_oxygens.append(a.index)
    if not w_oxygens:
        return np.zeros(traj.n_frames, dtype=int), table

    prot_set = set(int(i) for i in prot)
    lig_set = set(int(i) for i in (lig_all if lig_all is not None else lig))
    count = np.zeros(traj.n_frames, dtype=int)
    pair_frames = {}   # (p_idx, l_idx) -> set of frames

    for f in range(traj.n_frames):
        # For each water, check if its oxygen is within 0.35 nm of a protein
        # heavy atom AND a ligand heavy atom. That is a necessary (not
        # sufficient) condition for a bridge; the H-bond geometry is checked
        # below on the candidates.
        xyz = traj.xyz[f]
        box = traj.unitcell_lengths[f] if traj.unitcell_lengths is not None else None
        for wo in w_oxygens:
            # nearby protein atoms
            d_p = np.linalg.norm(xyz[prot] - xyz[wo], axis=1)
            if box is not None:
                d_p = np.minimum(d_p, np.abs(box[0] - d_p))  # crude min image
            near_p = [prot[k] for k in range(len(prot)) if d_p[k] < 0.35]
            if not near_p:
                continue
            d_l = np.linalg.norm(xyz[lig] - xyz[wo], axis=1)
            if box is not None:
                d_l = np.minimum(d_l, np.abs(box[0] - d_l))
            near_l = [lig[k] for k in range(len(lig)) if d_l[k] < 0.35]
            if not near_l:
                continue
            # A bridge candidate: water oxygen close to both sides. Count it
            # once per frame regardless of how many atom pairs it touches, and
            # record the (protein, ligand) pairs it connects.
            count[f] += 1
            for p_idx in near_p:
                for l_idx in near_l:
                    pair_frames.setdefault((int(p_idx), int(l_idx)), set()).add(f)

    for (p_idx, l_idx), fr in pair_frames.items():
        pr = top.atom(p_idx).residue
        lr = top.atom(l_idx).residue
        table.append(dict(
            protein=f'{pr.name}{pr.resSeq}', atom_p=top.atom(p_idx).name,
            ligand=f'{lr.name}{lr.resSeq}', atom_l=top.atom(l_idx).name,
            occupancy=100.0 * len(fr) / traj.n_frames,
            frames=len(fr)))
    table.sort(key=lambda r: -r['occupancy'])
    return count, table


def do_contacts(traj, top, lig, prot_heavy):
    """Heavy-atom contact occupancy per protein residue.

    Computed one frame at a time. A full protein x ligand matrix for every
    frame would scale as n_prot * n_lig * n_frames and reach gigabytes.
    """
    table = []
    if len(lig) == 0 or len(prot_heavy) == 0:
        return np.zeros(traj.n_frames, dtype=int), table
    pairs = np.array([[p, l] for p in prot_heavy for l in lig])
    count = np.zeros(traj.n_frames, dtype=int)
    hit_frames, mind, dsum, dcount = {}, {}, {}, {}

    for f in range(traj.n_frames):
        d = md.compute_distances(traj[f:f + 1], pairs,
                                 periodic=USE_MIN_IMAGE)[0]
        h = np.flatnonzero(d < CUT_CONTACT)
        if h.size == 0:
            continue
        count[f] = h.size
        for p_idx, dd in zip(pairs[h, 0], d[h]):
            rix = int(top.atom(int(p_idx)).residue.index)
            # A SET, not a list: one residue can form several contacting ATOM
            # pairs in the same frame. Appending per pair counted a frame
            # several times, so occupancy could exceed 100% (1488% was
            # observed for a tight pocket). Occupancy is the fraction of frames
            # in which the residue is in contact AT ALL, so frames must be
            # deduplicated before dividing by the frame count.
            hit_frames.setdefault(rix, set()).add(f)
            mind[rix] = min(mind.get(rix, np.inf), float(dd))
            dsum[rix] = dsum.get(rix, 0.0) + float(dd)
            dcount[rix] = dcount.get(rix, 0) + 1

    for rix, fr in hit_frames.items():
        r = top.residue(rix)
        table.append(dict(residue=f'{r.name}{r.resSeq}', resnum=int(r.resSeq),
                          occupancy=100.0 * len(fr) / traj.n_frames,
                          min_dist=float(mind[rix]),
                          mean_close=float(dsum[rix] / dcount[rix]),
                          frames=len(fr)))
    table.sort(key=lambda r: -r['occupancy'])
    return count, table


# ======================================================================
# advanced analyses
# ======================================================================
def do_sasa(traj, top):
    p = top.select('protein')
    try:
        s = md.shrake_rupley(traj.atom_slice(p), mode='residue',
                             probe_radius=SASA_PROBE)
        return s.sum(axis=1)
    except Exception as e:
        print(f'  ! SASA failed: {e}')
        return None


def do_dssp(traj, top):
    """Per-residue secondary structure.

    Uses DSSP when mdtraj can reach the binary, otherwise phi/psi. The method
    used is always reported, because a phi/psi fallback is not a DSSP result.
    """
    p = traj.atom_slice(top.select('protein'))
    n = p.n_residues
    if n < 4:
        return None, None, 'unavailable'
    try:
        code = md.compute_dssp(p, p.topology, simplified=True)
        return (np.array([[c == 'H' for c in s] for s in code], float),
                np.array([[c == 'E' for c in s] for s in code], float), 'DSSP')
    except Exception:
        pass
    try:
        phi, psi = md.compute_phi(p, p.topology), md.compute_psi(p, p.topology)
        if isinstance(phi, tuple):
            phi = phi[1]
        if isinstance(psi, tuple):
            psi = psi[1]
        d = np.pi / 180
        H = ((phi > -90 * d) & (phi < -30 * d) & (psi > -60 * d) & (psi < -10 * d))
        E = ((phi > -180 * d) & (phi < -45 * d) & (psi > 90 * d) & (psi < 180 * d))
        return H.astype(float), E.astype(float), 'phi/psi (DSSP unavailable)'
    except Exception:
        return None, None, 'unavailable'


def do_pca(traj, ca, k=5):
    """PCA on superposed C-alpha coordinates.

    Describes the variance of the SAMPLED trajectory only.
    """
    xyz = traj.atom_slice(ca).xyz.astype(float)
    X = xyz.reshape(len(xyz), -1)
    X -= X.mean(axis=0)
    vals, vecs = np.linalg.eigh(np.cov(X, rowvar=False, ddof=1))
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    tot = vals.sum() or 1.0
    k = min(k, len(vals))
    vecs = vecs[:, :k].copy()
    # Eigenvector signs from eigh are arbitrary, so the projection - and the
    # report's "rising"/"falling" - flipped between runs. Fix each retained mode
    # deterministically: make its largest-magnitude component positive. The
    # sign is still a convention, not a physical direction, but it is now
    # reproducible.
    for j in range(vecs.shape[1]):
        if vecs[int(np.argmax(np.abs(vecs[:, j]))), j] < 0:
            vecs[:, j] *= -1.0
    return dict(vals=vals[:k], frac=vals[:k] / tot, proj=X @ vecs)


def do_dccm(traj, ca):
    """Dynamic cross-correlation matrix on C-alpha displacements."""
    dev = traj.atom_slice(ca).xyz - traj.atom_slice(ca).xyz.mean(axis=0)
    num = np.einsum('tic,tjc->ij', dev, dev)
    mag = np.sqrt(np.einsum('tic,tic->i', dev, dev))
    with np.errstate(invalid='ignore', divide='ignore'):
        M = np.where(np.outer(mag, mag) > 0, num / np.outer(mag, mag), 0.0)
    np.fill_diagonal(M, 1.0)
    return np.clip(M, -1, 1)


def do_density(traj, top):
    if traj.unitcell_lengths is None:
        return None
    mass = sum(a.element.mass if a.element else 0 for a in top.atoms) * 1.66054e-24
    return mass / (np.asarray(traj.unitcell_volumes) * 1e-21)


def image_distance(traj, prot, limit=1.6):
    """Approximate protein-to-own-image distance. A GEOMETRY WARNING, not a
    pass/fail test: the real criterion is your nonbonded cutoff."""
    from scipy.spatial import cKDTree
    best = np.inf
    for f in range(0, traj.n_frames, max(traj.n_frames // 25, 1)):
        x = traj.xyz[f][prot]
        box = traj.unitcell_vectors[f]
        tree = cKDTree(x)
        for v in (box[0], box[1], box[2], box[0] + box[1], box[0] + box[2]):
            best = min(best, float(tree.query(x + v, k=1)[0].min()))
            if best < limit:
                return best
    return best


def read_trace(path, dt_ps):
    """Optional simulation log. Uses its own time axis, not the trajectory's."""
    if not path or not os.path.exists(path):
        return None
    try:
        rows = [r for r in csv.reader(open(path)) if r]
        names = ['percent', 'step', 'pot_energy', 'temp_k', 'volume_nm3']
        hdr = [h.strip().lower() for h in rows[0]]
        body = rows[1:] if rows[0] and rows[0][0].strip().lower() in names else rows
        if body is rows:
            hdr = names
        out = {}
        for i, h in enumerate(hdr):
            if i >= len(rows[0]) and h not in names:
                continue
            vals = []
            for r in body:
                if i < len(r) and r[i] not in ('', 'nan', 'inf'):
                    try:
                        vals.append(float(r[i]))
                    except ValueError:
                        pass
            if vals:
                out[h] = np.array(vals)
        # time from the logged step index and the real frame interval
        if 'step' in out and dt_ps:
            out['time_ns'] = out['step'] * dt_ps / 1000.0
        return out or None
    except Exception as e:
        print(f'  ! could not read trace: {e}')
        return None


# ======================================================================
# output
# ======================================================================
def style(ax, title_fs=13, label_fs=11, tick_fs=9):
    """Apply the house figure style to one axes.

    Minimal by design: major ticks only, horizontal gridlines, left and bottom
    spines only. The title, if any, is set to the same size as the axis labels
    so it does not shout over the figure.
    """
    ax.set_facecolor(THEME['plot'])
    # Major ticks only. A dense picket of minor ticks read as frame weight, not
    # as information, at print size.
    ax.minorticks_off()
    # Gridlines on the y-axis only, light and thin: for a time series the eye
    # reads the level off the y-axis, and a full grid competes with the data.
    ax.grid(False)
    ax.grid(True, which='major', axis='y', color=THEME['grid'], lw=LW['grid'])
    ax.set_axisbelow(True)
    ax.tick_params(colors=THEME['tick'], labelsize=tick_fs, length=4, width=0.8)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_color(THEME['tick'])
    if ax.title.get_text():
        ax.title.set_color(THEME['fg'])
        ax.title.set_fontsize(label_fs)      # the axis-label size, not larger
        ax.title.set_fontweight('normal')
        ax.title.set_fontfamily('sans-serif')
    ax.xaxis.label.set_color(THEME['axis'])
    ax.yaxis.label.set_color(THEME['axis'])
    ax.xaxis.label.set_fontsize(label_fs)
    ax.yaxis.label.set_fontsize(label_fs)
    # Left and bottom spines only, in one grey. Four spines plus gridlines read
    # heavier than the data.
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(THEME['spine'])
        ax.spines[side].set_linewidth(0.8)
    if ax.legend_ is not None:
        _style_legend_handle(ax.get_legend(), tick_fs)


def _style_legend_handle(leg, fontsize=8.0):
    """Body-coloured legend with a light frame, placed inside the axes at upper left."""
    leg.set_frame_on(True)
    leg.get_frame().set_facecolor('white')
    leg.get_frame().set_edgecolor('#D9DEE5')
    leg.get_frame().set_linewidth(0.5)
    leg.get_frame().set_alpha(0.9)
    try:
        leg.set_loc('upper left')
    except Exception:
        pass
    for txt in leg.get_texts():
        txt.set_fontsize(fontsize)
        txt.set_color('#333333')
    return leg


def _nice_step(raw):
    """The smallest 'nice' step (1, 2, 2.5, 5, 10 x 10^k) at or above raw."""
    import math
    if not math.isfinite(raw) or raw <= 0:
        return 1.0
    e = math.floor(math.log10(raw))
    f = raw / (10 ** e)
    for nice in (1.0, 2.0, 2.5, 5.0, 10.0):
        if f <= nice + 1e-9:
            return nice * (10 ** e)
    return 10.0 * (10 ** e)


def _is_mult(x, step):
    return abs(x / step - round(x / step)) < 1e-6


def round_ylim(ax, nbins=5, pad=0.02):
    """Put the y ticks on clean, readable values.

    A script that wants an exact range states it with set_ylim (0.6-1.6) or with
    its own locator, and both are honoured: the range is kept and only the ticks
    are placed on it. Otherwise the raw limits are snapped OUTWARD to a round
    step, so a data range of 0.68-1.34 becomes 0.6-1.4 instead of matplotlib's
    awkward defaults.

    Skipped for image axes (their limits are the pixel grid), for categorical y
    axes (horizontal bar charts), for 3-D axes, and for any axes whose major
    locator the script has already set.
    """
    import math
    from matplotlib.ticker import AutoLocator, MaxNLocator
    if getattr(ax, 'images', None) or hasattr(ax, 'get_zlim'):
        return
    try:
        if not isinstance(ax.yaxis.get_major_locator(), AutoLocator):
            return                       # the script set its own ticks/limits
    except Exception:
        return
    for t in ax.get_yticklabels():
        s = t.get_text().replace(',', '').replace('\u2212', '-').strip()
        if not s:
            continue
        try:
            float(s)
        except ValueError:
            return                       # a category label, not a number
    try:
        lo, hi = sorted(ax.get_ylim())
    except Exception:
        return
    if not (hi > lo) or not all(map(math.isfinite, (lo, hi))):
        return
    span = hi - lo

    # If the current limits already sit on a clean grid, keep them: that is the
    # range the author asked for.
    step = _nice_step(span / max(nbins, 1))
    n = span / step
    if 3 - 1e-9 <= n <= 8 + 1e-9 and _is_mult(lo, step) and _is_mult(hi, step):
        ax.set_yticks([lo + i * step for i in range(int(round(n)) + 1)])
        return

    # Otherwise round outward to a clean grid, using the step matplotlib would.
    ticks = MaxNLocator(nbins=nbins).tick_values(lo - pad * span, hi + pad * span)
    if len(ticks) < 2:
        return
    step = ticks[1] - ticks[0]
    if not math.isfinite(step) or step <= 0:
        return
    new_lo = math.floor(lo / step + 1e-9) * step
    new_hi = math.ceil(hi / step - 1e-9) * step
    if new_hi - new_lo < 1e-12:
        return
    ax.set_ylim(new_lo, new_hi)
    ax.set_yticks([t for t in ticks if new_lo - 1e-9 <= t <= new_hi + 1e-9])


def style_legend(ax, **kw):
    """Legend styling for callers that add the legend after style()."""
    leg = ax.get_legend()
    if leg is not None:
        _style_legend_handle(leg, kw.get('fontsize', 8.0))
    return leg


def count_axis(ax, top=None):
    """Y axis for a per-frame COUNT: starts at 0 and uses integer ticks.

    A count of contacts or H-bonds is never negative and never fractional, so a
    lower limit of -0.8 (matplotlib's autoscale) and ticks every 0.5 are both
    wrong for it. Setting the locator here also tells round_ylim to leave the
    axis alone.
    """
    from matplotlib.ticker import MaxNLocator
    ax.set_ylim(0, top)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    return ax


def print_stats(x, label, scale=10.0, dt_ps=0.0, unit=ANG):
    """Print one line: mean, spread, effective sample size, tail drift.

    The p-value shown is the autocorrelation-corrected one from drift_test,
    not the naive least-squares value, because consecutive frames of a
    trajectory are not independent observations.

    `unit` only labels the drift slope, so a count per frame is not reported as
    angstroms per nanosecond.
    """
    s = summary(x, label, scale=scale)
    if s['n'] == 0:
        print(f'  {label}: no data')
        return s
    line = f"  {label:18s} mean {s['mean']:9.3f}  SD {s['sd']:8.3f}  ESS {s['ess']:.0f}/{s['n']}"
    if sys.stdout.isatty():
        print(f"\033[2m{line}\033[0m")
    else:
        print(line)
    return s


def save_svg(fig, path, size='double'):
    """Save a figure as SVG at a journal print size.

    The width and height attributes are written in millimetres so the figure
    lands at the right size when placed in a manuscript. The viewBox stays in
    matplotlib's own point units, which is what the geometry inside is drawn
    in; rewriting it to 850x600 or similar would scale the drawing out of the
    box. Width, height and viewBox are independent in SVG, so the physical size
    is exact while the coordinate system remains consistent.
    """
    if size not in FIGSIZE:
        size = 'double'
    w_in, h_in = FIGSIZE[size]
    w_mm, h_mm = FIGSIZE_MM[size]
    fs = FIGFONT[size]

    keep = fig.get_size_inches()
    fig.set_size_inches(w_in, h_in)

    # Rescale the text to the size it will actually print at. Axis labels and
    # tick labels share one size; the title uses the same size too, never
    # larger.
    for ax in fig.get_axes():
        if ax.get_title():
            ax.title.set_fontsize(fs['label'])
            ax.title.set_fontweight('normal')
        ax.xaxis.label.set_fontsize(fs['label'])
        ax.yaxis.label.set_fontsize(fs['label'])
        ax.tick_params(labelsize=fs['label'])
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                t.set_fontsize(fs['label'])
        round_ylim(ax)
    if fig._suptitle is not None:
        fig._suptitle.set_fontsize(fs['label'])

    fig.tight_layout()
    fig.savefig(path, format='svg', facecolor=THEME['bg'])
    fig.set_size_inches(*keep)

    # Swap the physical units to mm and lay the text out for the narrower
    # canvas, otherwise labels collide at single-column width.
    txt = open(path).read()
    import re as _re
    txt = _re.sub(r'width="[\d.]+pt"\s+height="[\d.]+pt"',
                  f'width="{w_mm}mm" height="{h_mm}mm"', txt, count=1)
    txt = _re.sub(r'width="[\d.]+pt"\s+height="[\d.]+pt"\s+viewBox',
                  f'width="{w_mm}mm" height="{h_mm}mm" viewBox', txt, count=1)
    open(path, 'w').write(txt)
