#  Prometheus MD: the GOLD Standard in portable Molecular Dynamics for Protein-Ligand Complexes
# Coded by the user
# ver 3.4.1: Production Reliability & Optimized I/O Performance Suite
# (c) 2026

import os
import subprocess
import sys

# --- Failsafe Headless Matplotlib Backend Initialization ---
os.environ['MPLBACKEND'] = 'Agg'

import glob
import json
import math
import time
import random
import pickle
import tempfile
import argparse
import shutil
import numpy as np
from openmm.app import *
from openmm import *
from openmm.unit import *
from pdbfixer import PDBFixer

# --- Ligand support check with detailed error catching ---
HAS_GAFF = False
GAFF_IMPORT_ERROR = None
try:
    from openmmforcefields.generators import GAFFTemplateGenerator
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import rdFMCS
    from rdkit.Chem import rdMolAlign
    from rdkit.Geometry import Point3D
    from openff.toolkit.topology import Molecule as OFFMolecule
    HAS_GAFF = True
except ImportError as e:
    GAFF_IMPORT_ERROR = str(e)

# SMIRNOFF (OpenFF small-molecule FF) needs no external binaries, so it is a
# usable fallback when AmberTools (antechamber/parmchk2/sqm) is unavailable.
try:
    from openmmforcefields.generators import SMIRNOFFTemplateGenerator
    HAS_SMIRNOFF = True
except Exception:
    HAS_SMIRNOFF = False

# --- MDTraj XTC reporter check ---
HAS_MDTRAJ = False
try:
    from mdtraj.reporters import XTCReporter
    HAS_MDTRAJ = True
except ImportError:
    pass

STANDARD_AA = {'ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE',
               'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL',
               'HID','HIE','HIP','CYX','CYM'}
# Terminal caps. These are covalently bonded to the protein chain, not free
# small molecules, so they must never be routed to GAFF ligand parameterisation.
# Amber14 templates ACE and NME natively as ordinary residues, so treating them
# as protein is both correct and sufficient. Add other cap names here as needed
# (e.g. CALA/NALA, NMA) rather than adding them to STANDARD_AA.
PROTEIN_CAPS = {'ACE','NME'}
STANDARD_NA = {'DA','DC','DG','DT','A','C','G','U','ADE','CYT','GUA','THY','URA',
               'DA5','DC5','DG5','DT5','DA3','DC3','DG3','DT3'}
WATER_NAMES = {'HOH','WAT','SOL','TIP3','TIP4'}
ION_NAMES = {
    # Monovalent cations
    'NA', 'NA+', 'SOD', 'K', 'K+', 'POT', 'LI', 'LI+', 'RB', 'RB+', 'CS', 'CS+',
    # Monovalent anions
    'CL', 'CL-', 'CLA', 'BR', 'BR-', 'I', 'I-', 'F', 'F-',
    # Divalent cations
    'CA', 'CA2+', 'CAL', 'MG', 'MG2+', 'MG2', 'ZN', 'ZN2+', 'ZN2',
    'FE', 'FE2+', 'MN', 'MN2+', 'CU', 'CU2+', 'NI', 'NI2+',
    'CO', 'CO2+', 'CD', 'CD2+', 'HG', 'HG2+', 'PB', 'PB2+',
    'SN', 'SN2+', 'PD', 'PD2+', 'PT', 'PT2+', 'AG', 'AG2+',
    'SR', 'SR2+', 'BA', 'BA2+', 'BE', 'BE2+', 'RA', 'RA2+',
    'V', 'V2+', 'YB', 'YB2+', 'SM', 'SM2+', 'EU', 'EU2+',
    # Trivalent cations
    'AL', 'AL3+', 'FE3+', 'CR', 'CR3+', 'IN', 'IN3+',
    'TL', 'TL3+', 'Y', 'Y3+', 'LA', 'LA3+', 'CE', 'CE3+',
    'PR', 'PR3+', 'ND', 'ND3+', 'SM3+', 'EU3+',
    'GD', 'GD3+', 'TB', 'TB3+', 'DY', 'DY3+',
    'ER', 'ER3+', 'TM', 'TM3+', 'LU', 'LU3+',
    # Tetravalent cations
    'HF', 'HF4+', 'ZR', 'ZR4+', 'CE4+', 'TH', 'TH4+',
    'PU', 'PU4+',
    # NOTE: 'U' is deliberately NOT listed. Uranium is vanishingly rare in
    # biological structures, whereas RNA uracil is commonly written as 'U';
    # stripping it would silently delete a nucleotide from an RNA system.
}

# Metals that are normally part of the structure rather than the
# crystallisation solution. These are NOT stripped by default: deleting a
# structural Zn or Mg leaves a protein missing its metal, and the resulting
# system will not refold correctly no matter how long it is simulated.
STRUCTURAL_METALS = {'ZN', 'ZN2+', 'MG', 'MG2+', 'FE', 'FE2+', 'FE3+',
                     'CU', 'CU2+', 'MN', 'MN2+', 'NI', 'NI2+', 'CO', 'CO2+',
                     'CA', 'CA2+', 'CD', 'CD2+', 'HG', 'HG2+', 'PB', 'PB2+'}
# Default: keep structural metals. --strip-metals forces the old behaviour for
# systems where the metal really is crystallisation junk.
KEEP_METALS = True

# Crystallization solvents & buffers to strip (Blacklist)
CRYSTAL_ARTIFACTS = {'SO4', 'EDO', 'LIH', 'PO4', '017', 'DMS', 'GOL', 'IPA', 'ACT'}

# Supported water models: name -> (forcefield XML, openmm addSolvent model)
# amber14 water XMLs embed the full MonovalentIon set (Na/Cl/K...), so these
# combos are self-consistent. tip5p uses charmm36 water XML (conflicts with
# amber14 1-4 scales if mixed with amber14 protein).
WATER_MODELS = {
    'tip3p':    ('amber14/tip3p.xml',    'tip3p'),
    'tip3pfb':  ('amber14/tip3pfb.xml',  'tip3p'),
    'spce':     ('amber14/spce.xml',     'spce'),
    'tip4pew':  ('amber14/tip4pew.xml',  'tip4pew'),
    'tip4pfb':  ('amber14/tip4pfb.xml',  'tip4p'),
    'tip5p':    ('charmm36/tip5p.xml',   'tip5p'),
    'tip5pew':  ('charmm36/tip5pew.xml', 'tip5p'),
    'tip4p2005':('charmm36/tip4p2005.xml','tip4p'),
    'swm4ndp':  ('charmm36/swm4ndp.xml', 'swm4ndp'),
    'opc':      ('opc.xml',              'tip4pew'),
}

# Formats the ligand template reader can actually parse. A .pdb is NOT one of
# them: PDB carries no bond orders, so using it as a parameterisation template
# would silently produce wrong charges and wrong GAFF atom types.
LIGAND_TEMPLATE_EXTS = ('.sdf', '.mol2', '.mol')


def preflight_checks(args):
    """Validate everything cheap before any expensive work starts.

    The failures checked here are the ones that otherwise surface minutes or
    hours later, as a Python traceback from deep inside topology building:
    a missing input, a ligand template in a format the reader cannot use, box
    flags that are silently ignored, or a length flag that overrides another.

    Returns a list of human-readable errors. Empty means the arguments are
    self-consistent; it does NOT mean the science is right.
    """
    errors = []
    warnings_ = []

    # ---- input structure -------------------------------------------------
    if args.pdb and not os.path.exists(args.pdb):
        errors.append(f"structure file not found: {args.pdb}")
    elif args.pdb and not os.path.isfile(args.pdb):
        errors.append(f"structure path is not a file: {args.pdb}")

    _supported_ff = {'amber14','amber19','charmm36','charmm36_2024','amber96','amber99sb','amber99sbildn','amber99sbnmr','amber03','amber10','amberfb15'}
    if getattr(args, 'forcefield', None) and args.forcefield not in _supported_ff:
        errors.append(f"force field '{args.forcefield}' is not supported by the fixed-charge pipeline. "
                      f"Supported: {', '.join(sorted(_supported_ff))}")

    # --ligand-resname sanity check (lightweight PDB scan)
    if getattr(args, 'ligand_resname', None) and getattr(args, 'pdb', None) and os.path.exists(args.pdb):
        try:
            with open(args.pdb) as _f:
                _found = any(l[17:20].strip() == args.ligand_resname for l in _f if l.startswith(('ATOM','HETATM')))
            if not _found:
                errors.append(f"ligand residue name '{args.ligand_resname}' not found in {args.pdb}")
        except Exception:
            pass

    if args.batch and not os.path.exists(args.batch):
        errors.append(f"batch file not found: {args.batch}")
    elif args.batch:
        try:
            samples = parse_batch_file(args.batch, quiet=True)
        except SystemExit:
            samples = []
        for name, pdb, lig in samples:
            if not os.path.exists(pdb):
                errors.append(f"batch sample '{name}': structure not found: {pdb}")
            elif not os.path.isfile(pdb):
                errors.append(f"batch sample '{name}': not a file: {pdb}")
            if lig:
                if not os.path.exists(lig):
                    errors.append(f"batch sample '{name}': ligand template not found: {lig}")
                else:
                    ext = os.path.splitext(lig)[1].lower()
                    if ext not in LIGAND_TEMPLATE_EXTS:
                        errors.append(f"batch sample '{name}': unsupported ligand format '{ext}' for {lig}")

    # ---- ligand template -------------------------------------------------
    if args.ligand:
        if not os.path.exists(args.ligand):
            errors.append(f"ligand template not found: {args.ligand}")
        else:
            ext = os.path.splitext(args.ligand)[1].lower()
            if ext not in LIGAND_TEMPLATE_EXTS:
                errors.append(
                    f"ligand template '{os.path.basename(args.ligand)}' has "
                    f"unsupported format '{ext}'.\n"
                    f"      Supported: {', '.join(LIGAND_TEMPLATE_EXTS)}\n"
                    f"      Convert it, e.g.:\n"
                    f"        obabel {args.ligand} -O ligand.sdf --partialcharge gasteiger\n"
                    f"      A PDB cannot be used directly: it stores no bond "
                    f"orders, so the\n"
                    f"      resulting charges and atom types would be wrong.")

    # ---- flags that do nothing in the current mode -----------------------
    if args.vacuum:
        ignored = []
        if getattr(args, 'box_shape', 'cube') != 'cube':
            ignored.append('--box-shape')
        if getattr(args, 'box_padding', 1.0) != 1.0:
            ignored.append('--box-padding')
        if getattr(args, 'box_vectors', None):
            ignored.append('--box-vectors')
        if ignored:
            warnings_.append(
                f"{', '.join(ignored)} ignored: --vacuum builds no box, so "
                f"there is nothing to shape or pad.")

    # ---- length flags that override each other ---------------------------
    # Same precedence as get_run_times(): validate-1ns > fast > test > steps.
    gates = [n for n, a in (('--validate-1ns', 'validate_1ns'),
                            ('--fast', 'fast'), ('--test', 'test'),
                            ('--smoke', 'smoke'), ('--steps', 'steps'))
             if getattr(args, a, None)]
    if len(gates) > 1:
        warnings_.append(
            f"{', '.join(gates)} were all given. Only the first takes effect "
            f"({gates[0]}).")
    if gates and getattr(args, 'production_ns', None):
        warnings_.append(
            f"{gates[0]} overrides --production-ns; the run length will be set "
            f"by {gates[0]}.")

    # ---- hardware / performance ------------------------------------------
    # Reject an impossible precision up front rather than letting the platform
    # silently substitute a different one, which would change the numerics
    # without saying so.
    if getattr(args, 'precision', 'auto') != 'auto':
        _p = args.precision
        if _p == 'mixed' and getattr(args, 'platform', 'auto') == 'cpu':
            errors.append(
                "--precision mixed is a GPU option; the CPU platform does not "
                "support it.\n      Use --precision single or --precision double "
                "with --platform cpu.")


    # ---- ranges ----------------------------------------------------------
    if getattr(args, 'temperature', None) is not None and not (0 < args.temperature < 1000):
        errors.append(f"temperature {args.temperature} K is outside a sane range (0-1000 K)")
    if getattr(args, 'production_ns', None) is not None and args.production_ns <= 0:
        errors.append(f"--production-ns must be positive, got {args.production_ns}")
    if getattr(args, 'steps', None) is not None and args.steps < 1:
        errors.append(f"--steps must be at least 1, got {args.steps}")
    if getattr(args, 'multirun', 1) < 1:
        errors.append(f"--multirun must be at least 1, got {args.multirun}")

    # ---- science warnings (not errors) ----------------------------------
    if args.vacuum:
        warnings_.append(
            "--vacuum runs with no solvent and no dielectric screening. Long-range "
            "electrostatics are\n      far stronger than reality and exposed "
            "polar groups are unsolvated, so a\n      compact or flat-looking "
            "RMSD here does NOT indicate a stable fold.\n      Results are not "
            "comparable to a solvated run or to published values.")

    if errors:
        print("\n" + "─" * 66)
        print(" INPUT ERRORS - nothing was run")
        print("─" * 66)
        for e in errors:
            print(f"  x {e}")
        print("─" * 66 + "\n")
    for w in warnings_:
        print(f"  ! {w}")
    if warnings_:
        print()

    return errors


_section_first = [True]

class _BoxedSection:
    """Context manager that wraps printed output in a light-gray box."""
    def __init__(self, title):
        self.title = title
        self._buf = []
        self._old_print = None
    def __enter__(self):
        self._old_print = __builtins__.print
        def _boxed(*args, **kw):
            text = ' '.join(str(a) for a in args)
            for line in text.split('\n'):
                self._buf.append(line)
        __builtins__.print = _boxed
        return self
    def __exit__(self, *exc):
        __builtins__.print = self._old_print
        width = 76
        pad = 71 - len(self.title)
        if not _section_first[0]:
            print(f"  └{'─' * 74}┘")
        _section_first[0] = False
        print(f"\n  ┌─ {self.title} {'─' * pad}┐")
        for line in self._buf:
            print(f"  │ {line.ljust(width - 4)} │")
        print(f"  └{'─' * 74}┘")

def section(title):
    """Print a section header with a thin rule."""
    width = 54
    bar = "─" * width
    print(f"\n  {bar}")
    print(f"  {title}")
    print(f"  {bar}")

def print_intro_banner(add_slogan_separator=True):
    width = 78
    bar = "═" * width
    print(f"\n╔{bar}╗")
    print(f"║{'PROMETHEUS MD':^{width}}║")
    print(f"║{'Portable Molecular Dynamics for Protein-Ligand Systems':^{width}}║")
    print(f"╚{bar}╝\n")

def get_run_times(args):
    timestep = 0.004              # 4 fs timestep
    nvt_time = 250                # 250 ps NVT
    equil_time = 750              # 750 ps NPT
    production_time = 50000       # 50,000 ps = 50 ns
    report_interval = 2500        # 2,500 steps x 0.004 ps = 10 ps/frame
    if args.validate_1ns:
        production_time = 1000                        # 1,000 ps = 1 ns
        report_interval = 1250                        # 1,250 steps x 0.004 ps = 5 ps/frame > 200 frames in 1 ns
    elif args.fast:
        production_time = 1000
        report_interval = 2500
    elif getattr(args, 'smoke', False):
        n = int(getattr(args, 'steps', None) or 10)
        production_time = n * timestep      # 10 steps by default
        nvt_time = 1
        equil_time = 1
        report_interval = 1                  # one frame per step, so the DCD is never empty
    elif args.test:
        production_time = 2
        nvt_time = 2
        equil_time = 2
        report_interval = 500
    elif args.steps:
        n = max(1, int(args.steps))
        production_time = n * timestep               # --steps 5 > 5 production steps (absolute minimum)
        nvt_time = 1
        equil_time = 1
        if args.report_every and args.report_every > 0:
            report_interval = max(1, int(args.report_every))
        else:
            report_interval = n                          # 1 frame at the very end, always openable
    elif args.production_ns:
        production_time = int(args.production_ns * 1000)  # e.g. --production-ns 15 > 15,000 ps
    return timestep, nvt_time, equil_time, production_time, report_interval

def print_run_requirements(args, temperature):
    timestep, nvt_time, equil_time, production_time, report_interval = get_run_times(args)
    total_ps = nvt_time + equil_time + production_time
    mode = 'VACUUM' if args.vacuum else f'SOLVATED ({args.box_shape})'
    print("─" * 50)
    print(" SETUP")
    print("─" * 50)
    print(f"  Structure : {os.path.basename(args.pdb) if args.pdb else 'BATCH (' + str(getattr(args, 'batch', None)) + ')'}")
    print(f"  Mode      : {mode}")
    if args.vacuum:
        # Naming a water model in vacuum is misleading: there is no water, so
        # TIP3P is not being used and the run cannot be compared to solvated work.
        print(f"  Force field: {args.forcefield.upper()} (no water model; vacuum)")
    else:
        print(f"  Force field: {args.forcefield.upper()} + {args.water_model.upper()}")
        print(f"  Box padding: {args.box_padding} nm")
    print(f"  Timestep  : {timestep*1000:.0f} fs (HMR)")
    if args.vacuum:
        eq_label = f"{nvt_time} ps NVT + {equil_time} ps NVT"
    else:
        eq_label = f"{nvt_time} ps NVT + {equil_time} ps NPT"
    print(f"  Equilibration: {eq_label}")
    # Which flag actually set the length. These override --production-ns silently,
    # which is the single most common reason a run comes out shorter than expected.
    # Order MUST mirror get_run_times(): validate-1ns > fast > test > steps.
    gate = None
    for name, attr in (('--validate-1ns', 'validate_1ns'), ('--fast', 'fast'),
                       ('--test', 'test'), ('--smoke', 'smoke'),
                       ('--steps', 'steps')):
        if getattr(args, attr, None):
            gate = name
            break
    if gate and getattr(args, 'production_ns', None):
        print(f"  ! {gate} overrides --production-ns "
              f"{args.production_ns}; running {production_time/1000:.2f} ns instead.")
    prod_ps = production_time
    if prod_ps < 1:
        prod_str = f"{prod_ps * 1000:.0f} fs"
    elif prod_ps < 1000:
        prod_str = f"{prod_ps:.2f} ps" if prod_ps < 100 else f"{prod_ps:.0f} ps"
    else:
        prod_str = f"{prod_ps/1000:.2f} ns"
    print(f"  Production : {prod_str} ({int(production_time/timestep):,} steps)")
    print(f"  Total      : {(nvt_time + equil_time + production_time)/1000:.2f} ns "
          f"(includes {(nvt_time + equil_time)/1000:.2f} ns fixed equilibration)")
    frames = int(production_time/(report_interval*timestep)) if report_interval*timestep > 0 else 0
    interval_ps = report_interval * timestep
    if interval_ps < 1:
        interval_str = f"{interval_ps*1000:.1f} fs"
    elif interval_ps < 1000:
        interval_str = f"{interval_ps:.1f} ps"
    else:
        interval_str = f"{interval_ps/1000:.2f} ns"
    print(f"  Frames     : reporter interval {interval_str}")
    print(f"  Temperature: {temperature} K")
    print(f"  Seed       : {args.seed if args.seed else 'random'}")
    traj_fmt = getattr(args, 'traj_format', 'xtc').upper()
    if args.vacuum:
        traj_fmt = "DCD (vacuum mode)"
    elif not HAS_MDTRAJ and traj_fmt in ("XTC", "NC", "TNG"):
        traj_fmt = "DCD (MDTraj missing)"
    print(f"  Trajectory : {traj_fmt}")
    print("─" * 50 + "\n")

def detect_threads(flag=None, is_cpu_only=False):
    """Resolve the CPU helper-thread count.

    Precedence: explicit --threads N > env PROMETHEUS_THREADS > auto-detected.

    Auto-detection deliberately does NOT take every core. On a GPU run these
    threads drive the CPU-side bonded/constraint path and the PME feeder; if
    they occupy all cores the GPU starves waiting on work. On a pure CPU run
    every core genuinely helps, so the cap is lifted.

    Colab and most shared VMs report many vCPUs but give far fewer of them real
    CPU time, so the auto value is capped rather than trusted outright.
    """
    if flag is not None and flag > 0:
        return int(flag)
    env = os.environ.get('PROMETHEUS_THREADS')
    if env and env.strip().isdigit() and int(env) > 0:
        return int(env)

    cores = os.cpu_count() or 4
    # Respect an explicit affinity mask when the platform set one (containers,
    # taskset, cgroup-limited notebooks).
    try:
        if hasattr(os, 'sched_getaffinity'):
            cores = len(os.sched_getaffinity(0)) or cores
    except Exception:
        pass

    if is_cpu_only:
        return max(1, min(cores, 64))
    # GPU present: reserve headroom so the feeder thread is never starved.
    return max(1, min(cores - 1 if cores > 2 else cores, 8))

def supported_precisions(platform):
    """Report which precision values this platform actually accepts.

    Probed by trying to set each one, because OpenMM exposes no public list of
    valid values. Returns only the values that were genuinely accepted.
    """
    good = []
    for v in ('single', 'mixed', 'double'):
        try:
            platform.setPropertyDefaultValue('Precision', v)
            good.append(v)
        except Exception:
            pass
    return good or ['(platform exposes no Precision property)']


def get_best_platform(threads=None, platform_choice='auto', performance_mode='auto',
                      precision_choice='auto'):
    """Pick a compute platform from what this OpenMM build actually provides.

    Nothing here assumes a particular GPU, CUDA version, or vendor. The platform
    list is queried from OpenMM itself, and only platforms present in that list
    are considered. `auto` prefers a GPU platform when one exists and falls back
    to CPU when none is usable; an explicit request for a platform that is not
    installed is an error rather than a silent substitution, because silently
    running a different backend is exactly the kind of surprise that wastes a
    night of GPU time.

    performance_mode only affects implementation-level knobs (precision, CPU
    helper threads, GPU offload of bonded terms). It never touches temperature,
    timestep, cutoff, constraints, or the nonbonded method.
    """
    threads = threads or detect_threads()
    available = {}
    for i in range(Platform.getNumPlatforms()):
        name = Platform.getPlatform(i).getName()
        available[name] = Platform.getPlatform(i)

    gpu_order = ['CUDA', 'HIP', 'OpenCL', 'Metal']
    present_gpu = [n for n in gpu_order if n in available]
    perf = (performance_mode or 'auto').lower()

    def _gpu_tune(plat, name):
        """Apply performance properties that THIS platform actually supports.

        Each is set in its own try/except because OpenMM raises on properties a
        given backend does not implement, and an unknown property must not take
        the whole platform selection down.
        """
        applied, skipped = [], []

        def _set(prop, value, record_precision=False):
            try:
                plat.setPropertyDefaultValue(prop, value)
                applied.append(f"{prop}={value}")
                if record_precision:
                    _PRECISION_USED.value = value
                    return True
            except Exception:
                skipped.append(prop)
            return False

        # CPU helper threads. On a GPU run these drive the bonded/constraint
        # fallback, so they matter; oversubscribing them starves the GPU feeder.
        _set('CPUThreads', str(threads))

        # Precision. GPU offload of the nonbonded inner loop is the big win.
        # Mixed is not offered on every backend, so it is only set when the
        # platform advertises it.
        if precision_choice != 'auto':
            if not _set('Precision', precision_choice, record_precision=True):
                # Requested explicitly, so a failure must be loud rather than
                # silently becoming a different precision.
                sys.exit(
                    f"\n  x --precision {precision_choice} was requested but the "
                    f"{name} platform does not support it.\n"
                    f"    Supported here: {', '.join(supported_precisions(plat))}.\n")
        elif name in ('CUDA', 'HIP', 'OpenCL'):
            _set('Precision', 'mixed', record_precision=True)

        # NOTE: names like 'OpenMM_UseCudaStreams' are NOT real OpenMM
        # properties. They were being set, silently rejected, and counted as
        # "tuning applied". Only names OpenMM actually implements are used here;
        # anything else is left to OpenMM's own defaults.
        if name == 'CPU':
            _set('Threads', str(threads))

        if perf == 'safe' and name != 'CPU':
            # Conservative: full precision rather than mixed.
            _set('Precision', 'double', record_precision=True)
        return applied, skipped

    # ---- explicit request ------------------------------------------------
    if platform_choice and platform_choice != 'auto':
        # CLI names are lowercase; OpenMM reports 'CUDA'/'OpenCL'/'CPU'.
        want = {'cuda': 'CUDA', 'opencl': 'OpenCL', 'cpu': 'CPU',
                'hip': 'HIP', 'metal': 'Metal'}.get(
                    platform_choice.strip().lower(), platform_choice.strip())
        if want not in available:
            sys.exit(
                f"\n  x Platform '{want}' is not available in this OpenMM build.\n"
                f"    Installed platforms: {', '.join(sorted(available))}\n"
                f"    Use --platform auto to pick whatever is available.\n")
        plat = available[want]
        applied, skipped = _gpu_tune(plat, want)
        print(f"  Platform: {want} (explicitly requested)")
        if applied:
            print(f"    tuning: {', '.join(applied)}")
        if want == 'CPU':
            try:
                plat.setPropertyDefaultValue('Threads', str(threads))
            except Exception:
                pass
        return plat

    # ---- auto ------------------------------------------------------------
    if present_gpu:
        name = present_gpu[0]
        plat = available[name]
        applied, skipped = _gpu_tune(plat, name)
        dev = ''
        try:
            dev = plat.getPropertyDefaultValue('DeviceIndex')
        except Exception:
            pass
        print(f"  Platform: {name} (auto-selected; GPU present)")
        if applied:
            print(f"    tuning: {', '.join(applied)}")
        if name in ('CUDA', 'HIP', 'OpenCL'):
            print(f"    mode: GPU offload | precision: "
                  f"{getattr(_PRECISION_USED, 'value', 'default')} | helper threads: {threads}")
        return plat

    # ---- CPU fallback ----------------------------------------------------
    if 'CPU' in available:
        plat = available['CPU']
        try:
            plat.setPropertyDefaultValue('Threads', str(threads))
        except Exception:
            pass
        print(f"  Platform: CPU (no GPU platform in this OpenMM build)")
        print(f"    threads: {threads} | expect this to be much slower than a GPU run")
        return plat

    print("  Platform: default/first available "
          f"({', '.join(sorted(available)) or 'unknown'}) - no known-good backend")
    return Platform.getPlatform(0)


class _PRECISION_USED:
    """Records the precision actually applied, for the performance summary."""
    value = 'default'


def _file_digest(path):
    """SHA-256 of a file's CONTENTS, or a short sentinel when absent.

    Chunked so a large template is not read into memory. Caches must key on
    content, not filename: renaming or editing a template changes the system it
    produces while leaving the name identical.
    """
    if not path or not os.path.exists(path):
        return '<none>'
    import hashlib
    h = hashlib.sha256()
    try:
        with open(path, 'rb') as f:
            for blk in iter(lambda: f.read(1024 * 1024), b''):
                h.update(blk)
    except OSError:
        return '<unreadable>'
    return h.hexdigest()[:16]


def topology_signature(topology):
    """SHA-256 identity of the rebuilt system (chain|residue names|atom names|elements).
    Used to prove a resumed checkpoint belongs to the SAME system build (the NaN-class
    of cross-account failures comes from resuming a checkpoint built on a different system)."""
    import hashlib
    h = hashlib.sha256()
    for res in topology.residues():
        h.update(res.name.encode())
        for atom in res.atoms():
            elem = atom.element.symbol if atom.element is not None else '?'
            h.update(atom.name.encode())
            h.update(elem.encode())
    return h.hexdigest()

def save_checkpoint(simulation, checkpoint_file, current_step, total_steps, percent_complete):
    state = simulation.context.getState(getPositions=True, getVelocities=True,
                                       getEnergy=True, enforcePeriodicBox=True)
    try:
        box_vectors = state.getPeriodicBoxVectors(asNumpy=True)
    except Exception:
        box_vectors = None
    checkpoint_data = {
        'step': current_step,
        'total_steps': total_steps,
        'percent_complete': percent_complete,
        'positions': state.getPositions(asNumpy=True),
        'velocities': state.getVelocities(asNumpy=True),
        'box_vectors': box_vectors,
        'timestamp': time.time(),
        'potential_energy': state.getPotentialEnergy(),
        'kinetic_energy': state.getKineticEnergy(),
        'topology_hash': topology_signature(simulation.topology),
        # Pickles are version-fragile. Recording the OpenMM version lets a
        # resume detect a mismatch instead of failing obscurely later.
        'openmm_version': __import__('openmm').version.version,
        'format_version': 2,
    }
    # Write to a temporary file in the SAME directory, then rename. rename is
    # atomic within a filesystem, so a reader either sees the old complete
    # checkpoint or the new one, never a half-written file.
    tmp = checkpoint_file + '.tmp'
    try:
        with open(tmp, 'wb') as f:
            pickle.dump(checkpoint_data, f)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, checkpoint_file)
    except Exception:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass
        raise

    info = checkpoint_file.replace('.chk', '_info.txt')
    tmp_info = info + '.tmp'
    with open(tmp_info, 'wb') as f:
        f.write(f"Step: {current_step}\n".encode())
        f.write(f"Percent Complete: {percent_complete}%\n".encode())
        f.write(f"Potential Energy: {state.getPotentialEnergy()}\n".encode())
    os.replace(tmp_info, info)
    print(f"    checkpoint {percent_complete}%")

def load_checkpoint(checkpoint_file, simulation):
    if not os.path.exists(checkpoint_file):
        return None
    print(f"  > loading checkpoint...")
    with open(checkpoint_file, 'rb') as f:
        checkpoint_data = pickle.load(f)

    current_num_particles = simulation.context.getSystem().getNumParticles()
    checkpoint_num_particles = len(checkpoint_data['positions'])
    if current_num_particles != checkpoint_num_particles:
        print(f"! WARNING: Checkpoint particle count ({checkpoint_num_particles}) does not match "
              f"current system particle count ({current_num_particles}).")
        print("   The physical topology or water box configuration has changed. Ignoring this checkpoint and starting fresh.")
        return None

    simulation.context.setPositions(checkpoint_data['positions'])
    simulation.context.setVelocities(checkpoint_data['velocities'])
    if checkpoint_data.get('box_vectors') is not None:
        simulation.context.setPeriodicBoxVectors(*checkpoint_data['box_vectors'])

    check_pos = simulation.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(nanometer)
    if np.isnan(check_pos).any() or np.isinf(check_pos).any():
        print("x CRITICAL: the restored checkpoint contains NaN/Inf coordinates.")
        print("   The checkpoint does not match this platform/build (mismatched complex.pdb or GPU).")
        print("   Nothing was written to the trajectory. Fix the inputs and re-run.")
        sys.exit(1)

    print(f"  > resuming from step {checkpoint_data['step']} ({checkpoint_data['percent_complete']}%)")
    return checkpoint_data

def sanitize_pdb_atom_names(input_pdb):
    print("    pre-sanitizing PDB input...")
    temp_pdb = tempfile.NamedTemporaryFile(suffix="_sanitized.pdb", delete=False, mode="w")
    residue_atom_names = {}

    with open(input_pdb, 'r') as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and len(line) >= 20:
                res_name_field = line[17:20].strip()
                if res_name_field in {'NPHE', 'NHIS', 'NTYR'}:
                    corrected_res = res_name_field[1:]
                    line = line[:17] + f"{corrected_res:>3}" + line[20:]

            if line.startswith(("ATOM", "HETATM")) and len(line) >= 30:
                prefix = line[:30]
                coord_part = line[30:54]
                suffix = line[54:] if len(line) > 54 else "\n"

                tokens = coord_part.strip().split()
                if len(tokens) >= 3:
                    x_str, y_str, z_str = tokens[0], tokens[1], tokens[2]
                else:
                    import re
                    numbers = re.findall(r'-?\d+\.\d+|-?\d+', coord_part)
                    if len(numbers) >= 3:
                        x_str, y_str, z_str = numbers[0], numbers[1], numbers[2]
                    else:
                        x_str = coord_part[0:8].strip()
                        y_str = coord_part[8:16].strip()
                        z_str = coord_part[16:24].strip()

                try:
                    x_val = float(x_str)
                    y_val = float(y_str)
                    z_val = float(z_str)
                    line = f"{prefix}{x_val:8.3f}{y_val:8.3f}{z_val:8.3f}{suffix}"
                except ValueError:
                    line = f"{prefix}{str(x_str)[:8]:>8}{str(y_str)[:8]:>8}{str(z_str)[:8]:>8}{suffix}"

                if len(line) >= 26:
                    atom_name = line[12:16].strip()
                    res_name = line[17:20].strip()
                    chain_id = line[21]
                    res_seq = line[22:26].strip()
                    element = line[76:78].strip() if len(line) >= 78 else ""

                    res_key = (chain_id, res_seq, res_name)
                    if res_key not in residue_atom_names:
                        residue_atom_names[res_key] = set()

                    seen_names = residue_atom_names[res_key]

                    if not atom_name or atom_name in seen_names:
                        if not element:
                            cleaned_name = ''.join([c for c in atom_name if c.isalpha()])
                            element = cleaned_name[:2] if len(cleaned_name) >= 2 else (cleaned_name[:1] if cleaned_name else "C")

                        element = element.upper().strip()
                        if not element:
                            element = "C"

                        counter = 1
                        new_name = f"{element}{counter}"
                        if len(new_name) < 4:
                            padded_name = f" {new_name:<3}"
                        else:
                            padded_name = f"{new_name[:4]:<4}"

                        while padded_name.strip() in seen_names:
                            counter += 1
                            new_name = f"{element}{counter}"
                            if len(new_name) < 4:
                                padded_name = f" {new_name:<3}"
                            else:
                                padded_name = f"{new_name[:4]:<4}"

                        line = line[:12] + padded_name + line[16:]
                        atom_name = padded_name.strip()

                    seen_names.add(atom_name)

            temp_pdb.write(line)

    temp_pdb.close()
    return temp_pdb.name

def classify_residues(topology):
    protein, nucleic, ligand, water, ion = [], [], [], [], []
    for res in topology.residues():
        name = res.name.strip()
        if name in WATER_NAMES:
            water.append(res)
        elif name in ION_NAMES:
            ion.append(res)
        elif name in STANDARD_AA or name in PROTEIN_CAPS:
            protein.append(res)
        elif name in STANDARD_NA:
            nucleic.append(res)
        elif name not in CRYSTAL_ARTIFACTS:
            ligand.append(res)
    return protein, nucleic, ligand, water, ion

def extract_residue_as_rdkit_mol(topology, positions, residue):
    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False, mode="w") as f:
        temp_path = f.name
    try:
        modeller = Modeller(topology, positions)
        target_index = getattr(residue, 'index', None)
        to_delete = [r for r in list(modeller.topology.residues())
                     if (target_index is not None and getattr(r, 'index', None) != target_index)
                     or (target_index is None and r != residue)]
        print(f"  > kept residue {getattr(residue, 'index', '?')}; deleting {len(to_delete)} other residues")
        modeller.delete(to_delete)
        with open(temp_path, 'w') as f:
            PDBFile.writeFile(modeller.topology, modeller.positions, f)
        pdb_mol = Chem.MolFromPDBFile(temp_path, removeHs=False, sanitize=False)
        return pdb_mol
    finally:
        if os.path.exists(temp_path):
            os.unlink(temp_path)

def transfer_coordinates(template_mol, pdb_mol):
    t_mol = Chem.Mol(template_mol)
    p_mol = Chem.Mol(pdb_mol)

    t_core = Chem.RemoveHs(t_mol)
    p_core = Chem.RemoveHs(p_mol)

    print(f"  [Alignment] Template heavy atoms: {t_core.GetNumAtoms()} | Reference PDB heavy atoms: {p_core.GetNumAtoms()}")

    try:
        fixed_mol = Chem.AllChem.AssignBondOrdersFromTemplate(template_mol, pdb_mol)
        print("  > direct connectivity mapping successful.")
        return Chem.AddHs(fixed_mol, addCoords=True)
    except Exception as e:
        print(f"  ! Direct connectivity mapping failed: {e}. Executing topological MCS alignment...")

    try:
        mcs = rdFMCS.FindMCS([t_core, p_core],
                             atomCompare=rdFMCS.AtomCompare.CompareElements,
                             bondCompare=rdFMCS.BondCompare.CompareAny,
                             timeout=15)

        if mcs.numAtoms == 0:
            raise ValueError("No common heavy-atom substructure found between template and PDB.")

        print(f"  [Alignment] Found MCS with {mcs.numAtoms} heavy atoms.")
        mcs_query = Chem.MolFromSmarts(mcs.smartsString)

        t_matches = t_core.GetSubstructMatches(mcs_query)
        p_matches = p_core.GetSubstructMatches(mcs_query)

        if not t_matches or not p_matches:
            raise ValueError("MCS substructure matching failed to map onto molecules.")

        t_match = t_matches[0]
        p_match = p_matches[0]

        t_heavy_indices = [atom.GetIdx() for atom in t_mol.GetAtoms() if atom.GetSymbol() != 'H']
        p_heavy_indices = [atom.GetIdx() for atom in p_mol.GetAtoms() if atom.GetSymbol() != 'H']

        atom_map = []
        for t_idx_core, p_idx_core in zip(t_match, p_match):
            t_orig_idx = t_heavy_indices[t_idx_core]
            p_orig_idx = p_heavy_indices[p_idx_core]
            atom_map.append((t_orig_idx, p_orig_idx))

        t_mol_with_hs = Chem.AddHs(t_mol, addCoords=True)

        if len(atom_map) < 3:
            print(f"  ! Only {len(atom_map)} matching heavy atoms found. Performing pure translation alignment to avoid singular matrices...")
            t_conf = t_mol_with_hs.GetConformer()
            p_conf = p_mol.GetConformer()

            t_mapped_pts = np.array([list(t_conf.GetAtomPosition(t_idx)) for t_idx, _ in atom_map])
            p_mapped_pts = np.array([list(p_conf.GetAtomPosition(p_idx)) for _, p_idx in atom_map])

            t_centroid = np.mean(t_mapped_pts, axis=0)
            p_centroid = np.mean(p_mapped_pts, axis=0)

            translation = p_centroid - t_centroid

            for atom_idx in range(t_mol_with_hs.GetNumAtoms()):
                pos = np.array(list(t_conf.GetAtomPosition(atom_idx)))
                new_pos = pos + translation
                t_conf.SetAtomPosition(atom_idx, Point3D(float(new_pos[0]), float(new_pos[1]), float(new_pos[2])))

            print(f"  > applied translation shift: {translation} A.")
            return t_mol_with_hs

        rmsd, transform = rdMolAlign.GetAlignmentTransform(t_mol_with_hs, p_mol, atomMap=atom_map)
        print(f"  > optimal 3D alignment computed. RMSD: {rmsd:.4f} A on {len(atom_map)} heavy atoms.")

        Chem.AllChem.TransformMol(t_mol_with_hs, transform)
        return t_mol_with_hs

    except Exception as ex:
        raise RuntimeError(
            f"\\n  x Topological MCS alignment failed: {ex}.\\n"
            f"    Supply a valid template with --ligand (.sdf/.mol2/.mol).\\n"
            f"    Continuing would use the wrong connectivity.")

def write_ligand_pdb_unique(mol, path, resname):
    """Write an RDKit mol to PDB giving every atom a unique name.

    Two problems this avoids:

    1. OpenMM's PDB reader DISCARDS atoms whose names repeat inside a residue.
       A docked ligand usually carries only a few explicit hydrogens; AddHs()
       then names the new ones H1..H6, colliding with existing H1..H3, so
       OpenMM silently threw 6 atoms away.  The residue then no longer has the
       molecule's formula and the template generator cannot match it
       ("No template found for residue N").
    2. openmmforcefields names its generated template atoms <element><counter>
       in molecule order.  Using the identical scheme here keeps the residue
       and the template in sync, which is what the generator matches on.
    """
    block = Chem.MolToPDBBlock(mol)
    counts = {}
    out = []
    for line in block.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            element = line[76:78].strip() or line[12:16].strip()[:1].upper()
            if not element:
                element = "C"
            counts[element] = counts.get(element, 0) + 1
            name = f"{element}{counts[element]}"
            field = f" {name:<3}"[:4].ljust(4)      # PDB cols 13-16
            line = line[:12] + field + line[16:]
            line = line[:17] + f"{resname:>3s}" + line[20:]
        out.append(line)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\nEND\n")


def prepare_ligand_from_template(pdb_res, openmm_topology, openmm_positions, template_file_path):
    if not HAS_GAFF:
        return None

    print(f"  >  Parameterizing ligand '{pdb_res.name}' with template chemistry...")
    ext = os.path.splitext(template_file_path)[1].lower()
    if ext == '.sdf':
        supplier = Chem.SDMolSupplier(template_file_path, removeHs=False)
        template_mol = supplier[0] if len(supplier) > 0 else None
    elif ext in ['.mol2', '.mol']:
        template_mol = Chem.MolFromMol2File(template_file_path, removeHs=False) if ext == '.mol2' else Chem.MolFromMolFile(template_file_path, removeHs=False)
    else:
        print(f"  x Unsupported template format: {ext}")
        return None

    if template_mol is None:
        print("  x Failed to parse template file.")
        return None

    pdb_mol = extract_residue_as_rdkit_mol(openmm_topology, openmm_positions, pdb_res)
    if pdb_mol is None:
        print("  ! Direct coordinate extraction failed. Using raw template coordinates...")
        return Chem.AddHs(template_mol, addCoords=True)

    return transfer_coordinates(template_mol, pdb_mol)

def resolve_ligand_ff(ligand_ff):
    """Pick the small-molecule force field, preferring GAFF2 when it can run.

    GAFF2 needs the AmberTools executables (antechamber, parmchk2, sqm).  If they
    are missing we fall back to SMIRNOFF so the run still completes -- but the
    small-molecule parameters are then NOT GAFF2, so this is announced loudly.
    """
    if ligand_ff == 'auto':
        ligand_ff = 'gaff2' if ambertools_available() else 'smirnoff'
        if ligand_ff == 'smirnoff':
            print("  ! AmberTools (antechamber) not found -> falling back to SMIRNOFF for the ligand.")
            print("    For GAFF2 parameters, install AmberTools and put its bin/ on PATH:")
            print("      micromamba create -p ./ambertools -c conda-forge ambertools")
            print("      export PATH=$PWD/ambertools/bin:$PATH")
    return ligand_ff


def ambertools_available():
    """True when the AmberTools executables GAFF2 needs are on PATH."""
    missing = [t for t in ('antechamber', 'parmchk2', 'sqm') if shutil.which(t) is None]
    if missing:
        print(f"  ! AmberTools executables missing: {', '.join(missing)}")
        return False
    return True


def build_ligand_template_generator(off_molecules, ligand_ff):
    """Create the OpenMM template generator for the small molecules."""
    if ligand_ff == 'gaff2':
        if not ambertools_available():
            raise RuntimeError(
                "GAFF2 ligand parameters require AmberTools (antechamber, parmchk2, sqm), "
                "which was not found on PATH.\n"
                "   Fix A: micromamba create -p ./ambertools -c conda-forge ambertools && "
                "export PATH=$PWD/ambertools/bin:$PATH\n"
                "   Fix B: re-run with --ligand-ff smirnoff (OpenFF Sage; NOT GAFF2)."
            )
        print(f"    AmberTools found -> GAFF2 (am1bcc + parmchk2)")
        return GAFFTemplateGenerator(molecules=off_molecules, forcefield='gaff-2.11')

    if ligand_ff == 'smirnoff':
        if not HAS_SMIRNOFF:
            raise RuntimeError(
                "--ligand-ff smirnoff requested but openmmforcefields does not expose "
                "SMIRNOFFTemplateGenerator in this environment."
            )
        print(f"    using SMIRNOFF (openff-2.2.0) small-molecule parameters")
        return SMIRNOFFTemplateGenerator(molecules=off_molecules, forcefield='openff-2.2.0')

    raise ValueError(f"Unknown --ligand-ff '{ligand_ff}' (use: gaff2, smirnoff, auto)")


def run_split_fix_merge(input_pdb, env_pH, ligand_file_path=None, ligand_ff='gaff2',
                        allow_auto_ligand=False, ligand_resname=None):
    section("TOPOLOGY")
    ligand_ff = resolve_ligand_ff(ligand_ff)
    sanitized_pdb = sanitize_pdb_atom_names(input_pdb)

    try:
        fixer = PDBFixer(filename=sanitized_pdb)
        protein_res, nucleic_res, ligand_res, water_res, ion_res = classify_residues(fixer.topology)

        # If multiple non-standard residues are present, require an explicit
        # ligand residue name so we don't silently replace a cofactor/glycan.
        if len(ligand_res) > 1:
            if ligand_resname:
                ligand_res = [r for r in ligand_res if r.name.strip() == ligand_resname]
                if not ligand_res:
                    raise RuntimeError(f"No residue named '{ligand_resname}' found among non-standard residues.")
            else:
                names = sorted({r.name.strip() for r in ligand_res})
                raise RuntimeError(
                    f"Multiple non-standard residues found: {names}. "
                    f"Pass --ligand-resname NAME to select the ligand; "
                    f"other non-standard residues are kept as-is.")

        all_res = list(fixer.topology.residues())
        # Structural metals are part of the protein, not crystallisation
        # solution. Stripping a Zn or Mg leaves a metal site that can never
        # refold correctly, no matter how long the run is. So the default keeps
        # them: only the ions OUTSIDE STRUCTURAL_METALS are stripped. The
        # --strip-metals flag switches back to removing every ion.
        ions_to_strip = ((ION_NAMES - STRUCTURAL_METALS) if KEEP_METALS
                         else ION_NAMES)
        to_delete = [r for r in all_res
                     if r.name.strip() in CRYSTAL_ARTIFACTS | WATER_NAMES | ions_to_strip]

        mse_count = 0
        for residue in fixer.topology.residues():
            res_name = residue.name.strip()
            if res_name == 'MSE':
                residue.name = 'MET'
                mse_count += 1
                for atom in residue.atoms():
                    if atom.element.symbol == 'Se':
                        atom.element = Element.getBySymbol('S')
                        atom.name = 'SD'
            elif res_name in {'NPHE', 'NHIS', 'NTYR'}:
                residue.name = res_name[1:]

        if mse_count > 0:
            print(f"  Converted {mse_count} 'MSE' residues to 'MET'.")

        if ligand_res and not HAS_GAFF:
            raise ImportError(
                f"\n\nERROR: Custom ligand(s) detected, but dependencies are missing!\n"
                f"   Detail: {GAFF_IMPORT_ERROR}\n\n"
                "     >  Install the missing dependencies into the SAME "
                "interpreter running this script.\n"
                "        pip / uv:\n"
                "          python -m pip install openmmforcefields rdkit\n"
                "          (or: uv pip install openmmforcefields rdkit)\n"
                "        conda:\n"
                "          conda install -c conda-forge openmmforcefields rdkit -y\n"
                f"\n     >  Interpreter in use: {sys.executable}\n"
                "        Installing into a different environment is the usual "
                "cause of this error.\n"
                "        AmberTools (antechamber/sqm) is only needed for "
                "--ligand-ff gaff2;\n"
                "        --ligand-ff smirnoff avoids the external binaries.\n"
            )

        stripped_ligand_files = []
        rdkit_ligand_mols = []
        off_molecules = []

        if ligand_res and HAS_GAFF:
            print(f"  >  Isolated {len(ligand_res)} ligand(s) from PDBFixer: {[r.name for r in ligand_res]}")
            initial_positions = fixer.positions
            to_delete.extend(ligand_res)

            for idx, lig in enumerate(ligand_res):
                if ligand_file_path and os.path.exists(ligand_file_path):
                    lig_mol = prepare_ligand_from_template(lig, fixer.topology, initial_positions, ligand_file_path)
                else:
                    if not allow_auto_ligand:
                        raise RuntimeError(
                            f"\n  x No ligand template for '{lig.name}'.\n"
                            f"    Supply a valid template with --ligand (.sdf/.mol2/.mol),\n"
                            f"    or pass --allow-auto-ligand to auto-extract from the PDB\n"
                            f"    (not recommended: no bond orders or charges).\n"
                            f"    In batch mode, this sample fails and the rest continue.")
                    print(f"  ! No SDF/MOL2 template provided. Attempting direct auto-extraction for '{lig.name}'...")
                    lig_mol = extract_residue_as_rdkit_mol(fixer.topology, initial_positions, lig)
                    if lig_mol is not None:
                        try:
                            Chem.SanitizeMol(lig_mol)
                            lig_mol = Chem.AddHs(lig_mol, addCoords=True)
                        except Exception as e:
                            raise RuntimeError(
                                f"\n  x Sanitize failed for ligand '{lig.name}': {e}\n"
                                f"    Supply a valid template with --ligand "
                                f"(.sdf/.mol2/.mol).\n"
                                f"    Continuing would silently delete the ligand and "
                                f"produce a protein-only\n    simulation, which looks "
                                f"like a valid result but is the wrong system.")

                if lig_mol is None:
                    raise RuntimeError(
                        f"\n  x Ligand '{lig.name}' could not be built from the "
                        f"template.\n"
                        f"    Supply a valid template with --ligand (.sdf/.mol2/.mol).\n"
                        f"    Continuing would silently drop the ligand and give a "
                        f"protein-only run,\n    which looks like a valid result but "
                        f"is not the system you asked for.")
                if lig_mol is not None:
                    rdkit_ligand_mols.append((lig.name, lig_mol))
                    fd, tmp_path = tempfile.mkstemp(suffix=".pdb")
                    os.close(fd)
                    write_ligand_pdb_unique(lig_mol, tmp_path, lig.name)
                    stripped_ligand_files.append(tmp_path)

        if to_delete:
            modeller = Modeller(fixer.topology, fixer.positions)
            modeller.delete(to_delete)
            fixer.topology = modeller.topology
            fixer.positions = modeller.positions
            fixer.missingResidues = {}

        print("    repairing backbones & protonating...")
        # findMissingResidues() REPOPULATES missingResidues, undoing the reset
        # above. Re-clear it afterwards so PDBFixer does not try to build whole
        # missing chains that were deliberately stripped.
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(env_pH)

        for residue in fixer.topology.residues():
            res_name = residue.name.strip()
            if res_name in {'NPHE', 'NHIS', 'NTYR'}:
                residue.name = res_name[1:]

        final_modeller = Modeller(fixer.topology, fixer.positions)
        gaff_generators = []

        for name, lig_mol in rdkit_ligand_mols:
            print(f"  >  Generating {ligand_ff.upper()} parameters for target ligand '{name}'...")
            try:
                off_mol = OFFMolecule.from_rdkit(lig_mol, allow_undefined_stereo=True)
                off_molecules.append(off_mol)
            except Exception as e:
                raise RuntimeError(f"Failed converting RDKit molecule to OpenFF molecule format: {e}")

        if off_molecules:
            gaff_generators.append(build_ligand_template_generator(off_molecules, ligand_ff))

        for lig_pdb_path in stripped_ligand_files:
            lig_pdb = PDBFile(lig_pdb_path)
            final_modeller.add(lig_pdb.topology, lig_pdb.positions)
            os.unlink(lig_pdb_path)

        print(f"    done ({final_modeller.topology.getNumAtoms()} atoms)")
        return final_modeller, gaff_generators

    finally:
        if os.path.exists(sanitized_pdb):
            try:
                os.unlink(sanitized_pdb)
            except Exception:
                pass

def wrap_ligand_to_protein(modeller):
    topology = modeller.topology
    positions = modeller.positions

    protein_atoms = []
    ligand_atoms = []

    for atom in topology.atoms():
        res_name = atom.residue.name.strip()
        if res_name in STANDARD_AA or res_name in STANDARD_NA or res_name in PROTEIN_CAPS:
            protein_atoms.append(atom.index)
        elif (res_name not in WATER_NAMES and
              res_name not in ION_NAMES and
              res_name not in CRYSTAL_ARTIFACTS):
            ligand_atoms.append(atom.index)

    if not protein_atoms or not ligand_atoms:
            return

    pos_array = np.array(positions.value_in_unit(nanometer))
    protein_pos = pos_array[protein_atoms]
    protein_com = np.mean(protein_pos, axis=0)

    ligand_pos = pos_array[ligand_atoms]
    ligand_com = np.mean(ligand_pos, axis=0)

    box_vectors = topology.getPeriodicBoxVectors()
    if box_vectors is not None:
        box_array = np.array([v.value_in_unit(nanometer) for v in box_vectors])
        box_matrix = box_array.copy()

        try:
            inv_box = np.linalg.inv(box_matrix)
        except np.linalg.LinAlgError:
            inv_box = None

        if inv_box is not None:
            delta = ligand_com - protein_com
            frac_delta = inv_box @ delta
            frac_shift = np.round(frac_delta)
            shift = box_matrix.T @ frac_shift
        else:
            box_lengths = np.diag(box_matrix)
            delta = ligand_com - protein_com
            shift = np.zeros(3)
            for i in range(3):
                if box_lengths[i] > 0:
                    shift[i] = round(delta[i] / box_lengths[i]) * box_lengths[i]

        if np.any(shift != 0):
            print(f"  > shifting ligand coordinates by periodic vector {-shift} nm to match protein unit cell.")
            for idx in ligand_atoms:
                pos_array[idx] -= shift
    else:
        print("     i No periodic boundaries found on input topology. Using absolute spatial alignment.")

    modeller.positions = [Vec3(x, y, z) for x, y, z in pos_array] * nanometer

def center_solute_complex(modeller):
    positions = modeller.positions.value_in_unit(nanometer)
    pos_array = np.array(positions)

    center = np.mean(pos_array, axis=0)
    translated_positions = pos_array - center

    modeller.positions = [Vec3(x, y, z) for x, y, z in translated_positions] * nanometer
    # (translated)

def center_solvated_system_in_box(modeller):
    print("    centering solvated system in box...")
    box_vectors = modeller.topology.getPeriodicBoxVectors()
    if box_vectors is None:
        print("    no periodic box vectors found. Skipping centering in box.")
        return

    box_array = np.array([v.value_in_unit(nanometer) for v in box_vectors])
    box_center_frac = np.array([0.5, 0.5, 0.5])
    box_center = box_array.T @ box_center_frac
    positions = np.array(modeller.positions.value_in_unit(nanometer))

    solute_indices = []
    for atom in modeller.topology.atoms():
        res_name = atom.residue.name.strip()
        if (res_name not in WATER_NAMES and
            res_name not in ION_NAMES and
            res_name not in CRYSTAL_ARTIFACTS):
            solute_indices.append(atom.index)

    if not solute_indices:
        solute_indices = list(range(len(positions)))

    solute_center = np.mean(positions[solute_indices], axis=0)
    shift = box_center - solute_center
    print(f"   Solute center of mass: {solute_center[0]:.3f}, {solute_center[1]:.3f}, {solute_center[2]:.3f} nm")
    print(f"   Periodic box center  : {box_center[0]:.3f}, {box_center[1]:.3f}, {box_center[2]:.3f} nm")
    print(f"  > shifting all {len(positions)} atoms by shift vector: {shift[0]:.3f}, {shift[1]:.3f}, {shift[2]:.3f} nm")

    positions_shifted = positions + shift
    modeller.positions = [Vec3(x, y, z) for x, y, z in positions_shifted] * nanometer


def solvate_system(modeller, ff_protein, ff_water, ff_map, box_type,
                  box_padding, ionic_strength, pre_sim_pdb, gaff_generators,
                  resume_from_checkpoint=True, vacuum=False, box_vectors_custom=None,
 ):
    section("SOLVATION")
    solvated_pkl = 'solvated_system.pkl'
    # Identity of the solute BEFORE solvation. Previously this was computed
    # after addSolvent(), so the value written to the cache never matched the
    # pre-solvation value compared against it on load and the cache never hit.
    input_topo_hash = topology_signature(modeller.topology)
    # Solvation settings also belong in the cache key: the same protein in a
    # different box or water model is a different system.
    solvate_tag = f'{ff_protein}|{ff_water}|{box_type}|{box_padding}|{ionic_strength}|{vacuum}|'

    if ff_water in WATER_MODELS:
        water_xml_path, solvent_model = WATER_MODELS[ff_water]
    else:
        water_xml_path, solvent_model = f"{ff_water}.xml", 'tip3p'

    # Water models that lack ion templates cannot use addSolvent's ionicStrength
    IONLESS_WATER = {'opc', 'opc3', 'tip4pew', 'tip4pfb', 'tip5p', 'tip5pew', 'tip4p2005', 'swm4ndp'}

    def _make_forcefield(protein_xml):
        try:
            return ForceField(protein_xml, water_xml_path)
        except Exception:
            return ForceField(protein_xml, water_xml_path.split('/')[-1])

    if not vacuum and resume_from_checkpoint and os.path.exists(solvated_pkl) and os.path.exists(pre_sim_pdb):
        print(f"    loading cached system...")
        try:
            with open(solvated_pkl, 'rb') as f:
                cached_data = pickle.load(f)

            cached_hash = cached_data.get('input_topology_hash', None)
            cached_tag = cached_data.get('solvate_tag', None)
            if cached_hash is not None and cached_hash != input_topo_hash:
                print("  ! Cache topology mismatch (different input structure). Re-solvating...")
            elif cached_tag is not None and cached_tag != solvate_tag:
                print("  ! Cache settings mismatch (different force field / box / "
                      "water model). Re-solvating...")
            else:
                cached_pdb = PDBFile(pre_sim_pdb)
                modeller = Modeller(cached_pdb.topology, cached_pdb.positions)

                protein_xml = ff_map[ff_protein]
                forcefield = _make_forcefield(protein_xml)

                for generator in gaff_generators:
                    if hasattr(generator, 'generator'):
                        forcefield.registerTemplateGenerator(generator.generator)
                    else:
                        forcefield.registerTemplateGenerator(generator)

                print(f"    done ({modeller.topology.getNumAtoms()} atoms)")
                return modeller, forcefield
        except Exception as e:
            print(f"  ! Failed to load cached solvated system ({e}). Proceeding to re-solvate...")

    wrap_ligand_to_protein(modeller)
    center_solute_complex(modeller)

    if vacuum:
        protein_xml = ff_map[ff_protein]
        forcefield = ForceField(protein_xml)
        for generator in gaff_generators:
            gen = generator.generator if hasattr(generator, 'generator') else generator
            forcefield.registerTemplateGenerator(gen)
        print("    vacuum mode (no solvent)")
        return modeller, forcefield

    protein_xml = ff_map[ff_protein]
    forcefield = _make_forcefield(protein_xml)

    for generator in gaff_generators:
        if hasattr(generator, 'generator'):
            forcefield.registerTemplateGenerator(generator.generator)
        else:
            forcefield.registerTemplateGenerator(generator)
        print("    GAFF template registered")

    print(f"    adding water box ({ff_water} / {solvent_model}) shape '{box_type}' padding {box_padding} nm...")
    if ff_water in IONLESS_WATER:
        print(f"  ! {ff_water} has no ion templates in its XML — skipping ionicStrength ({ionic_strength} M). Add ions manually if needed.")
        _ions = 0*molar
    else:
        _ions = ionic_strength*molar
    if box_type in ('hexagonal', 'triclinic') and box_vectors_custom is not None:
        modeller.addSolvent(forcefield,
                            boxVectors=box_vectors_custom,
                            model=solvent_model,
                            ionicStrength=_ions)
    else:
        modeller.addSolvent(forcefield,
                            padding=box_padding*nanometer,
                            model=solvent_model,
                            boxShape=box_type,
                            ionicStrength=_ions)


    center_solvated_system_in_box(modeller)
    print(f"    done ({modeller.topology.getNumAtoms()} atoms)")
    with open(pre_sim_pdb, 'w') as f:
        PDBFile.writeFile(modeller.topology, modeller.positions, f)

    try:
        with open(solvated_pkl, 'wb') as f:
            pickle.dump({
                'num_atoms': modeller.topology.getNumAtoms(),
                'topology_hash': topology_signature(modeller.topology),
                'input_topology_hash': input_topo_hash,
                'solvate_tag': solvate_tag
            }, f)
        print(f"  > saved {solvated_pkl}")
    except Exception:
        pass

    return modeller, forcefield

def adaptive_minimization(simulation, k_max):
    minimization_steps = [
        {'k': k_max, 'tolerance': 20.0, 'max_iter': 500, 'name': 'Solvent relaxation (heavy restraints)'},
        {'k': 100.0, 'tolerance': 10.0, 'max_iter': 1000, 'name': 'Sidechain packing (medium restraints)'},
        {'k': 10.0, 'tolerance': 5.0, 'max_iter': 1500, 'name': 'Global backbone relaxation'},
        {'k': 0.0, 'tolerance': 2.0, 'max_iter': 2000, 'name': 'Unrestrained final refinement'}
    ]
    for step in minimization_steps:
        simulation.context.setParameter("k", step['k'])
        simulation.minimizeEnergy(tolerance=step['tolerance']*kilojoule_per_mole/nanometer,
                                 maxIterations=step['max_iter'])
    print("  │   > energy minimization completed")

def check_system_stability(simulation, modeller):
    state = simulation.context.getState(getEnergy=True)
    pot_energy = state.getPotentialEnergy().value_in_unit(kilojoules_per_mole)
    kin_energy = state.getKineticEnergy().value_in_unit(kilojoules_per_mole)
    print(f"\n  Potential Energy: {pot_energy:.1f} kJ/mol | Kinetic Energy: {kin_energy:.1f} kJ/mol")
    if not math.isfinite(pot_energy) or not math.isfinite(kin_energy):
        print("  ! FATAL: non-finite energy detected. Aborting.")
        raise SystemExit(1)
    if pot_energy > 0:
        print(f"  ! WARNING: Positive potential energy ({pot_energy:.1f} kJ/mol). "
              f"System may be strained but continuing.")
    else:
        print(f"  > energy values validated. System is structurally stable.")
    return True

def apply_failsafe_hmr(system, topology, hydrogen_mass=4.0):
    print(f"    applying HMR ({hydrogen_mass} Da)...")
    bonds = list(topology.bonds())
    atom_masses = [system.getParticleMass(i).value_in_unit(dalton) for i in range(system.getNumParticles())]

    skip_atoms = set()
    for atom in topology.atoms():
        res_name = atom.residue.name.strip()
        if res_name in WATER_NAMES or res_name in ION_NAMES:
            skip_atoms.add(atom.index)

    hydrogens = set()
    for i in range(system.getNumParticles()):
        if i not in skip_atoms and 0.8 < atom_masses[i] < 1.6:
            hydrogens.add(i)

    heavy_to_hs = {}
    for bond in bonds:
        a1, a2 = bond.atom1.index, bond.atom2.index
        if a1 in hydrogens and a2 not in hydrogens and a2 not in skip_atoms:
            heavy_to_hs.setdefault(a2, []).append(a1)
        elif a2 in hydrogens and a1 not in hydrogens and a1 not in skip_atoms:
            heavy_to_hs.setdefault(a1, []).append(a2)

    safety_floor = 2.0
    transferred_count = 0
    h_class = {}   # atom.index -> 'protein' | 'ligand' (for verification)

    for atom in topology.atoms():
        res_name = atom.residue.name.strip()
        if res_name in WATER_NAMES or res_name in ION_NAMES or res_name in CRYSTAL_ARTIFACTS:
            h_class[atom.index] = 'solvent'
        elif res_name in STANDARD_AA or res_name in STANDARD_NA or res_name in PROTEIN_CAPS:
            h_class[atom.index] = 'protein'
        else:
            h_class[atom.index] = 'ligand'

    transfer_classes = {'protein': 0, 'ligand': 0}

    for heavy_idx, h_indices in heavy_to_hs.items():
        heavy_mass = atom_masses[heavy_idx]
        num_hs = len(h_indices)
        if num_hs == 0:
            continue

        needed_per_h = [hydrogen_mass - atom_masses[h_idx] for h_idx in h_indices]
        total_needed = sum(needed_per_h)

        if heavy_mass - total_needed < safety_floor:
            available_mass = heavy_mass - safety_floor
            if available_mass <= 0:
                continue
            scale = available_mass / total_needed
            needed_per_h = [amt * scale for amt in needed_per_h]
            total_needed = available_mass

        for h_idx, amt in zip(h_indices, needed_per_h):
            atom_masses[h_idx] += amt
            system.setParticleMass(h_idx, atom_masses[h_idx] * dalton)
            transferred_count += 1
            cls = h_class.get(h_idx, 'protein')
            if cls in transfer_classes:
                transfer_classes[cls] += 1

        atom_masses[heavy_idx] -= total_needed
        system.setParticleMass(heavy_idx, atom_masses[heavy_idx] * dalton)

    n_prot_h = 0
    n_lig_h = 0
    for i, c in h_class.items():
        if 0.8 < atom_masses[i] < 1.6:
            if c == 'protein':
                n_prot_h += 1
            elif c == 'ligand':
                n_lig_h += 1
    print(f"       repartitioned {transferred_count} H atoms")
    if n_prot_h > 0 or n_lig_h > 0:
        print(f"  ! {n_prot_h} protein and {n_lig_h} ligand hydrogen atoms left below 4.0 Da "
              "(mass budget exhausted at those heavy atoms - HMR partial).")
        if n_lig_h > 0:
            print("     >  Slow stiff-torsion ligand flag: consider running with the Langevin integrator at 2 fs "
                  "instead of 4 fs HMR if distortions appear.")

def get_best_reporter(base_name, report_interval, append=False, vacuum=False, traj_format='xtc'):
    if vacuum and traj_format in ('xtc', 'nc', 'tng'):
        traj_format = 'dcd'
    if vacuum and traj_format == 'dcd':
        filepath = f"{base_name}.dcd"
        print(f"  > writing {filepath} (DCD, vacuum mode)")
        return DCDReporter(filepath, report_interval, append=append)

    if traj_format == 'tng':
        filepath = f"{base_name}.xtc"
        if append:
            print(f"  > appending to {filepath} (XTC, will convert to TNG post-run)")
        else:
            print(f"  > writing {filepath} (XTC, will convert to TNG post-run)")
        if not HAS_MDTRAJ:
            print(f"  ! MDTraj not detected - TNG conversion skipped, keeping XTC")
        return XTCReporter(filepath, report_interval, append=append)
    elif traj_format == 'xtc' and HAS_MDTRAJ:
        filepath = f"{base_name}.xtc"
        if append:
            print(f"  > appending to {filepath} (XTC)")
        else:
            print(f"  > writing {filepath} (XTC)")
        return XTCReporter(filepath, report_interval, append=append)
    elif traj_format == 'nc' and HAS_MDTRAJ:
        from mdtraj.reporters import NetCDFReporter
        filepath = f"{base_name}.nc"
        if append:
            print(f"  > appending to {filepath} (NetCDF)")
        else:
            print(f"  > writing {filepath} (NetCDF)")
        return NetCDFReporter(filepath, report_interval, append=append)
    else:
        filepath = f"{base_name}.dcd"
        if traj_format not in ('xtc', 'dcd', 'nc', 'tng'):
            print(f"  ! Unknown format '{traj_format}', falling back to DCD")
        if not HAS_MDTRAJ and traj_format in ('xtc', 'nc', 'tng'):
            print(f"  ! MDTraj not detected, falling back to DCD")
        if append:
            print(f"  > appending to {filepath} (DCD)")
        else:
            print(f"  > writing {filepath} (DCD)")
        return DCDReporter(filepath, report_interval, append=append)

_LIG_DIST_INDEX_CACHE = {}


def _lig_dist_index_sets(topology):
    """Protein / ligand atom indices for min_ligand_protein_distance, cached per topology.

    The index walk is O(N) over every atom and only depends on residue names, so
    it is hoisted out of the per-frame reporting path.
    """
    key = id(topology)
    cached = _LIG_DIST_INDEX_CACHE.get(key)
    if cached is not None:
        return cached
    prot_idx, lig_idx = [], []
    for atom in topology.atoms():
        res_name = atom.residue.name.strip()
        if res_name in STANDARD_AA or res_name in STANDARD_NA or res_name in PROTEIN_CAPS:
            prot_idx.append(atom.index)
        elif (res_name not in WATER_NAMES and
              res_name not in ION_NAMES and
              res_name not in CRYSTAL_ARTIFACTS):
            lig_idx.append(atom.index)
    sets = (np.array(prot_idx, dtype=int), np.array(lig_idx, dtype=int))
    _LIG_DIST_INDEX_CACHE[key] = sets
    return sets


def min_ligand_protein_distance(modeller, positions_nm=None):
    positions = (np.array(positions_nm) if positions_nm is not None
                 else np.array(modeller.positions.value_in_unit(nanometer)))
    prot_idx, lig_idx = _lig_dist_index_sets(modeller.topology)
    if prot_idx.size == 0 or lig_idx.size == 0:
        return float('nan')
    prot_pos = positions[prot_idx]
    dmin = 1e9
    for li in positions[lig_idx]:
        d = np.sqrt(((prot_pos - li) ** 2).sum(axis=1)).min()
        if d < dmin:
            dmin = d
    return dmin

def count_good_dcd_frames(path, natoms=None, limit=None):
    """Count complete DCD frames WITHOUT decoding coordinates (O(1), safe on Drive FUSE):
    CHARMM/OpenMM DCD = 276-byte header + N frames of 3*(8+4*natoms) bytes each.
    Returns (good_frames, byte_offset_after_last_good) so a partial tail can be truncated."""
    import struct
    if not os.path.exists(path):
        return 0, None
    fs = os.path.getsize(path)
    if fs < 276:
        return None, None
    try:
        with open(path, 'rb') as f:
            f.seek(8)
            nfile = struct.unpack('<i', f.read(4))[0]
            f.seek(268)
            file_natoms = struct.unpack('<i', f.read(4))[0]
        n_atoms = file_natoms if file_natoms and file_natoms > 0 else natoms
        if not n_atoms or n_atoms <= 0:
            return None, None
        framesize = 3 * (8 + 4 * n_atoms)
        max_by_size = (fs - 276) // framesize if fs > 276 else 0
        if nfile <= 0 and max_by_size > 0:
            return None, None          # header contradicts a healthy size - suspect/foreign file, do NOT truncate
        good = min(max(nfile, 0), max_by_size)
        if limit is not None:
            good = min(good, limit)
        offset = 276 + good * framesize
        return good, offset
    except Exception:
        return None, None

def truncate_dcd_to(path, byte_offset):
    if byte_offset is None:
        return False
    size = os.path.getsize(path)
    if size > byte_offset:
        with open(path, 'r+b') as f:
            f.truncate(byte_offset)
        return True
    return False

def patch_dcd_frame_count(path, nframes):
    """Rewrite the NFILE int32 (byte offset 8) so the header agrees with the real frame
    count after a partial-tail truncation. DCDReporter(append=True) validates this and
    errors on a mismatch (OpenMM DCD = 276-byte header + frames of 3*(8+4*n) bytes)."""
    import struct
    try:
        with open(path, 'r+b') as f:
            f.seek(8)
            f.write(struct.pack('<i', int(nframes)))
        return True
    except Exception:
        return False

def seamless_preflight(trajectory_filename, vacuum, start_step, report_interval, natoms):
    if not os.path.exists(trajectory_filename):
        if start_step > 0:
            print("  ! Resume requested but trajectory file missing - only the checkpoint will resume.")
        return True
    print("  >  SEAMLESS mode: verifying trajectory integrity before appending...")
    if not vacuum:
        print(f"  ! {trajectory_filename} (XTC): trailing-frame check is not performed for XTC. "
              "A hard kill mid-write may leave a partial frame that MDTraj cannot read. "
              "Verify with mdtraj.load if a resume fails.")
        return True
    good, off = count_good_dcd_frames(trajectory_filename, natoms=natoms)
    if good is None:
        print("  x Could not validate the DCD header (foreign, corrupt, or count mismatch).")
        print(f"     >  Moving it to '{trajectory_filename}.foreign' so the run starts a FRESH trajectory;")
        print("      restore it from production_chunk_*.dcd if it held good frames.")
        return False
    size = os.path.getsize(trajectory_filename)
    if off is not None and size > off:
        truncate_dcd_to(trajectory_filename, off)
        patch_dcd_frame_count(trajectory_filename, good)
        print(f"  > removed trailing frame (file was {size} B, now {off} B).")
    ck_frames = start_step // report_interval
    print(f"     >  DCD holds {good} complete frame(s) | checkpoint implies {ck_frames} frame(s).")
    if good == ck_frames:
        patch_dcd_frame_count(trajectory_filename, good)
        print("  > aligned - appending continues seamlessly from the last frame.")
    elif good > ck_frames:
        _, off_ck = count_good_dcd_frames(trajectory_filename, natoms=natoms, limit=ck_frames)
        if off_ck:
            truncate_dcd_to(trajectory_filename, off_ck)
            patch_dcd_frame_count(trajectory_filename, ck_frames)
        print(f"  > trajectory was AHEAD of checkpoint ({good} > {ck_frames}) - truncated to {ck_frames} "
              "frames so resume does not duplicate the last segment.")
    else:
        print(f"  ! Trajectory BEHIND checkpoint ({good} < {ck_frames}) - the final frames were lost "
              "(bad transfer/hard kill). Resume will RE-RUN that short tail from the checkpoint; "
              "recover the missing fragment from the chunk backups if you need it.")
    return True

def write_resume_state(sim_step, total_steps, timestep_ps, report_interval, vacuum, topology=None):
    resume = {
        'mode': 'vacuum' if vacuum else 'solvated',
        'last_step': int(sim_step),
        'total_steps': int(total_steps),
        'timestep_ps': float(timestep_ps),
        'report_interval': int(report_interval),
        'frames_written': int(sim_step // report_interval),
        'topology_hash': topology_signature(topology) if topology is not None else None
    }
    with open('resume_state.json', 'w') as f:
        json.dump(resume, f, indent=2)

def print_transfer_pack(vacuum, traj_format='xtc'):
    import hashlib
    import glob as _glob
    if vacuum:
        traj = "production.dcd"
    elif traj_format == 'nc':
        traj = "production.nc"
    elif traj_format == 'tng':
        traj = "production.tng"
    else:
        traj = "production.xtc"
    files = ['production_checkpoint.chk', traj, 'binding_trace.csv', 'resume_state.json']
    files += sorted(_glob.glob('production_chunk_*.dcd') + _glob.glob('production_chunk_*.xtc'))
    files += ['heating.dcd', 'equilibration.dcd', 'production.log']
    files += ['solvated.pdb', 'solvated_system.pkl', 'equilibrated.cif', 'equilibrated.pdb',
              'minimized.cif', 'minimized.pdb']
    files = list(dict.fromkeys(files))
    print("\n  TRANSFER PACK - copy these files when switching Colab accounts:")
    for fn in files:
        if os.path.exists(fn):
            # Chunked so a multi-GB trajectory is not read into memory.
            _h = hashlib.md5()
            with open(fn, 'rb') as _f:
                for _blk in iter(lambda: _f.read(1024 * 1024), b''):
                    _h.update(_blk)
            md5 = _h.hexdigest()[:12]
            print(f"     {fn:<34} {os.path.getsize(fn):>12,} B   md5 {md5}")
        else:
            print(f"     {fn:<34} (not created yet)")
    print("  ! Keep all files in the same folder with the same names.")
    print("  ! NEVER add --no-resume on the second account (that wipes the checkpoint).\n")

def safe_clear_reporters(simulation):
    for reporter in list(simulation.reporters):
        if hasattr(reporter, 'close'):
            try:
                reporter.close()
            except Exception:
                pass
    simulation.reporters.clear()

def load_cached_system(signature, cache_tag):
    """Reuse a previously built System when the inputs are provably identical.

    Rebuilding runs PDBFixer, antechamber/AM1-BCC and createSystem; for a short
    or resumed production run that setup, not the dynamics, is the wall time.
    """
    xml_path, meta_path = 'system_cache.xml', 'system_cache.json'
    if not (os.path.exists(xml_path) and os.path.exists(meta_path)):
        return None
    try:
        with open(meta_path) as fh:
            meta = json.load(fh)
        if meta.get('signature') != signature or meta.get('tag') != cache_tag:
            return None
        with open(xml_path) as fh:
            print(f"  > reusing cached System ({meta.get('note', 'identical inputs')}) - skipping createSystem")
            return XmlSerializer.deserialize(fh.read())
    except Exception as e:
        print(f"  ! system cache unusable ({e}); rebuilding.")
        return None


def save_cached_system(system, signature, cache_tag, note=''):
    try:
        with open('system_cache.xml', 'w') as fh:
            fh.write(XmlSerializer.serialize(system))
        with open('system_cache.json', 'w') as fh:
            json.dump({'signature': signature, 'tag': cache_tag, 'note': note}, fh)
    except Exception:
        pass          # caching is an optimisation; never fail the run for it


def _set_random_seed_safe(seed):
    return int(seed) if seed is not None else 2024


def run_benchmark(simulation, system, modeller, timestep, platform_name, threads,
                  vacuum, bench_steps=400, seed=None):
    """Measure real throughput on THIS machine, then exit.

    This is the only source of a trustworthy ns/day figure. The startup summary
    prints an order-of-magnitude estimate which is labelled as such; nothing
    should be claimed about performance without coming from here.

    Method: a few warm-up steps so JIT compilation and CUDA context setup are
    not counted, then a timed block. Trajectory write cost is measured separately
    by timing the same block with the reporter attached.
    """
    import time as _time
    n = max(1, int(bench_steps))
    section("BENCHMARK")
    print(f"  Timing {n:,} steps on {platform_name} ...", flush=True)

    # Minimise and thermally start first. Timing an unminimised, un-thermalised
    # structure is meaningless and can even blow up at a 4 fs timestep.
    simulation.minimizeEnergy(maxIterations=200)
    simulation.context.setVelocitiesToTemperature(
        310 * kelvin, _set_random_seed_safe(seed))
    # Force a device sync: GPU work is asynchronous, so the timer must not start
    # until the CPU has actually waited for the queue.
    simulation.context.getState(getEnergy=True)

    # Warm-up: JIT compilation and memory pool fill are not part of steady state.
    simulation.step(min(20, n))
    simulation.context.getState(getEnergy=True)

    t0 = _time.perf_counter()
    simulation.step(n)
    dt = _time.perf_counter() - t0

    steps_per_s = n / dt if dt > 0 else float('inf')
    # steps/s * ps/step = ps/s; * 86400 = ps/day; / 1000 = ns/day.
    # Dividing by 1e6 instead of 1e3 understated the result a thousandfold.
    ns_per_day = steps_per_s * timestep * 86400.0 / 1000.0

    print(f"  atoms            : {modeller.topology.getNumAtoms():,}")
    print(f"  timestep         : {timestep*1000:.0f} fs")
    print(f"  platform         : {platform_name}")
    print(f"  precision        : {_PRECISION_USED.value}")
    print(f"  CPU threads      : {threads}")
    print(f"  nonbonded        : {'NoCutoff (vacuum)' if vacuum else 'PME, 1.0 nm cutoff'}")
    print(f"  steps/sec        : {steps_per_s:,.0f}")
    print(f"  MEASURED ns/day  : {ns_per_day:,.1f}")
    if vacuum:
        print("  note: measured in VACUUM. Solvated PME is typically 5-15x slower")
        print("        for a comparable atom count, so this overestimates a real run.")

    # Trajectory write overhead, measured rather than assumed.
    try:
        if vacuum:
            probe = '_bench_traj.dcd'
            simulation.reporters = [DCDReporter(probe, 1)]
        elif HAS_MDTRAJ:
            from mdtraj.reporters import XTCReporter
            probe = '_bench_traj.xtc'
            simulation.reporters = [XTCReporter(probe, 1)]
        else:
            probe = None
            simulation.reporters = [DCDReporter('_bench_traj.dcd', 1)]
            probe = '_bench_traj.dcd'
        simulation.step(min(50, n))
        t0 = _time.perf_counter()
        simulation.step(n)
        dt_traj = _time.perf_counter() - t0
        overhead = ((dt_traj - dt) / dt * 100.0) if dt > 0 else float('nan')
        simulation.reporters = []
        for f in (probe,):
            if os.path.exists(f):
                os.remove(f)
        print(f"  traj overhead    : {overhead:+.1f}% with a frame every step")
        print("                    (a real run writes one frame per report_interval, so"
              " the steady-state\n                     cost is far lower than this worst case)")
    except Exception as e:
        print(f"  traj overhead    : not measured ({type(e).__name__})")

    print("\n  This is a measurement on this machine, at this atom count.")
    print("  Compare --threads N values by re-running this command.\n")
    return


def setup_and_run(modeller, forcefield, temperature, pressure, timestep, nvt_time, equil_time,
                 production_time, report_interval, log_freq, checkpoint_freq=25,
                 resume_from_checkpoint=True, use_hmr=True, is_validation_run=False, vacuum=False,
                 seed=None, integrator_kind='langevin', seamless=False, threads=None, traj_format='xtc',
                 platform_choice='auto', performance_mode='auto', precision_choice='auto',
                 monitor_structure_every=0.0, trajectory_backup=0,
                 benchmark=False, benchmark_steps=400,
                 ff_identity=None, ligand_ff_name='gaff2',
                 ligand_template_path=None):
    # SIGTERM handler installed at the START, not at production start. Colab and
    # Kaggle reclaim instances with SIGTERM; the default action is immediate
    # process death, which previously lost the entire equilibration silently.
    def _sigterm_handler(signum, frame):
        raise SystemExit(128 + signum)
    try:
        import signal as _signal
        _prev_sigterm = _signal.signal(_signal.SIGTERM, _sigterm_handler)
    except Exception:
        _prev_sigterm = None

    section("SIMULATION SETUP")

    timestep = float(timestep)
    report_interval = int(report_interval)
    checkpoint_freq = int(checkpoint_freq)
    total_steps = int(round(production_time / timestep))

    system_kwargs = {
        'nonbondedMethod': NoCutoff if vacuum else PME,
        'nonbondedCutoff': 1.0*nanometer,
        'constraints': HBonds,
        'rigidWater': True
    }

    if vacuum:
        pass
    # Cache only the RAW system (before HMR/restraints/barostat are added),
    # keyed on the topology identity plus every parameter that affects the build.
    topo_sig = topology_signature(modeller.topology)
    # The topology signature records WHICH atoms exist, not the parameters they
    # were given. Two different force fields applied to the same PDB therefore
    # produce an identical signature, so without the XML list below a CHARMM36
    # run can silently reuse an AMBER14 system. The file list captures the
    # protein FF, the water model and the ligand FF together.
    # ForceField has no public getFiles(), so the parameter sources are named
    # explicitly. ff_identity must include the LIGAND force field: the topology
    # hash cannot distinguish GAFF2 from SMIRNOFF, since both produce the same
    # atoms and residue names.
    _ff_files = list(ff_identity or ['<unknown>'])
    cache_tag = json.dumps({
        'kwargs': {k: str(v) for k, v in system_kwargs.items()},
        'hmr': bool(use_hmr),
        'openmm': __import__('openmm').version.version,
        'ff_files': sorted(_ff_files),
        'ligand_ff': str(ligand_ff_name),
        'ligand_template': _file_digest(ligand_template_path),
    }, sort_keys=True)

    system = load_cached_system(topo_sig, cache_tag)
    if system is None:
        system = forcefield.createSystem(modeller.topology, **system_kwargs)
        save_cached_system(system, topo_sig, cache_tag, note='raw system')

    if use_hmr:
        apply_failsafe_hmr(system, modeller.topology, hydrogen_mass=4.0)

    k_max = 1000.0
    formula = ("0.5 * k * ((x - x0)^2 + (y - y0)^2 + (z - z0)^2)" if vacuum
               else "0.5 * k * periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint_force = CustomExternalForce(formula)
    restraint_force.addGlobalParameter("k", k_max)
    restraint_force.addPerParticleParameter("x0")
    restraint_force.addPerParticleParameter("y0")
    restraint_force.addPerParticleParameter("z0")

    protein_backbone = ['CA']
    nucleic_backbone = ["C3'", "C4'", "C5'"]
    prot_count = 0
    na_count = 0
    lig_count = 0
    positions_nm = modeller.positions.value_in_unit(nanometer)
    particles_added = []

    for atom in modeller.topology.atoms():
        res_name = atom.residue.name.strip()
        is_prot = atom.name in protein_backbone
        is_na = atom.name in nucleic_backbone
        is_ligand = (res_name not in STANDARD_AA and
                     res_name not in PROTEIN_CAPS and
                     res_name not in STANDARD_NA and
                     res_name not in WATER_NAMES and
                     res_name not in ION_NAMES and
                     res_name not in CRYSTAL_ARTIFACTS)
        is_heavy = atom.element is not None and atom.element.symbol != 'H'

        if is_prot or is_na or (is_ligand and is_heavy):
            pos = positions_nm[atom.index]
            p_idx = restraint_force.addParticle(atom.index, [pos[0], pos[1], pos[2]])
            particles_added.append((p_idx, atom.index))
            if is_prot: prot_count += 1
            if is_na: na_count += 1
            if is_ligand and is_heavy: lig_count += 1

    system.addForce(restraint_force)
    print(f"    applying restraints to {prot_count} Cα + {lig_count} ligand atoms")

    barostat = None
    _BAROSTAT_FREQ = 0
    if not vacuum:
        barostat = MonteCarloBarostat(pressure*bar, temperature*kelvin, 25)
        system.addForce(barostat)
        _BAROSTAT_FREQ = 25
        print("    barostat: MonteCarloBarostat (1.0 bar)")

    cmm_remover = CMMotionRemover()
    system.addForce(cmm_remover)
    # CMMotionRemover active (center-of-mass drift suppressed)

    if integrator_kind == 'nose-hoover':
        integrator = NoseHooverIntegrator(temperature*kelvin, 1.0/picosecond, timestep*picoseconds)
        print("  >  Nose-Hoover thermostat: true canonical (NVT/NPT) sampling active (friction 1/ps). "
              "Reproducibility note: Nose-Hoover is deterministic (no random seed).")
    else:
        integrator = LangevinMiddleIntegrator(temperature*kelvin, 2/picosecond, timestep*picoseconds)
        if seed is not None:
            integrator.setRandomNumberSeed(seed)
        print("    thermostat: LangevinMiddle")
    integrator.setConstraintTolerance(1e-6)

    platform = get_best_platform(threads=threads, platform_choice=platform_choice,
                                 performance_mode=performance_mode,
                                 precision_choice=precision_choice)
    _plat_name = platform.getName()
    print(f"    platform: {_plat_name}")
    if threads is None:
        threads = detect_threads(threads, is_cpu_only=(_plat_name == 'CPU'))
        print(f"    CPU helper threads: {threads}")

    # Performance summary. Reports what was actually applied, never a guess.
    simulation = Simulation(modeller.topology, system, integrator, platform)
    simulation.context.setPositions(modeller.positions)

    if benchmark:
        run_benchmark(simulation, system, modeller, timestep, _plat_name, threads,
                      vacuum, benchmark_steps, seed)
        return

    checkpoint_file = 'production_checkpoint.chk'
    start_step = 0
    start_percent = 0

    if resume_from_checkpoint and os.path.exists(checkpoint_file):
        checkpoint_data = load_checkpoint(checkpoint_file, simulation)
        if checkpoint_data:
            start_step = checkpoint_data['step']
            start_percent = min(100, max(0, int(start_step / total_steps * 100)))
            # Refuse to resume an XTC/NC run without --seamless (would duplicate frames).
            if (not seamless and traj_format in ('xtc', 'nc', 'tng')):
                print("  ! ERROR: resuming an XTC/NC run without --seamless is not supported.")
                print("    Re-run with --seamless, or delete the trajectory and restart.")
                sys.exit(1)
            ck_hash = checkpoint_data.get('topology_hash')
            if ck_hash:
                rebuilt_hash = topology_signature(modeller.topology)
                if ck_hash != rebuilt_hash:
                    print("CRITICAL: rebuilt topology != checkpoint topology "
                          f"({rebuilt_hash[:12]} vs {ck_hash[:12]}).")
                    print("   The checkpoint belongs to a DIFFERENT system build (mismatched complex.pdb, "
                          "PDBFixer, or ligand template). Resuming would corrupt / NaN.")
                    print("   Nothing was written. Fix the inputs so they rebuild the identical system.")
                    sys.exit(1)
                print(f"  Topology identity verified ({rebuilt_hash[:12]}) - checkpoint matches this system.")

    if start_step == 0:
        adaptive_minimization(simulation, k_max)

    min_state = simulation.context.getState(getPositions=True)
    min_positions = min_state.getPositions(asNumpy=True).value_in_unit(nanometer)

    for p_idx, atom_idx in particles_added:
        pos = min_positions[atom_idx]
        restraint_force.setParticleParameters(p_idx, atom_idx, [pos[0], pos[1], pos[2]])

    restraint_force.updateParametersInContext(simulation.context)
    print("  > restraint reference coordinates aligned. Starting shock-free heating.")

    try:
        with open('minimized.cif', 'w') as f:
            PDBxFile.writeFile(simulation.topology, min_state.getPositions(), f)
        print("  > saved minimized.cif")
    except Exception:
        with open('minimized.pdb', 'w') as f:
            PDBFile.writeFile(simulation.topology, min_state.getPositions(), f)
        print("  > saved minimized.pdb")

    section("EQUILIBRATION")
    # Seeded from --seed (replica_seed, which is seed + replica for
    # --multirun). Without this the initial velocities come from an
    # unseeded RNG and the run is NOT reproducible despite --seed.
    simulation.context.setVelocitiesToTemperature(
        temperature*kelvin, _set_random_seed_safe(seed))
    simulation.context.applyConstraints(1e-6)

    nvt_steps = int(nvt_time / timestep)
    simulation.context.setParameter("k", k_max)

    integrator.setStepSize(0.001 * picoseconds)
    simulation.context.applyConstraints(1e-6)
    simulation.step(2000)
    integrator.setStepSize(timestep * picoseconds)
    simulation.context.applyConstraints(1e-6)

    simulation.reporters.append(get_best_reporter('heating', report_interval, vacuum=vacuum, traj_format=traj_format))
    # Genuine NVT: the barostat must be off for the heating stage, otherwise
    # the volume drifts during heating and the stage labelled NVT is really
    # NPT. Frequency 0 disables a MonteCarloBarostat.
    if barostat is not None and _BAROSTAT_FREQ:
        barostat.setFrequency(0)
        print("    barostat paused for the NVT heating stage")
    _vol_before = None
    if barostat is not None:
        try:
            _vol_before = simulation.context.getState().getPeriodicBoxVolume().value_in_unit(nanometer**3)
        except Exception:
            _vol_before = None
    print(f"    NVT heating ({nvt_time} ps)...", end="", flush=True)
    try:
        simulation.step(nvt_steps)
    except (KeyboardInterrupt, SystemExit):
        print("\n  x Equilibration interrupted (SIGTERM/Ctrl+C).")
        print("    A mid-equilibration state cannot be resumed from, so no")
        print("    checkpoint was written. Re-run the SAME command to restart")
        print("    from the beginning of this sample.")
        raise
    # (NVT heating complete)

        if barostat is not None and _vol_before is not None:
            try:
                _vol_after = simulation.context.getState().getPeriodicBoxVolume().value_in_unit(nanometer**3)
                if abs(_vol_after - _vol_before) > 1e-6:
                    print(f"  ! WARNING: box volume changed during NVT heating "
                          f"({_vol_before:.3f} -> {_vol_after:.3f} nm^3). "
                          f"barostat.setFrequency(0) may not have paused the barostat.")
            except Exception:
                pass

        if barostat is not None and _BAROSTAT_FREQ:
            barostat.setFrequency(_BAROSTAT_FREQ)
        safe_clear_reporters(simulation)

        simulation.context.reinitialize(preserveState=True)

        simulation.reporters.append(get_best_reporter('equilibration', report_interval, vacuum=vacuum, traj_format=traj_format))

        num_stages = 10
        k_values = [k_max - (i * (k_max / (num_stages - 1))) for i in range(num_stages)]
        steps_per_stage = int((equil_time / timestep) / len(k_values))

        for idx, k_val in enumerate(k_values):
            simulation.context.setParameter("k", k_val)
            simulation.step(steps_per_stage)
        print("  │   > NPT equilibration completed")

        eq_state = simulation.context.getState(getPositions=True)
        try:
            with open('equilibrated.cif', 'w') as f:
                PDBxFile.writeFile(simulation.topology, eq_state.getPositions(), f)
            print("    saved equilibrated.cif")
        except Exception:
            with open('equilibrated.pdb', 'w') as f:
                PDBFile.writeFile(simulation.topology, eq_state.getPositions(), f)
            print("  > saved equilibrated.pdb")

        simulation.context.setParameter("k", 0.0)
        check_system_stability(simulation, modeller)
        safe_clear_reporters(simulation)
    else:
        print("  > Resuming directly from production checkpoint. Skipping equilibration phases.")
        simulation.context.setParameter("k", 0.0)

    if vacuum:
        trajectory_filename = "production.dcd"
    elif traj_format == 'nc':
        trajectory_filename = "production.nc"
    elif traj_format == 'tng':
        trajectory_filename = "production.xtc"  # TNG is converted post-run
    else:
        trajectory_filename = "production.xtc"
    append_mode = os.path.exists(trajectory_filename) and start_step > 0

    if append_mode and not seamless and traj_format in ('xtc', 'nc', 'tng'):
        print("  ! ERROR: resuming an XTC/NC run without --seamless is not supported "
              "(would duplicate frames).")
        print("    Re-run with --seamless, or delete the trajectory and restart.")
        raise SystemExit(1)
    if seamless and os.path.exists(trajectory_filename):
        ok = seamless_preflight(trajectory_filename, vacuum, start_step, report_interval,
                                modeller.topology.getNumAtoms())
        if not ok:
            backup = trajectory_filename + ".foreign"
            os.replace(trajectory_filename, backup)
            append_mode = False
            print(f"  > trajectory moved to '{backup}'. Starting fresh production.")

    simulation.reporters.append(get_best_reporter('production', report_interval, append=append_mode, vacuum=vacuum, traj_format=traj_format))

    # Colab and Kaggle reclaim an instance with SIGTERM. The default action is
    # an immediate process death, which loses every uncheckpointed step. This
    # raises SystemExit so the loop's existing handler saves a checkpoint first.
    section("PRODUCTION")

    # Reset the Context's step counter. During warm-up, NVT and NPT the
    # integrator has already advanced simulation.currentStep. A reporter fires
    # on multiples of reportInterval measured from that counter, so without this
    # reset every production frame lands off the expected grid. It also means a
    # resumed run must restore the counter to the resume point, otherwise it
    # restarts from zero and the trajectory frames do not line up.
    simulation.currentStep = start_step
    if start_step:
        # setTime keeps the context clock aligned with the resume point.
        try:
            simulation.context.setTime(start_step * timestep)
        except Exception:
            pass
        print(f"  > restored step counter to {start_step:,} for a frame-aligned resume")

    steps_remaining = total_steps - start_step
    if steps_remaining <= 0:
        print("  Active simulation run is already complete.")
        return

    step_chunk = max(1, int(total_steps / 100))
    if start_step > 0:
        print(f"  > resuming production at step {start_step:,} "
              f"({start_step*timestep/1000:.2f} ns of {total_steps*timestep/1000:.2f} ns) - "
              f"{steps_remaining:,} steps ({steps_remaining*timestep/1000:.2f} ns) remaining.")

    print(f"    length: {total_steps * timestep / 1000:.2f} ns ({total_steps:,} steps)")
    print(f"    logging every {log_freq}% | checkpoint every {checkpoint_freq}%")

    # Degrees of freedom are a property of the SYSTEM, not of the frame, so the
    # sum is done once here. It used to be recomputed by a Python loop over every
    # atom on every log line, which for a ~100k atom system was tens of
    # milliseconds of pure Python each time.
    real_atoms_dof = 0
    for atom in modeller.topology.atoms():
        if system.getParticleMass(atom.index).value_in_unit(dalton) > 0:
            real_atoms_dof += 3
    _DOF = [real_atoms_dof - system.getNumConstraints() - 3]   # -3 for CMMotionRemover

    # Structure monitoring is off unless asked for: it needs coordinates, and
    # pulling them every log line is expensive.
    monitor_interval_steps = int(monitor_structure_every / (timestep * 0.001)) \
        if monitor_structure_every and monitor_structure_every > 0 else 0
    monitor_structure = monitor_interval_steps > 0
    last_structure_step = current_step = start_step


    last_time = time.time()
    try:
        from rich.progress import Progress, BarColumn, TextColumn, TimeElapsedColumn
        _rich_progress = Progress(
            TextColumn("[bold blue]{task.description}"),
            BarColumn(bar_width=40),
            TextColumn("{task.percentage:>5.1f}%"),
            TimeElapsedColumn(),
            transient=False,
        )
        _rich_task = _rich_progress.add_task("Production", total=total_steps, completed=current_step)
        _rich_progress.start()
    except Exception:
        _rich_progress = None
        _rich_task = None
    # Steps integrated since the last log line. The loop runs in chunks smaller
    # than the logging interval, so the speed numerator must be the ACCUMULATED
    # step count, not the size of the final chunk. Using the chunk understated
    # throughput by (steps per log / chunk size).
    steps_since_log = 0
    aligned = int(start_percent / checkpoint_freq) * checkpoint_freq
    last_checkpoint_percent = aligned
    last_backup_percent = int(start_percent)
    next_log_percent = int(start_percent) + log_freq

    while current_step < total_steps:
        remaining_now = total_steps - current_step
        steps_to_run = min(step_chunk, remaining_now)
        if seamless:
            next_frame = ((current_step + report_interval - 1) // report_interval) * report_interval
            if current_step < next_frame:
                steps_to_run = min(steps_to_run, next_frame - current_step)
        try:
            simulation.step(steps_to_run)
            steps_since_log += steps_to_run
        except (KeyboardInterrupt, SystemExit):
            if seamless and current_step % report_interval != 0:
                sim_step = (current_step // report_interval) * report_interval
            else:
                sim_step = current_step
            pct_int = min(99, max(1, int(sim_step / total_steps * 100)))
            save_checkpoint(simulation, checkpoint_file, sim_step, total_steps, pct_int)
            try:
                write_resume_state(sim_step, total_steps, timestep, report_interval, vacuum, topology=modeller.topology)
            except Exception:
                pass
            safe_clear_reporters(simulation)
            if _prev_sigterm is not None:
                try:
                    import signal as _signal
                    _signal.signal(_signal.SIGTERM, _prev_sigterm)
                except Exception:
                    pass
            if _rich_progress is not None:
                _rich_progress.stop()
            print(f"\n  >   Interrupted at step {sim_step:,} ({sim_step*timestep/1000:.2f} ns). "
                  f"Checkpoint saved. Re-run the SAME command to resume from this point. "
                  f"Use --pack to see the file list to copy to the next account.")
            raise SystemExit(130)
        current_step = min(total_steps, current_step + steps_to_run)
        percent = min(100, int(current_step / total_steps * 100))
        if _rich_progress is not None:
            _rich_progress.update(_rich_task, completed=current_step,
                                 description=f"Production {percent}%")

        if seamless and current_step % report_interval == 0:
            pct_ck = min(99, max(1, percent))
            save_checkpoint(simulation, checkpoint_file, current_step, total_steps, pct_ck)
            write_resume_state(current_step, total_steps, timestep, report_interval, vacuum, topology=modeller.topology)

        if percent >= next_log_percent or current_step >= total_steps:
            # Energy only. Asking for positions here forces a full coordinate
            # copy plus a device sync on every log line, which is the single
            # largest avoidable cost in the loop. Structure monitoring, when
            # enabled, fetches coordinates separately and far less often.
            state = simulation.context.getState(getEnergy=True)
            pot_energy = state.getPotentialEnergy().value_in_unit(kilojoules_per_mole)
            kin_energy = state.getKineticEnergy()
            if math.isnan(pot_energy) or math.isinf(pot_energy):
                save_checkpoint(simulation, checkpoint_file, current_step, total_steps, percent)
                raise RuntimeError(f"  >  NaN/Inf potential energy at {percent}% ({pot_energy} kJ/mol). "
                                   "Simulation blown up. Checkpoint saved - reduce timestep or inspect structure.")
            try:
                volume = state.getPeriodicBoxVolume().value_in_unit(nanometer**3)
            except Exception:
                volume = float('nan')

            dof = _DOF[0]
            # Compute temperature correctly: T = 2 * KE / (dof * R)
            # KE in kJ/mol, R = 0.008314462618 kJ/(mol·K)
            kin_kj = kin_energy.value_in_unit(kilojoules_per_mole)
            temp = (2000.0 * kin_kj / (8.314462618 * dof)) if dof > 0 else float('nan')

            current_time = time.time()
            elapsed = current_time - last_time
            # ns/day for the block just run: ps/day / 1000. The old expression
            # carried an extra factor of 1000, so the logged speed read up to
            # 1000x too high in ns/day terms.
            # ns/day for everything integrated since the previous log line.
            speed = ((steps_since_log * timestep * 86400.0 / 1000.0) / elapsed
                     if elapsed > 0 and steps_since_log > 0 else 0.0)

            # Ligand-protein minimum distance needs coordinates, so it runs
            # only when explicitly enabled and only every monitor_interval steps.
            # The value is interpolated between samples in the CSV, and the full
            # contact analysis belongs in post-processing, not in the hot loop.
            lig_dist = float('nan')
            if monitor_structure and monitor_interval_steps > 0 and (
                    current_step - last_structure_step) >= monitor_interval_steps:
                pstate = simulation.context.getState(getPositions=True)
                lig_dist = min_ligand_protein_distance(
                    modeller,
                    positions_nm=pstate.getPositions(asNumpy=True).value_in_unit(nanometer))
                last_structure_step = current_step
            trace_row = f"  {percent:>4}  {current_step:>10}  {pot_energy:>15.1f}  {temp:>6.1f}K  {volume:>8.1f}  {speed:>10.1f}  {lig_dist:>8.3f}"
            # (trace row suppressed for minimal output; data is in binding_trace.csv)
            with open('binding_trace.csv', 'a') as tf:
                tf.write(f"{percent},{current_step},{pot_energy:.2f},{temp:.2f},{volume if volume==volume else 0.0},{lig_dist:.4f}\n")
            last_time = current_time
            steps_since_log = 0
            next_log_percent = percent - (percent % log_freq) + log_freq

        # Save primary recovery state every checkpoint_freq % (optimized to 25%)
        if percent >= last_checkpoint_percent + checkpoint_freq or percent == 100:
            save_checkpoint(simulation, checkpoint_file, current_step, total_steps, percent)
            write_resume_state(current_step, total_steps, timestep, report_interval, vacuum, topology=modeller.topology)
            last_checkpoint_percent = percent

        # Optional trajectory backups. Copying the whole trajectory is O(file)
        # and, when the working directory is on Google Drive, that is real money
        # in time. Checkpoints remain independent of this, so resume safety does
        # not depend on the backup existing.
        if trajectory_backup and percent % trajectory_backup == 0 and percent != last_backup_percent:
            segment_ext = os.path.splitext(trajectory_filename)[1]
            segment_filename = f"production_chunk_{percent}pct{segment_ext}"
            if os.path.exists(trajectory_filename) and os.path.getsize(trajectory_filename) > 276:
                t_c0 = time.time()
                shutil.copy(trajectory_filename, segment_filename)
                print(f"  > backup chunk: {segment_filename} "
                      f"({os.path.getsize(segment_filename)/1e6:.1f} MB, {time.time()-t_c0:.1f}s)")
                last_backup_percent = percent

    try:
        safe_clear_reporters(simulation)
        write_resume_state(total_steps, total_steps, timestep, report_interval, vacuum, topology=modeller.topology)
    finally:
        if _prev_sigterm is not None:
            try:
                import signal as _signal
                _signal.signal(_signal.SIGTERM, _prev_sigterm)
            except Exception:
                pass

    # Convert to TNG if requested
    if traj_format == 'tng' and HAS_MDTRAJ and os.path.exists(trajectory_filename):
        import mdtraj as md
        tng_filename = os.path.splitext(trajectory_filename)[0] + '.tng'
        print(f"    converting {trajectory_filename} > {tng_filename}...")
        try:
            traj = md.load(trajectory_filename, top=modeller.topology)
            traj.save_tng(tng_filename)
            print(f"    done ({os.path.getsize(tng_filename)/1024/1024:.1f} MB)")
        except Exception as e:
            print(f"    conversion failed: {e}")

    if _rich_progress is not None:
        _rich_progress.stop()
    print("─" * 50)
    print(" COMPLETED")
    print("─" * 50)
    print(f"  Trajectory: {trajectory_filename}")
    interval_ps = report_interval * timestep
    if interval_ps < 1:
        interval_str = f"{interval_ps*1000:.1f} fs"
    elif interval_ps < 1000:
        interval_str = f"{interval_ps:.1f} ps"
    else:
        interval_str = f"{interval_ps/1000:.2f} ns"
    print(f"  Frames: ~{int(total_steps/report_interval)} (reporter interval {interval_str})")
    print("─" * 50)
    # Marker file so --analyse can confirm completion (skip smoke/short runs).
    if not is_validation_run and total_steps > 50:
        try:
            with open('COMPLETED', 'w') as _cf:
                _cf.write(f"{total_steps}\n")
        except Exception:
            pass
    
    if is_validation_run:
        print("\n  Validation complete. Run:")
        print(f"    gmx check -f {trajectory_filename}")
        print("  Expected: ~200 frames, 5 ps timestep, 0-1000 ps")

def interactive_mode(args=None):
    """Interactive wizard: prompts for every parameter, then returns an argparse.Namespace."""
    import sys
    if args is None:
        args = argparse.Namespace()

    def ask_choice(prompt, options, default=None):
        print(f"\n  {prompt}")
        for i, opt in enumerate(options, 1):
            marker = " [default]" if opt == default else ""
            print(f"    {i}) {opt}{marker}")
        while True:
            raw = input(f"  Enter choice [1-{len(options)}] (default={default}): ").strip()
            if raw == '' and default is not None:
                return default
            try:
                idx = int(raw) - 1
                if 0 <= idx < len(options):
                    return options[idx]
            except ValueError:
                if raw in options:
                    return raw
            print(f"    x Invalid. Enter a number 1-{len(options)} or the option name.")

    def ask_number(prompt, default, cast=float, low=None, high=None):
        while True:
            raw = input(f"  {prompt} (default={default}): ").strip()
            if raw == '':
                return default
            try:
                val = cast(raw)
                if low is not None and val < low:
                    print(f"    x Must be >= {low}")
                    continue
                if high is not None and val > high:
                    print(f"    x Must be <= {high}")
                    continue
                return val
            except ValueError:
                print(f"    x Invalid number.")

    def ask_yesno(prompt, default='yes'):
        while True:
            raw = input(f"  {prompt} (default={default}): ").strip().lower()
            if raw == '':
                return default == 'yes'
            if raw in ('y', 'yes'):
                return True
            if raw in ('n', 'no'):
                return False
            print("    x Enter y or n.")

    def ask_string(prompt, default=''):
        raw = input(f"  {prompt} (default={default or '(none)'}): ").strip()
        return raw if raw else default

    print_intro_banner()
    print("  Interactive Mode - answer each question (Enter = default)")
    print("=" * 50)

    # 1. Input structure
    if getattr(args, 'pdb', None):
        pdb = args.pdb
        print(f"\n  1. Input PDB file path: {pdb}")
    else:
        pdb = ask_string("  1. Input PDB file path")
    if not pdb:
        print("  x PDB file is required. Exiting.")
        sys.exit(1)
    if not os.path.exists(pdb):
        print(f"  x File not found: {pdb}")
        sys.exit(1)

    # 2. Ligand
    ligand = ask_string("  2. Ligand file (SDF/MOL2, optional)")
    ligand_resname = ask_string("  2c. Ligand residue name (optional, e.g. UNL)")
    allow_auto = False
    if not ligand:
        allow_auto = ask_yesno("  2b. Allow auto-extraction from PDB if no template?", default='no')

    # 3. Mode
    vacuum = not ask_yesno("  3. Solvated mode with water box?", default='yes')

    # 4. Force field
    ff_options = ['amber14','amber19','charmm36','charmm36_2024',
                  'amber96','amber99sb','amber99sbildn','amber99sbnmr',
                  'amber03','amber10','amberfb15']
    forcefield = ask_choice("  4. Protein force field:", ff_options, default='amber14')

    # 5. Water model
    if not vacuum:
        wm_options = list(WATER_MODELS.keys())
        water_model = ask_choice("  5. Water model:", wm_options, default='tip3p')
    else:
        water_model = 'tip3p'

    # 6. Box shape
    if not vacuum:
        box_options = ['cube', 'octahedron', 'dodecahedron', 'hexagonal', 'triclinic']
        box_shape = ask_choice("  6. Box shape:", box_options, default='cube')
    else:
        box_shape = 'cube'

    # 7. Box vectors (if triclinic)
    box_vectors = None
    if box_shape == 'triclinic':
        box_vectors = ask_string("  7. Box vectors (9 floats, nm: ax,ay,az,bx,by,bz,cx,cy,cz)")

    # 8. Box padding
    if not vacuum:
        box_padding = ask_number("  8. Box padding (nm)", default=1.0, cast=float, low=0.1, high=10.0)
    else:
        box_padding = 1.0

    # 9. Temperature
    temperature = ask_number("  9. Temperature (K)", default=310.0, cast=float, low=200, high=600)

    # 10. Production length
    production_ns = ask_number("  10. Production length (ns)", default=50.0, cast=float, low=0.001)
    if production_ns <= 0:
        production_ns = 50.0

    # 11. Integrator
    integrator = ask_choice("  11. Thermostat:", ['langevin', 'nose-hoover'], default='langevin')

    # 12. Seed
    seed_str = ask_string("  12. Random seed (blank=random)")
    seed = int(seed_str) if seed_str else None

    # 13. Trajectory format
    traj_format = ask_choice("  13. Trajectory format:", ['xtc', 'dcd', 'nc', 'tng'], default='xtc')

    # 14. Replicas
    multirun = int(ask_number("  14. Number of replicas", default=1, cast=int, low=1, high=20))

    # 15. Seamless
    seamless = ask_yesno("  15. Seamless resume mode?", default='yes')

    # 16. Threads
    threads_str = ask_string("  16. CPU threads (blank=auto)")
    threads = int(threads_str) if threads_str else None

    # 17. Checkpoint frequency
    checkpoint_freq = int(ask_number("  17. Checkpoint every N%", default=25, cast=int, low=1, high=100))

    # Summary
    print("\n" + "=" * 50)
    print("  YOUR SETUP")
    print("=" * 50)
    print(f"  PDB         : {pdb}")
    print(f"  Ligand      : {ligand or '(none)'}")
    print(f"  Mode        : {'VACUUM' if vacuum else f'SOLVATED ({box_shape})'}")
    print(f"  Force field : {forcefield.upper()}")
    if not vacuum:
        print(f"  Water model : {water_model.upper()}")
        print(f"  Box padding : {box_padding} nm")
    print(f"  Temperature : {temperature} K")
    print(f"  Production  : {production_ns} ns")
    print(f"  Integrator  : {integrator}")
    print(f"  Seed        : {seed or 'random'}")
    print(f"  Trajectory  : {traj_format.upper()}")
    print(f"  Replicas    : {multirun}")
    print(f"  Seamless    : {seamless}")
    print(f"  Threads     : {threads or 'auto'}")
    print(f"  Checkpoint  : every {checkpoint_freq}%")
    print("=" * 50)

    if not ask_yesno("\n  Start simulation?", default='yes'):
        print("  Aborted.")
        sys.exit(0)

    # Build namespace
    ns = argparse.Namespace(
        pdb=pdb,
        ligand=ligand if ligand else None,
        allow_auto_ligand=allow_auto,
        ligand_resname=ligand_resname if ligand_resname else None,
        ligand_ff='gaff2',
        forcefield=forcefield,
        box_shape=box_shape,
        box_vectors=box_vectors,
        box_padding=box_padding,
        water_model=water_model,
        validate_1ns=False,
        production_ns=production_ns,
        fast=False,
        test=False,
        steps=None,
        no_resume=False,
        vacuum=vacuum,
        temperature=temperature,
        seed=seed,
        integrator=integrator,
        multirun=multirun,
        threads=threads,
        checkpoint_freq=checkpoint_freq,
        seamless=seamless,
        traj_format=traj_format,
        pack=False,
        batch=None,
    )
    return ns

def parse_batch_file(path, quiet=False):
    """Parse a batch text file into a list of (sample_name, pdb_path, ligand_path).

    Format per line (skip blank lines and # comments):
        sample_name, path/to/file.pdb, ligand.sdf
        sample_name, path/to/file.pdb
        path/to/file.pdb            -> name derived from filename
        name:path[:ligand]          (colon-separated also accepted)
    """
    samples = []
    if not os.path.exists(path):
        print(f"  x Batch file not found: {path}")
        sys.exit(1)
    with open(path) as f:
        for lineno, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            name = pdb = lig = None
            if ':' in line and ',' not in line:
                parts = [p.strip() for p in line.split(':')]
                if len(parts) >= 2:
                    name, pdb = parts[0], parts[1]
                    lig = parts[2] if len(parts) >= 3 else None
            else:
                line = line.replace(',', ' ')
                parts = line.split()
                if len(parts) >= 3:
                    name, pdb, lig = parts[0], parts[1], parts[2]
                    lig = lig if not lig.lower().startswith('#') else None
                elif len(parts) == 2:
                    name, pdb, lig = parts[0], parts[1], None
                else:
                    pdb = parts[0]
                    name = os.path.splitext(os.path.basename(pdb))[0]
                    lig = None
            if not name or not pdb:
                if not quiet:
                    print(f"  ! Batch line {lineno}: bad entry '{line}' — skipping")
                continue
            samples.append((name, pdb, lig))
    if not samples:
        print("  x No valid samples found in batch file.")
        sys.exit(1)
    return samples

def run_single_sample(input_pdb, ligand_path, args, ff_map, ff_protein, ff_water, env_pH, ionic_strength):
    """Run the full pipeline (fix -> solvate -> minimize/equilibrate -> produce)
    for ONE structure in the CURRENT directory. Honors --multirun replicas."""
    modeller, gaff_generators = run_split_fix_merge(
        input_pdb=input_pdb,
        env_pH=env_pH,
        ligand_file_path=ligand_path,
        ligand_ff=getattr(args, 'ligand_ff', 'gaff2'),
        allow_auto_ligand=getattr(args, 'allow_auto_ligand', False),
        ligand_resname=getattr(args, 'ligand_resname', None)
    )

    pre_sim_pdb = 'solvated.pdb'
    box_vectors_custom = None
    if args.box_shape == 'hexagonal':
        L = (2 * args.box_padding + 4.0)
        H = L
        box_vectors_custom = [
            Vec3(L, 0, 0),
            Vec3(-L/2, L*0.8660254, 0),
            Vec3(0, 0, H)
        ]
        print(f"  > hexagonal prism vectors: L={L:.2f} nm, H={H:.2f} nm")
    elif args.box_shape == 'triclinic':
        if args.box_vectors:
            vals = [float(x) for x in args.box_vectors.split(',')]
            if len(vals) != 9:
                raise ValueError("--box-vectors requires exactly 9 comma-separated floats (nm): ax,ay,az,bx,by,bz,cx,cy,cz")
            box_vectors_custom = [
                Vec3(vals[0], vals[1], vals[2]),
                Vec3(vals[3], vals[4], vals[5]),
                Vec3(vals[6], vals[7], vals[8])
            ]
            print(f"  > custom triclinic vectors: a=({vals[0]},{vals[1]},{vals[2]}) b=({vals[3]},{vals[4]},{vals[5]}) c=({vals[6]},{vals[7]},{vals[8]}) nm")
        else:
            raise ValueError("--box-shape triclinic requires --box-vectors (9 floats, nm)")

    modeller, forcefield = solvate_system(
        modeller=modeller,
        ff_protein=ff_protein,
        ff_water=ff_water,
        ff_map=ff_map,
        box_type=args.box_shape,
        box_padding=args.box_padding,
        ionic_strength=ionic_strength,
        pre_sim_pdb=pre_sim_pdb,
        gaff_generators=gaff_generators,
        resume_from_checkpoint=not args.no_resume,
        vacuum=args.vacuum,
        box_vectors_custom=box_vectors_custom,
    )

    # Print unit cell box dimensions for solvated systems.
    if not args.vacuum:
        try:
            bv = modeller.topology.getPeriodicBoxVectors()
            if bv is not None:
                bx = [float(v.value_in_unit(nanometer)[i]) for i, v in enumerate(bv)]
                print(f"  > unit cell box: {bx[0]:.3f} x {bx[1]:.3f} x {bx[2]:.3f} nm")
            else:
                print("  > unit cell box: (not set on topology)")
        except Exception as e:
            print(f"  > unit cell box: (error: {e})")

    if args.no_resume:
        # Remove stale resume artefacts so they cannot be mistaken for output of
        # the fresh run that is about to start.
        _stale = ['production_checkpoint.chk', 'production_checkpoint_info.txt',
                  'resume_state.json', 'binding_trace.csv', 'COMPLETED']
        _gone = []
        for _f in _stale:
            if os.path.exists(_f):
                try:
                    os.remove(_f)
                    _gone.append(_f)
                except OSError:
                    pass
        for _f in [x for x in os.listdir('.') if x.startswith('production_chunk_')]:
            try:
                os.remove(_f)
                _gone.append(_f)
            except OSError:
                pass
        if _gone:
            print(f"  > --no-resume: cleared stale artefacts: {', '.join(sorted(_gone))}")

    timestep, nvt_time, equil_time, production_time, report_interval = get_run_times(args)

    base_seed = args.seed
    for replica in range(max(1, args.multirun)):
        replica_seed = (base_seed + replica) if base_seed is not None else None

        if args.multirun > 1:
            replica_dir = f"run_{replica:02d}"
            os.makedirs(replica_dir, exist_ok=True)
            prev_dir = os.getcwd()
            os.chdir(replica_dir)
            print(f"\n{'#'*70}\n# REPLICA {replica+1}/{args.multirun}  (dir: {replica_dir}, seed: {replica_seed})\n{'#'*70}\n")

        setup_and_run(
            modeller=modeller,
            forcefield=forcefield,
            temperature=args.temperature,
            pressure=1.0,
            timestep=timestep,
            nvt_time=nvt_time,
            equil_time=equil_time,
            production_time=production_time,
            report_interval=report_interval,
            log_freq=5,
            checkpoint_freq=args.checkpoint_freq,
            resume_from_checkpoint=not args.no_resume,
            use_hmr=True,
            is_validation_run=args.validate_1ns,
            vacuum=args.vacuum,
            seed=replica_seed,
            integrator_kind=args.integrator,
            seamless=args.seamless,
            threads=args.threads,
            traj_format=args.traj_format,
            # Previously these CLI flags existed but never reached the
            # simulation, so they were accepted and silently ignored.
            ff_identity=[ff_protein, ff_water, getattr(args, 'ligand_ff', 'gaff2')],
            ligand_ff_name=getattr(args, 'ligand_ff', 'gaff2'),
            ligand_template_path=getattr(args, 'ligand', None),
            platform_choice=getattr(args, 'platform', 'auto'),
            performance_mode=getattr(args, 'performance', 'auto'),
            precision_choice=getattr(args, 'precision', 'auto'),
            monitor_structure_every=getattr(args, 'monitor_structure_every', 0.0) or 0.0,
            trajectory_backup=getattr(args, 'trajectory_backup', 0) or 0,
            benchmark=getattr(args, 'benchmark', False)
        )

        if args.multirun > 1:
            os.chdir(prev_dir)

def _enable_line_buffering():
    """Make output appear as it happens, even when stdout is a pipe.

    Python block-buffers stdout whenever it is not a TTY. In Colab and Kaggle
    the script's output is a pipe, so every progress line sits in an 8 KB buffer
    and the whole run appears at once at the end. Line buffering here makes the
    MD progress table update in real time, which matters most for a long run
    where the only way to see it is alive is the log.
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(line_buffering=True)
        except Exception:
            pass


def main():
    _enable_line_buffering()

    parser = argparse.ArgumentParser(description="Prometheus MD - Premium Pipeline for Proteins & Ligands")
    parser.add_argument("pdb", nargs='?', default=None, help="Path to complex PDB file (omit to use --interactive)")
    parser.add_argument("-i", "--interactive", action="store_true",
                        help="Interactive mode: prompts for every parameter step by step")
    parser.add_argument("--batch", type=str, default=None,
                        help="Run multiple structures back-to-back from a text file. Each line: <sample_name> <path.pdb> [ligand]. "
                             "Outputs are sorted into per-sample folders. Same production settings apply to all samples. "
                             "--ligand-resname and --allow-auto-ligand apply to every sample.")
    parser.add_argument("--ligand", help="Optional ligand structure file (SDF, MOL2, or MOL) for template parameterization")
    parser.add_argument("--ligand-resname", default=None,
                        help="Residue name of the ligand to parameterize (e.g. UNL). "
                             "Required when the structure has multiple non-standard residues.")
    parser.add_argument("--allow-auto-ligand", action="store_true",
                        help="Allow auto-extracting the ligand from the PDB when no template is given. "
                             "Not recommended: no bond orders or charges.")
    parser.add_argument("--ligand-ff", choices=['gaff2', 'smirnoff', 'auto'], default='gaff2',
                        help="Small-molecule force field for the ligand: 'gaff2' (default; needs AmberTools on PATH), "
                             "'smirnoff' (OpenFF Sage, no external binaries), or 'auto' (gaff2 when AmberTools is found, "
                             "otherwise smirnoff).")
    parser.add_argument("--forcefield",
                        choices=['amber14','amber19','charmm36','charmm36_2024',
                                 'amber96','amber99sb','amber99sbildn','amber99sbnmr',
                                 'amber03','amber10','amberfb15'],
                        default='amber14',
                        help="Protein force field (default: amber14). Built-in: amber14, amber19, charmm36, charmm36_2024, amber96, amber99sb, amber99sbildn, amber99sbnmr, amber03, amber10, amberfb15")
    parser.add_argument("--box-shape", choices=['cube', 'octahedron', 'dodecahedron', 'hexagonal', 'triclinic'], default='cube',
                        help="Water box shape: cube (default), octahedron (~29%% less water), dodecahedron (~35%% less), hexagonal (membrane/lipid), or triclinic (custom vectors via --box-vectors)")
    parser.add_argument("--box-vectors", type=str, default=None,
                        help="Custom triclinic box vectors (9 floats, nm): ax,ay,az,bx,by,bz,cx,cy,cz. "
                             "Requires --box-shape triclinic. Example: '4,0,0,0,4,0,0,0,4' for a cube.")
    parser.add_argument("--box-padding", type=float, default=1.0,
                        help="Minimum solute-to-box-edge distance in nm (default: 1.0). Larger values reduce periodic image artifacts.")
    parser.add_argument("--water-model", choices=list(WATER_MODELS.keys()), default='tip3p',
                        help="Water model for the solvent box (solvated mode only). Ignored with --vacuum.")
    parser.add_argument("--validate-1ns", action="store_true",
                        help="Run 1 ns validation mode (200 frames at 5 ps/frame) to check reporter configuration before full run")
    parser.add_argument("--production-ns", type=float, default=None,
                        help="Total production length in ns (default: 50). Use the cumulative total for cross-account splits, "
                             "e.g. 15 on account A (0-15), 30 on B (15-30), 50 on C (30-50). Overridden by the gate flags.")
    parser.add_argument("--fast", action="store_true", help="Fast mode for testing (1 ns production, 250/750 ps equilibration)")
    parser.add_argument("--smoke", action="store_true",
                        help="Fastest possible code check: 10 MD steps in vacuum, 1 frame per step. "
                             "Forces --vacuum and a fixed seed. Verifies that the system builds, "
                             "the platform is detected, the integrator runs and the trajectory is "
                             "writable. This is NOT scientific validation and must not be reported "
                             "as a result. Combine with --ligand to check the ligand path too.")
    parser.add_argument("--test", action="store_true", help="Minimal test run (2 ps production) for verifying scripts")
    parser.add_argument("--steps", type=int, default=None,
                        help="Run an ABSOLUTE minimum number of production steps (1..any). Lowest possible run value: "
                             "--steps 1 exercises pipeline + writes a 1-frame DCD in seconds. Overrides --production-ns.")
    parser.add_argument("--report-every", type=int, default=None,
                        help="Write trajectory frame every N steps (default: auto). Use with --steps for fine control, "
                             "e.g. --steps 50 --report-every 1 gives 50 frames.")
    parser.add_argument("--no-resume", action="store_true", help="Overwrite existing checkpoints and start a fresh simulation")
    parser.add_argument("--vacuum", action="store_true", help="Vacuum-only: no water box, no ions, no PBC (NoCutoff, NVT equilibration)")
    parser.add_argument("--temperature", type=float, default=310.0, help="Simulation temperature in Kelvin (default: 310 K)")
    parser.add_argument("--seed", type=int, default=None, help="Random seed for Langevin integrator (reproducible simulations)")
    parser.add_argument("--integrator", choices=['langevin', 'nose-hoover'], default='langevin',
                        help="Thermostat for NVT/NPT sampling: 'langevin' (default, stochastic) or 'nose-hoover' (true canonical, deterministic)")
    parser.add_argument("--multirun", type=int, default=1,
                        help="Number of independent replica runs (each in run_00/, run_01/, ...). Seeds are seed+replica.")
    parser.add_argument("--threads", type=int, default=None,
                        help="CPU helper threads for CUDA bonded/Constrain ops, or the full thread count on the CPU "
                             "fallback. Default: env PROMETHEUS_THREADS, else auto = min(64, cpu_count) on CPU, "
                             "min(8, cpu_count-1) on GPU.")
    parser.add_argument("--checkpoint-freq", type=int, default=25, choices=range(1, 101),
                        help="Save recovery checkpoint every N%% of the run (default 25). Use a small value (1-5) to resume within a few ns of a stop.")
    parser.add_argument("--seamless", action="store_true",
                        help="Frame-aligned resume mode for cross-account transfers: saves a checkpoint at every trajectory "
                             "frame, verifies/repairs any partially-written trajectory before appending, and writes resume_state.json.")
    parser.add_argument("--traj-format", choices=['xtc', 'dcd', 'nc', 'tng'], default='xtc',
                        help="Trajectory output format: xtc (compressed, default), dcd (full precision), nc (NetCDF, full precision), tng (GROMACS TNG, written post-run via MDTraj)")
    # ---- hardware / performance (new, all optional, defaults preserve behaviour)
    parser.add_argument("--platform", choices=['auto', 'cuda', 'opencl', 'cpu'], default='auto',
                        help="Compute platform: 'auto' (default) picks whatever this OpenMM build "
                             "actually provides, preferring a GPU and falling back to CPU. An explicit "
                             "request for an unavailable platform is an error, not a silent substitution.")
    parser.add_argument("--performance", choices=['auto', 'maximum', 'balanced', 'safe'], default='auto',
                        help="Implementation-level performance profile. Affects precision and CPU helper "
                             "threads only. It never changes temperature, timestep, cutoff, constraints, "
                             "nonbonded method, force field, or water model.")
    parser.add_argument("--precision", choices=['auto', 'single', 'mixed', 'double'], default='auto',
                        help="Compute precision for GPU platforms. Only offered if the selected platform "
                             "supports it. 'auto' uses mixed precision on GPU, which is standard for "
                             "production MD and does not affect the physics.")
    parser.add_argument("--monitor-structure-every", type=float, default=0.0, metavar="NS",
                        help="Fetch coordinates and record ligand-protein minimum distance every NS "
                             "nanoseconds. Default 0 = OFF, so routine logging requests energy only and "
                             "avoids a per-frame GPU->CPU coordinate copy. Detailed contact analysis "
                             "belongs in post-processing.")
    parser.add_argument("--trajectory-backup", type=int, default=0, choices=[0, 25, 50],
                        help="Copy the trajectory to a chunk file at this percentage of the run. "
                             "Default 0 = no backup, because copying the whole trajectory is expensive "
                             "I/O when the working directory is on network storage. Checkpoints and "
                             "resume do not depend on this.")
    parser.add_argument("--strip-metals", action="store_true",
                        help="Also remove Zn/Mg/Fe/Cu/Mn and other structural metals. "
                             "OFF by default, because a protein missing its metal will not "
                             "refold correctly. Turn this on only when you are sure the metal "
                             "is crystallisation artefact rather than part of the structure.")
    parser.add_argument("--benchmark", action="store_true",
                        help="Run a short fixed timing simulation and report atom count, platform, threads, "
                             "steps/sec and ns/day. This is the only way to get a MEASURED throughput "
                             "number; the startup summary shows a rough estimate only.")
    parser.add_argument("--pack", action="store_true",
                        help="Print the exact file list (with md5 hashes) to copy when switching Colab accounts, then exit.")
    parser.add_argument("--analyse", action="store_true",
                        help="After a successful single-sample run, run prometheus.sh "
                             "post-analysis on the output directory. Off by default.")

    args = parser.parse_args()

    global KEEP_METALS
    KEEP_METALS = not getattr(args, 'strip_metals', False)

    if getattr(args, 'smoke', False):
        # Force the cheapest possible path. Without this, a forgotten --vacuum
        # on the command line would add minutes of solvation to a "fast" check.
        args.vacuum = True
        if not args.steps:
            args.steps = 10
        args.seed = args.seed if args.seed is not None else 42
        # A smoke test MUST start clean. Without this it resumes whatever the
        # previous run left behind, reports "already complete", exits in a
        # second and checks nothing at all.
        args.no_resume = True

    start_time = time.time()

    # Tee all output to md.log so detailed info is preserved.
    import sys as _sys
    _log_path = os.path.join(os.getcwd(), 'md.log')
    _log_fh = open(_log_path, 'w')
    class _Tee:
        def __init__(self, *streams):
            self.streams = streams
        def write(self, data):
            for st in self.streams:
                st.write(data)
                st.flush()
        def flush(self):
            for st in self.streams:
                st.flush()
    _sys.stdout = _Tee(_sys.__stdout__, _log_fh)
    _sys.stderr = _Tee(_sys.__stderr__, _log_fh)

    if args.interactive or (args.pdb is None and not args.batch):
        if args.batch:
            print("  x Use either --batch or -i/--interactive, not both.")
            sys.exit(1)
        if args.pdb:
            args.pdb = os.path.abspath(args.pdb)
        args = interactive_mode(args)
        start_time = time.time()

    if not args.pdb and not args.batch:
        print("  x No PDB file specified. Use: python prometheus.py <pdb> or python prometheus.py -i")
        sys.exit(1)

    if preflight_checks(args):
        sys.exit(1)

    print_intro_banner()
    print_run_requirements(args, args.temperature)
    if getattr(args, 'smoke', False):
        print("  ┌─ SMOKE TEST ─────────────────────────────────────────────────────┐")
        print("  │  ! 10-step verification only                                    │")
        print("  │  ! No meaningful sampling                                       │")
        print("  │  ! NOT a simulation result                                      │")
        print("  │  ! Do not use for scientific analysis or reporting              │")
        print("  └────────────────────────────────────────────────────────────────┘")

    if args.pack:
        print_transfer_pack(args.vacuum, traj_format=getattr(args, 'traj_format', 'xtc'))
        print(f"   Also transfer the INPUTS: {args.pdb}  and  {args.ligand or '(no ligand)'}")
        return

    ff_map = {
        'amber14':          'amber14-all.xml',
        'amber19':          'amber19-all.xml',
        'charmm36':         'charmm36.xml',
        'charmm36_2024':    'charmm36_2024.xml',
        'amoeba2013':       'amoeba2013.xml',
        'amoeba2009':       'amoeba2009.xml',
        'charmm_polar_2019':'charmm_polar_2019.xml',
        'amber96':          'amber96.xml',
        'amber99sb':        'amber99sb.xml',
        'amber99sbildn':    'amber99sbildn.xml',
        'amber99sbnmr':     'amber99sbnmr.xml',
        'amber03':          'amber03.xml',
        'amber10':          'amber10.xml',
        'amberfb15':        'amberfb15.xml',
    }
    ff_protein = args.forcefield
    ff_water = args.water_model
    env_pH = 7.4
    ionic_strength = 0.15

    # ---- BATCH MODE: multiple samples back-to-back ----
    if args.batch:
        samples = parse_batch_file(args.batch)
        section(f"BATCH MODE")
        print(f"  {len(samples)} sample(s) from {args.batch}:")
        for idx, (name, pdb, lig) in enumerate(samples, 1):
            print(f"  {idx}. {name:<20} <- {pdb}" + (f"  [ligand: {lig}]" if lig else ""))
        print("─" * 50)

        base_dir = os.getcwd()
        batch_ok, batch_failed = [], []
        for idx, (name, pdb, lig) in enumerate(samples, 1):
            if not os.path.exists(pdb):
                print(f"\n  ! Sample '{name}' PDB not found: {pdb} — SKIPPING")
                continue
            abs_pdb = os.path.abspath(pdb)
            abs_lig = os.path.abspath(lig) if lig else None
            sample_dir = name
            os.makedirs(sample_dir, exist_ok=True)
            os.chdir(sample_dir)
            print(f"\n{'#'*70}")
            print(f"# SAMPLE {idx}/{len(samples)}: {name}  (dir: {sample_dir}/)")
            print(f"# Structure: {pdb}")
            print(f"{'#'*70}\n")
            try:
                run_single_sample(
                    input_pdb=abs_pdb,
                    ligand_path=abs_lig,
                    args=args,
                    ff_map=ff_map,
                    ff_protein=ff_protein,
                    ff_water=ff_water,
                    env_pH=env_pH,
                    ionic_strength=ionic_strength
                )
                batch_ok.append(name)
            except KeyboardInterrupt:
                os.chdir(base_dir)
                print(f"\n  x Batch interrupted at sample {idx} ({name}).")
                raise
            except (Exception, SystemExit) as e:
                # Keep going: one bad structure must not kill the whole batch.
                if isinstance(e, SystemExit) and getattr(e, 'code', None) == 130:
                    msg = "interrupted (resumable)"
                else:
                    msg = f"{type(e).__name__}: {e}"
                batch_failed.append((name, msg))
                print(f"\n  x Sample {idx} ({name}) FAILED: {msg}")
                print("    continuing with the next sample.")
            finally:
                # Always return, even on failure, or every later sample writes
                # into the wrong directory.
                os.chdir(base_dir)

        total_time = time.time() - start_time
        hours, remainder = divmod(total_time, 3600)
        minutes, seconds = divmod(remainder, 60)
        if batch_failed:
            section(f"BATCH COMPLETE WITH ERRORS")
            for _n, _e in batch_failed:
                print(f"  x {_n}: {_e}")
            print(f"  completed: {len(batch_ok)}   failed: {len(batch_failed)}")
            # A non-zero exit so an automated caller does not treat a partially
            # failed batch as success.
            sys.exit(1)
        section(f"BATCH COMPLETE")
        for name, pdb, lig in samples:
            if os.path.isdir(name):
                print(f"  {name:<20} -> {name}/  (outputs inside)")
            else:
                print(f"  {name:<20} -> SKIPPED (no output)")
        print(f"  Total time: {int(hours):02d}:{int(minutes):02d}:{int(seconds):02d}")
        print("─" * 50)
        return

    # ---- SINGLE SAMPLE MODE ----
    run_single_sample(
        input_pdb=args.pdb,
        ligand_path=args.ligand,
        args=args,
        ff_map=ff_map,
        ff_protein=ff_protein,
        ff_water=ff_water,
        env_pH=env_pH,
        ionic_strength=ionic_strength
    )

    total_time = time.time() - start_time
    hours, remainder = divmod(total_time, 3600)
    minutes, seconds = divmod(remainder, 60)

    # Collect output files
    output_files = []
    if args.multirun > 1:
        for rep in range(args.multirun):
            rep_dir = f"run_{rep:02d}"
            if os.path.isdir(rep_dir):
                section(f"OUTPUT FILES ({rep_dir}/)")
                rep_files = []
                for f in os.listdir(rep_dir):
                    fpath = os.path.join(rep_dir, f)
                    if os.path.isfile(fpath):
                        size = os.path.getsize(fpath)
                        rep_files.append((f, size))
                        output_files.append((f, size))
                rep_files.sort(key=lambda x: x[0])
                for fname, fsize in rep_files:
                    size_str = f"{fsize/1024/1024:.1f} MB" if fsize >= 1024*1024 else (f"{fsize/1024:.1f} KB" if fsize >= 1024 else f"{fsize} B")
                    print(f"  {fname:<40} {size_str:>10}")
        total_size = 0
        for _, s in output_files:
            total_size += s
        print("─" * 50)
    else:
        for f in os.listdir('.'):
            if os.path.isfile(f):
                size = os.path.getsize(f)
                output_files.append((f, size))
        output_files.sort(key=lambda x: x[0])

        section("OUTPUT FILES")
        total_size = 0
        for fname, fsize in output_files:
            if fsize >= 1024*1024:
                size_str = f"{fsize/1024/1024:.1f} MB"
            elif fsize >= 1024:
                size_str = f"{fsize/1024:.1f} KB"
            else:
                size_str = f"{fsize} B"
            print(f"  {fname:<40} {size_str:>10}")
            total_size += fsize
    if total_size >= 1024*1024:
        total_str = f"{total_size/1024/1024:.1f} MB"
    elif total_size >= 1024:
        total_str = f"{total_size/1024:.1f} KB"
    else:
        total_str = f"{total_size} B"
    print(f"  {'TOTAL':<40} {total_str:>10}")
    print(f"\n  Total time: {int(hours):02d}:{int(minutes):02d}:{int(seconds):02d}")
    print("─" * 50)

    # Post-analysis: trigger prometheus.sh if available and requested.
    prometheus_sh = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            'analysis', 'prometheus.sh')
    if (getattr(args, 'analyse', False)
            and os.path.exists(prometheus_sh) and os.access(prometheus_sh, os.X_OK)
            and not getattr(args, 'smoke', False)
            and not getattr(args, 'batch', False)):
        _completed = False
        try:
            import json as _json
            with open('resume_state.json') as _f:
                _st = _json.load(_f)
            if int(_st.get('last_step', 0)) >= int(_st.get('total_steps', 1)):
                _completed = True
        except Exception:
            _completed = False
        if _completed:
            section("POST-ANALYSIS")
            multirun = getattr(args, 'multirun', 1) or 1
            if multirun > 1:
                for _r in range(multirun):
                    _rdir = f'run_{_r:02d}'
                    if os.path.isdir(_rdir):
                        print(f"  analysing {_rdir}/ ...")
                        try:
                            _rc = subprocess.run(
                                [prometheus_sh, '--all', '--dir', _rdir,
                                 '--out', os.path.join(_rdir, 'analysis')],
                                check=False).returncode
                            print(f"    return code: {_rc}")
                        except Exception as e:
                            print(f"  ! post-analysis failed: {e}")
            else:
                try:
                    _rc = subprocess.run(
                        [prometheus_sh, '--all', '--dir', '.', '--out', 'analysis'],
                        check=False).returncode
                    print(f"  post-analysis return code: {_rc}")
                except Exception as e:
                    print(f"  ! post-analysis failed: {e}")
        else:
            print("\n  (run did not reach 100%; skipping post-analysis)")

if __name__ == '__main__':
    main()