#!/usr/bin/env python3
"""config.py - one place for every tunable default.

Every threshold, name list and setup constant lives here, so changing one
behaviour is a one-line edit instead of a hunt across a dozen scripts. The
analysis scripts import this module and read the values; a project can override
any of them WITHOUT editing code by dropping a ``config.toml`` next to
this file, or by pointing the ``PROMETHEUS_CONFIG`` (or legacy ``ROYAL_CONFIG``) environment variable at one.

Command-line flags still win over the config (the scripts pass their ``--flags``
on top of ``RC.get(...)``), so a single run can be tweaked without touching
either file.

Access:
    import config as RC
    RC.get('thresholds.hbond_dist_nm')     # 0.35
    RC.get('names.water')                  # {'HOH', 'WAT', ...}

The TOML file only needs the keys you want to change; the rest fall back to the
defaults below:

    [thresholds]
    hbond_dist_nm = 0.35
    [report]
    trend_sd = 1.0
    [names]
    water = ["HOH", "WAT", "SOL"]
"""
import os

# ----------------------------------------------------------------------
# Defaults. This dict IS the single source of truth; a TOML file only
# overrides the keys it mentions.
# ----------------------------------------------------------------------
DEFAULTS = {
    'thresholds': {
        # H-bond geometry: H...A distance and D-H...A angle.
        'hbond_dist_nm': 0.35,
        'hbond_angle_deg': 120.0,
        # Heavy-atom contact distance.
        'contact_cutoff_nm': 0.45,
        # SASA probe radius.
        'sasa_probe_nm': 0.14,
    },
    'report': {
        # Head/tail window as a fraction of the run, and the two thresholds in
        # units of the whole-series SD.
        'window': 0.2,
        'flat_sd': 0.3,
        'trend_sd': 1.0,
        'indicator_style': 'ticks',
    },
    'names': {
        # Residue names treated as solvent. Merged from the two lists that used
        # to live in mdcore.py and prometheus.py.
        'water': [
            'HOH', 'WAT', 'SOL', 'TIP', 'TIP3', 'TIP3P', 'T3P', 'SPC',
            'TIP4', 'TIP4P', 'T4P', 'SPCE', 'H2O',
        ],
        # Residue names treated as a free ion / counter-ion.
        'ions': [
            # monovalent cations
            'NA', 'NA+', 'SOD', 'K', 'K+', 'POT', 'LI', 'LI+', 'RB', 'RB+',
            'CS', 'CS+',
            # monovalent anions
            'CL', 'CL-', 'CLA', 'BR', 'BR-', 'I', 'I-', 'F', 'F-',
            # divalent / trivalent / others
            'CA', 'CA2+', 'CAL', 'MG', 'MG2+', 'MG2', 'ZN', 'ZN2+', 'ZN2',
            'FE', 'FE2+', 'FE3+', 'MN', 'MN2+', 'CU', 'CU2+', 'NI', 'NI2+',
            'CO', 'CO2+', 'CD', 'CD2+', 'HG', 'HG2+', 'PB', 'PB2+',
            'SN', 'SN2+', 'PD', 'PD2+', 'PT', 'PT2+', 'AG', 'AG2+',
            'SR', 'SR2+', 'BA', 'BA2+', 'BE', 'BE2+', 'RA', 'RA2+',
            'V', 'V2+', 'YB', 'YB2+', 'SM', 'SM2+', 'EU', 'EU2+',
            'AL', 'AL3+', 'CR', 'CR3+', 'IN', 'IN3+', 'TL', 'TL3+',
            'Y', 'Y3+', 'LA', 'LA3+', 'CE', 'CE3+', 'PR', 'PR3+', 'ND', 'ND3+',
            'SM3+', 'EU3+', 'GD', 'GD3+', 'TB', 'TB3+', 'DY', 'DY3+',
            'ER', 'ER3+', 'TM', 'TM3+', 'LU', 'LU3+', 'HF', 'HF4+', 'ZR', 'ZR4+',
            'CE4+', 'TH', 'TH4+', 'PU', 'PU4+',
            # NOTE: 'U' is deliberately NOT listed: uranium is vanishingly rare
            # in biological structures, whereas RNA uracil is often written 'U'.
        ],
        # Metals that are normally part of the structure (enzyme cofactors), NOT
        # the crystallisation solution, so they are kept by default. Deleting a
        # structural Zn/Mg leaves a protein that cannot refold correctly.
        #
        # Calcium is the deliberate exception: 'CA'/'CA2+' are NOT listed, so
        # calcium is stripped by default, because in deposited structures it is
        # far more often a buffer/crystallisation ion than a catalytic one. If
        # your protein has a structural Ca, add 'CA' and 'CA2+' here (or set
        # names.structural_metals in the TOML).
        'structural_metals': [
            'ZN', 'ZN2+', 'MG', 'MG2+', 'FE', 'FE2+', 'FE3+',
            'CU', 'CU2+', 'MN', 'MN2+', 'NI', 'NI2+', 'CO', 'CO2+',
            'CD', 'HG2+',
        ],
    },
}


def _merge(base, over):
    """Deep-merge `over` onto `base`, returning a new dict."""
    out = dict(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def _toml_path():
    """Where to look for an override file, or None."""
    env = os.environ.get('PROMETHEUS_CONFIG') or os.environ.get('ROYAL_CONFIG')
    if env:
        return env if os.path.exists(env) else None
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'config.toml')
    if os.path.exists(here):
        return here
    return None


def load(path=None):
    """Return the effective config: DEFAULTS with any TOML overrides applied."""
    cfg = _merge(DEFAULTS, {})
    p = path or _toml_path()
    if not p:
        return cfg
    try:
        import tomllib
        with open(p, 'rb') as f:
            cfg = _merge(cfg, tomllib.load(f))
    except Exception as e:      # a broken override must not stop the run
        import sys
        print(f'  ! could not read {p} ({type(e).__name__}: {e}); using defaults',
              file=sys.stderr)
    return cfg


CFG = load()


def get(dotted, default=None):
    """Fetch a value by dotted key, e.g. get('thresholds.hbond_dist_nm')."""
    node = CFG
    for part in dotted.split('.'):
        if not isinstance(node, dict) or part not in node:
            return default
        node = node[part]
    return node


def water():
    """Set of solvent residue names."""
    return set(get('names.water') or [])


def ions():
    """Set of free-ion residue names."""
    return set(get('names.ions') or [])


def structural_metals():
    """Set of ion names that are part of the structure and kept by default."""
    return set(get('names.structural_metals') or [])
