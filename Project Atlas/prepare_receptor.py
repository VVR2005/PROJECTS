#!/usr/bin/env python3
"""Inspect, clean, and prepare a protein receptor for QuickVina / AutoDock Vina.

Checks
------
chains, residues, atoms, element composition, missing residues, chain breaks,
non-standard residues, missing heavy atoms, waters, heterogens/cofactors,
altlocs, zero-occupancy atoms, duplicate atoms, disulfide candidates,
AlphaFold pLDDT statistics.

Repairs
-------
optional missing-residue rebuild, non-standard residue replacement, missing
heavy atoms, hydrogens at pH, water/heterogen removal.

Outputs
-------
`<name>_clean.pdb` and a validated docking-ready `<name>.pdbqt`.
PDBQT backends, tried in order until one validates:
  meeko -> openbabel -> MGLTools prepare_receptor4.py

Inputs: .pdb, .pdb.gz, .cif/.mmcif (single file or directory).

Usage
-----
  python prepare_receptor.py --input proteins --outdir prepared
  python prepare_receptor.py --input rec.pdb --inspect
  python prepare_receptor.py --input rec.pdb --pdbqt-backend mgl
  python prepare_receptor.py --interactive
"""
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import warnings
from collections import Counter, defaultdict
from pathlib import Path

warnings.filterwarnings("ignore")

VENV = "/home/vr/Applications/venv"
MEEKO = os.path.join(VENV, "bin", "mk_prepare_receptor.py")
HERE = Path(__file__).resolve().parent

MGL_CANDIDATES = [
    "/home/vr/Applications/mgltools_x86_64Linux2_1.5.7.tar_/"
    "mgltools_x86_64Linux2_1.5.7",
]
WATER_NAMES = {"HOH", "WAT", "DOD", "TIP3", "SOL"}
PDB_SUFFIXES = {".pdb", ".ent", ".cif", ".mmcif", ".pdb.gz", ".ent.gz"}


def ask(prompt, default=None):
    suffix = f" [{default}]" if default else ""
    val = input(f"{prompt}{suffix}: ").strip()
    return val or default


def find_mgltools():
    for base in MGL_CANDIDATES:
        pythonsh = Path(base) / "bin" / "pythonsh"
        script = Path(base) / "MGLToolsPckgs" / "AutoDockTools" / "Utilities24" / "prepare_receptor4.py"
        if pythonsh.exists() and script.exists():
            return str(pythonsh), str(script)
    return None, None


def _f(line, a, b):
    try:
        return float(line[a:b])
    except ValueError:
        return None


def list_inputs(spec):
    p = Path(spec)
    if p.is_dir():
        out = [f for f in sorted(p.iterdir())
               if f.is_file() and any(f.name.lower().endswith(s) for s in PDB_SUFFIXES)]
        return out
    return [p]


def decompress_to_temp(path):
    if path.name.lower().endswith(".gz"):
        fd, tmp = tempfile.mkstemp(suffix=Path(path.stem).suffix)
        with gzip.open(path, "rb") as src, os.fdopen(fd, "wb") as dst:
            shutil.copyfileobj(src, dst)
        return Path(tmp), True
    return path, False


def raw_report(pdb):
    atoms, het = [], []
    chains = set()
    residues = defaultdict(set)
    altlocs = zero_occ = duplicate = 0
    ca_bfac, sg_atoms = [], []
    with open(pdb) as fh:
        for line in fh:
            rec = line[:6].strip()
            if rec not in ("ATOM", "HETATM"):
                continue
            name = line[12:16].strip()
            altloc = line[16].strip()
            resname = line[17:20].strip()
            chain = line[21].strip() or "_"
            resseq = line[22:26].strip()
            icode = line[26].strip()
            occ, bfac = _f(line, 54, 60), _f(line, 60, 66)
            x, y, z = _f(line, 30, 38), _f(line, 38, 46), _f(line, 46, 54)
            key = (chain, resseq, icode)
            chains.add(chain)
            if rec == "HETATM":
                het.append(resname)
                if resname in WATER_NAMES:
                    continue
            if altloc not in ("", " ", "A"):
                altlocs += 1
            if occ == 0.0:
                zero_occ += 1
            if name in residues[key]:
                duplicate += 1
            residues[key].add(name)
            if name == "CA" and bfac is not None:
                ca_bfac.append(bfac)
            if resname == "CYS" and name == "SG" and x is not None:
                sg_atoms.append((chain, resseq, (x, y, z)))
            atoms.append((chain, resseq, icode, name, x, y, z))

    by_res = defaultdict(list)
    for a in atoms:
        by_res[(a[0], a[1], a[2])].append(a)
    breaks = []
    for chain in chains:
        keys = sorted({k for k in by_res if k[0] == chain},
                      key=lambda k: (int(k[1]) if k[1].lstrip("-").isdigit() else 0, k[2]))
        for k1, k2 in zip(keys, keys[1:]):
            c = next((a for a in by_res[k1] if a[3] == "C"), None)
            n = next((a for a in by_res[k2] if a[3] == "N"), None)
            if c and n and all(v is not None for v in (c[4], c[5], c[6], n[4], n[5], n[6])):
                d = sum((c[4 + i] - n[4 + i]) ** 2 for i in range(3)) ** 0.5
                if d > 2.0:
                    breaks.append((chain, k1[1], k2[1], round(d, 2)))

    ss = []
    for i in range(len(sg_atoms)):
        for j in range(i + 1, len(sg_atoms)):
            a, b = sg_atoms[i], sg_atoms[j]
            d = sum((a[2][k] - b[2][k]) ** 2 for k in range(3)) ** 0.5
            if d <= 2.5:
                ss.append((a[0], a[1], b[1], round(d, 2)))

    plddt = None
    if ca_bfac:
        n = len(ca_bfac)
        plddt = {"mean": round(sum(ca_bfac) / n, 2), "min": round(min(ca_bfac), 2),
                 "max": round(max(ca_bfac), 2),
                 "ge90": round(100 * sum(b >= 90 for b in ca_bfac) / n, 1),
                 "70_90": round(100 * sum(70 <= b < 90 for b in ca_bfac) / n, 1),
                 "50_70": round(100 * sum(50 <= b < 70 for b in ca_bfac) / n, 1),
                 "lt50": round(100 * sum(b < 50 for b in ca_bfac) / n, 1)}
    return {"chains": sorted(chains), "n_residues": len(residues), "n_atoms": len(atoms),
            "heterogens": dict(Counter(het)),
            "waters": sum(1 for r in het if r in WATER_NAMES),
            "altlocs": altlocs, "zero_occ": zero_occ, "duplicate_atoms": duplicate,
            "breaks": breaks, "disulfides": ss, "plddt": plddt,
            "elements": dict(Counter(a[3][0] for a in atoms))}


def fixer_report(f):
    f.findMissingResidues()
    missing = [(c, r, n) for (c, r), n in (f.missingResidues or {}).items()]
    f.findNonstandardResidues()
    nonstd = [(r.name, r.id) for r in f.nonstandardResidues]
    return missing, nonstd


def print_report(pdb, raw, missing, nonstd, missing_atoms):
    print(f"\n=== {Path(pdb).name} ===")
    print(f"chains: {', '.join(raw['chains'])}")
    print(f"residues: {raw['n_residues']} | atoms: {raw['n_atoms']}")
    print(f"elements: {raw['elements']}")
    print(f"waters: {raw['waters']} | heterogens: {raw['heterogens'] or 'none'}")
    print(f"altlocs: {raw['altlocs']} | zero-occupancy atoms: {raw['zero_occ']} "
          f"| duplicate atom names: {raw['duplicate_atoms']}")
    if missing:
        print(f"missing residues: {len(missing)}")
        for c, r, n in missing[:10]:
            print(f"   chain {c} after {r}: {n} residue(s)")
        if len(missing) > 10:
            print(f"   ... {len(missing) - 10} more")
    else:
        print("missing residues: none")
    if nonstd:
        print(f"non-standard residues: {len(nonstd)}")
        for name, rid in nonstd[:10]:
            print(f"   {name} {rid[1]}{rid[2] or ''} chain {rid[0]}")
    else:
        print("non-standard residues: none")
    if missing_atoms:
        print(f"missing heavy atoms: {sum(len(v) for v in missing_atoms.values())} "
              f"in {len(missing_atoms)} residue(s)")
        for res, names in list(missing_atoms.items())[:10]:
            print(f"   {res.name}{res.id[1]}{res.id[2] or ''} chain {res.id[0]}: {', '.join(names)}")
        if len(missing_atoms) > 10:
            print(f"   ... {len(missing_atoms) - 10} more")
    else:
        print("missing heavy atoms: none")
    print(f"chain breaks (>2.0 A C-N): {len(raw['breaks'])}")
    for c, r1, r2, d in raw["breaks"][:5]:
        print(f"   chain {c}: {r1} -> {r2}  {d} A")
    if raw["disulfides"]:
        print(f"disulfide candidates: {len(raw['disulfides'])}")
        for c, r1, r2, d in raw["disulfides"][:5]:
            print(f"   CYS {r1} - CYS {r2} ({d} A)")
    else:
        print("disulfide candidates: none")
    p = raw["plddt"]
    if p:
        print(f"pLDDT (CA B-factor): mean {p['mean']} | min {p['min']} | max {p['max']}")
        print(f"   >=90: {p['ge90']}% | 70-90: {p['70_90']}% | "
              f"50-70: {p['50_70']}% | <50: {p['lt50']}%")


def validate_pdbqt(path):
    """Return (ok, message) after checking a receptor PDBQT is usable."""
    p = Path(path)
    if not p.exists() or p.stat().st_size == 0:
        return False, "file missing or empty"
    n_atom = 0
    bad = 0
    with open(p, errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                n_atom += 1
                if "nan" in line.lower():
                    bad += 1
    if n_atom == 0:
        return False, "no ATOM/HETATM records"
    if bad:
        return False, f"{bad} atom line(s) contain NaN"
    return True, f"{n_atom} atoms"


def run_meeko(clean_pdb, outdir, base):
    if not os.path.exists(MEEKO):
        return False, "meeko not found"
    out = Path(outdir) / f"{base}.pdbqt"
    if out.exists():
        out.unlink()
    cmd = [os.path.join(VENV, "bin", "python"), MEEKO, "--read_pdb",
           str(clean_pdb), "-o", str(Path(outdir) / base), "-p"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if not out.exists():
        return False, (proc.stderr or proc.stdout or "no output").strip()[:300]
    return validate_pdbqt(out)


def run_obabel(clean_pdb, outdir, base, ph):
    out = Path(outdir) / f"{base}.pdbqt"
    cmd = ["obabel", str(clean_pdb), "-O", str(out), "-xr", "-p", str(ph)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if not out.exists():
        return False, (proc.stderr or "no output").strip()[:300]
    return validate_pdbqt(out)


def run_mgltools(clean_pdb, outdir, base, mgl):
    pythonsh, script = mgl
    out = Path(outdir) / f"{base}.pdbqt"
    # MGLTools cannot handle spaces in paths: stage in a temp dir
    with tempfile.TemporaryDirectory(prefix="mgl_") as td:
        td = Path(td)
        src = td / "rec.pdb"
        dst = td / "rec.pdbqt"
        shutil.copyfile(clean_pdb, src)
        cmd = [pythonsh, script, "-r", str(src), "-o", str(dst),
               "-A", "hydrogens", "-U", "nphs_lps"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if not dst.exists():
            return False, (proc.stderr or proc.stdout or "no output").strip()[:300]
        shutil.copyfile(dst, out)
    return validate_pdbqt(out)


def make_pdbqt(clean_pdb, outdir, base, ph, backend, mgl):
    order = {"auto": ["meeko", "obabel", "mgl"],
             "meeko": ["meeko"], "obabel": ["obabel"],
             "mgl": ["mgl"], "none": []}[backend]
    errors = []
    for name in order:
        if name == "meeko":
            ok, msg = run_meeko(clean_pdb, outdir, base)
        elif name == "obabel":
            ok, msg = run_obabel(clean_pdb, outdir, base, ph)
        else:
            if not mgl or not mgl[0]:
                errors.append("mgl: not installed")
                continue
            ok, msg = run_mgltools(clean_pdb, outdir, base, mgl)
        if ok:
            print(f"PDBQT ({name}): {Path(outdir) / (base + '.pdbqt')} [{msg}]")
            return True, name
        errors.append(f"{name}: {msg}")
        print(f"  {name} failed: {msg}")
    return False, "; ".join(errors)


def load_fixer(path):
    from pdbfixer import PDBFixer
    from openmm.app import PDBxFile
    if path.name.lower().endswith((".cif", ".mmcif")):
        pdbx = PDBxFile(str(path))
        return PDBFixer(topology=pdbx.topology, positions=pdbx.positions)
    return PDBFixer(filename=str(path))


def prepare_one(pdb, outdir, ph, keep_het, keep_water, add_missing_res,
                make_pdbqt_flag, name, overwrite, inspect_only, backend, mgl):
    from openmm.app import PDBFile

    outdir = Path(outdir)
    base = name or Path(pdb).stem.replace(".pdb", "")
    clean_pdb = outdir / f"{base}_clean.pdb"
    out_pdbqt = outdir / f"{base}.pdbqt"

    src, temp = decompress_to_temp(Path(pdb))
    try:
        f = load_fixer(src)
        missing, nonstd = fixer_report(f)
        f.findMissingAtoms()
        missing_atoms = dict(f.missingAtoms)
        raw = raw_report(src)
        print_report(pdb, raw, missing, nonstd, missing_atoms)
    finally:
        if temp:
            src.unlink(missing_ok=True)

    if inspect_only:
        return {"name": base, "status": "inspected"}

    if not overwrite and out_pdbqt.exists():
        print(f"[skip] {out_pdbqt} exists (use --overwrite)")
        return {"name": base, "pdbqt": str(out_pdbqt), "status": "skipped"}

    outdir.mkdir(parents=True, exist_ok=True)
    src, temp = decompress_to_temp(Path(pdb))
    try:
        f = load_fixer(src)
        if missing:
            if add_missing_res:
                f.addMissingResidues()
                print("repair: added missing residues (coordinates are modelled)")
            else:
                print("repair: missing residues NOT added (use --add-missing-residues)")
        if nonstd:
            try:
                f.replaceNonstandardResidues()
                print("repair: non-standard residues replaced")
            except Exception as exc:
                print(f"repair: non-standard replacement failed ({exc})")
        if not keep_het:
            f.removeHeterogens(keepWater=keep_water)
            print("repair: waters removed" if not keep_water
                  else "repair: waters kept, other heterogens removed")
        f.findMissingResidues()
        f.findMissingAtoms()
        n_fix = sum(len(v) for v in f.missingAtoms.values())
        f.addMissingAtoms()
        if n_fix:
            print(f"repair: added {n_fix} missing heavy atom(s)")
        f.addMissingHydrogens(ph)
        print(f"repair: hydrogens added at pH {ph}")
        with open(clean_pdb, "w") as fh:
            PDBFile.writeFile(f.topology, f.positions, fh, keepIds=True)
    finally:
        if temp:
            src.unlink(missing_ok=True)

    n_res, n_atom = f.topology.getNumResidues(), f.topology.getNumAtoms()
    n_written = sum(1 for line in open(clean_pdb) if line.startswith(("ATOM", "HETATM")))
    if n_written != n_atom:
        print(f"WARNING: cleaned PDB has {n_written} atoms, topology says {n_atom}")
    print(f"cleaned: {n_res} residues, {n_atom} atoms -> {clean_pdb}")

    result = {"name": base, "clean_pdb": str(clean_pdb), "residues": n_res,
              "atoms": n_atom, "pdbqt": None, "backend": None}
    if not make_pdbqt_flag:
        result["status"] = "pdb-only"
        return result

    ok, info = make_pdbqt(clean_pdb, outdir, base, ph, backend, mgl)
    if not ok:
        result["status"] = f"pdbqt-failed ({info})"
        return result
    result["pdbqt"] = str(out_pdbqt)
    result["backend"] = info
    result["status"] = "ok"
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", help="PDB/CIF file or directory")
    ap.add_argument("--outdir", default=str(HERE / "prepared"))
    ap.add_argument("--ph", type=float, default=7.4)
    ap.add_argument("--keep-het", action="store_true")
    ap.add_argument("--keep-water", action="store_true")
    ap.add_argument("--add-missing-residues", action="store_true")
    ap.add_argument("--no-pdbqt", action="store_true")
    ap.add_argument("--inspect", action="store_true", help="report only, write nothing")
    ap.add_argument("--pdbqt-backend", default="auto",
                    choices=["auto", "meeko", "obabel", "mgl", "none"])
    ap.add_argument("--name")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--interactive", action="store_true")
    args = ap.parse_args()

    if args.interactive or not args.input:
        print("=== receptor preparation (interactive) ===")
        args.input = args.input or ask("Protein file or directory")
        args.outdir = ask("Output directory", args.outdir)
        args.ph = float(ask("pH", str(args.ph)))
        args.keep_het = args.keep_het or ask("Keep cofactors/heterogens? (y/N)", "N").lower().startswith("y")
        args.keep_water = args.keep_water or ask("Keep waters? (y/N)", "N").lower().startswith("y")
        args.add_missing_residues = args.add_missing_residues or ask(
            "Rebuild missing residues? (y/N)", "N").lower().startswith("y")
        args.inspect = args.inspect or ask("Report only, do not write? (y/N)", "N").lower().startswith("y")
        if not args.inspect:
            args.overwrite = args.overwrite or ask(
                "Overwrite existing outputs? (y/N)", "N").lower().startswith("y")

    src = Path(args.input)
    if not src.exists():
        sys.exit(f"input not found: {src}")
    files = list_inputs(src)
    if not files:
        sys.exit(f"no PDB/CIF files in {src}")
    if args.name and len(files) > 1:
        sys.exit("--name only works with a single input file")

    mgl = find_mgltools()
    if args.pdbqt_backend == "mgl" and not mgl[0]:
        sys.exit("MGLTools prepare_receptor4.py not found")
    if mgl[0]:
        print(f"MGLTools: {mgl[1]}")
    else:
        print("MGLTools: not found (meeko/obabel only)")

    print(f"processing {len(files)} file(s)")
    results = []
    for p in files:
        try:
            results.append(prepare_one(p, args.outdir, args.ph, args.keep_het,
                                       args.keep_water, args.add_missing_residues,
                                       not args.no_pdbqt, args.name, args.overwrite,
                                       args.inspect, args.pdbqt_backend, mgl))
        except Exception as exc:
            print(f"ERROR {p.name}: {exc}")
            results.append({"name": Path(p).stem, "status": f"error ({exc})"})

    if args.inspect:
        print(f"\nInspection complete: {len(results)} file(s), nothing written.")
        return

    ok = sum(1 for r in results if r["status"] == "ok")
    print(f"\nDone: {ok}/{len(results)} prepared with PDBQT")
    for r in results:
        if r["status"] != "ok":
            print(f"  {r['name']}: {r['status']}")
    if ok != len(results):
        sys.exit(1)


if __name__ == "__main__":
    main()
