#!/usr/bin/env python3
"""ProLIF interaction fingerprints: CSV/Excel/HTML reports, interactive 2D
lignetwork diagrams, and optional PyMOL sessions.

Receptor: any PDB (hydrogens added with PDBFixer at pH 7.4 only if missing).
Ligands:  SDF, MOL, MOL2, PDB, or PDBQT (single or multi-model); files, folders, globs.

PDBQT input has no reliable bond orders. Pass --template SMILES for the ligand
so bond orders can be assigned. Protonated amines (neutral N with four bonds)
are given a +1 charge before sanitisation.

Examples:
    python3 int.py --protein rec.pdb --ligand "poses/*.pdbqt" --template "CCO..."
    python3 int.py --protein rec.pdb --ligand work/ligand_pose*.mol --pymol /usr/bin/pymol
"""

import argparse
import glob
import html as htmlmod
import logging
import os
import re
import shutil
import subprocess
import sys
import warnings

warnings.filterwarnings("ignore", category=DeprecationWarning)

import MDAnalysis as mda
import numpy as np
import pandas as pd
import prolif as plf
from prolif.exceptions import FragmentedResidueError
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point2D

FragmentedResidueError.on_error = "warn"
logging.getLogger("MDAnalysis").setLevel(logging.ERROR)
logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
log = logging.getLogger("int")

KIND = {
    "HBDonor": "hbond", "HBAcceptor": "hbond",
    "Hydrophobic": "hydrophobic",
    "PiStacking": "pi", "EdgeToFace": "pi", "FaceToFace": "pi",
    "Anionic": "salt", "Cationic": "salt",
    "PiCation": "pication", "CationPi": "pication",
    "MetalDonor": "metal", "MetalAcceptor": "metal",
}
COLORS = {"hbond": "blue", "hydrophobic": "grey50", "pi": "violet",
          "salt": "red", "pication": "orange", "metal": "yellow"}
TYPE_RGB = {"hbond": (1.0, 0.82, 0.0), "hydrophobic": (0.55, 0.55, 0.55),
            "pi": (0.8, 0.2, 0.8), "salt": (0.1, 0.4, 1.0),
            "pication": (1.0, 0.5, 0.0), "metal": (0.5, 0.0, 0.5)}
TYPE_HEX = {"hbond": "#c9a000", "hydrophobic": "#777777", "pi": "#b33ab3",
            "salt": "#1a66e6", "pication": "#e67e00", "metal": "#802080"}
LIGAND_EXTS = (".sdf", ".mol", ".mol2", ".pdb", ".pdbqt")
LONG_COLUMNS = ["Pose", "Source", "Residue", "Chain", "Interaction", "Type",
                "Ligand_atoms", "Protein_atoms", "Distance_A"]


# ----------------------------------------------------------------------
# File discovery
# ----------------------------------------------------------------------

def natural_key(path):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", path)]


def expand_inputs(items):
    found = []
    for item in items:
        if os.path.isdir(item):
            found += glob.glob(os.path.join(item, "*"))
        elif any(c in item for c in "*?["):
            found += glob.glob(item)
        else:
            found.append(item)
    unique = []
    for p in found:
        ap = os.path.abspath(p)
        if os.path.isfile(ap) and ap not in unique and ap.lower().endswith(LIGAND_EXTS):
            unique.append(ap)
    return sorted(unique, key=natural_key)


# ----------------------------------------------------------------------
# Receptor
# ----------------------------------------------------------------------

def count_hydrogens(universe):
    return sum(1 for a in universe.atoms if (a.element or "").strip().upper() == "H")


def prepare_receptor(pdb, outdir, protonate):
    src = os.path.abspath(pdb)
    u = mda.Universe(src)
    has_h = count_hydrogens(u) > 0

    if has_h or not protonate:
        log.info("Receptor used as-is (%s hydrogens).", "with" if has_h else "no")
        final = src
    else:
        from pdbfixer import PDBFixer
        from openmm.app import PDBFile
        final = os.path.join(outdir, "receptor_protonated.pdb")
        if not os.path.exists(final) or os.path.getmtime(final) < os.path.getmtime(src):
            log.info("Adding hydrogens to receptor (pH 7.4)...")
            fixer = PDBFixer(filename=src)
            fixer.findMissingResidues()
            fixer.findMissingAtoms()
            fixer.addMissingAtoms()
            fixer.addMissingHydrogens(pH=7.4)
            with open(final, "w") as fh:
                PDBFile.writeFile(fixer.topology, fixer.positions, fh)
        else:
            log.info("Using cached protonated receptor: %s", final)

    # RDKit with proximity bonding is more tolerant of PDB bond inference than
    # MDAnalysis. Aromaticity/valence property checks are skipped for the receptor.
    mol = Chem.MolFromPDBFile(final, removeHs=False, proximityBonding=True, sanitize=False)
    if mol is None:
        sys.exit("Could not read receptor for ProLIF.")
    flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
    Chem.SanitizeMol(mol, sanitizeOps=flags, catchErrors=True)
    protein = plf.Molecule.from_rdkit(mol)

    u = mda.Universe(final)
    return final, u, protein


# ----------------------------------------------------------------------
# Ligands
# ----------------------------------------------------------------------

def fix_protonated_nitrogens(mol):
    """Set +1 on neutral, non-aromatic nitrogens with four bonds (protonated amines)."""
    mol.UpdatePropertyCache(strict=False)
    for atom in mol.GetAtoms():
        if (atom.GetSymbol() == "N" and atom.GetFormalCharge() == 0
                and not atom.GetIsAromatic() and atom.GetDegree() == 4):
            atom.SetFormalCharge(1)
    return mol


def sanitize_mol(mol, label):
    """Return a sanitised molecule, or None if RDKit rejects it."""
    mol = fix_protonated_nitrogens(mol)
    try:
        Chem.SanitizeMol(mol)
        return mol
    except Exception as exc:
        first = str(exc).splitlines()[0] if str(exc) else exc.__class__.__name__
        log.error("%s: cannot sanitise (%s). For PDBQT input, pass --template SMILES.",
                  label, first)
        return None


def ensure_hydrogens(mol):
    if not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        mol = Chem.AddHs(mol, addCoords=True)
    return mol


def read_with_obabel(path, outdir):
    obabel = shutil.which("obabel")
    if not obabel:
        return None
    base = os.path.splitext(os.path.basename(path))[0]
    out = os.path.join(outdir, f"_{base}.sdf")
    res = subprocess.run([obabel, path, "-O", out, "-h"], capture_output=True, text=True)
    if res.returncode != 0 or not os.path.exists(out) or os.path.getsize(out) == 0:
        log.warning("Open Babel could not convert %s", os.path.basename(path))
        return None
    # Read without sanitising: protonated amines are fixed in sanitize_mol.
    supplier = Chem.SDMolSupplier(out, removeHs=False, sanitize=False)
    return [m for m in supplier if m is not None]


def read_pdbqt_fallback(path, outdir, template):
    """Split a PDBQT into models and assign bond orders from a SMILES template."""
    with open(path) as fh:
        lines = fh.readlines()
    models, buf, inside = [], [], False
    for line in lines:
        if line.startswith("MODEL"):
            buf, inside = [], True
        elif line.startswith("ENDMDL"):
            models.append("".join(buf))
            inside = False
        elif inside:
            buf.append(line)
    if not models:
        models = ["".join(lines)]

    mols = []
    for i, text in enumerate(models, 1):
        tmp_qt = os.path.join(outdir, f"_model{i}.pdbqt")
        tmp_pdb = os.path.join(outdir, f"_model{i}.pdb")
        with open(tmp_qt, "w") as fh:
            fh.write(text)
        mda.Universe(tmp_qt).atoms.write(tmp_pdb)
        mol = Chem.MolFromPDBFile(tmp_pdb, removeHs=False, proximityBonding=True, sanitize=False)
        if mol is None:
            log.warning("Model %d in %s could not be parsed; skipped.", i, os.path.basename(path))
            continue
        if template is not None:
            try:
                heavy = Chem.RemoveHs(mol, sanitize=False)
                heavy = AllChem.AssignBondOrdersFromTemplate(template, heavy)
                mol = Chem.AddHs(heavy, addCoords=True)
            except Exception as exc:
                log.warning("Model %d: bond orders not assigned (%s). "
                            "Check the SMILES matches the ligand.", i, exc)
        mols.append(mol)
    return mols


def read_ligand_file(path, outdir, template):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".sdf":
        mols = list(Chem.SDMolSupplier(path, removeHs=False, sanitize=False))
    elif ext == ".mol":
        mols = [Chem.MolFromMolFile(path, removeHs=False, sanitize=False)]
    elif ext == ".mol2":
        mols = [Chem.MolFromMol2File(path, removeHs=False, sanitize=False)]
    elif ext == ".pdbqt":
        if template is not None:
            mols = read_pdbqt_fallback(path, outdir, template)
        else:
            mols = read_with_obabel(path, outdir)
            if mols is None:
                mols = read_pdbqt_fallback(path, outdir, None)
    elif ext == ".pdb":
        mols = read_with_obabel(path, outdir)
        if mols is None:
            mols = [Chem.MolFromPDBFile(path, removeHs=False, proximityBonding=True, sanitize=False)]
    else:
        return []
    return [m for m in mols if m is not None]


def load_ligands(files, outdir, smiles):
    template = None
    if smiles:
        template = Chem.MolFromSmiles(smiles)
        if template is None:
            sys.exit("The --template SMILES could not be parsed.")
        template = Chem.RemoveHs(template)

    poses = []
    for f in files:
        mols = read_ligand_file(f, outdir, template)
        if not mols:
            log.warning("No readable molecules in %s", os.path.basename(f))
        for mol in mols:
            mol = ensure_hydrogens(mol)
            label = f"Pose{len(poses) + 1}"
            mol = sanitize_mol(mol, label)
            if mol is None:
                continue
            poses.append((label, mol, os.path.basename(f)))
    if not poses:
        sys.exit("No usable ligand poses were loaded.")
    return poses


# ----------------------------------------------------------------------
# Clean ProLIF results
# ----------------------------------------------------------------------

def collect_rows(fp, poses, universe, prot_xyz):
    """One row per ProLIF interaction, plus per-pose contact points for the 2D drawing."""
    rows, contacts = [], {}
    for i, (label, mol, source) in enumerate(poses):
        lig_xyz = mol.GetConformer().GetPositions()
        contacts[label] = []
        for (_lr, pres), inter in fp.ifp[i].items():
            resid = f"{pres.name}{int(pres.number)}"
            chain = getattr(pres, "chain", "") or "A"
            for name, metas in inter.items():
                kind = KIND.get(name)
                if kind is None:
                    continue
                for meta in metas:
                    lig_idx = list(meta["parent_indices"]["ligand"])
                    prot_idx = list(meta["parent_indices"]["protein"])
                    if not lig_idx or not prot_idx:
                        continue
                    marked = lig_idx[:1] if kind in ("pi", "pication") else lig_idx
                    for j in marked:
                        contacts[label].append((j, resid, kind))
                    lig_names = [f"{mol.GetAtomWithIdx(j).GetSymbol()}{j + 1}" for j in lig_idx]
                    prot_names = [str(universe.atoms[j].name) for j in prot_idx]
                    dist = np.linalg.norm(lig_xyz[lig_idx].mean(axis=0)
                                          - prot_xyz[prot_idx].mean(axis=0))
                    rows.append({
                        "Pose": label,
                        "Source": source,
                        "Residue": resid,
                        "Chain": chain,
                        "Interaction": name,
                        "Type": kind,
                        "Ligand_atoms": ",".join(lig_names),
                        "Protein_atoms": ",".join(prot_names),
                        "Distance_A": round(float(dist), 2),
                    })
    return pd.DataFrame(rows, columns=LONG_COLUMNS), contacts


def residue_matrix(long_df, labels):
    if long_df.empty:
        return pd.DataFrame(index=labels)
    mat = long_df.pivot_table(index="Pose", columns="Residue", values="Type",
                              aggfunc="size", fill_value=0)
    return mat.reindex(labels, fill_value=0)


def pose_summary(long_df, labels, sources):
    s = pd.DataFrame(index=labels)
    s["Source"] = sources
    if long_df.empty:
        s["Total_contacts"] = 0
        s["Unique_residues"] = 0
        return s
    s["Total_contacts"] = long_df.groupby("Pose").size()
    s["Unique_residues"] = long_df.groupby("Pose")["Residue"].nunique()
    types = long_df.pivot_table(index="Pose", columns="Type", values="Residue",
                                aggfunc="size", fill_value=0)
    s = s.join(types)
    return s.fillna(0).astype({c: int for c in s.columns if c != "Source"})


# ----------------------------------------------------------------------
# 2D drawings and HTML report
# ----------------------------------------------------------------------

def heavy_index(mol, j):
    """Map a hydrogen to its heavy-atom neighbour so contacts on H still get a label."""
    atom = mol.GetAtomWithIdx(j)
    if atom.GetAtomicNum() == 1:
        nbrs = [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
        if nbrs:
            return nbrs[0]
    return j


def pose_svg(mol, contacts):
    """2D ligand drawing with residue labels joined to contact atoms by leader lines."""
    try:
        m = Chem.Mol(mol)
        for a in m.GetAtoms():
            a.SetIntProp("orig", a.GetIdx())
        mh = Chem.RemoveHs(m, sanitize=False)
        mh.UpdatePropertyCache(strict=False)
        AllChem.Compute2DCoords(mh)
        orig_to_new = {a.GetIntProp("orig"): a.GetIdx() for a in mh.GetAtoms()}

        notes = {}
        for j, resid, kind in contacts:
            new = orig_to_new.get(heavy_index(m, j))
            if new is None:
                continue
            entry = notes.setdefault(new, {"res": [], "kind": kind})
            if resid not in entry["res"]:
                entry["res"].append(resid)

        colours = {new: TYPE_RGB.get(e["kind"], (0.5, 0.5, 0.5)) for new, e in notes.items()}

        W, H = 620, 480
        d = rdMolDraw2D.MolDraw2DSVG(W, H)
        try:
            d.drawOptions().padding = 0.2
        except AttributeError:
            pass
        d.DrawMolecule(mh, highlightAtoms=list(colours), highlightAtomColors=colours)

        pts = {i: d.GetDrawCoords(i) for i in range(mh.GetNumAtoms())}
        cx = sum(p.x for p in pts.values()) / len(pts)
        cy = sum(p.y for p in pts.values()) / len(pts)

        for new, entry in notes.items():
            p = pts[new]
            vx, vy = p.x - cx, p.y - cy
            norm = (vx * vx + vy * vy) ** 0.5 or 1.0
            text = ", ".join(entry["res"])
            reach = 28 + 4.0 * len(text) * abs(vx / norm)
            lx = p.x + vx / norm * reach
            ly = p.y + vy / norm * reach
            d.SetColour(TYPE_RGB.get(entry["kind"], (0.5, 0.5, 0.5)))
            d.DrawLine(Point2D(p.x, p.y), Point2D(lx, ly))
            d.SetColour((0.15, 0.15, 0.15))
            d.DrawString(text, Point2D(lx, ly), True)

        d.FinishDrawing()
        return d.GetDrawingText()
    except Exception as exc:
        return f"<p class='warn'>2D drawing unavailable: {htmlmod.escape(str(exc))}</p>"


def write_html(path, labels, poses, long_df, summary, contacts, receptor_name, cutoff):
    css = """
    body{font-family:Arial,Helvetica,sans-serif;margin:28px;color:#222;background:#f6f7f9}
    h1{font-size:22px;margin:0 0 4px} .muted{color:#666;font-size:13px}
    .section{background:#fff;border:1px solid #dcdfe4;border-radius:8px;padding:14px 16px;margin-bottom:20px}
    .legend{display:flex;gap:16px;flex-wrap:wrap;font-size:13px;margin-top:8px}
    .lg i{display:inline-block;width:12px;height:12px;border-radius:50%;margin-right:6px;vertical-align:middle}
    .grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(560px,1fr));gap:18px}
    .card{background:#fff;border:1px solid #dcdfe4;border-radius:8px;padding:14px 16px}
    .ct{display:flex;justify-content:space-between;align-items:baseline;border-bottom:1px solid #eee;margin-bottom:6px;padding-bottom:6px}
    .ct h2{font-size:17px;margin:0}
    .cnt{font-size:13px;color:#444;margin:6px 0}
    table.tbl{border-collapse:collapse;width:100%;font-size:12px}
    table.tbl th,table.tbl td{border-bottom:1px solid #eee;padding:5px 7px;text-align:left}
    table.tbl th{background:#f3f4f6;font-weight:600}
    svg{max-width:100%;height:auto}
    .warn{color:#b00}
    """
    legend = "".join(
        f"<span class='lg'><i style='background:{TYPE_HEX[k]}'></i>{k}</span>"
        for k in TYPE_HEX)

    summary_html = summary.reset_index().rename(columns={"index": "Pose"}).to_html(
        index=False, classes="tbl", border=0)

    by_label = {p[0]: p for p in poses}
    cards = []
    for label in labels:
        _, mol, src = by_label[label]
        svg = pose_svg(mol, contacts.get(label, []))
        sub = long_df[long_df["Pose"] == label]
        if sub.empty:
            table = "<p class='muted'>No contacts within the cutoff.</p>"
            count = 0
        else:
            table = sub[["Residue", "Interaction", "Ligand_atoms", "Distance_A"]].to_html(
                index=False, classes="tbl", border=0)
            count = len(sub)
        cards.append(
            f"<div class='card'>"
            f"<div class='ct'><h2>{label}</h2><span class='muted'>{htmlmod.escape(src)}</span></div>"
            f"{svg}"
            f"<div class='cnt'><b>{count}</b> contacts</div>"
            f"{table}</div>")

    doc = f"""<!doctype html>
<html><head><meta charset='utf-8'><title>ProLIF report</title><style>{css}</style></head>
<body>
<h1>ProLIF interaction report</h1>
<div class='muted'>Receptor: {htmlmod.escape(receptor_name)} &middot;
Pocket cutoff: {cutoff} Å &middot; Poses: {len(labels)}</div>
<div class='section' style='margin-top:14px'>
  <b>Summary</b>
  {summary_html}
</div>
<div class='section'>
  <b>Interaction types</b>
  <div class='legend'>{legend}</div>
  <div class='muted' style='margin-top:6px'>Drawings show ligand atoms in contact, labelled with the protein residue ID.</div>
</div>
<div class='grid'>
{''.join(cards)}
</div>
</body></html>"""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)


# ----------------------------------------------------------------------
# Interactive ProLIF lignetwork diagrams
# ----------------------------------------------------------------------

def write_lignetwork(fp, plf_mols, outdir, threshold=0.3):
    """Save ProLIF's interactive 2D diagrams: one aggregate view and one per pose."""
    lig_dir = os.path.join(outdir, "lignetwork")
    os.makedirs(lig_dir, exist_ok=True)

    def save(view, path):
        if hasattr(view, "save"):
            view.save(path)
        else:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(view._repr_html_())
        log.info("Wrote %s", path)

    try:
        agg = fp.plot_lignetwork(plf_mols[0], kind="aggregate", threshold=threshold)
        save(agg, os.path.join(lig_dir, "aggregate.html"))
    except Exception as exc:
        log.warning("Aggregate lignetwork skipped: %s", exc)

    for i, mol in enumerate(plf_mols):
        try:
            view = fp.plot_lignetwork(mol, kind="frame", frame=i)
            save(view, os.path.join(lig_dir, f"pose{i + 1}.html"))
        except Exception as exc:
            log.warning("Pose %d lignetwork skipped: %s", i + 1, exc)


# ----------------------------------------------------------------------
# PyMOL session
# ----------------------------------------------------------------------

def build_pml(sdf, prot_pdb, pse, ifp, lig_xyz, prot_xyz, cutoff, preset):
    bg = "black" if preset == "dark_mode" else "white"
    txt = "white" if preset == "dark_mode" else "black"

    lines = [
        "reinitialize",
        f"load {prot_pdb}, protein",
        f"load {sdf}, ligand",
        "hide everything",
        "show cartoon, protein",
        "color grey60, protein",
        "set cartoon_transparency, 0.35, protein",
        "show sticks, ligand",
        "set stick_radius, 0.22",
        "color green, ligand and elem C",
        "color red, ligand and elem O",
        "color blue, ligand and elem N",
        "color white, ligand and elem H",
        f"select pocket, byres (protein within {cutoff} of ligand)",
        "show sticks, pocket",
        "color grey40, pocket and elem C",
        "set dash_gap, 0.35",
        "set dash_length, 0.4",
        "set dash_radius, 0.06",
        "set dash_width, 1.5",
        "set dash_round_ends, 0",
        "set label_size, 12",
        f"set label_color, {txt}",
        "set ray_trace_mode, 1",
        "set antialias, 2",
    ]

    groups, residues, n = {}, set(), 0
    res_kinds = {}
    for (_lig_res, prot_res), inter in ifp.items():
        resnum = int(prot_res.number)
        chain = getattr(prot_res, "chain", "") or "A"
        token = f"{prot_res.name}{resnum}"
        residues.add((chain, resnum, prot_res.name))
        for name, metas in inter.items():
            kind = KIND.get(name)
            if kind is None:
                continue
            res_kinds.setdefault((chain, resnum), set()).add(kind)
            for meta in metas:
                lig_idx = list(meta["parent_indices"]["ligand"])
                prot_idx = list(meta["parent_indices"]["protein"])
                if not lig_idx or not prot_idx:
                    continue
                n += 1
                obj = f"{kind}_{token}_{n}"
                if len(lig_idx) == 1 and len(prot_idx) == 1:
                    lsel = f"ligand and index {lig_idx[0] + 1}"
                    psel = f"protein and index {prot_idx[0] + 1}"
                else:
                    lp = lig_xyz[lig_idx].mean(axis=0)
                    pp = prot_xyz[prot_idx].mean(axis=0)
                    lsel, psel = f"lp_{n}", f"pp_{n}"
                    lines.append(f"pseudoatom {lsel}, pos=[{lp[0]:.3f},{lp[1]:.3f},{lp[2]:.3f}]")
                    lines.append(f"pseudoatom {psel}, pos=[{pp[0]:.3f},{pp[1]:.3f},{pp[2]:.3f}]")
                lines.append(f"distance {obj}, {lsel}, {psel}")
                lines.append(f"color {COLORS[kind]}, {obj}")
                groups.setdefault(kind, []).append(obj)

    for kind, objs in groups.items():
        lines.append(f"group {kind}, {' '.join(objs)}")
    for chain, resnum, resname in sorted(residues, key=lambda r: r[1]):
        kinds = sorted(res_kinds.get((chain, resnum), ()))
        lbl = f"{resname}{resnum}" + (f" [{','.join(kinds)}]" if kinds else "")
        col = COLORS.get(kinds[0], "white") if kinds else "white"
        lines.append(f'label (chain {chain} and resi {resnum} and name CA), "{lbl}"')
        lines.append("set label_size, 16")
        lines.append("set label_color, darkblue")

    lines += [
        "show spheres, lp_* or pp_*",
        "set sphere_scale, 0.15",
        "show dashes",
        "enable *",
        f"bg_color {bg}",
        "orient ligand",
        "zoom ligand, 10",
        f"save {pse}, format=pse",
        "quit",
    ]
    return "\n".join(lines) + "\n"


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--protein", required=True, help="Receptor PDB")
    ap.add_argument("--ligand", nargs="+", required=True, help="Files, folders, or globs")
    ap.add_argument("--template", help="SMILES for bond orders (needed for PDBQT input)")
    ap.add_argument("--cutoff", type=float, default=6.0, help="Pocket cutoff (A)")
    ap.add_argument("--jobs", type=int, default=1, help="ProLIF parallel jobs")
    ap.add_argument("--threshold", type=float, default=0.3,
                    help="Minimum pose frequency for the aggregate lignetwork (0-1)")
    ap.add_argument("--outdir", default="prolif_results", help="Output folder")
    ap.add_argument("--no-protonate", action="store_true", help="Do not add hydrogens to receptor")
    ap.add_argument("--pymol", default="pymol", help="PyMOL executable (or full path)")
    ap.add_argument("--no-pymol", action="store_true", help="Skip PyMOL sessions")
    ap.add_argument("--preset", choices=["publication", "dark_mode"], default="publication")
    args = ap.parse_args()

    outdir = os.path.abspath(args.outdir)
    os.makedirs(outdir, exist_ok=True)

    files = expand_inputs(args.ligand)
    if not files:
        sys.exit("No ligand files matched --ligand.")
    log.info("Ligand files (%d):", len(files))
    for f in files:
        log.info("  %s", f)

    prot_path, universe, protein = prepare_receptor(args.protein, outdir, not args.no_protonate)
    prot_xyz = universe.atoms.positions.copy()

    poses = load_ligands(files, outdir, args.template)
    labels = [p[0] for p in poses]
    mols = [p[1] for p in poses]
    log.info("Loaded %d pose(s).", len(mols))

    log.info("Computing ProLIF fingerprints (cutoff %.1f A)...", args.cutoff)
    plf_mols = [plf.Molecule.from_rdkit(m) for m in mols]
    fp = plf.Fingerprint(count=True, vicinity_cutoff=args.cutoff)
    fp.run_from_iterable(plf_mols, protein, n_jobs=args.jobs, progress=False)

    long_df, contacts = collect_rows(fp, poses, universe, prot_xyz)
    sources = [p[2] for p in poses]
    counts = fp.to_dataframe()
    counts.index = labels[:len(counts)]
    counts.index.name = "Pose"
    binary = (counts > 0).astype(int)

    b = binary.values.astype(float)
    inter = b @ b.T
    total = b.sum(axis=1)
    union = total[:, None] + total[None, :] - inter
    with np.errstate(divide="ignore", invalid="ignore"):
        tani = np.where(union > 0, inter / union, 0.0)
    tani_df = pd.DataFrame(tani, index=counts.index, columns=counts.index)

    summary = pose_summary(long_df, labels, sources)
    rmatrix = residue_matrix(long_df, labels)

    long_df.to_csv(os.path.join(outdir, "ifp_long.csv"), index=False)
    counts.to_csv(os.path.join(outdir, "ifp_counts.csv"))
    binary.to_csv(os.path.join(outdir, "ifp_binary.csv"))
    rmatrix.to_csv(os.path.join(outdir, "residue_matrix.csv"))
    summary.to_csv(os.path.join(outdir, "pose_summary.csv"))

    xlsx = os.path.join(outdir, "ifp_report.xlsx")
    with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
        summary.to_excel(w, sheet_name="Summary")
        long_df.to_excel(w, sheet_name="Long", index=False)
        rmatrix.to_excel(w, sheet_name="Residue_matrix")
        counts.to_excel(w, sheet_name="Counts")
        binary.to_excel(w, sheet_name="Binary")
        tani_df.to_excel(w, sheet_name="Tanimoto")
    log.info("Wrote %s", xlsx)

    write_lignetwork(fp, plf_mols, outdir, threshold=args.threshold)

    if not args.no_pymol:
        pymol_bin = shutil.which(args.pymol) or (args.pymol if os.path.isfile(args.pymol) else None)
        if not pymol_bin:
            log.warning("PyMOL not found (%s); sessions skipped.", args.pymol)
        else:
            for i, mol in enumerate(mols, 1):
                sdf = os.path.join(outdir, f"ligand_pose{i}.sdf")
                with Chem.SDWriter(sdf) as w:
                    w.write(mol)
                pse = os.path.join(outdir, f"pose{i}_ifp.pse")
                pml = os.path.join(outdir, f"pose{i}_ifp.pml")
                lig_xyz = mol.GetConformer().GetPositions()
                text = build_pml(os.path.abspath(sdf), os.path.abspath(prot_path),
                                 os.path.abspath(pse), fp.ifp[i - 1], lig_xyz, prot_xyz,
                                 args.cutoff, args.preset)
                with open(pml, "w") as fh:
                    fh.write(text)
                subprocess.run([pymol_bin, "-cq", os.path.abspath(pml)], check=False)
                log.info("%s %s", "Saved" if os.path.exists(pse) else "FAILED", pse)

    log.info("Done. Results in %s", outdir)


if __name__ == "__main__":
    main()