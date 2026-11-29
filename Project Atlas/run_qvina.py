#!/usr/bin/env python3
"""Clean, fast QuickVina 2 batch/individual docking runner.

Modes
-----
1) Individual (explicit box):
   python run_qvina.py --receptor R.pdbqt --ligand L.pdbqt \
       --center 24.74 15.36 4.56 --size 25 25 25

2) Individual from a project conf:
   python run_qvina.py --conf 08_Docking_Results/conf_AChE_alpha_cyperone.txt

3) Bunch of confs:
   python run_qvina.py --conf-dir 08_Docking_Results --pattern "conf_*.txt"

4) All-vs-all combinations (auto sorting into per-receptor folders):
   python run_qvina.py --receptors 03_Prepared_Receptors \
       --ligands 05_Prepared_Ligands --conf-dir 08_Docking_Results \
       --outdir qvina_out --summary qvina_summary.csv

   Box source per receptor (first that exists):
     --boxes boxes.json  ->  conf_<rec>_*.txt in --conf-dir  ->  receptor centroid + --size

Options
-------
--tool qvina02|qvina-w|vina   (default qvina02)
--exh 8|32, --modes 9, --seed, --cpu (default all cores)
--sort                        sort summary by best affinity (default on)
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

QVINA02 = "/home/vr/Applications/bin/qvina02"
QVINAW = "/home/vr/Applications/bin/qvina-w"
VINA = "/usr/bin/vina"
BIN = {"qvina02": QVINA02, "qvina-w": QVINAW, "vina": VINA}
HERE = Path(__file__).resolve().parent


def ask(prompt, default=None):
    suffix = f" [{default}]" if default else ""
    val = input(f"{prompt}{suffix}: ").strip()
    return val or default


def parse_conf(path):
    d = {}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        d[k.strip()] = v.strip()
    return d


def pdbqt_centroid(path):
    xs, ys, zs = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
            except ValueError:
                continue
    if not xs:
        raise ValueError(f"no atoms in {path}")
    return (sum(xs) / len(xs), sum(ys) / len(ys), sum(zs) / len(zs))


def pdbqt_bounds(path):
    """Return (center xyz, size xyz) that encloses all atoms."""
    xs, ys, zs = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            try:
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
            except ValueError:
                continue
    if not xs:
        raise ValueError(f"no atoms in {path}")
    center = ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2, (min(zs) + max(zs)) / 2)
    size = (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))
    return center, size


def resolve_list(spec, default_dir, suffix=".pdbqt"):
    """Turn a directory or comma list of names/paths into concrete file paths."""
    p = Path(spec)
    if p.is_dir():
        flat = sorted(p.glob(f"*{suffix}"))
        return flat if flat else sorted(p.glob(f"*/*{suffix}"))
    items = []
    for tok in spec.split(","):
        tok = tok.strip()
        if not tok:
            continue
        cand = Path(tok)
        if cand.is_file():
            items.append(cand)
        else:
            flat = Path(default_dir) / f"{tok}{suffix}"
            nested = Path(default_dir) / tok / f"{tok}{suffix}"
            items.append(flat if flat.is_file() else nested)
    return items


def box_for(receptor, boxes, conf_dir, size, blind=False, padding=5.0):
    """Return (cx, cy, cz, sx, sy, sz) for a receptor."""
    name = receptor.stem
    if blind:
        (cx, cy, cz), (ex, ey, ez) = pdbqt_bounds(receptor)
        return (cx, cy, cz, ex + 2 * padding, ey + 2 * padding, ez + 2 * padding)
    if boxes and name in boxes:
        b = boxes[name]
        return (b["center"][0], b["center"][1], b["center"][2],
                b["size"][0], b["size"][1], b["size"][2])
    if conf_dir:
        for c in sorted(Path(conf_dir).glob(f"conf_{name}_*.txt")):
            d = parse_conf(c)
            return (float(d["center_x"]), float(d["center_y"]), float(d["center_z"]),
                    float(d["size_x"]), float(d["size_y"]), float(d["size_z"]))
    cx, cy, cz = pdbqt_centroid(receptor)
    return (cx, cy, cz, size, size, size)


def run_one(tool, receptor, ligand, box, out, exh, modes, seed, cpu, log):
    binpath = BIN[tool]
    cx, cy, cz, sx, sy, sz = box
    cmd = [binpath, "--receptor", str(receptor), "--ligand", str(ligand),
           "--center_x", str(cx), "--center_y", str(cy), "--center_z", str(cz),
           "--size_x", str(sx), "--size_y", str(sy), "--size_z", str(sz),
           "--exhaustiveness", str(exh), "--num_modes", str(modes),
           "--energy_range", "3", "--seed", str(seed), "--cpu", str(cpu),
           "--out", str(out)]
    t0 = time.time()
    with open(log, "w") as fh:
        proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    total = time.time() - t0
    logtxt = Path(log).read_text()
    best = None
    for line in logtxt.splitlines():
        m = re.match(r"\s*1\s+(-?\d+\.\d+)", line)
        if m:
            best = float(m.group(1))
            break
    search = None
    m = re.search(r"searching finished in ([0-9.]+)", logtxt)
    if m:
        search = float(m.group(1))
    return proc.returncode, best, search, total


def min_ligand_protein_dist(receptor, pose):
    """Return minimum distance (A) between ligand and receptor heavy atoms, or None."""
    def atoms(path):
        xs = []
        for line in Path(path).read_text().splitlines():
            if line.startswith(("ATOM", "HETATM")):
                try:
                    xs.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                except ValueError:
                    continue
        return xs
    rec = atoms(receptor); lig = atoms(pose)
    if not rec or not lig:
        return None
    import math
    best = 1e9
    for (x1, y1, z1) in lig:
        for (x2, y2, z2) in rec:
            d = (x1-x2)**2 + (y1-y2)**2 + (z1-z2)**2
            if d < best:
                best = d
    return round(math.sqrt(best), 2)


def _worker(spec):
    """Run one docking job in a worker process; returns a summary row dict."""
    tool = spec["tool"]; receptor = spec["receptor"]; ligand = spec["ligand"]
    box = spec["box"]; out = spec["out"]; log = spec["log"]
    exh = spec["exh"]; modes = spec["modes"]; seed = spec["seed"]; cpu = spec["cpu"]
    label = spec["label"]
    rc, best, search, total = run_one(tool, receptor, ligand, box, out, exh, modes, seed, cpu, log)
    md = min_ligand_protein_dist(receptor, out)
    if md is not None and md < 1.5:
        print(f"   WARNING: pose clashes (min dist {md} A)")
    return {"label": label, "receptor": Path(receptor).stem,
            "ligand": Path(ligand).stem, "best_affinity": best,
            "search_sec": search, "total_sec": round(total, 2),
            "rc": rc, "min_dist": md, "out": str(out)}


def _print_job_result(row, tool):
    st = (f"{row['search_sec']}s" if row['search_sec'] is not None else "n/a")
    print(f"[{tool}] {row['label']} ...")
    print(f"   best={row['best_affinity']}  search={st}  total={row['total_sec']}s  rc={row['rc']}")



def write_summary(path, rows, sort=True):
    if sort:
        rows = sorted(rows, key=lambda r: (r["best_affinity"] is None,
                                           r["best_affinity"] if r["best_affinity"] is not None else 0))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return rows

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool", default="qvina02", choices=list(BIN))
    ap.add_argument("--conf")
    ap.add_argument("--conf-dir")
    ap.add_argument("--pattern", default="conf_*.txt")
    ap.add_argument("--receptors", help="dir or comma list (all-vs-all mode)")
    ap.add_argument("--ligands", help="dir or comma list (all-vs-all mode)")
    ap.add_argument("--receptor-dir", default=str(HERE / "proteins"))
    ap.add_argument("--ligand-dir", default=str(HERE / "ligands"))
    ap.add_argument("--boxes", help="JSON: {receptor: {center:[x,y,z], size:[x,y,z]}}")
    ap.add_argument("--receptor")
    ap.add_argument("--ligand")
    ap.add_argument("--center", nargs=3, type=float, metavar=("X", "Y", "Z"))
    ap.add_argument("--size", nargs=3, type=float, metavar=("X", "Y", "Z"))
    ap.add_argument("--out")
    ap.add_argument("--outdir", default=str(HERE / "qvina_out"))
    ap.add_argument("--summary", default=str(HERE / "qvina_summary.csv"))
    ap.add_argument("--exh", type=int, default=8)
    ap.add_argument("--modes", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20260722)
    ap.add_argument("--cpu", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--no-sort", action="store_true", help="keep run order in summary")
    ap.add_argument("--blind", action="store_true",
                    help="blind/overall docking: qvina-w, box = whole protein + padding")
    ap.add_argument("--padding", type=float, default=5.0,
                    help="Angstrom padding for blind box (default 5)")
    ap.add_argument("--interactive", action="store_true",
                    help="prompt for receptor dir, ligand dir, exhaustiveness, blind mode")
    ap.add_argument("--resume", action="store_true",
                    help="skip jobs whose output pose already exists and is non-empty")
    ap.add_argument("--jobs", type=int, default=1,
                    help="parallel docking jobs (default 1; >1 uses more RAM/CPU)")
    ap.add_argument("--retry", type=int, default=0,
                    help="re-run failed jobs up to N times")
    args = ap.parse_args()

    if args.interactive or (not args.receptors and not args.ligands and not args.conf
                            and not args.conf_dir and not args.receptor):
        print("=== QuickVina interactive setup ===")
        args.receptors = args.receptors or ask("Protein/receptor directory or list", "03_Prepared_Receptors")
        args.ligands = args.ligands or ask("Ligand directory or list", "05_Prepared_Ligands")
        args.exh = int(ask("Exhaustiveness", str(args.exh)))
        blind = ask("Blind / overall docking with QuickVina-W? (y/N)", "N").lower().startswith("y")
        if blind:
            args.blind = True
            args.tool = "qvina-w"
        args.conf_dir = args.conf_dir or ask("Box source: conf directory (blank = blind/centroid)", "")
        args.outdir = ask("Output directory", args.outdir)
        args.summary = ask("Summary CSV", args.summary)

    if args.blind and args.tool == "qvina02":
        args.tool = "qvina-w"

    os.makedirs(args.outdir, exist_ok=True)
    boxes = json.loads(Path(args.boxes).read_text()) if args.boxes else None
    rows = []
    progress = {"done": 0, "total": 0}

    def do(label, receptor, ligand, box, out, log):
        if getattr(args, "resume", False) and Path(out).exists() and Path(out).stat().st_size > 0:
            best = None
            if Path(log).exists():
                for line in Path(log).read_text().splitlines():
                    m = re.match(r"\\s*1\\s+(-?\\d+\\.\\d+)", line)
                    if m:
                        best = float(m.group(1)); break
            print(f"[{args.tool}] {label} ... (cached, skipped)", flush=True)
            progress["done"] += 1
            print(f"@@PROGRESS\\t{progress['done']}\\t{progress['total']}\\t{label}\\t"
                  f"{'NA' if best is None else best}", flush=True)
            md = None
            try:
                md = min_ligand_protein_dist(receptor, out)
            except Exception:
                md = None
            rows.append({"label": label, "receptor": Path(receptor).stem,
                         "ligand": Path(ligand).stem, "best_affinity": best,
                         "search_sec": None, "total_sec": 0.0,
                         "rc": 0, "min_dist": md, "out": str(out)})
            return
        print(f"[{args.tool}] {label} ...", flush=True)
        rc, best, search, total = run_one(args.tool, receptor, ligand, box, out,
                                          args.exh, args.modes, args.seed, args.cpu, log)
        st = f"{search}s" if search is not None else "n/a"
        md = min_ligand_protein_dist(receptor, out)
        if md is not None and md < 1.5:
            print(f"   WARNING: pose clashes (min dist {md} A)")
        print(f"   best={best}  search={st}  total={total:.2f}s  rc={rc}  minDist={md}")
        progress["done"] += 1
        print(f"@@PROGRESS\t{progress['done']}\t{progress['total']}\t{label}\t"
              f"{'NA' if best is None else best}", flush=True)
        rows.append({"label": label, "receptor": Path(receptor).stem,
                     "ligand": Path(ligand).stem, "best_affinity": best,
                     "search_sec": search, "total_sec": round(total, 2),
                     "rc": rc, "min_dist": md, "out": str(out)})

    if args.receptors and args.ligands:
        receptors = resolve_list(args.receptors, args.receptor_dir)
        ligands = resolve_list(args.ligands, args.ligand_dir)
        if not receptors or not ligands:
            sys.exit("no receptors or ligands found")
        progress["total"] = len(receptors) * len(ligands)
        print(f"all-vs-all: {len(receptors)} receptors x {len(ligands)} ligands "
              f"= {len(receptors) * len(ligands)} jobs")
        specs = []
        for receptor in receptors:
            rdir = Path(args.outdir) / receptor.stem
            rdir.mkdir(parents=True, exist_ok=True)
            box = box_for(receptor, boxes, args.conf_dir,
                          args.size[0] if args.size else 22.0,
                          blind=args.blind, padding=args.padding)
            for ligand in ligands:
                out = rdir / f"{ligand.stem}.pdbqt"
                log = rdir / f"{ligand.stem}.log"
                specs.append({"tool": args.tool, "receptor": str(receptor),
                              "ligand": str(ligand), "box": box, "out": str(out),
                              "log": str(log), "exh": args.exh, "modes": args.modes,
                              "seed": args.seed, "cpu": args.cpu,
                              "label": f"{receptor.stem}/{ligand.stem}"})

        jobs_n = max(1, int(args.jobs))
        if jobs_n == 1 or args.resume:
            for sp in specs:
                do(sp["label"], sp["receptor"], sp["ligand"], sp["box"],
                   sp["out"], sp["log"])
        else:
            from concurrent.futures import ThreadPoolExecutor, as_completed
            print(f"running {len(specs)} jobs with {jobs_n} workers", flush=True)
            todo = []
            for sp in specs:
                if args.resume and Path(sp["out"]).exists() and Path(sp["out"]).stat().st_size > 0:
                    best = None
                    lp = Path(sp["log"])
                    if lp.exists():
                        for line in lp.read_text().splitlines():
                            m = re.match(r"\s*1\s+(-?\d+\.\d+)", line)
                            if m:
                                best = float(m.group(1)); break
                    progress["done"] += 1
                    print(f"[{args.tool}] {sp['label']} ... (cached, skipped)")
                    print(f"@@PROGRESS\t{progress['done']}\t{progress['total']}\t{sp['label']}\t"
                          f"{'NA' if best is None else best}", flush=True)
                    md = None
                    try:
                        md = min_ligand_protein_dist(sp["receptor"], sp["out"])
                    except Exception:
                        md = None
                    rows.append({"label": sp["label"], "receptor": Path(sp["receptor"]).stem,
                                 "ligand": Path(sp["ligand"]).stem, "best_affinity": best,
                                 "search_sec": None, "total_sec": 0.0, "rc": 0,
                                 "min_dist": md, "out": sp["out"]})
                else:
                    todo.append(sp)
            with ThreadPoolExecutor(max_workers=jobs_n) as ex:
                futs = {ex.submit(_worker, sp): sp for sp in todo}
                for fut in as_completed(futs):
                    row = fut.result()
                    _print_job_result(row, args.tool)
                    progress["done"] += 1
                    print(f"@@PROGRESS\t{progress['done']}\t{progress['total']}\t{row['label']}\t"
                          f"{'NA' if row['best_affinity'] is None else row['best_affinity']}",
                          flush=True)
                    rows.append(row)

    elif args.conf_dir:
        confs = sorted(Path(args.conf_dir).glob(args.pattern))
        progress["total"] = len(confs)
        for p in confs:
            d = parse_conf(p)
            label = p.stem.replace("conf_", "")
            out = Path(args.outdir) / f"out_{label}.pdbqt"
            log = Path(args.outdir) / f"out_{label}.log"
            box = (float(d["center_x"]), float(d["center_y"]), float(d["center_z"]),
                   float(d["size_x"]), float(d["size_y"]), float(d["size_z"]))
            do(label, d["receptor"], d["ligand"], box, out, log)

    elif args.conf:
        progress["total"] = 1
        d = parse_conf(args.conf)
        label = Path(args.conf).stem.replace("conf_", "") or "single"
        out = Path(args.out) if args.out else Path(args.outdir) / f"out_{label}.pdbqt"
        log = Path(args.outdir) / f"{Path(out).stem}.log"
        box = (float(d["center_x"]), float(d["center_y"]), float(d["center_z"]),
               float(d["size_x"]), float(d["size_y"]), float(d["size_z"]))
        do(label, d["receptor"], d["ligand"], box, out, log)

    else:
        if not (args.receptor and args.ligand and (args.blind or (args.center and args.size))):
            ap.error("provide --conf, --conf-dir, --receptors/--ligands, "
                     "or --receptor/--ligand/--center/--size (or --blind)")
        label = f"{Path(args.receptor).stem}_{Path(args.ligand).stem}"
        progress["total"] = 1
        out = Path(args.out) if args.out else Path(args.outdir) / f"{label}.pdbqt"
        log = Path(args.outdir) / f"{label}.log"
        box = (box_for(Path(args.receptor), None, None, args.size[0] if args.size else 22.0,
                       blind=args.blind, padding=args.padding)
               if args.blind else (*args.center, *args.size))
        do(label, args.receptor, args.ligand, box, out, log)

    # ---- retry failed jobs --------------------------------------------------
    if args.retry and args.retry > 0 and args.receptors and args.ligands:
        receptors = resolve_list(args.receptors, args.receptor_dir)
        ligands = resolve_list(args.ligands, args.ligand_dir)
        for attempt in range(1, args.retry + 1):
            failed_labels = {r["label"] for r in rows if r.get("rc", 0) != 0}
            if not failed_labels:
                break
            print(f"\\nretry attempt {attempt}: {len(failed_labels)} failed job(s)", flush=True)
            # rebuild specs for failed jobs
            retry_specs = []
            for receptor in receptors:
                rdir = Path(args.outdir) / receptor.stem
                box = box_for(receptor, boxes, args.conf_dir,
                              args.size[0] if args.size else 22.0,
                              blind=args.blind, padding=args.padding)
                for ligand in ligands:
                    label = f"{receptor.stem}/{ligand.stem}"
                    if label in failed_labels:
                        out = rdir / f"{ligand.stem}.pdbqt"
                        log = rdir / f"{ligand.stem}.log"
                        retry_specs.append({"tool": args.tool, "receptor": str(receptor),
                                           "ligand": str(ligand), "box": box,
                                           "out": str(out), "log": str(log),
                                           "exh": args.exh, "modes": args.modes,
                                           "seed": args.seed, "cpu": args.cpu,
                                           "label": label})
            # remove old failed rows
            rows[:] = [r for r in rows if r.get("rc", 0) == 0]
            for sp in retry_specs:
                do(sp["label"], sp["receptor"], sp["ligand"], sp["box"],
                   sp["out"], sp["log"])
    print(f"\nSummary -> {args.summary}  ({len(rows)} jobs)")
    ordered = write_summary(args.summary, rows, sort=not args.no_sort)
    if not args.no_sort:
        print("Best 5:")
        for r in ordered[:5]:
            ba = r.get("best_affinity")
            val = "NA" if ba is None else f"{ba:>7}"
            print(f"  {val}  {r['receptor']}/{r['ligand']}")


if __name__ == "__main__":
    main()
