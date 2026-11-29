# Prometheus MD — analysis scripts

One script per analysis. Each writes its own CSV and SVG figure into an output
folder, so you run only what you need.

```
mdcore.py                  shared code: loading, statistics, the analyses
config.py                  every threshold and name list, in one place
make_report.py             builds the combined PDF report
indicator.py               the status indicator drawn in the report
rmsd.py                    C-alpha RMSD over time
rmsf.py                    per-residue C-alpha flexibility
rg.py                      radius of gyration (compactness)
ligand_rmsd.py             ligand movement in the protein frame
ligand_rmsd_internal.py    ligand shape change, rigid motion removed
hbond.py                   protein-ligand H-bonds and occupancy
contact.py                 protein-ligand contact occupancy
sasa.py                    solvent-accessible surface area
secondary_structure.py     helix and sheet content
pca.py                     principal components of the motion
dccm.py                    dynamic cross-correlation matrix
density.py                 box density, a setup sanity check
energy_trace.py            temperature and energy from the simulation log
```

## The easiest way: the launcher

```bash
cd analysis
./prometheus.sh --dir ~/sim/prometheus_outputs
```

`--dir` scans the folder and picks the files for you.

Results land in `./analysis/<name>/` plus a log per run in `./analysis/logs/`.

## One-shot full run (no menu)

```bash
cd analysis
./prometheus.sh --all --traj production.xtc --topo equilibrated.cif --ligand UNL
```

## Running a single script directly

The order is **trajectory first, topology second**.

```bash
cd analysis

python rmsd.py production.xtc equilibrated.cif
python hbond.py production.xtc equilibrated.cif --ligand UNL
python rmsd.py production.xtc equilibrated.cif --skip 0.2 --stride 2
python rmsd.py production.xtc equilibrated.cif --size single
```

Every script takes `trajectory`, `topology`, and `--out FOLDER`.
Ligand scripts also need `--ligand NAME`. All scripts accept `--skip FRACTION`
(discard the start of the run) and `--stride N`.

Run with `--help` on any script for its own options.

## Figures

Figures are vector SVG. Text stays as text, so they are crisp at any zoom and
editable in Illustrator or Inkscape. `make_report.py` produces the combined
multi-panel report as PDF.
