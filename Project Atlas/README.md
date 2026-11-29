# Project Atlas — QuickVina docking workspace

Self-contained QuickVina / AutoDock Vina workflow. Scripts resolve paths
relative to this folder, so they work from any working directory.

## Folder layout

```
Project Atlas/
  proteins/        input receptor PDB files (AlphaFold or experimental)
  ligands/         ligand PDBQT files
  confs/           optional conf_<receptor>_<ligand>.txt box files
  prepared/        cleaned receptors + PDBQT (output of prepare_receptor.py)
  qvina_out/       docking poses + logs, sorted per receptor
  runs/            one folder per pipeline run
  pipeline.sh      end-to-end: prepare -> dock -> summary
  prepare_receptor.py
  prepare_receptor4.py   MGLTools wrapper
  run_qvina.py
  int.py           ProLIF interaction analysis (separate tool)
```

## 0. Everything at once (pipeline)

```bash
# proteins.txt: one PDB/CIF path per line (or pass a directory with -p)
./pipeline.sh -p proteins.txt -l ligands/ -e 8 --blind
./pipeline.sh -p proteins/ -l ligands/ -c confs/ -e 32
```

Each run creates `runs/run_<timestamp>/` with `prepared/`, `docking/`,
`summary.csv`, and `pipeline.log`. Options: `-t qvina02|qvina-w|vina`,
`-b/--blind`, `-c/--conf-dir`, `-j/--cpu`, `--ph`, `--skip-prepare`,
`-o/--outdir`.

Note: when using `-c`, conf files must be named
`conf_<prepared-receptor-stem>_<ligand>.txt` (the stem is the input PDB
basename, e.g. `conf_AF-Q5ZEX8-F1-model_v6_alpha_cyperone.txt`). Without
`-c` and without `-b`, a centroid box of `--size` (default 22 Å) is used.

## 1. Prepare receptors

```bash
# all PDBs in proteins/ -> prepared/*.pdbqt
/home/vr/Applications/venv/bin/python prepare_receptor.py --input proteins

# one file
/home/vr/Applications/venv/bin/python prepare_receptor.py --input proteins/foo.pdb
```

Pipeline: PDBFixer (missing atoms, hydrogens at pH 7.4, waters/heterogens
removed) -> cleaned PDB -> validated PDBQT.

PDBQT backends are tried in order until one validates: **meeko** ->
**openbabel** -> **MGLTools prepare_receptor4.py**. Force one with
`--pdbqt-backend meeko|obabel|mgl|none`. Every PDBQT is checked for atoms and
NaNs before being accepted.

Options: `--ph`, `--keep-het`, `--keep-water`, `--add-missing-residues`,
`--no-pdbqt`, `--inspect`, `--pdbqt-backend`, `--name`, `--overwrite`,
`--interactive`.

`prepare_receptor4.py` in this folder is a local wrapper around MGLTools'
original script; it handles paths with spaces (the original cannot):

```bash
/home/vr/Applications/venv/bin/python prepare_receptor4.py \
  -r proteins/foo.pdb -o prepared/foo.pdbqt
```

## 2. Dock

Interactive:

```bash
/home/vr/Applications/venv/bin/python run_qvina.py --interactive
```

All receptors x all ligands, known pockets (boxes from `confs/`):

```bash
/home/vr/Applications/venv/bin/python run_qvina.py \
  --receptors prepared --ligands ligands --conf-dir confs --exh 32
```

Blind / overall docking (QuickVina-W, box encloses whole protein):

```bash
/home/vr/Applications/venv/bin/python run_qvina.py \
  --receptors prepared --ligands ligands --blind --padding 5 --exh 8
```

Single ligand + explicit box:

```bash
/home/vr/Applications/venv/bin/python run_qvina.py \
  --receptor prepared/rec.pdbqt --ligand ligands/lig.pdbqt \
  --center 10 10 10 --size 22 22 22
```

Outputs: `qvina_out/<receptor>/<ligand>.pdbqt` + `.log`;
`qvina_summary.csv` sorted best affinity first.

## Tools used

- QuickVina 2: `/home/vr/Applications/bin/qvina02`
- QuickVina-W: `/home/vr/Applications/bin/qvina-w`
- Vina 1.2.7: `/usr/bin/vina`
- Python env: `/home/vr/Applications/venv/bin/python` (PDBFixer, OpenMM, Meeko)

## Notes

- Docking scores are predictions, not proof of binding.
- `qvina02` for defined pockets, `qvina-w` for unknown sites.
- Blind-docking scores are not directly comparable to site-directed runs.
