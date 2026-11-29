#!/usr/bin/env python3
"""Local wrapper for MGLTools `prepare_receptor4.py`.

The bundled MGLTools script is Python 2 and cannot handle spaces in paths.
This wrapper stages the input/output in a temporary directory, runs the real
script with MGLTools' own interpreter, then moves the PDBQT back.

Usage (same options as prepare_receptor4.py):
  python prepare_receptor4.py -r receptor.pdb -o receptor.pdbqt
  python prepare_receptor4.py -r receptor.pdb -o receptor.pdbqt -A hydrogens -U nphs_lps

If `--input` / `--output` are used, they map to -r / -o.
"""
import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

MGL_BASES = [
    "/home/vr/Applications/mgltools_x86_64Linux2_1.5.7.tar_/mgltools_x86_64Linux2_1.5.7",
]


def find_mgltools():
    for base in MGL_BASES:
        pythonsh = Path(base) / "bin" / "pythonsh"
        script = Path(base) / "MGLToolsPckgs" / "AutoDockTools" / "Utilities24" / "prepare_receptor4.py"
        if pythonsh.exists() and script.exists():
            return pythonsh, script
    return None, None


def main():
    ap = argparse.ArgumentParser(description="MGLTools prepare_receptor4 wrapper")
    ap.add_argument("-r", "--receptor", "--input", dest="receptor", required=True)
    ap.add_argument("-o", "--output", dest="output", required=True)
    ap.add_argument("-A", dest="autodock_type", default="hydrogens",
                    choices=["hydrogens", "bonds", "check"])
    ap.add_argument("-U", dest="cleanup", default="nphs_lps",
                    help="nphs_lps | nphs | lps | none")
    ap.add_argument("--keep-altloc", action="store_true")
    args = ap.parse_args()

    pythonsh, script = find_mgltools()
    if not pythonsh:
        sys.exit("MGLTools prepare_receptor4.py not found")

    src = Path(args.receptor)
    dst = Path(args.output)
    if not src.exists():
        sys.exit(f"input not found: {src}")

    with tempfile.TemporaryDirectory(prefix="mgl_") as td:
        td = Path(td)
        tmp_in = td / "receptor.pdb"
        tmp_out = td / "receptor.pdbqt"
        shutil.copyfile(src, tmp_in)
        cmd = [str(pythonsh), str(script), "-r", str(tmp_in), "-o", str(tmp_out),
               "-A", args.autodock_type, "-U", args.cleanup]
        if args.keep_altloc:
            cmd.append("-k")
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if not tmp_out.exists():
            sys.stderr.write(proc.stdout + proc.stderr)
            sys.exit("prepare_receptor4 produced no output")
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(tmp_out, dst)

    n_atoms = sum(1 for line in open(dst) if line.startswith(("ATOM", "HETATM")))
    print(f"wrote {dst} ({n_atoms} atoms)")


if __name__ == "__main__":
    main()
