#!/usr/bin/env bash
# =============================================================================
#  Project Atlas — QuickVina pipeline
#  Prepare receptors and ligands -> blind/site docking -> ranked results
#  -> optional ProLIF interaction analysis
# =============================================================================
#  Interactive:      ./pipeline.sh
#  Non-interactive:  ./pipeline.sh -p proteins/ -l ligands/ -e 8
#                    ./pipeline.sh -p proteins/ -l ligands/ -c confs/ --site
#  Dry run:          ./pipeline.sh -p proteins/ -l ligands/ --dry-run
#  Plain output:     NO_COLOR=1 ./pipeline.sh
#  ProLIF templates: templates/<ligand-stem>.smi (SMILES, one line)
# =============================================================================
set -euo pipefail

START=$SECONDS
VERSION="2.5"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${ATLAS_PYTHON:-/home/vr/Applications/venv/bin/python}"
[[ -x "$PY" ]] || PY="$(command -v python3 || echo python3)"
PREP="$HERE/prepare_receptor.py"
DOCK="$HERE/run_qvina.py"
INTPY="$HERE/int.py"

run_ifp() {
  local top_pose top_receptor
  top_pose=$(tail -n +2 "$SUMMARY" | head -1 | cut -d, -f9 | tr -d "\r")
  [[ -f "$top_pose" ]] || { warn "no pose found"; return 1; }
  top_receptor=$(tail -n +2 "$SUMMARY" | head -1 | cut -d, -f2 | tr -d "\r")
  local prep_pdb="$PREP_DIR/${top_receptor}.pdb"
  [[ -f "$prep_pdb" ]] || prep_pdb="$PREP_DIR/${top_receptor}_clean.pdb"
  [[ -f "$prep_pdb" ]] || { warn "no prepared receptor pdb"; return 1; }
  local ifp_dir="$OUTDIR/ifp"
  mkdir -p "$ifp_dir"
  step "▸" "Interaction analysis (ProLIF)"
  "$PY" "$INTPY" --protein "$prep_pdb" --ligand "$top_pose" --outdir "$ifp_dir" >>"$LOG" 2>&1
  if [[ $? -eq 0 ]]; then ok "IFP results: $ifp_dir"; else warn "IFP failed (see pipeline.log)"; fi
}
TEMPLATE_DIR="$HERE/templates"
W=62
TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/atlas.XXXXXX")"
trap 'rm -rf "$TMP_DIR"' EXIT

# ---- palette ---------------------------------------------------------------
if [[ -t 1 && -z "${NO_COLOR:-}" ]]; then
  R=$'\e[0m'; B=$'\e[1m'
  RED=$'\e[31m'; GRN=$'\e[32m'; YEL=$'\e[33m'
  MAG=$'\e[35m'; CYN=$'\e[36m'; GRY=$'\e[90m'; WHT=$'\e[97m'
else
  R=; B=; RED=; GRN=; YEL=; MAG=; CYN=; GRY=; WHT=
fi

# ---- ui primitives ---------------------------------------------------------
rule() { local s; printf -v s '%*s' "${1:-$W}" ''; printf '%s%s%s' "$GRY" "${s// /─}" "$R"; }

banner() {
  local t="Project Atlas  ·  QuickVina pipeline  v$VERSION"
  local inner=$((W - 2)) pad l
  printf -v l '%*s' "$inner" ''; l="${l// /─}"
  pad=$(( inner - ${#t} - 2 ))
  printf '\n  %s╭%s╮%s\n' "$CYN" "$l" "$R"
  printf '  %s│%s  %s%s%s%*s%s│%s\n' "$CYN" "$R" "$B$WHT" "$t" "$R" "$pad" "" "$CYN" "$R"
  printf '  %s╰%s╯%s\n\n' "$CYN" "$l" "$R"
}

step() { # step <number> <title>
  printf '\n  %s%s %s%s  %s%s%s\n' "$MAG" "$B" "$1" "$R" "$B$WHT" "$2" "$R"
  printf '  %s\n' "$(rule 56)"
}

ok()   { printf '  %s✔%s  %s\n' "$GRN" "$R" "$*"; }
warn() { printf '  %s!%s  %s\n' "$YEL" "$R" "$*"; }
err()  { printf '  %s✘%s  %s\n' "$RED" "$R" "$*" >&2; }
info() { printf '  %s·%s  %s%s%s\n' "$GRY" "$R" "$GRY" "$*" "$R"; }
die()  { err "$*"; exit 1; }
kv()   { printf '  %s%-10s%s %s\n' "$GRY" "$1" "$R" "$2"; }

fmt_secs() { printf '%dm %02ds' $(( $1 / 60 )) $(( $1 % 60 )); }

# bar <done> <total> <label> [best]
# Redraws one line in place. Width is measured on plain text and the label
# is trimmed so the line never wraps.
bar() {
  local cur=${1:-0} tot=${2:-1} label=${3:-} best=${4:-} style=${5:-${BAR_STYLE:-block}}
  local width=24 i fill pct s="" val="" plain cols room
  local full empty
  case "$style" in
    dots)    full="●"; empty="○" ;;
    arrows)  full="▸"; empty="▹" ;;
    braille) full="⣿"; empty="⣀" ;;
    classic) full="#"; empty="-" ;;
    *)       full="█"; empty="░" ;;
  esac
  (( tot > 0 )) || tot=1
  (( cur > tot )) && cur=$tot
  pct=$(( 100 * cur / tot ))
  fill=$(( width * cur / tot ))
  for (( i=0; i<width; i++ )); do
    if (( i < fill )); then s+="$full"; else s+="$empty"; fi
  done
  if [[ -n "$best" && "$best" != NA ]]; then val="$best kcal/mol"; fi

  if [[ ! -t 1 ]]; then
    printf '  [%s/%s] %s %s\n' "$cur" "$tot" "$label" "$val"
    return 0
  fi

  cols=$(tput cols 2>/dev/null || echo 80)
  plain="  $s $(printf '%3d%%' "$pct")  $cur/$tot  $val  $label"
  if (( ${#plain} >= cols )); then
    room=$(( cols - ${#plain} + ${#label} - 2 ))
    (( room < 4 )) && room=4
    label="${label:0:room}…"
  fi

  printf '\r\033[2K  %s%s%s %3d%%  %s%s/%s%s  %s%s%s  %s%s%s' \
    "$GRN" "$s" "$R" "$pct" "$B" "$cur" "$tot" "$R" \
    "$GRN" "$val" "$R" "$GRY" "$label" "$R"

  if (( cur >= tot )); then printf '\n'; fi
  return 0
}
bar_clear() { [[ -t 1 ]] && printf '\r\033[2K'; }

ask() { # ask <prompt> [default]
  local p="$1" d="${2:-}" v
  if [[ -n "$d" ]]; then read -rp "  ${CYN}?${R} ${p} ${GRY}[${d}]${R}: " v
  else                     read -rp "  ${CYN}?${R} ${p}: " v; fi
  printf '%s' "${v:-$d}"
}

menu() { # menu <prompt> <default-index> <option...>  -> chosen index on stdout
  local prompt="$1" def="$2"; shift 2
  local n=$# i=1 o sel
  if [[ -t 0 && -t 1 ]] && command -v fzf >/dev/null 2>&1; then
    sel=$(printf '%s\n' "$@" | fzf --prompt="$prompt › " --height=$((n+4)) --border \
          --pointer="❯" --marker="✔" \
          --color="fg:#c0c0c0,bg:#1a1a2e,hl:#00d4ff,fg+:#ffffff,bg+:#2a2a4e,hl+:#00ff88,info:#888888,prompt:#00d4ff,pointer:#00ff88,marker:#00ff88,border:#444466" \
          2>/dev/null)
    if [[ -z "$sel" ]]; then sel="${!def}"; fi
    i=1
    for o in "$@"; do
      [[ "$o" == "$sel" ]] && { printf '%s' "$i"; return 0; }
      i=$((i+1))
    done
    printf '%s' "$def"
    return 0
  fi
  printf '\n  %s?%s %s%s%s\n' "$CYN" "$R" "$B" "$prompt" "$R" >&2
  for o in "$@"; do
    if (( i == def )); then
      printf '    %s❯ %d%s  %s%s%s  %s(default)%s\n' "$GRN" "$i" "$R" "$B" "$o" "$R" "$GRY" "$R" >&2
    else
      printf '      %s%d%s  %s\n' "$GRY" "$i" "$R" "$o" >&2
    fi
    i=$((i+1))
  done
  read -rp "    ${CYN}›${R} choice ${GRY}[${def}]${R}: " sel
  sel="${sel:-$def}"
  [[ "$sel" =~ ^[0-9]+$ ]] && (( sel >= 1 && sel <= n )) || sel="$def"
  printf '%s' "$sel"
}

pick_multi() { # pick_multi <title> <array...>  -> 0-based indices on stdout
  local title="$1"; shift
  local arr=("$@") n=${#arr[@]} i
  if [[ -t 0 && -t 1 ]] && command -v fzf >/dev/null 2>&1; then
    local chosen
    chosen=$(printf '%s\n' "${arr[@]##*/}" | fzf --multi --prompt="$title › " \
             --height=$((n+6)) --border --header="Tab=toggle  Enter=confirm  (default: all)" \
             --pointer="❯" --marker="✔" \
             --color="fg:#c0c0c0,bg:#1a1a2e,hl:#00d4ff,fg+:#ffffff,bg+:#2a2a4e,hl+:#00ff88,info:#888888,prompt:#00d4ff,pointer:#00ff88,marker:#00ff88,border:#444466" 2>/dev/null)
    if [[ -z "$chosen" ]]; then
      for i in "${!arr[@]}"; do printf '%s\n' "$i"; done
      return 0
    fi
    local line
    while IFS= read -r line; do
      for i in "${!arr[@]}"; do
        if [[ "$(basename "${arr[$i]}")" == "$line" ]]; then
          printf '%s\n' "$i"
        fi
      done
    done <<< "$chosen"
    return 0
  fi
  printf '\n  %s?%s %s%s%s %s(%d found)%s\n' "$CYN" "$R" "$B" "$title" "$R" "$GRY" "$n" "$R" >&2
  for i in "${!arr[@]}"; do
    printf '      %s%2d%s  %s\n' "$GRY" "$((i+1))" "$R" "$(basename "${arr[$i]}")" >&2
  done
  local sel; read -rp "    ${CYN}›${R} select ${GRY}[all]${R} (e.g. 1,3-5): " sel
  sel="${sel:-all}"
  local out=()
  if [[ "${sel,,}" == "all" ]]; then
    for i in "${!arr[@]}"; do out+=("$i"); done
  else
    local part a b j
    local -a parts
    IFS=',' read -ra parts <<< "$sel"
    for part in "${parts[@]}"; do
      part="${part//[[:space:]]/}"
      if [[ "$part" =~ ^([0-9]+)-([0-9]+)$ ]]; then
        a=${BASH_REMATCH[1]}; b=${BASH_REMATCH[2]}
        for ((j=a; j<=b; j++)); do (( j>=1 && j<=n )) && out+=("$((j-1))") || true; done
      elif [[ "$part" =~ ^[0-9]+$ ]]; then
        (( part>=1 && part<=n )) && out+=("$((part-1))") || true
      fi
    done
  fi
  [[ ${#out[@]} -gt 0 ]] || die "no valid selection"
  printf '%s\n' "${out[@]}"
}

open_path() { # open a folder if a desktop session exists, else print the path
  local p="$1"
  if [[ ! -e "$p" ]]; then warn "not found: $p"; return 1; fi
  if [[ -n "${DISPLAY:-}${WAYLAND_DISPLAY:-}" ]] && command -v xdg-open >/dev/null 2>&1; then
    nohup xdg-open "$p" >/dev/null 2>&1 &
    ok "opened in your file manager"
  else
    warn "no desktop session detected"
    kv "Path" "$p"
  fi
}

view_file() { # pager when interactive, plain cat otherwise
  if [[ -t 1 ]] && command -v less >/dev/null 2>&1; then
    env -u LESS less -RS -- "$1"
  else
    cat -- "$1"
  fi
}

# ---- file helpers ----------------------------------------------------------
stem_of() { # path -> name without directory, .gz or extension
  local b; b="$(basename "$1")"; b="${b%.gz}"; b="${b%.*}"; printf '%s' "$b"
}

collect_files() { # <dir | list.txt | file> -> receptor paths
  local src="$1"
  if [[ -d "$src" ]]; then
    find "$src" -maxdepth 1 -type f \
      \( -iname "*.pdb" -o -iname "*.ent" -o -iname "*.cif" -o -iname "*.pdb.gz" \) | sort
  elif [[ -f "$src" && "$src" == *.txt ]]; then
    local line
    while IFS= read -r line; do
      line="${line%%#*}"
      line="$(printf '%s' "$line" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')"
      [[ -z "$line" ]] && continue
      [[ -e "$line" ]] || { err "not found: $line"; return 1; }
      printf '%s\n' "$line"
    done < "$src"
  elif [[ -f "$src" ]]; then
    printf '%s\n' "$src"
  else
    err "not found: $src"; return 1
  fi
}

collect_ligands() { # <dir> -> ligand files in any supported format
  find "$1" -maxdepth 1 -type f \
    \( -iname "*.pdbqt" -o -iname "*.sdf" -o -iname "*.mol2" -o -iname "*.mol" -o -iname "*.pdb" \) | sort
}

needv() { [[ $# -ge 2 && -n "$2" ]] || { err "option $1 requires a value"; exit 1; }; }

# ---- results helpers -------------------------------------------------------
summary_clean() { tr -d '\r' < "$SUMMARY"; }

show_table() { # show_table [limit]
  local limit="${1:-10}"
  summary_clean | awk -F, -v lim="$limit" -v B="$B" -v R="$R" -v G="$GRN" '
    NR == 1 { printf "  %s%-40s %10s %10s %10s %4s%s\n", B, "Job", "kcal/mol", "search", "total", "rc", R; next }
    NR - 1 > lim { next }
    {
      c = (NR == 2) ? G : ""
      printf "  %s%-40s %10s %9ss %9ss %4s%s\n", c, substr($1, 1, 40), $4, $5, $6, $7, R
    }'
}

best_affinity() { summary_clean | awk -F, 'NR == 2 { print $4 }'; }

# ---- usage -----------------------------------------------------------------
usage() {
  cat <<EOF
${B}Project Atlas · QuickVina pipeline${R}

  ${B}Interactive:${R}   ./pipeline.sh

  ${B}Non-interactive:${R}
    ./pipeline.sh -p <proteins.txt|dir|file> -l <ligands/> [options]

  ${B}Options:${R}
    -p, --proteins PATH   protein list file, directory, or single PDB
    -l, --ligands DIR     ligand directory (pdbqt, sdf, mol2, mol, pdb)
    -e, --exh N           exhaustiveness (default 8)
    --modes N             poses per job (default 9)
    -t, --tool NAME       qvina02 | qvina-w | vina
    -b, --blind           blind docking (default, QuickVina-W)
        --site            site docking (needs -c, or --center and --size)
    -c, --conf-dir DIR    box definitions conf_<receptor>_<ligand>.txt
        --center X Y Z    explicit box centre (site mode)
        --size X Y Z      explicit box size   (site mode)
        --ifp N           after docking, run ProLIF on the top N poses
    -o, --outdir DIR      run directory (default runs/run_<timestamp>)
        --prepared DIR    prepared PDBQT directory (with --skip-prepare)
        --skip-prepare    reuse prepared receptors instead of preparing again
        --ph FLOAT        pH for receptor and ligand prep (default 7.4)
        --prep-jobs N     parallel ligand prep workers (default 1)
        --fast            triage preset: exh 4, modes 5 (not for final numbers)
        -j, --cpu N           CPUs per job (default all)
        --jobs N          parallel docking jobs (default 1; uses more RAM)
        --dry-run         show the plan and exit without running anything
        --resume-dir DIR  resume an existing run directory (skip done jobs)
    --refine-top N    re-dock the top N poses at exhaustiveness 32 (two-stage)
    --dedup           drop duplicate ligands by InChI before docking
        --interactive     force the wizard
    -h, --help

  ${B}Environment:${R}
    ATLAS_PYTHON          python interpreter (default: the venv path above)
    NO_COLOR              set to any value to disable colours

  ${B}ProLIF templates:${R}
    templates/<ligand-stem>.smi   SMILES used to fix bond orders for PDBQT input
EOF
}

# ---- args ------------------------------------------------------------------
PROTEINS=""; LIGANDS=""; EXH=8; TOOL=""; BLIND=1; CONF_DIR=""
OUTDIR=""; PREP_IN=""; SKIP_PREPARE=0; PH=7.4; CPU=""; CPU_SET=0; ACTION="full"
CPU_SET=0
INTERACTIVE=0; DRY_RUN=0; CENTER=""; SIZE=""; IFP_N=0; RESUME=0; PREP_JOBS=2; MODES=10; FAST=0; DOCK_JOBS=2; REFINE_TOP=0; DEDUP=0
PROT_FILES=(); LIG_FILES=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -p|--proteins)  needv "$1" "${2-}"; PROTEINS="$2"; shift 2 ;;
    -l|--ligands)   needv "$1" "${2-}"; LIGANDS="$2"; shift 2 ;;
    -e|--exh)       needv "$1" "${2-}"; EXH="$2"; shift 2 ;;
    --modes)        needv "$1" "${2-}"; MODES="$2"; shift 2 ;;
    --prep-jobs)    needv "$1" "${2-}"; PREP_JOBS="$2"; shift 2 ;;
    --fast)         FAST=1; shift ;;
    -t|--tool)      needv "$1" "${2-}"; TOOL="$2"; shift 2 ;;
    -b|--blind)     BLIND=1; shift ;;
    --site)         BLIND=0; shift ;;
    -c|--conf-dir)  needv "$1" "${2-}"; CONF_DIR="$2"; BLIND=0; shift 2 ;;
    --center)       [[ $# -ge 4 ]] || die "--center needs X Y Z"; CENTER="$2 $3 $4"; BLIND=0; shift 4 ;;
    --size)         [[ $# -ge 4 ]] || die "--size needs X Y Z"; SIZE="$2 $3 $4"; BLIND=0; shift 4 ;;
    --ifp)          needv "$1" "${2-}"; IFP_N="$2"; shift 2 ;;
    -o|--outdir)    needv "$1" "${2-}"; OUTDIR="$2"; shift 2 ;;
    --prepared)     needv "$1" "${2-}"; PREP_IN="$2"; shift 2 ;;
    --skip-prepare) SKIP_PREPARE=1; shift ;;
    --ph)           needv "$1" "${2-}"; PH="$2"; shift 2 ;;
    -j|--cpu)       needv "$1" "${2-}"; CPU="$2"; CPU_SET=1; shift 2 ;;
    --jobs)         needv "$1" "${2-}"; DOCK_JOBS="$2"; shift 2 ;;
    --dry-run)      DRY_RUN=1; shift ;;
    --resume)       RESUME=1; shift ;;
    --resume-dir)   needv "$1" "${2-}"; OUTDIR="$2"; SKIP_PREPARE=1; RESUME=1; shift 2 ;;
    --refine-top)   needv "$1" "${2-}"; REFINE_TOP="$2"; shift 2 ;;
    --dedup)        DEDUP=1; shift ;;
    --interactive)  INTERACTIVE=1; shift ;;
    -h|--help)      usage; exit 0 ;;
    *) err "unknown option: $1"; usage; exit 1 ;;
  esac
done

if [[ $SKIP_PREPARE -eq 1 ]]; then ACTION=dock; fi

# ---- apply --fast preset ---------------------------------------------------
if (( FAST == 1 )); then
  EXH=4; MODES=5
fi

# ---- auto-balance CPU across parallel jobs ---------------------------------
if (( CPU_SET == 0 && DOCK_JOBS > 1 )); then
  nproc=$(nproc 2>/dev/null || echo 4)
  CPU=$(( nproc / DOCK_JOBS ))
  (( CPU < 1 )) && CPU=1
fi
[[ -z "$CPU" ]] && CPU="$(nproc 2>/dev/null || echo 4)"

# ---- configuration ---------------------------------------------------------
banner

if [[ $INTERACTIVE -eq 1 || -z "$PROTEINS" || -z "$LIGANDS" ]]; then
  INTERACTIVE=1

  step "01" "Receptors"
  [[ -z "$PROTEINS" ]] && PROTEINS="$(ask "Protein file, list, or directory" "proteins")"
  mapfile -t PROT_ALL < <(collect_files "$PROTEINS")
  [[ ${#PROT_ALL[@]} -gt 0 ]] || die "no receptor files found"
  mapfile -t PROT_SEL < <(pick_multi "Select receptors" "${PROT_ALL[@]}")
  for i in "${PROT_SEL[@]}"; do PROT_FILES+=("${PROT_ALL[$i]}"); done

  step "02" "Ligands"
  [[ -z "$LIGANDS" ]] && LIGANDS="$(ask "Ligand directory" "ligands")"
  [[ -d "$LIGANDS" ]] || die "ligand dir not found: $LIGANDS"
  mapfile -t LIG_ALL < <(collect_ligands "$LIGANDS")
  [[ ${#LIG_ALL[@]} -gt 0 ]] || die "no ligand files (pdbqt/sdf/mol2/mol/pdb) in $LIGANDS"
  mapfile -t LIG_SEL < <(pick_multi "Select ligands" "${LIG_ALL[@]}")
  for i in "${LIG_SEL[@]}"; do LIG_FILES+=("${LIG_ALL[$i]}"); done

  step "03" "Docking mode"
  mode=$(menu "How should QuickVina search?" 1 \
    "Blind / overall — QuickVina-W, whole protein (recommended)" \
    "Site-directed — boxes from conf directory" \
    "Custom box — explicit centre and size")
  case "$mode" in
    1) BLIND=1 ;;
    2) BLIND=0; CONF_DIR="$(ask "Conf directory" "confs")" ;;
    3) BLIND=0
       CENTER="$(ask "Box centre X Y Z" "0 0 0")"
       SIZE="$(ask "Box size X Y Z" "22 22 22")" ;;
  esac

  step "04" "Search settings"
  e=$(menu "Exhaustiveness" 1 "8 (fast)" "16" "32 (thorough)" "64 (very thorough)" "custom")
  case "$e" in
    1) EXH=8 ;; 2) EXH=16 ;; 3) EXH=32 ;; 4) EXH=64 ;;
    5) EXH="$(ask "Exhaustiveness" "8")" ;;
  esac
  if [[ $BLIND -eq 1 ]]; then
    t=$(menu "Engine" 1 "QuickVina-W (blind, recommended)" "QuickVina 2" "AutoDock Vina 1.2.7")
    case "$t" in 1) TOOL=qvina-w ;; 2) TOOL=qvina02 ;; 3) TOOL=vina ;; esac
  else
    t=$(menu "Engine" 1 "QuickVina 2 (site, recommended)" "QuickVina-W" "AutoDock Vina 1.2.7")
    case "$t" in 1) TOOL=qvina02 ;; 2) TOOL=qvina-w ;; 3) TOOL=vina ;; esac
  fi
  CPU="$(ask "CPU threads" "$(nproc)")"
  PH="$(ask "Receptor and ligand prep pH" "7.4")"

  step "05" "Output"
  rn=$(menu "Run mode" 1 "New run (fresh directory)" "Resume an existing run (skip done jobs)")
  if [[ "$rn" == "2" ]]; then
    OUTDIR="$(ask "Existing run directory" "$HERE/runs")"
    [[ -d "$OUTDIR" ]] || die "run dir not found: $OUTDIR"
    SKIP_PREPARE=1
    RESUME=1
    # count already-completed poses
    _done=$(find "$OUTDIR/docking" -name "*.pdbqt" 2>/dev/null | wc -l)
    info "resume mode: $([[ -f "$OUTDIR/summary.csv" ]] && echo "$(($(wc -l < "$OUTDIR/summary.csv")-1)) jobs in summary," || echo "no summary yet,") $_done pose(s) already on disk -> will skip those"
    info "resume mode: reusing prepared/ and skipping completed poses"
  else
    OUTDIR="$(ask "Run directory" "$HERE/runs/run_$(date +%Y%m%d_%H%M%S)")"
  fi
  a=$(menu "Action" 1 "Full: prepare + dock" "Prepare receptors and ligands only" "Dock only (reuse prepared/)")
  case "$a" in
    1) ACTION=full ;;
    2) ACTION=prepare ;;
    3) ACTION=dock; SKIP_PREPARE=1
       PREP_IN="$(ask "Prepared receptor directory (PDBQT)" "$HERE/prepared")" ;;
  esac
else
  mapfile -t PROT_FILES < <(collect_files "$PROTEINS")
  [[ ${#PROT_FILES[@]} -gt 0 ]] || die "no receptor files found in: $PROTEINS"
  [[ -d "$LIGANDS" ]] || die "ligand dir not found: $LIGANDS"
  mapfile -t LIG_FILES < <(collect_ligands "$LIGANDS")
  [[ ${#LIG_FILES[@]} -gt 0 ]] || die "no ligand files (pdbqt/sdf/mol2/mol/pdb) in $LIGANDS"
fi

# ---- defaults & validation -------------------------------------------------
if [[ -z "$TOOL" ]]; then
  if [[ $BLIND -eq 1 ]]; then TOOL=qvina-w; else TOOL=qvina02; fi
fi
[[ -n "$OUTDIR" ]] || OUTDIR="$HERE/runs/run_$(date +%Y%m%d_%H%M%S)"
[[ -n "$CPU" ]] || CPU="$(nproc)"
PREP_DIR="$OUTDIR/prepared"
[[ -n "$PREP_IN" ]] && PREP_DIR="$PREP_IN"
DOCK_DIR="$OUTDIR/docking"
LIG_CONV="$OUTDIR/ligands_pdbqt"
SUMMARY="$OUTDIR/summary.csv"; LOG="$OUTDIR/pipeline.log"

validate() {
  [[ -x "$PY" ]] || die "python not found (set ATLAS_PYTHON)"
  [[ -f "$DOCK" ]] || die "missing $DOCK"
  if [[ $ACTION != "dock" ]]; then [[ -f "$PREP" ]] || die "missing $PREP"; fi
  if (( IFP_N > 0 )); then [[ -f "$INTPY" ]] || die "missing $INTPY (needed for --ifp)"; fi
  [[ "$EXH" =~ ^[0-9]+$ ]] && (( EXH >= 1 )) || die "exhaustiveness must be a positive integer"
  [[ "$CPU" =~ ^[0-9]+$ ]] && (( CPU >= 1 )) || die "CPU count must be a positive integer"
  [[ "$PH" =~ ^[0-9]+(\.[0-9]+)?$ ]] || die "pH must be a number"
  case "$TOOL" in qvina02|qvina-w|vina) ;; *) die "unknown engine: $TOOL" ;; esac
  if [[ $BLIND -eq 0 ]]; then
    [[ -n "$CONF_DIR" || ( -n "$CENTER" && -n "$SIZE" ) ]] \
      || die "site mode needs -c DIR, or both --center and --size"
    [[ -z "$CONF_DIR" || -z "$CENTER" ]] \
      || die "use either --conf-dir or --center/--size, not both"
    [[ -z "$CENTER" ]] || [[ "$CENTER $SIZE" =~ ^(-?[0-9.]+\ ){5}-?[0-9.]+$ ]] \
      || die "--center and --size each need three numbers"
  fi
  if [[ -n "$CONF_DIR" && ! -d "$CONF_DIR" ]]; then die "conf dir not found: $CONF_DIR"; fi
}
validate

# ---- plan ------------------------------------------------------------------
if [[ $INTERACTIVE -eq 1 ]]; then step "06" "Review"; else step "··" "Plan"; fi
kv "Receptors" "${#PROT_FILES[@]}"
for f in "${PROT_FILES[@]}"; do printf '             %s·%s %s\n' "$GRY" "$R" "$(basename "$f")"; done
kv "Ligands" "${#LIG_FILES[@]}"
for f in "${LIG_FILES[@]}"; do printf '             %s·%s %s\n' "$GRY" "$R" "$(basename "$f")"; done
kv "Mode" "$([[ $BLIND -eq 1 ]] && echo 'blind / overall' || echo 'site-directed')"
kv "Engine" "$TOOL   ${GRY}exh${R} $EXH   ${GRY}cpu${R} $CPU   ${GRY}pH${R} $PH"
kv "Parallel" "$([[ $DOCK_JOBS -gt 1 ]] && echo "hybrid: $DOCK_JOBS processes x $CPU threads" || echo "single process, $CPU threads")"
kv "Action" "$ACTION"
kv "Output" "$OUTDIR"

if [[ $DRY_RUN -eq 1 ]]; then
  printf '\n  %s●%s dry run, nothing executed.\n\n' "$YEL" "$R"; exit 0
fi

if [[ $INTERACTIVE -eq 1 ]]; then
  read -rp "  ${CYN}?${R} Start the run? ${GRY}[Y/n/b=back]${R}: " go
  case "${go:-Y}" in
    [Nn]) info "cancelled."; exit 0 ;;
    [Bb]) info "restarting wizard..."; exec "$0" ;;
  esac
fi

mkdir -p "$PREP_DIR" "$DOCK_DIR"
: > "$LOG"
log() { printf '%s\n' "$*" >> "$LOG"; }
log "Project Atlas · QuickVina $VERSION"
log "receptors=${#PROT_FILES[@]} ligands=${#LIG_FILES[@]} engine=$TOOL exh=$EXH cpu=$CPU ph=$PH action=$ACTION"
log "outdir=$OUTDIR"

# ---- prepare receptors -----------------------------------------------------
PREP_FAILS=()
if [[ $ACTION != "dock" && $SKIP_PREPARE -eq 0 ]]; then
  step "▸" "Preparing receptors"
  for p in "${PROT_FILES[@]}"; do
    s="$(stem_of "$p")"
    # auto-skip if outputs exist and are newer than the input
    if [[ $SKIP_PREPARE -eq 0 && -f "$PREP_DIR/$s.pdbqt" && -f "$PREP_DIR/${s}_clean.pdb" && "$PREP_DIR/$s.pdbqt" -nt "$p" ]]; then
      ok "$(basename "$p")  ${GRY}→ $s.pdbqt (cached)${R}"
      continue
    fi
    if "$PY" "$PREP" --input "$p" --outdir "$PREP_DIR" --ph "$PH" --overwrite >>"$LOG" 2>&1 \
       && [[ -f "$PREP_DIR/$s.pdbqt" ]]; then
      ok "$(basename "$p")  ${GRY}→ $s.pdbqt${R}"
    else
      warn "preparation failed: $(basename "$p")  ${GRY}(see pipeline.log)${R}"
      PREP_FAILS+=("$s")
    fi
  done
  n_ok=$(( ${#PROT_FILES[@]} - ${#PREP_FAILS[@]} ))
  info "prepared $n_ok of ${#PROT_FILES[@]} receptor(s)"
  (( n_ok > 0 )) || die "no receptors prepared"
fi

# ---- prepare ligands -------------------------------------------------------
convert_ligands() { # converts non-PDBQT ligands into $LIG_CONV, updates LIG_FILES (parallel, cached)
  local f ext stem
  local -a ready=() jobs=() pids=()
  mkdir -p "$LIG_CONV"

  # First, handle PDBQT inputs and cached conversions
  for f in "${LIG_FILES[@]}"; do
    ext="$(printf '%s' "${f##*.}" | tr '[:upper:]' '[:lower:]')"
    if [[ "$ext" == pdbqt ]]; then
      ready+=("$f"); continue
    fi
    stem="$(stem_of "$f")"
    if [[ -s "$LIG_CONV/$stem.pdbqt" && "$LIG_CONV/$stem.pdbqt" -nt "$f" ]]; then
      ready+=("$LIG_CONV/$stem.pdbqt")
      continue
    fi
    # launch conversion in background
    (
      if obabel "$f" -O "$LIG_CONV/$stem.pdbqt" --gen3d -p "$PH" >>"$LOG" 2>&1 \
         && [[ -s "$LIG_CONV/$stem.pdbqt" ]]; then
        printf 'OK\t%s\t%s\n' "$(basename "$f")" "$stem"
      else
        printf 'FAIL\t%s\t%s\n' "$(basename "$f")" "$stem"
      fi
    ) &
    jobs+=("$f|$stem")
    pids+=("$!")
    # cap concurrency
    while (( ${#pids[@]} >= PREP_JOBS )); do
      wait "${pids[0]}" 2>/dev/null || true
      pids=("${pids[@]:1}")
    done
  done

  # collect results from the parallel jobs
  wait 2>/dev/null || true
  # re-evaluate: check which conversions succeeded
  for f in "${LIG_FILES[@]}"; do
    ext="$(printf '%s' "${f##*.}" | tr '[:upper:]' '[:lower:]')"
    [[ "$ext" == pdbqt ]] && continue
    stem="$(stem_of "$f")"
    if [[ -s "$LIG_CONV/$stem.pdbqt" ]]; then
      # only count if not already added (cached path added above)
      :
    fi
  done

  # Build ready list deterministically from LIG_FILES order
  ready=()
  for f in "${LIG_FILES[@]}"; do
    ext="$(printf '%s' "${f##*.}" | tr '[:upper:]' '[:lower:]')"
    if [[ "$ext" == pdbqt ]]; then
      ready+=("$f"); continue
    fi
    stem="$(stem_of "$f")"
    if [[ -s "$LIG_CONV/$stem.pdbqt" ]]; then
      ready+=("$LIG_CONV/$stem.pdbqt")
    else
      warn "conversion failed: $(basename "$f")  ${GRY}(see pipeline.log)${R}"
    fi
  done
  (( ${#ready[@]} > 0 )) || die "no ligands could be prepared"
  LIG_FILES=("${ready[@]}")
}

if [[ $ACTION != "dock" ]]; then
  if (( DEDUP == 1 )); then
    step "▸" "Deduplicating ligands (InChI)"
    command -v obabel >/dev/null 2>&1 || die "obabel required for --dedup"
    declare -A _seen=()
    _uniq=()
    for f in "${LIG_FILES[@]}"; do
      inh=$(obabel "$f" -oinchi 2>/dev/null | head -1)
      [[ -z "$inh" ]] && inh="$f"
      if [[ -z "${_seen[$inh]:-}" ]]; then
        _seen[$inh]=1; _uniq+=("$f")
      else
        warn "duplicate skipped: $(basename "$f")"
      fi
    done
    LIG_FILES=("${_uniq[@]}")
    info "${#LIG_FILES[@]} unique ligand(s)"
  fi
  step "▸" "Preparing ligands"
  convert_ligands
fi

if [[ $ACTION == "prepare" ]]; then
  ok "prepare-only run complete: $PREP_DIR and $LIG_CONV"; exit 0
fi

# ---- link selected inputs --------------------------------------------------
SEL_REC="$OUTDIR/receptors_selected"; rm -rf "$SEL_REC"; mkdir -p "$SEL_REC"
n_rec=0
for p in "${PROT_FILES[@]}"; do
  s="$(stem_of "$p")"; src="$PREP_DIR/$s.pdbqt"
  if [[ -f "$src" ]]; then
    ln -sf "$(realpath "$src")" "$SEL_REC/"; n_rec=$((n_rec+1))
  else
    warn "no prepared PDBQT for $s (skipped)"
  fi
done
(( n_rec > 0 )) || die "none of the selected receptors has a prepared PDBQT in $PREP_DIR"

# Large receptors with a blind box are slow; warn before the long run starts.
for p in "${PROT_FILES[@]}"; do
  s="$(stem_of "$p")"; src="$PREP_DIR/$s.pdbqt"
  [[ -f "$src" ]] || continue
  atoms=$(grep -c '^ATOM' "$src" 2>/dev/null) || atoms=0
  if (( atoms > 8000 && BLIND == 1 )); then
    warn "$s has $atoms atoms; a blind box over the whole protein will be slow. Consider --site."
  fi
done

SEL_LIG="$OUTDIR/ligands_selected"; rm -rf "$SEL_LIG"; mkdir -p "$SEL_LIG"
for f in "${LIG_FILES[@]}"; do
  ln -sf "$(realpath "$f")" "$SEL_LIG/" 2>/dev/null || cp "$f" "$SEL_LIG/"
done

# ---- dock ------------------------------------------------------------------
step "▸" "Docking"
DOCK_ARGS=(--receptors "$SEL_REC" --ligands "$SEL_LIG" --outdir "$DOCK_DIR"
           --summary "$SUMMARY" --exh "$EXH" --modes "$MODES" --tool "$TOOL" --cpu "$CPU" --jobs "$DOCK_JOBS")
if (( BLIND == 1 )); then DOCK_ARGS+=(--blind); fi
if [[ -n "$CONF_DIR" ]]; then DOCK_ARGS+=(--conf-dir "$CONF_DIR"); fi
if [[ -n "$CENTER" ]]; then
  read -r cx cy cz <<< "$CENTER"; DOCK_ARGS+=(--center "$cx" "$cy" "$cz")
fi
if (( RESUME == 1 )); then DOCK_ARGS+=(--resume); fi

set +e
"$PY" "$DOCK" "${DOCK_ARGS[@]}" 2>&1 | tee -a "$LOG" | \
while IFS= read -r line; do
  if [[ "$line" == $'@@PROGRESS\t'* ]]; then
    IFS=$'\t' read -r _ cur tot label best <<< "$line"
    bar "$cur" "$tot" "$label" "$best"
  elif [[ "$line" == *[Ee]rror* || "$line" == *Traceback* ]]; then
    bar_clear
    printf '  %s%s%s\n' "$RED" "$line" "$R"
  fi
done
rc=${PIPESTATUS[0]}
set -e
bar_clear
(( rc == 0 )) || die "docking failed (exit $rc), see pipeline.log"
sed -i '/^@@PROGRESS/d' "$LOG" 2>/dev/null || true

# ---- results ---------------------------------------------------------------
[[ -f "$SUMMARY" ]] || die "summary not produced: $SUMMARY"
N_JOBS=$(( $(wc -l < "$SUMMARY") - 1 ))
(( N_JOBS > 0 )) || warn "summary has no docking jobs"

step "✦" "Ranked results"
show_table 10
if (( N_JOBS > 10 )); then info "showing top 10 of $N_JOBS (open the summary for all)"; fi
if (( ${#PREP_FAILS[@]} > 0 )); then
  warn "receptors that failed preparation: ${PREP_FAILS[*]}"
fi

BEST="$(best_affinity)"
ELAPSED=$(( SECONDS - START ))
printf '\n'
kv "Jobs"    "$N_JOBS"
kv "Best"    "${GRN}${B}${BEST:-n/a}${R} kcal/mol"
kv "Time"    "$(fmt_secs "$ELAPSED")"
kv "Summary" "$SUMMARY"
kv "Poses"   "$DOCK_DIR/<receptor>/<ligand>.pdbqt"
kv "Log"     "$LOG"

# ---- run manifest (self-documenting) ---------------------------------------
{
  printf '# Run %s\\n\\n' "$(basename "$OUTDIR")"
  printf '**Date:** %s\\n\\n' "$(date)"
  printf '**Environment**\\n\\n'
  printf -- '- python: %s\\n' "$("$PY" --version 2>&1)"
  printf -- '- qvina: %s\\n' "$(qvina02 --version 2>&1 | head -1 || echo n/a)"
  printf -- '- obabel: %s\\n' "$(obabel -V 2>&1 | head -1 || echo n/a)"
  printf -- '- openmm: %s\\n\\n' "$("$PY" -c 'import openmm;print(openmm.__version__)' 2>/dev/null || echo n/a)"
  printf '## Parameters\\n\\n'
  printf '| Key | Value |\\n|---|---|\\n'
  printf '| receptors | %s |\\n' "${#PROT_FILES[@]}"
  printf '| ligands | %s |\\n' "${#LIG_FILES[@]}"
  printf '| engine | %s |\\n' "$TOOL"
  printf '| exhaustiveness | %s |\\n' "$EXH"
  printf '| modes | %s |\\n' "$MODES"
  printf '| cpu | %s |\\n' "$CPU"
  printf '| jobs | %s |\\n' "$DOCK_JOBS"
  printf '| blind | %s |\\n' "$([[ $BLIND -eq 1 ]] && echo yes || echo no)"
  printf '| pH | %s |\\n\\n' "$PH"
  printf '## Top hits\\n\\n```\n'
  { head -1 "$SUMMARY"; tail -n +2 "$SUMMARY" | head -10; } | column -t -s,
  printf '```\\n\\n## Paths\\n\\n- summary: `%s`\\n- poses: `%s`\\n- log: `%s`\\n' "$SUMMARY" "$DOCK_DIR" "$LOG"
} > "$OUTDIR/README_run.md"
ok "manifest: $OUTDIR/README_run.md"

# ---- organize all data into one workbook ------------------------------------
mkdir -p "$OUTDIR/reports"
step "▸" "Organizing results"
if "$PY" "$HERE/organize_results.py" --run "$OUTDIR" --out "$OUTDIR/reports/combined_results.xlsx" >>"$LOG" 2>&1; then
  ok "combined workbook: $OUTDIR/reports/combined_results.xlsx"
else
  warn "organize step failed (see pipeline.log)"
fi

if [[ $INTERACTIVE -eq 1 ]]; then
  while true; do
    r=$(menu "What next?" 1 \
      "View ranked table (scrollable)" \
      "Run interaction analysis on top poses" \
      "View summary CSV (scrollable)" \
      "Show file paths" \
      "Open interaction reports folder" \
      "Finish")
    case "$r" in
      1) show_table 100000 > "$TMP_DIR/table.txt"; view_file "$TMP_DIR/table.txt" ;;
      2) run_ifp || true ;;
      3) summary_clean | column -t -s, > "$TMP_DIR/summary.txt"; view_file "$TMP_DIR/summary.txt" ;;
      4) printf '\n'
         kv "Summary" "$SUMMARY"
         kv "Poses"   "$DOCK_DIR"
         kv "Ligands" "$LIG_CONV"
         kv "Reports" "$OUTDIR/interactions" ;;
      5) open_path "$OUTDIR/interactions" ;;
      6) break ;;
    esac
  done
fi

printf '\n  %s✔%s  %sDone in %s%s\n\n' "$GRN" "$R" "$B" "$(fmt_secs $(( SECONDS - START )))" "$R"