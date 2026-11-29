#!/usr/bin/env bash
#
# prometheus.sh - interactive launcher for MD post-simulation analysis.
#
# Pick analyses from a menu, hit Enter, and it runs them. The 13 Python
# analysis scripts stay exactly as they are: nothing here is imported,
# rewritten, or monkeyed with. This file only draws a menu, checks the paths,
# starts the scripts one after another, and tells you what passed and what
# did not.
#
#   "Did you even equilibrate?" - the launcher, asking before blaming the ligand.
#
#   UI  ->  selection  ->  validation  ->  execution  ->  summary
#
# Results go to ./analysis/<analysis_name>/, plus a log per run in
# ./analysis/logs/. Nothing is installed, nothing is deleted.
#
# Safety: nothing is installed, no sudo, no destructive commands. Output goes
# only into the directory you pass to --out (default ./analysis).
#
# Usage:
#   chmod +x prometheus.sh
#   ./prometheus.sh
#   ./prometheus.sh --traj production.xtc --topo equilibrated.cif
#   ./prometheus.sh --all --traj production.xtc --topo equilibrated.cif
#
# Exit codes:
#   0   every selected analysis completed
#   1   at least one analysis failed
#   2   usage or environment problem (nothing was run)
#   130 interrupted with Ctrl+C
#
set -uo pipefail

# ======================================================================
# Configuration - this is the only part you edit when adding analyses
# ======================================================================

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

# Display label | python filename | needs --ligand | one-line description
ANALYSES=(
    "RMSD|rmsd.py|no|C-alpha RMSD over time"
    "RMSF|rmsf.py|no|Per-residue C-alpha flexibility"
    "Radius of Gyration|rg.py|no|Radius of gyration (mass-weighted)"
    "Ligand RMSD|ligand_rmsd.py|yes|Ligand movement in the protein frame"
    "Ligand Internal RMSD|ligand_rmsd_internal.py|yes|Ligand shape change, rigid motion removed"
    "Hydrogen Bonds|hbond.py|yes|Protein-ligand H-bond occupancy"
    "Contact Analysis|contact.py|yes|Protein-ligand contact occupancy"
    "SASA|sasa.py|no|Solvent-accessible surface area"
    "Secondary Structure|secondary_structure.py|no|Helix and sheet content"
    "PCA|pca.py|no|Principal components of the motion"
    "DCCM|dccm.py|no|Dynamic cross-correlation matrix"
    "Density|density.py|no|Box density, a setup sanity check"
    "Energy Trace|energy_trace.py|no|Temperature and energy from the log"
)

# NOTE: mdcore.py is a shared library imported by the scripts above, not an
# analysis in its own right, so it is deliberately absent from this list.

# Python interpreter candidates, best first. Nothing machine-specific here: set
# PROMETHEUS_PYTHON, or activate the environment (venv/conda) before running, or let
# it fall back to python3 on PATH.
PYTHON_CANDIDATES=(
    "${PROMETHEUS_PYTHON:-}"                              # explicit override
    "${ROYAL_PYTHON:-}"                              # legacy override
    "${VIRTUAL_ENV:-}${VIRTUAL_ENV:+/bin/python}"    # active venv / conda env
    "$(command -v python3 2>/dev/null || true)"
    "$(command -v python  2>/dev/null || true)"
)

# ----------------------------------------------------------------------
# Runtime options - all have sensible defaults, none are required
# ----------------------------------------------------------------------
OPT_TRAJ=""
OPT_TOPO=""
OPT_LIGAND=""
OPT_OUT=""
OPT_ALL=0
OPT_LIST=0
OPT_FZF=0
OPT_PYTHON=""
OPT_DIR=""
OPT_STRIDE=""
OPT_SKIP=""

INTERRUPTED=0
SWAPPED=0

# ======================================================================
# Output helpers
# ======================================================================
if [[ -t 1 ]]; then
    BOLD=$'\033[1m'; DIM=$'\033[2m'; RESET=$'\033[0m'
    GREEN=$'\033[32m'; RED=$'\033[31m'; YELLOW=$'\033[33m'
    BLUE=$'\033[34m'; CYAN=$'\033[36m'; MAGENTA=$'\033[35m'
    BRIGHT=$'\033[96m'
else
    BOLD=''; DIM=''; RESET=''; GREEN=''; RED=''; YELLOW=''; BLUE=''; CYAN=''; MAGENTA=''; BRIGHT=''
fi

# Terminal control sequences are emitted only when stdout is a real terminal, so
# a piped or redirected run does not collect invisible ESC[K garbage.
if [[ -t 1 ]]; then
    CLR_EOL=$'\033[K'      # erase to end of line
    CLR_BELOW=$'\033[J'    # erase from cursor to end of screen
    CLR_ALL=$'\033[2J'     # clear the whole screen
    CUR_HOME=$'\033[H'     # move the cursor to the top-left
else
    CLR_EOL=''; CLR_BELOW=''; CLR_ALL=''; CUR_HOME=''
fi

info()  { printf '%s\n' "$*"; }
warn()  { printf '%s\n' "${YELLOW}!${RESET} $*"; }
error() { printf '%s\n' "${RED}x${RESET} $*" >&2; }
ok()    { printf '%s\n' "${GREEN}v${RESET} $*"; }

have() { command -v "$1" >/dev/null 2>&1; }

# Repeat one character n times WITHOUT forking. The menu rules are redrawn on
# every keystroke; shelling out to `seq`/`printf` for each one is what makes the
# list flicker on a slower terminal.
repeat_char() {
    local ch="$1" n="$2" pad
    (( n > 0 )) || return 0
    printf -v pad '%*s' "$n" ''
    printf '%s' "${pad// /$ch}"
}

RULE_BAR="$(repeat_char '─' 52)"              # section rule between analyses

# Keep the terminal cursor hidden while the full-screen menu is up, and restore
# it on every exit path so the shell prompt is never left invisible.
PROMETHEUS_HIDDEN=0
hide_cursor() { [[ -t 1 ]] && { printf '\033[?25l'; PROMETHEUS_HIDDEN=1; }; return 0; }
show_cursor() { [[ "$PROMETHEUS_HIDDEN" == 1 ]] && { printf '\033[?25h'; PROMETHEUS_HIDDEN=0; }; return 0; }

die() {
    local code="$1"; shift
    error "$*"
    exit "$code"
}

usage() {
    cat <<EOF
${BOLD}prometheus.sh${RESET} - interactive MD post-simulation analysis

${BOLD}USAGE${RESET}
  ./prometheus.sh [options]

${BOLD}OPTIONS${RESET}
  --dir DIR        folder holding the run; trajectory and topology are
                   detected automatically from the filenames
  --traj FILE      trajectory file        (xtc, dcd, trr, h5, netcdf)
  --topo FILE      topology file          (pdb, cif, gro)
  --ligand NAME    ligand residue name, needed by the ligand analyses
  --out DIR        output root            (default: ./analysis)
  --all            one-shot full run: every analysis, then the PDF report,
                   without showing the menu
  --list           list the available analyses and exit
  --fzf            use fzf for selection instead of the built-in menu
  --python PATH    interpreter to use instead of auto-detection
  -h, --help       show this help

${BOLD}INTERPRETER${RESET}
  Auto-detected from PROMETHEUS_PYTHON, then an active venv/conda (\$VIRTUAL_ENV),
  then python3 on PATH. The environment must have mdtraj, numpy and matplotlib.

${BOLD}KEYS IN THE BUILT-IN MENU${RESET}
  UP / DOWN      move
  SPACE          select or deselect
  ENTER          continue
  A              select all
  N              clear all
  Q or ESC       quit

${BOLD}EXAMPLES${RESET}
  ./prometheus.sh
  ./prometheus.sh --traj production.xtc --topo equilibrated.cif
  ./prometheus.sh --all --traj production.xtc --topo equilibrated.cif \\
                     --ligand UNL
EOF
}

# Plain header + thin divider + indented lines. Matches the menu's minimal style.
box() {
    local title="$1"; shift
    printf '%s%s%s%s\n' "$BOLD" "$CYAN" "$title" "$RESET"
    printf '%s%s%s%s\n' "$DIM" "$MAGENTA" "$RULE_BAR" "$RESET"
    local line
    for line in "$@"; do printf '  %s\n' "$line"; done
    printf '\n'
}

rule() { printf '%s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"; }

# ======================================================================
# Registry, parsed once into parallel arrays
# ======================================================================
COUNT=${#ANALYSES[@]}
LABELS=(); SCRIPTS=(); NEEDS=(); DESCS=()
for ((i = 0; i < COUNT; i++)); do
    IFS='|' read -r _label _script _need _desc <<<"${ANALYSES[$i]}"
    LABELS+=("$_label"); SCRIPTS+=("$_script")
    NEEDS+=("$_need");   DESCS+=("$_desc")
done

# Does this analysis file require --ligand?
needs_ligand_for() {
    local f="$1" i
    for ((i = 0; i < COUNT; i++)); do
        if [[ "${SCRIPTS[$i]}" == "$f" ]]; then
            [[ "${NEEDS[$i]}" == yes ]] && printf 'yes' || printf 'no'
            return
        fi
    done
    printf 'no'
}

declare -a SELECTED=()
for ((i = 0; i < COUNT; i++)); do SELECTED[$i]=0; done

cursor=0

# ======================================================================
# Environment checks
# ======================================================================
detect_python() {
    if [[ -n "$OPT_PYTHON" ]]; then
        [[ -x "$OPT_PYTHON" ]] || die 2 "Interpreter not executable: $OPT_PYTHON"
        PY="$OPT_PYTHON"; return
    fi
    local c
    for c in "${PYTHON_CANDIDATES[@]}"; do
        [[ -n "$c" && -x "$c" ]] && { PY="$c"; return; }
    done
    die 2 "No usable Python interpreter found. Pass --python PATH."
}

check_deps() {
    local missing=0 f
    for ((i = 0; i < COUNT; i++)); do
        f="${SCRIPTS[$i]}"
        [[ -f "$SCRIPT_DIR/$f" ]] || { error "missing script: $f"; missing=1; }
    done
    (( missing == 0 )) || die 2 "Some analysis scripts are missing from $SCRIPT_DIR"

    if ! "$PY" -c 'import mdtraj, numpy, matplotlib' >/dev/null 2>&1; then
        error "The selected interpreter cannot import mdtraj, numpy and matplotlib:"
        printf '        %s\n' "$PY"
        die 2 "Activate the environment that has them, set PROMETHEUS_PYTHON, or pass --python PATH"
    fi
}

# ======================================================================
# Input collection
# ======================================================================

# Which files are worth offering as a trajectory, best stage first. "production"
# is the stage most analyses should be run on, so it wins over equilibration.
traj_rank() {
    local b; b="$(printf '%s' "${1##*/}" | tr '[:upper:]' '[:lower:]')"
    case "$b" in
        *production*)      printf 0 ;;
        *equilibration*)  printf 1 ;;
        *equilibrated*)   printf 2 ;;
        *heating*|*warm*|*minimiz*|*minim*) printf 3 ;;
        *checkpoint*|*_50pct*|*_100pct*)    printf 8 ;;
        *)                printf 5 ;;
    esac
}

# Which files are worth offering as a topology. An equilibrated or minimised
# structure carries the same atoms as production and is the usual choice.
topo_rank() {
    local b; b="$(printf '%s' "${1##*/}" | tr '[:upper:]' '[:lower:]')"
    case "$b" in
        *equilibrated*)   printf 0 ;;
        *minimized*|*minim*) printf 1 ;;
        *solvated*)       printf 2 ;;
        *system*|*complex*) printf 3 ;;
        *init*|*input*|*start*) printf 4 ;;
        *solvated_ion*|*ions*) printf 5 ;;
        *)                printf 6 ;;
    esac
}

file_size() { stat -c %s "$1" 2>/dev/null || printf 0; }

# Fill TRAJ_FOUND / TOPO_FOUND with "rank:size:path", best first.
scan_dir() {
    local dir="$1" f base ext r sz
    TRAJ_FOUND=(); TOPO_FOUND=()
    [[ -d "$dir" ]] || return 1
    dir="${dir%/}"                # avoid a doubled slash in every shown path
    for f in "$dir"/*; do
        [[ -f "$f" ]] || continue
        base="$(printf '%s' "${f##*/}")"
        ext="$(printf '%s' "$base" | sed 's/.*\.//' | tr '[:upper:]' '[:lower:]')"
        sz="$(file_size "$f")"
        case "$ext" in
            xtc|dcd|trr|nc|netcdf|crd|nc4)
                r="$(traj_rank "$f")"; TRAJ_FOUND+=("$r:$sz:$f") ;;
            pdb|cif|mmcif|pdbx|prmtop|parm7|prm7|psf|mol2)
                r="$(topo_rank "$f")"; TOPO_FOUND+=("$r:$sz:$f") ;;
            gro)
                # .gro can be either. Treat it as a topology, which is the
                # common case, and say so rather than pretending to know.
                r="$(topo_rank "$f")"; TOPO_FOUND+=("$r:$sz:$f") ;;
        esac
    done
    # sort by rank, then by size descending
    if (( ${#TRAJ_FOUND[@]} > 0 )); then
        mapfile -t TRAJ_FOUND < <(printf '%s\n' "${TRAJ_FOUND[@]}" | sort -t: -k1,1n -k2,2nr)
    fi
    if (( ${#TOPO_FOUND[@]} > 0 )); then
        mapfile -t TOPO_FOUND < <(printf '%s\n' "${TOPO_FOUND[@]}" | sort -t: -k1,1n -k2,2nr)
    fi
    return 0
}

path_of()    { local e="$1"; printf '%s' "${e#*:*:}"; }

# Scan a folder and fill OPT_TRAJ / OPT_TOPO from what is there.
autodetect_from_dir() {
    local dir="$1"
    scan_dir "$dir" || { warn "No such directory: $dir"; return 1; }
    info ""
    printf '  %s●%s  %s%sSCANNING%s  %s·%s  %s%s%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$RESET" "$DIM" "$dir" "$RESET"
    printf '  %s%s%s%s\n' "$DIM" "$MAGENTA" "$RULE_BAR" "$RESET"

    if (( ${#TRAJ_FOUND[@]} > 0 )); then
        printf '  %s%s%s\n' "$DIM" "trajectory" "$RESET"
        local e shown=0 total=${#TRAJ_FOUND[@]} limit=6
        (( total < limit )) && limit=$total
        for e in "${TRAJ_FOUND[@]}"; do
            (( shown >= 6 )) && break
            local bn="${e##*/}"
            if (( shown == limit - 1 && total <= 6 )); then
                printf '  %s└──%s %s%s%s\n' "$DIM" "$RESET" "$DIM" "$bn" "$RESET"
            elif (( shown == 5 )); then
                printf '  %s└──%s %s%s%s\n' "$DIM" "$RESET" "$DIM" "$bn" "$RESET"
            else
                printf '  %s├──%s %s%s%s\n' "$DIM" "$RESET" "$DIM" "$bn" "$RESET"
            fi
            (( shown++ ))
        done
        if (( total > 6 )); then
            printf '  %s└──%s %s... and %d more%s\n' "$DIM" "$RESET" "$DIM" "$((total - 6))" "$RESET"
        fi
        OPT_TRAJ="$(path_of "${TRAJ_FOUND[0]}")"
        printf '  %s✓%s %s%s%s\n' "$GREEN" "$RESET" "$GREEN$BOLD" "${OPT_TRAJ##*/}" "$RESET"
    else
        printf '  %s%s%s\n' "$YELLOW" "no trajectory found (looked for xtc, dcd, trr, netcdf)" "$RESET"
    fi

    if (( ${#TOPO_FOUND[@]} > 0 )); then
        printf '  %s%s%s\n' "$DIM" "topology" "$RESET"
        local e shown=0 total=${#TOPO_FOUND[@]}
        for e in "${TOPO_FOUND[@]}"; do
            (( shown >= 6 )) && break
            local bn="${e##*/}"
            if (( shown == 5 )) || (( shown == total - 1 && total <= 6 )); then
                printf '  %s└──%s %s%s%s\n' "$DIM" "$RESET" "$DIM" "$bn" "$RESET"
            else
                printf '  %s├──%s %s%s%s\n' "$DIM" "$RESET" "$DIM" "$bn" "$RESET"
            fi
            (( shown++ ))
        done
        if (( total > 6 )); then
            printf '  %s└──%s %s... and %d more%s\n' "$DIM" "$RESET" "$DIM" "$((total - 6))" "$RESET"
        fi
        OPT_TOPO="$(path_of "${TOPO_FOUND[0]}")"
        printf '  %s✓%s %s%s%s\n' "$GREEN" "$RESET" "$GREEN$BOLD" "${OPT_TOPO##*/}" "$RESET"
    else
        printf '  %s%s%s\n' "$YELLOW" "no topology found (looked for pdb, cif, gro, prmtop, psf)" "$RESET"
    fi
    printf '\n'
    return 0
}

# Ask mdcore which non-protein residues could be a ligand. Prints one per line,
# or nothing. Used to avoid asking for a ligand on a protein-only system, and to
# offer the names instead of making the user type them from memory.
ligand_candidates() {
    PYTHONPATH="$SCRIPT_DIR" "$PY" - "$OPT_TOPO" <<'PYEOF' 2>/dev/null
import sys
import mdcore as C
try:
    top = C.md.load_topology(sys.argv[1])
except Exception:
    sys.exit(0)
hits = sorted({r.name for r in top.residues
               if not r.is_protein and r.name not in C.WATER
               and r.name not in C.ION and len(list(r.atoms)) > 1})
print('\n'.join(hits))
PYEOF
}

# The example block shown above the input prompts.
print_input_examples() {
    info "  ${DIM}typical files, trajectory first then topology:${RESET}"
    info "    ${DIM}GROMACS   ${RESET}production.xtc        equilibrated.cif"
    info "    ${DIM}AMBER/PMD${RESET}production.nc         system.parm7"
    info "    ${DIM}NAMD     ${RESET}production.dcd        equilibrated.pdb"
    info "    ${DIM}OpenMM   ${RESET}production.xtc        system.pdb"
    info "    ${DIM}or point straight at a folder:${RESET}"
    info "    ${DIM}          ${RESET}--dir ~/sim/run1   ${RESET}${DIM}(files are detected)${RESET}"
    printf '\n'
}

# Sets the global REPLY. Printing the prompt to stdout and also capturing stdout
# would fold the prompt text into the returned value, so the two are kept apart.
ask_path() {                    # ask_path <prompt> <current value>
    local prompt="$1" current="$2" answer
    if [[ -n "$current" ]]; then
        printf '  %-22s %s %s(default)%s\n' "$prompt" "$current" "$DIM" "$RESET"
        REPLY="$current"
        return 0
    fi
    while true; do
        printf '  %-22s ' "$prompt"
        read -r answer || answer=""
        if [[ -z "$answer" ]]; then
            error "A path is required."
        elif [[ ! -e "$answer" ]]; then
            error "Not found: $answer"
        else
            REPLY="$answer"
            return 0
        fi
    done
}

# Extensions that are only ever a trajectory, or only ever a topology.
ext_of() { printf '%s' "${1##*.}"; }
lower() { printf '%s' "$1" | tr '[:upper:]' '[:lower:]'; }

TRAJ_ONLY="xtc dcd trr nc netcdf crd nc4"
TOPO_ONLY="pdb cif mmcif pdbx prmtop parm7 prm7 psf mol2 gsd arc"

in_list() { local needle="$1"; shift; local v
            for v in $*; do [[ "$v" == "$needle" ]] && return 0; done; return 1; }

# The two positional arguments are easy to swap, and mdtraj reports a swap as a
# long, unhelpful traceback. Detect it here and correct it instead.
fix_swapped_inputs() {
    [[ -z "$OPT_TRAJ" || -z "$OPT_TOPO" ]] && return
    local te pe
    te="$(lower "$(ext_of "$OPT_TRAJ")")"; pe="$(lower "$(ext_of "$OPT_TOPO")")"
    if in_list "$te" $TOPO_ONLY && in_list "$pe" $TRAJ_ONLY; then
        warn "Arguments were the wrong way round; swapping them."
        info "  trajectory <- $OPT_TOPO"
        info "  topology   <- $OPT_TRAJ"
        local tmp="$OPT_TRAJ"; OPT_TRAJ="$OPT_TOPO"; OPT_TOPO="$tmp"
        SWAPPED=1
    fi
}

collect_inputs() {
    # Paths given on the command line are not checked by ask_path, because it
    # treats them as defaults. Verify them here so a typo fails immediately with
    # a clear message instead of 13 identical Python tracebacks.
    local p
    for p in "$OPT_TRAJ" "$OPT_TOPO"; do
        [[ -n "$p" && ! -e "$p" ]] && die 2 "File not found: $p"
    done

    fix_swapped_inputs

    info ""
    info "${BOLD}Inputs${RESET}"
    # Only worth explaining when something still has to be typed.
    if [[ -z "$OPT_TRAJ" || -z "$OPT_TOPO" ]]; then
        print_input_examples
    fi
    ask_path 'trajectory' "$OPT_TRAJ"; OPT_TRAJ="$REPLY"
    ask_path 'topology'   "$OPT_TOPO"; OPT_TOPO="$REPLY"
    printf '\n'

    local need_ligand=0
    for ((i = 0; i < COUNT; i++)); do
        (( SELECTED[i] == 1 )) || continue
        [[ "${NEEDS[$i]}" == yes ]] && need_ligand=1
    done

    if (( need_ligand )) && [[ -z "$OPT_LIGAND" ]]; then
        mapfile -t LIG_CANDS < <(ligand_candidates)
        if (( ${#LIG_CANDS[@]} == 0 )); then
            # Nothing to bind. Do not sit there asking for a name that cannot
            # exist in this topology; say what will be skipped and move on.
            warn "No ligand found in this topology, so the 4 ligand analyses "
            warn "will be skipped. Rerun with --ligand only if that is wrong."
            local i
            for ((i = 0; i < COUNT; i++)); do
                [[ "${NEEDS[$i]}" == yes ]] && SELECTED[$i]=0
            done
            printf '\n'
        else
            # Auto-detect the ligand from the topology. If several non-protein
            # residues qualify, prefer the first; the user can override with
            # --ligand NAME.
            OPT_LIGAND="${LIG_CANDS[0]}"
            if (( ${#LIG_CANDS[@]} == 1 )); then
                info "  ${GREEN}✓${RESET} ligand: $OPT_LIGAND"
            else
                info "  ${GREEN}✓${RESET} ligand: $OPT_LIGAND  ${DIM}(of ${#LIG_CANDS[@]} candidates)${RESET}"
            fi
            printf '\n'
        fi
    fi
    # Results land in the output folder (default: ./analysis), so running the
    # launcher from a run directory keeps everything together there.
    if [[ -z "$OPT_OUT" ]]; then
        if [[ -t 0 ]]; then
            printf '  %-22s ' "output folder"
            read -r _of || _of=""
            OPT_OUT="${_of:-analysis}"
        else
            OPT_OUT="analysis"
        fi
    fi
}

# ======================================================================
# Built-in menu
# ======================================================================
draw_menu() {
    # Repaint IN PLACE: home the cursor, erase each line to its end, and finish
    # with erase-below to clear anything left below the frame. A full clear
    # (ESC[2J) blanks the screen first, which is what makes the list flash on
    # every key press.
    printf '%s' "$CUR_HOME"
    printf '  %s●%s  %s%sPROMETHEUS%s  %s·%s  %sMD post-simulation analysis%s%s\n' \
        "$MAGENTA$BOLD" "$RESET" "$BOLD" "$BRIGHT" "$RESET" "$DIM" "$RESET" "$DIM" "$RESET" "$CLR_EOL"
    printf '  %s%s%s%s%s\n' "$DIM" "$MAGENTA" "$RULE_BAR" "$RESET" "$CLR_EOL"
    local i mark sel=0
    for ((i = 0; i < COUNT; i++)); do
        if (( SELECTED[i] == 1 )); then
            mark="${GREEN}●${RESET}"; ((sel++))
        else
            mark="${DIM}○${RESET}"
        fi
        if (( i == cursor )); then
            printf '  %s❯%s %b %s%-*s%s %s%s%s%s\n' \
                "$MAGENTA$BOLD" "$RESET" "$mark" "$BOLD$BRIGHT" 22 "${LABELS[$i]}" "$RESET" "$DIM" "${DESCS[$i]}" "$RESET" "$CLR_EOL"
        else
            printf '    %b %-*s %s%s%s%s\n' \
                "$mark" 22 "${LABELS[$i]}" "$DIM" "${DESCS[$i]}" "$RESET" "$CLR_EOL"
        fi
    done
    printf '  %s%d%s/%d  %s↑↓ move  SPACE toggle  A all  N none  ENTER run  Q quit%s%s\n' \
        "$CYAN$BOLD" "$sel" "$RESET" "$COUNT" "$DIM" "$RESET" "$CLR_EOL"
    printf '%s' "$CLR_BELOW"
}

# Sets the global KEY. Deliberately not named the same as anything the caller
# declares local, or the assignment is silently swallowed.
KEY=""

read_key() {
    KEY=""
    local key="" rest=""
    # BLOCKING read, no timeout. A timeout repainted the whole menu every 0.5 s
    # while nothing was pressed; that idle repaint was the flicker. The terminal
    # delivers a typed Enter as an empty, SUCCESSFUL read.
    IFS= read -rsn1 key || { KEY=QUIT; return 0; }   # EOF -> quit cleanly
    if [[ "$key" == $'\e' ]]; then
        # A short follow-up read tells arrow keys (ESC [ A/B) from a bare ESC.
        IFS= read -rsn2 -t 0.05 rest 2>/dev/null || true
        case "$rest" in
            '[A') KEY=UP ;;
            '[B') KEY=DOWN ;;
            '')   KEY=QUIT ;;      # bare Escape
            *)    KEY=IGNORE ;;
        esac
        return 0
    fi
    [[ -z "$key" ]] && { KEY=ENTER; return 0; }
    case "$key" in
        $'\n'|$'\r') KEY=ENTER ;;
        ' ')          KEY=SPACE ;;
        $'\003')      KEY=QUIT ;;
        [aA])         KEY=ALL ;;
        [nN])         KEY=NONE ;;
        [qQ])         KEY=QUIT ;;
        *)            KEY=IGNORE ;;
    esac
}

menu() {
    local i
    hide_cursor
    printf '%s%s' "$CLR_ALL" "$CUR_HOME"   # clear ONCE, then repaint in place
    while true; do
        draw_menu
        read_key
        case "$KEY" in
            UP)    (( cursor > 0 ))         && (( cursor-- )) ;;
            DOWN)  (( cursor < COUNT - 1 )) && (( cursor++ )) ;;
            SPACE) SELECTED[$cursor]=$(( 1 - SELECTED[$cursor] )) ;;
            ALL)   for ((i=0;i<COUNT;i++)); do SELECTED[$i]=1; done ;;
            NONE)  for ((i=0;i<COUNT;i++)); do SELECTED[$i]=0; done ;;
            ENTER) break ;;
            QUIT)  show_cursor
                   printf '\n'
                   info "Cancelled. Nothing was run."
                   exit 130 ;;
        esac
    done
    show_cursor
}

# Alternative selector when the user prefers fzf.
menu_fzf() {
    have fzf || die 2 "fzf is not installed. Install it with: sudo apt install fzf"
    local list="" i label
    for ((i = 0; i < COUNT; i++)); do
        label="${LABELS[$i]}"
        list+=$(printf '%02d  %s\n' "$i" "$label")$'\n'
    done
    local picked
    picked="$(printf '%s' "$list" | fzf --multi --reverse --no-sort \
              --prompt='analyses> ' --header=$'TAB or SPACE to toggle, ENTER to confirm\n' \
              --delimiter='  ' --with-nth=2..)"
    printf '%s' "$picked" | while read -r line; do
        [[ "$line" =~ ^([0-9]{2}) ]] && SELECTED[${BASH_REMATCH[1]}]=1
    done
}

# ======================================================================
# Confirmation
# ======================================================================
confirm() {
    local chosen=() i
    for ((i = 0; i < COUNT; i++)); do
        (( SELECTED[i] == 1 )) && chosen+=("${LABELS[$i]}")
    done
    if (( ${#chosen[@]} == 0 )); then
        warn "Nothing selected. Nothing to run."
        exit 2
    fi

    printf '\n'
    box "SELECTED ANALYSES" "${chosen[@]}"
    printf '\n  %sTotal:%s %d analyses\n\n' "$BOLD" "$RESET" "${#chosen[@]}"
    printf '  trajectory : %s\n  topology   : %s\n' "$OPT_TRAJ" "$OPT_TOPO"
    printf '  output     : %s\n' "$OPT_OUT"
    (( SWAPPED )) && printf '  %s(note: input order was corrected automatically)%s\n' "$DIM" "$RESET"
    [[ -n "$OPT_LIGAND" ]] && printf '  ligand     : %s\n' "$OPT_LIGAND"
    [[ -n "$OPT_STRIDE" ]] && printf '  %sstride     : every %s frame%s\n' "$DIM" "$OPT_STRIDE" "$RESET"
    printf '  python     : %s\n\n' "$PY"

    local answer
    read -r -p '  Start analysis? [Y/n]: ' answer
    case "$answer" in
        [nN]*) info "Aborted. Nothing was run."; exit 0 ;;
    esac
}

# ======================================================================
# Execution
# ======================================================================
run_all() {
    local -a ok_list=() fail_list=()
    local -a ok_scripts=() fail_scripts=()
    local total=0 i idx=0 script slug label needs_lig args outdir log rc f

    for ((i = 0; i < COUNT; i++)); do
        (( SELECTED[i] == 1 )) && (( total++ ))
    done

    mkdir -p "$OPT_OUT" || die 2 "Could not create output directory: $OPT_OUT"

    for ((i = 0; i < COUNT; i++)); do
        (( SELECTED[i] == 1 )) || continue
        (( idx++ ))

        script="${SCRIPTS[$i]}"
        label="${LABELS[$i]}"
        needs_lig="${NEEDS[$i]}"
        slug="${script%.py}"
        outdir="$OPT_OUT/$slug"
        log="$OPT_OUT/logs/$slug.log"
        mkdir -p "$outdir" "$OPT_OUT/logs" || { fail_list+=("$label"); continue; }

        printf '  %s%s%s%s\n' "$DIM" "$MAGENTA" "$RULE_BAR" "$RESET"
        printf '  %s[%d/%d]%s %s\n' "$BOLD" "$idx" "$total" "$RESET" "$label"

        args=("$SCRIPT_DIR/$script" "$OPT_TRAJ" "$OPT_TOPO" --out "$outdir")
        # Forwarded to every script; they all accept both.
        [[ -n "$OPT_STRIDE" ]] && args+=(--stride "$OPT_STRIDE")
        [[ -n "$OPT_SKIP"   ]] && args+=(--skip "$OPT_SKIP")
        [[ "$needs_lig" == "yes" ]] && args+=(--ligand "$OPT_LIGAND")

        "$PY" "${args[@]}" 2>&1 | tee "$log"
        rc=${PIPESTATUS[0]}

        if (( rc == 0 )); then
            printf '\n  %s✓%s %s  →  %s\n\n' "$GREEN" "$RESET" "$label" "$outdir"
            ok_list+=("$label"); ok_scripts+=("$script")
        else
            if (( rc > 128 )); then
                INTERRUPTED=$rc
                printf '\n  %sx%s %s was interrupted (exit %d)\n\n' "$RED" "$RESET" "$label" "$rc"
            else
                printf '\n  %sx%s %s failed (exit %d), log: %s\n\n' \
                    "$RED" "$RESET" "$label" "$rc" "$log"
            fi
            fail_list+=("$label"); fail_scripts+=("$script")
        fi

        # A Ctrl+C inside a child shows up as an exit code above 128.
        (( rc > 128 )) && break
    done

    # Build the PDF from whatever finished. A failure here must not change the
    # exit status of the analyses, so it is reported and otherwise ignored.
    local reporter="$SCRIPT_DIR/make_report.py"
    if [[ -f "$reporter" ]] && (( ${#ok_list[@]} > 0 )); then
        printf '  %s── report%s\n' "$DIM" "$RESET"
        local -a rargs=("$OPT_OUT"
            --title "$(basename "${OPT_TRAJ:-trajectory}") analysis"
            --trajectory "$(basename "${OPT_TRAJ:-}")"
            --topology "$(basename "${OPT_TOPO:-}")"
            --out "$OPT_OUT/report.pdf")
        [[ -n "$OPT_STRIDE" ]] && rargs+=(--stride "$OPT_STRIDE")
        [[ -n "$OPT_LIGAND" ]] && rargs+=(--ligand "$OPT_LIGAND")
        "$PY" "$reporter" "${rargs[@]}" 2>&1 | sed 's/^/  /'
    fi

    printf '\n'
    if (( ${#fail_list[@]} == 0 )); then
        box "ANALYSIS COMPLETE" \
            "completed  ${#ok_list[@]}    failed  0" \
            "path       $(cd "$OPT_OUT" && pwd)"
    else
        box "ANALYSIS COMPLETE" \
            "completed  ${#ok_list[@]}    failed  ${#fail_list[@]}" \
            "failed     $(printf '%s ' "${fail_list[@]}")" \
            "path       $(cd "$OPT_OUT" && pwd)"
    fi
    printf '\n'

    if (( ${#fail_list[@]} > 0 )); then
        printf '  %sRe-run only what failed:%s\n' "$DIM" "$RESET"
        local f
        for f in "${fail_scripts[@]}"; do
            printf '    %s %s/%s %q %q --out %q' \
                "$PY" "$SCRIPT_DIR" "$f" "$OPT_TRAJ" "$OPT_TOPO" "$OPT_OUT/${f%.py}"
            [[ -n "$OPT_STRIDE" ]] && printf ' --stride %q' "$OPT_STRIDE"
            [[ -n "$OPT_SKIP"   ]] && printf ' --skip %q' "$OPT_SKIP"
            [[ -n "$OPT_LIGAND" ]] && [[ "$(needs_ligand_for "$f")" == yes ]] \
                && printf ' --ligand %q' "$OPT_LIGAND"
            printf '\n'
        done
        printf '\n'
    fi

    (( INTERRUPTED > 0 )) && return 130
    (( ${#fail_list[@]} > 0 )) && return 1
    return 0
}

# ======================================================================
# Entry point
# ======================================================================
main() {
    while (( $# )); do
        case "$1" in
            --dir)    OPT_DIR="${2:-}"; shift 2 ;;
            --traj)   OPT_TRAJ="${2:-}"; shift 2 ;;
            --topo)   OPT_TOPO="${2:-}"; shift 2 ;;
            --ligand) OPT_LIGAND="${2:-}"; shift 2 ;;
            --out)    OPT_OUT="${2:-}"; shift 2 ;;
            --stride) OPT_STRIDE="${2:-}"; shift 2 ;;
            --skip)   OPT_SKIP="${2:-}"; shift 2 ;;
            --python) OPT_PYTHON="${2:-}"; shift 2 ;;
            --all)    OPT_ALL=1; shift ;;
            --fzf)    OPT_FZF=1; shift ;;
            --list)   OPT_LIST=1; shift ;;
            -h|--help) usage; exit 0 ;;
            *) die 2 "Unknown option: $1  (try --help)" ;;
        esac
    done

    if (( OPT_LIST )); then
        printf '\n  %sAvailable analyses%s  (%s in %s)\n\n' \
            "$BOLD" "$RESET" "$COUNT" "$SCRIPT_DIR"
        local i
        for ((i = 0; i < COUNT; i++)); do
            local need=" "
            [[ "${NEEDS[$i]}" == yes ]] && need="*"
            printf '   %s %s%-22s%s %-28s %s%s%s\n' \
                "$need" "$BOLD" "${LABELS[$i]}" "$RESET" "${SCRIPTS[$i]}" \
                "$DIM" "${DESCS[$i]}" "$RESET"
        done
        printf '\n  %s*%s needs --ligand\n\n' "$DIM" "$RESET"
        exit 0
    fi

    detect_python
    check_deps

    if (( OPT_ALL )); then
        local i
        for ((i = 0; i < COUNT; i++)); do SELECTED[$i]=1; done
    elif (( OPT_FZF )); then
        printf '\n  %sSelector:%s fzf\n\n' "$BOLD" "$RESET"
        menu_fzf
    else
        menu
    fi

    # If nothing was given on the command line, ask for the working directory
    # interactively and auto-detect from it.
    if [[ -z "$OPT_DIR" && -z "$OPT_TRAJ" && -z "$OPT_TOPO" && -t 0 ]]; then
        printf '  %-22s ' "working directory"
        read -r _wd || _wd=""
        OPT_DIR="${_wd:-.}"
    fi

    # Scan a folder first, so the prompts below already have answers filled in.
    if [[ -n "$OPT_DIR" || -z "$OPT_TRAJ" || -z "$OPT_TOPO" ]]; then
        scan_dir "${OPT_DIR:-.}" || true
        if (( ${#TRAJ_FOUND[@]} > 0 || ${#TOPO_FOUND[@]} > 0 )); then
            autodetect_from_dir "${OPT_DIR:-.}"
        elif [[ -n "$OPT_DIR" ]]; then
            die 2 "No trajectory or topology files in ${OPT_DIR:-.}"
        fi
    fi

    collect_inputs
    confirm
    run_all
}

# Always restore the cursor on exit, so a Ctrl+C mid-menu never leaves the
# terminal without a visible cursor.
trap 'show_cursor' EXIT
# Ctrl+C should end the launcher tidily, not leave a half-drawn menu behind.
trap 'INTERRUPTED=130; show_cursor; printf "\n\n%sInterrupted.%s Nothing further was started.\n" "$YELLOW" "$RESET"; exit 130' INT

main "$@"