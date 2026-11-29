#!/usr/bin/env bash
#
# prometheus_run.sh - interactive launcher for MD simulation (prometheus.py)
#
#   "Simulate first, analyse after."
#
# Usage:
#   chmod +x prometheus_run.sh
#   ./prometheus_run.sh
#   ./prometheus_run.sh --pdb structure.pdb --vacuum --smoke
#   ./prometheus_run.sh -i
#
# Exit codes:
#   0   simulation completed
#   1   simulation failed
#   2   usage or environment problem
#   130 interrupted with Ctrl+C
#
set -uo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
SIM="$SCRIPT_DIR/prometheus.py"
POST="$SCRIPT_DIR/analysis/prometheus.sh"

if [[ -t 1 ]]; then
    BOLD=$'\033[1m'; DIM=$'\033[2m'; RESET=$'\033[0m'
    GREEN=$'\033[32m'; RED=$'\033[31m'; YELLOW=$'\033[33m'
    CYAN=$'\033[36m'; MAGENTA=$'\033[35m'; BLUE=$'\033[34m'
    CLR_EOL=$'\033[K'; CUR_HOME=$'\033[H'; CLR_BELOW=$'\033[J'; CLR_ALL=$'\033[2J'
else
    BOLD=''; DIM=''; RESET=''; GREEN=''; RED=''; YELLOW=''; CYAN=''; MAGENTA=''; BLUE=''
    CLR_EOL=''; CUR_HOME=''; CLR_BELOW=''; CLR_ALL=''
fi

RULE_BAR="$(printf '─%.0s' $(seq 1 52))"

info()  { printf '%s\n' "$*"; }
warn()  { printf '%s\n' "${YELLOW}!${RESET} $*"; }
error() { printf '%s\n' "${RED}x${RESET} $*" >&2; }
ok()    { printf '%s\n' "${GREEN}v${RESET} $*"; }
rule()  { printf '%s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"; }
die()   { error "$*"; exit 2; }

# ---- arrow-key selector (like prometheus.sh) ----
select_one() {
    # select_one <prompt> <default> <options...>
    local prompt="$1" default="$2"; shift 2
    local -a opts=("$@")
    local cursor=0 i n=${#opts[@]}
    for ((i=0;i<n;i++)); do [[ "${opts[$i]}" == "$default" ]] && { cursor=$i; break; }; done

    hide_cursor() { [[ -t 1 ]] && printf '\033[?25l'; }
    show_cursor() { [[ -t 1 ]] && printf '\033[?25h'; }
    trap 'show_cursor' EXIT

    hide_cursor
    while true; do
        printf '\033[2J\033[3J\033[H'
        printf '  %s%s%s  %s·%s  %s%s%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$prompt" "$RESET"
        printf '  %s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"
        for ((i=0;i<n;i++)); do
            if (( i == cursor )); then
                printf '  %s❯%s %s%-*s%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD$CYAN" 24 "${opts[$i]}" "$RESET"
            else
                printf '    %s%-*s%s\n' "$DIM" 24 "${opts[$i]}" "$RESET"
            fi
        done
        printf '  %s↑↓ move · ENTER select%s\n' "$DIM" "$RESET"
        printf '\033[J'
        local key="" rest=""
        IFS= read -rsn1 key || { show_cursor; printf '\n'; return 1; }
        if [[ "$key" == $'\e' ]]; then
            IFS= read -rsn2 -t 0.05 rest 2>/dev/null || true
            case "$rest" in '[A') (( cursor > 0 )) && (( cursor-- )) ;; '[B') (( cursor < n-1 )) && (( cursor++ )) ;; *) show_cursor; printf '\n'; return 1 ;; esac
        elif [[ -z "$key" ]]; then
            break
        elif [[ "$key" == $'\003' ]]; then
            show_cursor; printf '\n'; return 1
        fi
    done
    show_cursor
    printf '\n'
    SELECTED="${opts[$cursor]}"
}

ask_text() {
    local prompt="$1" default="$2"
    printf '  %-30s ' "$prompt" >&2
    read -r ans || ans=""
    printf '%s' "${ans:-$default}"
}

ask_yn() {
    local prompt="$1" default="$2"
    while true; do
        printf '  %-30s ' "$prompt" >&2
        read -r ans || ans=""
        ans="${ans:-$default}"
        case "$ans" in y|Y|yes) echo "yes"; return ;; n|N|no) echo "no"; return ;; *) printf '  x enter y or n\n' >&2 ;; esac
    done
}

usage() {
    cat <<EOF
${BOLD}prometheus_run.sh${RESET} - interactive MD simulation launcher

${BOLD}USAGE${RESET}
  ./prometheus_run.sh [options]

${BOLD}OPTIONS${RESET}
  --pdb FILE       input structure (PDB)
  --ligand FILE    ligand template (SDF/MOL2/MOL)
  --vacuum         vacuum simulation (no solvent)
  --smoke          10-step smoke test
  --interactive    interactive wizard (all factors manual)
  --out DIR        output directory (default: ./md_run)
  -h, --help       show this help

${BOLD}EXAMPLES${RESET}
  ./prometheus_run.sh
  ./prometheus_run.sh --pdb protein.pdb --vacuum --smoke
  ./prometheus_run.sh -i
EOF
}

# ---- parse args ----
OPT_PDB=""; OPT_LIGAND=""; OPT_VACUUM=0; OPT_SMOKE=0; OPT_INTERACTIVE=0; OPT_OUT="md_run"
while (( $# )); do
    case "$1" in
        --pdb)         OPT_PDB="${2:-}"; shift 2 ;;
        --ligand)      OPT_LIGAND="${2:-}"; shift 2 ;;
        --vacuum)      OPT_VACUUM=1; shift ;;
        --smoke)       OPT_SMOKE=1; shift ;;
        -i|--interactive) OPT_INTERACTIVE=1; shift ;;
        --out)         OPT_OUT="${2:-}"; shift 2 ;;
        -h|--help)     usage; exit 0 ;;
        *) die "Unknown option: $1  (try --help)" 2>/dev/null || { echo "Unknown: $1"; exit 2; } ;;
    esac
done

# ---- detect python ----
PY=""
for c in "${PROMETHEUS_PYTHON:-}" "/home/vr/Applications/venv/bin/python" "${VIRTUAL_ENV:+$VIRTUAL_ENV/bin/python}" "$(command -v python3 2>/dev/null)" "$(command -v python 2>/dev/null)"; do
    [[ -n "$c" && -x "$c" ]] && { PY="$c"; break; }
done
[[ -n "$PY" ]] || die "No Python interpreter found. Set PROMETHEUS_PYTHON."

# ---- interactive wizard ----
if (( OPT_INTERACTIVE )) || [[ -z "$OPT_PDB" && -t 0 ]]; then
    printf '\033[2J\033[3J\033[H'
    printf '\n  %s●%s  %sPROMETHEUS_RUN%s  %s·%s  %sMD simulation wizard%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$RESET" "$RESET"
    printf '  %s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"
    printf '\n  %s(Enter = default, ↑↓ to select)%s\n\n' "$DIM" "$RESET"

    if [[ -z "$OPT_PDB" ]]; then
        printf '  %-30s ' "input PDB" >&2
        read -r OPT_PDB || OPT_PDB=""
        [[ -f "$OPT_PDB" ]] || die "PDB not found: $OPT_PDB"
    fi
    OPT_LIGAND=$(ask_text "ligand file (optional)" "")

    _vac=$(ask_yn "solvated mode? (y/n)" "yes")
    [[ "$_vac" == "no" ]] && OPT_VACUUM=1

    if (( !OPT_VACUUM )); then
        select_one "water model" "tip3p" tip3p tip3pfb spce tip4pew tip4pfb tip5p tip5pew || true
        OPT_WM="${SELECTED:-tip3p}"
        select_one "box shape" "cube" cube octahedron dodecahedron hexagonal triclinic || true
        OPT_BOX="${SELECTED:-cube}"
        select_one "box padding (nm)" "1.0" 0.7 0.8 1.0 1.2 1.3 custom
        _pad="${SELECTED:-1.0}"
        if [[ "$_pad" == "custom" ]]; then OPT_PAD=$(ask_text "custom padding (nm)" "1.0"); else OPT_PAD="$_pad"; fi
    else
        OPT_WM="tip3p"; OPT_BOX="cube"; OPT_PAD="1.0"
    fi

    select_one "protein force field" "amber14" amber14 amber19 charmm36 charmm36_2024 amoeba2013 charmm_polar_2019 amber96 amber99sb amber99sbildn amber99sbnmr amber03 amber10 amberfb15
    OPT_FF="${SELECTED:-amber14}"

    select_one "temperature (K)" "310.0" 200 300 310 350 400 custom
    _temp="${SELECTED:-310.0}"
    if [[ "$_temp" == "custom" ]]; then OPT_TEMP=$(ask_text "custom temperature (K)" "310.0"); else OPT_TEMP="$_temp"; fi

    # Production length: preset list + custom
    select_one "production length" "50.0" smoke fast 50ns 100ns custom
    _ns="${SELECTED:-50ns}"
    case "$_ns" in
        smoke) OPT_NS="0.01" ;;
        fast) OPT_NS="0.1" ;;
        50ns) OPT_NS="50.0" ;;
        100ns) OPT_NS="100.0" ;;
        custom) OPT_NS=$(ask_text "custom production (ns)" "50.0") ;;
        *) OPT_NS="50.0" ;;
    esac
    select_one "thermostat" "langevin" langevin nose-hoover
    OPT_INT="${SELECTED:-langevin}"
    OPT_SEED=$(ask_text "random seed (blank=random)" "")
    select_one "trajectory format" "xtc" xtc dcd nc tng
    OPT_FMT="${SELECTED:-xtc}"
    select_one "number of replicas" "1" 1 2 3 4 custom
    _rep="${SELECTED:-1}"
    if [[ "$_rep" == "custom" ]]; then OPT_REP=$(ask_text "custom replicas" "1"); else OPT_REP="$_rep"; fi

    _seam=$(ask_yn "seamless resume? (y/n)" "yes")
    [[ "$_seam" == "yes" ]] && OPT_SEAMLESS=1 || OPT_SEAMLESS=0

    OPT_THR=$(ask_text "CPU threads (blank=auto)" "")

    select_one "checkpoint every N%" "25" 1 5 10 20 50 100 custom
    _ckpt="${SELECTED:-25}"
    if [[ "$_ckpt" == "custom" ]]; then OPT_CKPT=$(ask_text "custom checkpoint N%" "25"); else OPT_CKPT="$_ckpt"; fi
    OPT_OUT=$(ask_text "output directory" "md_run")
    _auto=$(ask_yn "allow auto-extract ligand? (y/n)" "no")
    [[ "$_auto" == "yes" ]] && OPT_ALLOW_AUTO="--allow-auto-ligand" || OPT_ALLOW_AUTO=""

    # ---- review / edit loop ----
    while true; do
        printf '\033[2J\033[3J\033[H'
        printf '\n  %s●%s  %sREVIEW%s  %s·%s  %sconfirm or edit%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$RESET" "$RESET"
        printf '  %s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"
        printf '  %s 1%s  PDB          %s\n' "$DIM" "$RESET" "$OPT_PDB"
        printf '  %s 2%s  ligand       %s\n' "$DIM" "$RESET" "${OPT_LIGAND:-none}"
        printf '  %s 3%s  vacuum       %s\n' "$DIM" "$RESET" "$([[ $OPT_VACUUM -eq 1 ]] && echo yes || echo no)"
        printf '  %s 4%s  forcefield  %s\n' "$DIM" "$RESET" "$OPT_FF"
        printf '  %s 5%s  water model %s\n' "$DIM" "$RESET" "$OPT_WM"
        printf '  %s 6%s  box shape    %s\n' "$DIM" "$RESET" "$OPT_BOX"
        printf '  %s 7%s  box padding  %s\n' "$DIM" "$RESET" "$OPT_PAD"
        printf '  %s 8%s  temperature  %s K\n' "$DIM" "$RESET" "$OPT_TEMP"
        printf '  %s 9%s  production   %s ns\n' "$DIM" "$RESET" "$OPT_NS"
        printf '  %s10%s  thermostat   %s\n' "$DIM" "$RESET" "$OPT_INT"
        printf '  %s11%s  seed         %s\n' "$DIM" "$RESET" "${OPT_SEED:-random}"
        printf '  %s12%s  traj format  %s\n' "$DIM" "$RESET" "$OPT_FMT"
        printf '  %s13%s  replicas     %s\n' "$DIM" "$RESET" "$OPT_REP"
        printf '  %s14%s  seamless     %s\n' "$DIM" "$RESET" "$([[ $OPT_SEAMLESS -eq 1 ]] && echo yes || echo no)"
        printf '  %s15%s  threads      %s\n' "$DIM" "$RESET" "${OPT_THR:-auto}"
        printf '  %s16%s  checkpoint   %s%%\n' "$DIM" "$RESET" "$OPT_CKPT"
        printf '  %s17%s  output dir   %s\n' "$DIM" "$RESET" "$OPT_OUT"
        printf '  %s18%s  auto-extract %s\n' "$DIM" "$RESET" "$([[ -n $OPT_ALLOW_AUTO ]] && echo yes || echo no)"
        printf '  %s 0%s  confirm and run\n' "$DIM" "$RESET"
        printf '  %s q%s  quit\n' "$DIM" "$RESET"
        printf '\n  choice: '
        read -r choice || choice="0"
        case "$choice" in
            0) break ;;
            q|Q) exit 0 ;;
            1) OPT_PDB=$(ask_text "input PDB" "$OPT_PDB"); [[ -f "$OPT_PDB" ]] || die "not found" ;;
            2) OPT_LIGAND=$(ask_text "ligand file" "$OPT_LIGAND") ;;
            3) _v=$(ask_yn "vacuum? (y/n)" "$([[ $OPT_VACUUM -eq 1 ]] && echo yes || echo no)"); [[ "$_v" == "yes" ]] && OPT_VACUUM=1 || OPT_VACUUM=0 ;;
            4) select_one "force field" "$OPT_FF" amber14 amber19 charmm36 charmm36_2024 amoeba2013 charmm_polar_2019 amber96 amber99sb amber99sbildn amber99sbnmr amber03 amber10 amberfb15; OPT_FF="$SELECTED" ;;
            5) select_one "water model" "$OPT_WM" tip3p tip3pfb spce tip4pew tip4pfb; OPT_WM="$SELECTED" ;;
            6) select_one "box shape" "$OPT_BOX" cube octahedron dodecahedron hexagonal triclinic; OPT_BOX="$SELECTED" ;;
            7) select_one "box padding" "$OPT_PAD" 0.7 0.8 1.0 1.2 1.3 custom; _p="${SELECTED:-1.0}"; [[ "$_p" == "custom" ]] && OPT_PAD=$(ask_text "custom padding (nm)" "$OPT_PAD") || OPT_PAD="$_p" ;;
            8) select_one "temperature (K)" "$OPT_TEMP" 200 300 310 350 400 custom; _t="${SELECTED:-310.0}"; [[ "$_t" == "custom" ]] && OPT_TEMP=$(ask_text "custom temperature (K)" "$OPT_TEMP") || OPT_TEMP="$_t" ;;
            9) select_one "production (ns)" "$OPT_NS" smoke fast 50ns 100ns custom; _n="${SELECTED:-50ns}"; case "$_n" in smoke) OPT_NS="0.01" ;; fast) OPT_NS="0.1" ;; 50ns) OPT_NS="50.0" ;; 100ns) OPT_NS="100.0" ;; custom) OPT_NS=$(ask_text "custom production (ns)" "$OPT_NS") ;; *) OPT_NS="50.0" ;; esac ;;
            10) select_one "thermostat" "$OPT_INT" langevin nose-hoover; OPT_INT="$SELECTED" ;;
            11) OPT_SEED=$(ask_text "seed (blank=random)" "$OPT_SEED") ;;
            12) select_one "traj format" "$OPT_FMT" xtc dcd nc tng; OPT_FMT="$SELECTED" ;;
            13) OPT_REP=$(ask_text "replicas" "$OPT_REP") ;;
            14) _s=$(ask_yn "seamless? (y/n)" "$([[ $OPT_SEAMLESS -eq 1 ]] && echo yes || echo no)"); [[ "$_s" == "yes" ]] && OPT_SEAMLESS=1 || OPT_SEAMLESS=0 ;;
            15) OPT_THR=$(ask_text "threads (blank=auto)" "$OPT_THR") ;;
            16) OPT_CKPT=$(ask_text "checkpoint N%" "$OPT_CKPT") ;;
            17) OPT_OUT=$(ask_text "output dir" "$OPT_OUT") ;;
            18) _a=$(ask_yn "auto-extract? (y/n)" "$([[ -n $OPT_ALLOW_AUTO ]] && echo yes || echo no)"); [[ "$_a" == "yes" ]] && OPT_ALLOW_AUTO="--allow-auto-ligand" || OPT_ALLOW_AUTO="" ;;
            *) printf '  x invalid choice\n' ;;
        esac
        printf '\033[2J\033[3J\033[H'
    done

    # Build args
    OPT_ARGS=("$SIM" "$OPT_PDB")
    [[ -n "$OPT_LIGAND" ]] && OPT_ARGS+=(--ligand "$OPT_LIGAND")
    (( OPT_VACUUM )) && OPT_ARGS+=(--vacuum)
    (( OPT_SMOKE )) && OPT_ARGS+=(--smoke --steps 5 --no-resume)
    OPT_ARGS+=(--forcefield "$OPT_FF" --water-model "$OPT_WM" --box-shape "$OPT_BOX" --box-padding "$OPT_PAD")
    OPT_ARGS+=(--temperature "$OPT_TEMP" --production-ns "$OPT_NS" --integrator "$OPT_INT")
    [[ -n "$OPT_SEED" ]] && OPT_ARGS+=(--seed "$OPT_SEED")
    OPT_ARGS+=(--traj-format "$OPT_FMT" --multirun "$OPT_REP")
    (( OPT_SEAMLESS )) && OPT_ARGS+=(--seamless)
    [[ -n "$OPT_THR" ]] && OPT_ARGS+=(--threads "$OPT_THR")
    OPT_ARGS+=(--checkpoint-freq "$OPT_CKPT")
    [[ -n "$OPT_ALLOW_AUTO" ]] && OPT_ARGS+=("$OPT_ALLOW_AUTO")
    ARGS=("${OPT_ARGS[@]}")
else
    # ---- detect input if not provided ----
    if [[ -z "$OPT_PDB" && -t 0 ]]; then
        printf '  %-22s ' "input PDB"
        read -r OPT_PDB || OPT_PDB=""
    fi
    [[ -z "$OPT_PDB" ]] && die "No PDB file specified. Use --pdb or -i."
    [[ -f "$OPT_PDB" ]] || die "PDB not found: $OPT_PDB"

    # ---- build args ----
    ARGS=("$SIM" "$OPT_PDB")
    [[ -n "$OPT_LIGAND" ]] && ARGS+=(--ligand "$OPT_LIGAND")
    (( OPT_VACUUM )) && ARGS+=(--vacuum)
    (( OPT_SMOKE )) && ARGS+=(--smoke --steps 5 --no-resume)
    (( OPT_INTERACTIVE )) && ARGS+=(-i)
fi

# ---- detect python ----
PY=""
for c in "${PROMETHEUS_PYTHON:-}" "/home/vr/Applications/venv/bin/python" "${VIRTUAL_ENV:+$VIRTUAL_ENV/bin/python}" "$(command -v python3 2>/dev/null)" "$(command -v python 2>/dev/null)"; do
    [[ -n "$c" && -x "$c" ]] && { PY="$c"; break; }
done
[[ -n "$PY" ]] || die "No Python interpreter found. Set PROMETHEUS_PYTHON."

# ---- run ----
printf '\033[2J\033[3J\033[H' 2>/dev/null || true
printf '\n  %s●%s  %sPROMETHEUS_RUN%s  %s·%s  %sMD simulation%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$RESET" "$RESET"
printf '  %s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"
printf '  %sinput%s     %s\n' "$DIM" "$RESET" "$OPT_PDB"
printf '  %soutput%s    %s\n' "$DIM" "$RESET" "$OPT_OUT"
printf '  %spython%s    %s\n\n' "$DIM" "$RESET" "$PY"

mkdir -p "$OPT_OUT" || die "Could not create output directory: $OPT_OUT"
cd "$OPT_OUT" || die "Could not enter output directory"

"$PY" "${ARGS[@]}" 2>&1 | sed 's/^/  /'
RC=${PIPESTATUS[0]}

cd - >/dev/null

if (( RC != 0 )); then
    error "Simulation failed (exit $RC)."
    exit 1
fi

ok "Simulation completed."

# ---- trigger post-analysis ----
if [[ -x "$POST" ]] && { [[ -f production.xtc ]] || [[ -f production.dcd ]] || [[ -f production.nc ]]; }; then
    printf '\n  %s●%s  %sPOST-ANALYSIS%s  %s·%s  %sprometheus.sh%s\n' "$MAGENTA$BOLD" "$RESET" "$BOLD" "$CYAN" "$RESET" "$DIM" "$RESET" "$RESET"
    printf '  %s%s%s\n' "$DIM" "$RULE_BAR" "$RESET"
    (cd "$OPT_OUT" && "$POST" --all --dir . 2>&1 | sed 's/^/  /')
fi

exit 0