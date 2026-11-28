#!/usr/bin/env bash
# Three s13.6 collapse runs that differ only in the nuclear network:
#   nonet      do_network = 0                         (NSE on, network off)
#   net        do_network = 1, network_after_bounce = 0 (network from t = 0)
#   netbounce  do_network = 1, network_after_bounce = 1 (network from bounce)
# Everything else comes from the repository's `parameters` file.
#
# usage: ./setup.sh [run_root]        (default run_root: ./runs)
# Table locations can be overridden through the environment, e.g.
#   EOS_TABLE=/path/SFHo.h5 NULIB_TABLE=/path/NuLib.h5 ./setup.sh
# Needs a GR1D binary built with HAVE_BURN=1 (make.inc) at the repository root.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$here/../.." && pwd)"
run_root="$(mkdir -p "${1:-$here/runs}" && cd "${1:-$here/runs}" && pwd)"

GR1D_BIN="${GR1D_BIN:-$repo/GR1D}"
BASE_PARAMS="${BASE_PARAMS:-$repo/parameters}"
PROFILES="${PROFILES:-$repo/profiles}"
HELM_TABLE="${HELM_TABLE:-$repo/src/helmeos/helm_table.dat}"
EOS_TABLE="${EOS_TABLE:-/mnt/c/Users/Lucab/Nextcloud/Tables/EOS/Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817.h5}"
NULIB_TABLE="${NULIB_TABLE:-/mnt/c/Users/Lucab/Nextcloud/Tables/Nulib/NuLib_SFHo_rho82_temp85_ye51_ng18_ns3_Itemp85_Ieta81_version1.0_20210217.h5}"

die() { echo "setup.sh: $*" >&2; exit 1; }

# --- checks -----------------------------------------------------------------
[[ -x "$GR1D_BIN" ]] || die "no GR1D binary at $GR1D_BIN (build with HAVE_BURN=1 in make.inc)"
nm "$GR1D_BIN" 2>/dev/null | grep -i burn_newton >/dev/null \
    || die "$GR1D_BIN was built without HAVE_BURN=1 (add it to make.inc and rebuild)"
[[ -f "$BASE_PARAMS" ]] || die "no parameter file at $BASE_PARAMS"
[[ -d "$PROFILES" ]]    || die "no profiles directory at $PROFILES"
[[ -s "$HELM_TABLE" ]]  || die "no Helmholtz table at $HELM_TABLE (git checkout -- src/helmeos/helm_table.dat)"
[[ -r "$EOS_TABLE" ]]   || die "EOS table not readable: $EOS_TABLE (set EOS_TABLE=...)"
[[ -r "$NULIB_TABLE" ]] || die "NuLib table not readable: $NULIB_TABLE (set NULIB_TABLE=...)"

# set_param FILE NAME VALUE: replace the active `NAME = ...` line, or append one
set_param() {
    local file="$1" name="$2" value="$3"
    if grep -Eq "^${name}[[:space:]]*=" "$file"; then
        sed -i -E "s|^(${name}[[:space:]]*=)[^#]*|\1 ${value}\t\t|" "$file"
    else
        printf '%s = %s\n' "$name" "$value" >> "$file"
    fi
}

# --- run directories -----------------------------------------------------------
make_run() {
    local name="$1" do_network="$2" after_bounce="$3"
    local dir="$run_root/$name"
    [[ -e "$dir" ]] && die "$dir exists; remove it or pick another run_root"
    mkdir -p "$dir"
    cp "$GR1D_BIN" "$dir/GR1D"
    cp "$BASE_PARAMS" "$dir/parameters"
    ln -s "$PROFILES" "$dir/profiles"
    ln -s "$HELM_TABLE" "$dir/$(basename "$HELM_TABLE")"
    ln -s "$EOS_TABLE" "$dir/$(basename "$EOS_TABLE")"
    ln -s "$NULIB_TABLE" "$dir/$(basename "$NULIB_TABLE")"

    local p="$dir/parameters"
    set_param "$p" jobname "\"s13.6 burn test: $name\""
    set_param "$p" outdir '"output"'
    set_param "$p" eos_table_name "\"$(basename "$EOS_TABLE")\""
    set_param "$p" opacity_table "\"$(basename "$NULIB_TABLE")\""
    set_param "$p" helm_table_name "\"$(basename "$HELM_TABLE")\""
    set_param "$p" do_burn 1
    set_param "$p" do_network "$do_network"
    set_param "$p" network_after_bounce "$after_bounce"
    mkdir -p "$dir/output"
    echo "  $dir  (do_network=$do_network, network_after_bounce=$after_bounce)"
}

echo "Setting up in $run_root:"
make_run nonet     0 0
make_run net       1 0
make_run netbounce 1 1

cat <<EOF

Run each one from its directory, e.g.
  cd $run_root/net && OMP_NUM_THREADS=8 ./GR1D > run.log 2>&1 &
EOF
