#!/bin/sh
# KomaMRI install for backend='julia' of mrfoundry_seqlib.simulate_with_koma (MRFoundry): Julia 1.10 LTS, KomaMRICore
# and KomaMRIFiles in DIR (default ./koma_julia) inside the workspace; no /tmp, no home folder.
#   sh setup_koma_julia.sh [DIR]            install and precompile (5-15 min): start it once, in the background
#   sh setup_koma_julia.sh [DIR] --dry-run  print what would be downloaded; writes nothing
# One install per folder: a second start while the first runs exits 3 and prints how long the first has been running.
# State: ./koma_status.json in the folder where the script is started (stage installing | ready | failed, pid, start,
# end, error, julia, project, depot, log, versions). Read it with: python mrfoundry_seqlib.py --sim-status
# The output of curl, tar and Julia goes to DIR/setup.log. Exit: 0 ready, 1 failed, 2 unsupported platform, 3 locked.
set -u
TARGET=./koma_julia; DRY=0
for a in "$@"; do case "$a" in --dry-run) DRY=1 ;; *) TARGET=$a ;; esac; done
case "$TARGET" in /*) DIR=$TARGET ;; *) DIR=$(pwd)/$TARGET ;; esac
VER=1.10.10
case "$(uname -s)-$(uname -m)" in
  Darwin-arm64)  URL=https://julialang-s3.julialang.org/bin/mac/aarch64/1.10/julia-$VER-macaarch64.tar.gz ;;
  Darwin-x86_64) URL=https://julialang-s3.julialang.org/bin/mac/x64/1.10/julia-$VER-mac64.tar.gz ;;
  Linux-x86_64)  URL=https://julialang-s3.julialang.org/bin/linux/x64/1.10/julia-$VER-linux-x86_64.tar.gz ;;
  Linux-aarch64) URL=https://julialang-s3.julialang.org/bin/linux/aarch64/1.10/julia-$VER-linux-aarch64.tar.gz ;;
  *) echo "unsupported platform $(uname -s)-$(uname -m): get Julia 1.10 from julialang.org" >&2; exit 2 ;;
esac
JL=$DIR/julia-$VER/bin/julia
if [ "$DRY" = 1 ]; then echo "would download $URL into $DIR and create $DIR/env"; echo "MRFOUNDRY_JULIA=$JL MRFOUNDRY_KOMA_PROJECT=$DIR/env"; exit 0; fi

STATUS=$(pwd)/koma_status.json; LOCK=$(pwd)/koma_setup.lock; LOG=$DIR/setup.log
now() { date +%s; }
if ! mkdir "$LOCK" 2>/dev/null; then
  [ -s "$LOCK/pid" ] || sleep 1                       # the other start may be between mkdir and writing its pid
  OPID=$(cat "$LOCK/pid" 2>/dev/null); OSTART=$(cat "$LOCK/start" 2>/dev/null)
  if [ -n "$OPID" ] && kill -0 "$OPID" 2>/dev/null; then
    echo "another install (pid $OPID) has been running in this folder for $(( $(now) - ${OSTART:-$(now)} )) s: not starting a second one." >&2
    echo "watch it with: python mrfoundry_seqlib.py --sim-status" >&2
    exit 3
  fi
  echo "removing the lock of an install that is no longer running (pid ${OPID:-unknown})"
  rm -rf "$LOCK"; mkdir "$LOCK" || exit 3
fi
START=$(now); echo "$START" > "$LOCK/start"; echo $$ > "$LOCK/pid"

esc() { printf '%s' "$1" | tr -d '\000-\037' | sed 's/\\/\\\\/g; s/"/\\"/g'; }
status() {  # stage end error KomaMRICore-version   (end, error, version: JSON values)
  printf '{"stage": "%s", "pid": %s, "start": %s, "end": %s, "error": %s, "julia": "%s", "project": "%s", "depot": "%s", "log": "%s", "versions": {"julia": "%s", "KomaMRICore": %s}}\n' \
    "$1" "$$" "$START" "$2" "$3" "$(esc "$JL")" "$(esc "$DIR/env")" "$(esc "$DIR/depot")" "$(esc "$LOG")" "$VER" "$4" > "$STATUS.tmp" && mv "$STATUS.tmp" "$STATUS"
}
fail() {
  LAST=$(grep -v '^[[:space:]]*$' "$LOG" 2>/dev/null | tail -n 1)
  status failed "$(now)" "\"$(esc "$1: $LAST")\"" null
  rm -rf "$LOCK"
  echo "FAILED after $(( $(now) - START )) s at: $1: $LAST (log: $LOG)" >&2
  exit 1
}
trap 'fail "interrupted"' INT TERM HUP

mkdir -p "$DIR/depot" "$DIR/env" || { rm -rf "$LOCK"; echo "cannot create $DIR" >&2; exit 1; }
: > "$LOG"
status installing null null null
echo "installing into $DIR (state: $STATUS, log: $LOG)"
if [ ! -x "$JL" ]; then
  echo "downloading $URL" >> "$LOG"
  curl -fsSL -o "$DIR/julia.tar.gz" "$URL" >> "$LOG" 2>&1 || fail "download of Julia $VER"
  tar -xzf "$DIR/julia.tar.gz" -C "$DIR" >> "$LOG" 2>&1 || fail "unpacking Julia $VER"
fi
export JULIA_DEPOT_PATH="$DIR/depot" JULIA_PKG_PRECOMPILE_AUTO=1 TMPDIR="$DIR"
"$JL" --project="$DIR/env" -e 'import Pkg; Pkg.add(["KomaMRICore", "KomaMRIFiles"]); using KomaMRICore, KomaMRIFiles; println("KomaMRICore ", pkgversion(KomaMRICore), " ready")' >> "$LOG" 2>&1 \
  || fail "installing KomaMRICore and KomaMRIFiles"
KV=$(sed -n 's/^KomaMRICore \([0-9][0-9A-Za-z.+-]*\) ready.*/\1/p' "$LOG" | tail -n 1)
status ready "$(now)" null "\"$(esc "${KV:-unknown}")\""
rm -rf "$LOCK"
trap - INT TERM HUP
echo "KomaMRICore ${KV:-unknown} ready after $(( $(now) - START )) s"
echo "export JULIA_DEPOT_PATH=$DIR/depot MRFOUNDRY_JULIA=$JL MRFOUNDRY_KOMA_PROJECT=$DIR/env"
