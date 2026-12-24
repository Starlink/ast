#!/bin/sh
# Build the drivers against a build of the prototype and run every check.
# usage: run.sh BUILD_DIR HEADER_DIR KERNEL_DIR [OUTPUT_DIR]
# KERNEL_DIR holds pck00011.tpc and naif0012.tls.  PYTHON names the interpreter to use.
set -e
[ $# -ge 3 ] || { sed -n '2,4p' "$0"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd)
build=$(cd "$1" && pwd)
headers=$(cd "$2" && pwd)
kernels=$(cd "$3" && pwd)
out=${4:-$(mktemp -d)}
mkdir -p "$out"
python=${PYTHON:-python3}

case $(uname) in
   Darwin) whole="-Wl,-force_load,"; end="" ;;
   *)      whole="-Wl,--whole-archive "; end="-Wl,--no-whole-archive" ;;
esac
for name in solar spice projections observers grid; do
   grf=$build/libast_grf_5.6.a
   [ $name = grid ] && grf=$build/libast_grf_log.a
   # shellcheck disable=SC2086
   ${CC:-cc} -std=c11 -D_DEFAULT_SOURCE -g -I"$build" -I"$build/src" -iquote "$here/../../../../../src" "$here/$name.c" -o "$out/$name" \
      -L"$build" -last $whole"$build/libast_err.a" $whole"$grf" $whole"$build/libast_grf3d.a" $end \
      -Wl,-rpath,"$build" -lm &
done
wait

"$python" -I "$here/spice.py" "$out/spice" "$kernels/pck00011.tpc" "$kernels/naif0012.tls" > "$out/spice.log" 2>&1 &
"$python" -I "$here/projections.py" "$out/projections" > "$out/projections.log" 2>&1 &
"$python" -I "$here/observers.py" "$out/observers" "$headers" > "$out/observers.log" 2>&1 &
"$out/grid" "$headers"/swap_*.hdr 32 "$out/grid.svg" > "$out/grid.log" 2>&1 &
find "$headers" -name "*.hdr" -print0 | xargs -0 -P 6 -n 6 "$python" -I "$here/solar.py" "$out/solar" > "$out/solar.log" 2>&1 || true
wait
sort -o "$out/solar.log" "$out/solar.log"
for name in solar spice projections observers grid; do echo "== $name"; cat "$out/$name.log"; done
echo "results are in $out"
