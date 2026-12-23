#!/usr/bin/env bash
# Build from the same tracked physics sources as compile1.bat.
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
out=${1:?Usage: build_linux.sh NEW_BUILD_DIRECTORY}
: "${MKL_RT:?Set MKL_RT to an absolute path to libmkl_rt.so or its versioned file}"
test -f "$MKL_RT" && [[ "$MKL_RT" == /* ]] || { echo "Invalid MKL_RT" >&2; exit 2; }
mkdir -- "$out"
cd "$out"
sources=(platform/posix hypic fun_b0 fun_record_display fun_grid fun_ini fun_antenna_irf fun_particles fun_mcc fun_zeta fun_fdfd fun_quanbo_cyl)
files=()
for name in "${sources[@]}"; do files+=("$src/$name.f90"); done
flags=(-O2 -fopenmp -fdec-structure -ffree-line-length-none -fallow-argument-mismatch -fbacktrace)
gfortran "${flags[@]}" -J . "${files[@]}" "$MKL_RT" -Wl,-rpath,"$(dirname "$MKL_RT")" -lpthread -lm -ldl -o vasimr
{
    gfortran --version | head -1
    printf 'flags=%s\n' "${flags[*]}"
    sha256sum vasimr "$MKL_RT" "${files[@]}"
} > build.txt
echo "Built $PWD/vasimr"
