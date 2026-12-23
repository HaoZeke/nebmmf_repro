#!/usr/bin/env bash
# Build NWChem from a commit or branch of nwchemgit/nwchem in subrepos/nwchem.
#
#   pixi run -e eon mknwchem              # the commit pinned in pixi.toml
#   ./scripts/build_nwchem.sh <commit>    # inside `pixi shell -e eon`
#
# Compilers, MPI and CMake come from the environment. NWChem downloads and
# builds OpenBLAS, ScaLAPACK and Global Arrays itself. JOBS limits the number of
# compile processes, which is the number of available cores by default.
set -euo pipefail

if [ $# -ne 1 ]; then
    echo "Usage: $0 <commit or branch>" >&2
    exit 2
fi
ref=$1

REPO_URL="https://github.com/nwchemgit/nwchem"
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
JOBS=${JOBS:-$(nproc)}

export NWCHEM_TOP="$ROOT/subrepos/nwchem"
export NWCHEM_TARGET=LINUX64
export NWCHEM_MODULES=all
# MPI, with the progress-rank runtime of ComEx.
export USE_MPI=1
export USE_MPIF=1
export USE_MPIF4=1
export ARMCI_NETWORK=MPI-PR
# BLAS, LAPACK and ScaLAPACK, all with 64-bit integers.
export BUILD_OPENBLAS=1
export BUILD_SCALAPACK=1
export USE_SCALAPACK=1
export BLAS_SIZE=8
export SCALAPACK_SIZE=8

for tool in git make cmake mpif90 mpicc; do
    command -v "$tool" >/dev/null ||
        { echo "$tool not found; run this in the eon environment: pixi run -e eon mknwchem" >&2; exit 1; }
done

# One commit is enough, and it can be fetched by its hash.
if [ ! -d "$NWCHEM_TOP/.git" ]; then
    git init --quiet "$NWCHEM_TOP"
    git -C "$NWCHEM_TOP" remote add origin "$REPO_URL"
fi
git -C "$NWCHEM_TOP" fetch --depth 1 origin "$ref"
git -C "$NWCHEM_TOP" checkout --detach FETCH_HEAD

make -C "$NWCHEM_TOP/src" nwchem_config
make -C "$NWCHEM_TOP/src" -j"$JOBS"

nwchem="$NWCHEM_TOP/bin/$NWCHEM_TARGET/nwchem"
[ -x "$nwchem" ] || { echo "make ended without $nwchem" >&2; exit 1; }
echo "Built $nwchem"
echo "Before running it: export NWCHEM_BASIS_LIBRARY=$NWCHEM_TOP/src/basis/libraries/"
