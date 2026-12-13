#!/bin/sh
# run_meta.sh RUN_DIR -- write RUN_DIR/meta.txt for reproducibility (rule R6):
# git commit (and whether the tree had uncommitted changes), compiler, flags, library versions.
set -eu
dir=${1:?usage: run_meta.sh RUN_DIR}
here=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$dir"
{
    echo "date:      $(date -Iseconds)"
    echo "commit:    $(git -C "$here" rev-parse --verify -q HEAD || echo none)"
    if [ -n "$(git -C "$here" status --porcelain 2>/dev/null)" ]; then
        echo "tree:      DIRTY (uncommitted changes)"
    else
        echo "tree:      clean"
    fi
    echo "compiler:  $(gcc --version | head -n 1)"
    echo "cflags:    $(make -s -C "$here" --no-print-directory -f Makefile -f - print-cflags <<'EOF'
print-cflags: ; @echo $(CFLAGS)
EOF
)"
    echo "lapacke:   $(pkg-config --modversion lapacke) (OpenBLAS)"
    echo "fftw3:     $(pkg-config --modversion fftw3)"
    echo "threads:   OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-unset} OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset}"
    echo "cpu:       $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
} > "$dir/meta.txt"
echo "wrote $dir/meta.txt"
