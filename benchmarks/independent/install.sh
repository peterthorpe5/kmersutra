#!/usr/bin/env bash
# Create a dedicated CPU environment. Run on a networked Linux node.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
prefix="${KS_ENV:-$HOME/.conda/envs/ks-independent-v1}"
while (($#)); do
    case "$1" in
        --prefix) prefix="${2:?Missing prefix}"; shift 2 ;;
        --help) echo "bash install.sh [--prefix /absolute/environment]"; exit 0 ;;
        *) echo "Unknown argument $1" >&2; exit 2 ;;
    esac
done
[[ "$(uname -sm)" == "Linux x86_64" ]] || { echo "Use a Linux x86_64 cluster node" >&2; exit 2; }
[[ "$prefix" = /* && "$prefix" != *[[:space:]]* ]] || { echo "Use an absolute prefix without spaces" >&2; exit 2; }
if [[ ! -x "$prefix/bin/python" ]]; then
    if command -v mamba >/dev/null; then
        mamba create --prefix "$prefix" --file "$here/linux-64.lock" --yes
    elif command -v micromamba >/dev/null; then
        micromamba create --prefix "$prefix" --file "$here/linux-64.lock" --yes
    else
        conda create --prefix "$prefix" --file "$here/linux-64.lock" --yes
    fi
elif [[ ! -f "$prefix/conda-meta/history" || ! -x "$prefix/bin/krakenuniq" ]]; then
    echo "Refusing to install over an unrelated environment at $prefix" >&2
    exit 2
fi
export PATH="$prefix/bin:$PATH" PYTHONNOUSERSITE=1
unset PYTHONPATH
python -m pip install --extra-index-url https://download.pytorch.org/whl/cpu 'torch==2.6.0+cpu'
python -m pip install 'alive-progress==3.3.0' 'legacy-cgi==2.6.4'
python -m pip install --no-deps \
  'https://codeload.github.com/peterthorpe5/kmersutra/zip/bd6c2d6b841eb590faca32a4d5d565821c0937bc#sha256=0be25c0c9353aeb21328324cac2f7529573a5788b38476812656a96264e0c572' \
  'https://codeload.github.com/matnguyen/perseus/zip/7d0ad344eedba41be7a0dbcd3d27904b0a5f3fb3#sha256=ad76e5137dfd11dcac41547078a81489e29abfc809e42d97c0db3465dceff81c'
python -m pip check
cd "$here"
python -m unittest discover -s tests
printf 'Installation ready in %s\n' "$prefix"
