# Source this to put the local toolchain on PATH.
#   source env/activate.sh
_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export VIRDET_ROOT="$_ROOT"
export PATH="$_ROOT/bin:$PATH"
# python deps live in the project venv
if [ -f "$_ROOT/.venv/bin/activate" ]; then
  # shellcheck disable=SC1091
  source "$_ROOT/.venv/bin/activate"
fi
export PYTHONPATH="$_ROOT/src:${PYTHONPATH:-}"
echo "virdet env: root=$VIRDET_ROOT"
echo "  minimap2: $(command -v minimap2 || echo MISSING)"
echo "  mmseqs:   $(command -v mmseqs || echo MISSING)"
