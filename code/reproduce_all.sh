#!/usr/bin/env bash
# Optional first argument sets the result directory, relative to the caller.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -gt 0 ]]; then
    exec python "$HERE/run_all.py" --outdir "$1"
fi
exec python "$HERE/run_all.py"
