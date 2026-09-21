#!/bin/bash
# Optional: build the distributed-lucj wheel into a wheelhouse and install from it (offline/cluster installs).
# Normal installs just use `pip install -e .`.   Usage: WHEELHOUSE=/path/to/wheels ./build_wheel.sh
set -euo pipefail
WHEELHOUSE="${WHEELHOUSE:?set WHEELHOUSE to the directory to build wheels into}"
pip wheel . --no-deps -w "$WHEELHOUSE"
pip install --find-links="$WHEELHOUSE" distributed-lucj
