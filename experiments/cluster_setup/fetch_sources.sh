# Login node, light only: fetch sources and wheels (compute nodes have no internet). Usage: fetch_sources.sh <base>
set -e
BASE=$1; cd $BASE
module load StdEnv/2023 python/3.11
[ -d fulqrum ] || git clone -q https://github.com/qiskit-community/fulqrum.git
(cd fulqrum && git checkout -q 433456c && git submodule update --init -q 2>/dev/null || true)
mkdir -p wheels
pip download -q --no-deps -d wheels -r req_dlucj.txt 2>&1 | tail -3
ls wheels | wc -l
