set -eu
cd "$(dirname "$0")"
export py=${SCIENTIFIC_PYTHON:-$HOME/.codex/tools/scientific-python/bin/python} PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD/tmp"
mkdir -p tmp
"$py" ../phase111/build.py
c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math -I. -I../phase101 tmp/solver.cpp -o tmp/run
c++ -std=c++17 -O3 -fPIC -shared ../phase113/filter.cpp -o tmp/filter.so
"$py" controls.py
"$py" witness.py
"$py" test_critical.py
"$py" run_interval.py
