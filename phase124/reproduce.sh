set -eu
cd "$(dirname "$0")"
export py="${SCIENTIFIC_PYTHON:-$HOME/.codex/tools/scientific-python/bin/python}" PYTHONDONTWRITEBYTECODE=1
mkdir -p tmp
export TMPDIR="$PWD/tmp"
"$py" -m pytest -q -p no:cacheprovider test_interval.py test_critical.py
"$py" stress.py
sh run_controls.sh
"$py" verify_paths.py
for file in stress controls anchors critical interval paths; do cmp "$file.csv" "expected/$file.csv"; done
echo "Matched six archived tables."
