# Attainable excursion counts under asymmetric rate bounds

Software and numerical data by Ling Qiu, Yu Zhang and Sisi Xu.

Given interval observations and separate bounds on rise and fall, which
excursion counts can one continuous signal realize? Each visit reaches
a positive threshold a. A second visit requires a reset strictly below −a.
This repository computes the count range and determines whether a limiting
threshold is attained. The tube-flow examples describe numerical records.
They do not certify transitions in the continuum solution.

## Reproduce the results

Start in the root of a fresh checkout. The test script regenerates working
tables and samples. Keep the sibling directories together.

    shasum -a 256 -c SHA256SUMS.txt
    export SCIENTIFIC_PYTHON="$(command -v python3)"
    sh phase124/reproduce.sh

Use a Python environment with NumPy and pytest, a C++17 compiler supporting
signed 128-bit integers and a POSIX shell. Tested on macOS arm64 with Python
3.14.8, NumPy 2.5.5 and pytest 9.2.0. To redraw the figures, install
Matplotlib and Arial separately and run figures.py from phase124 after
reproduction. See [the data guide](phase124/README.txt) for column meanings.

## Checks and entry points

- [Exact count bounds](phase112/exact.py) and [integer filter](phase113/filter.cpp).
- [Point thresholds](phase124/critical.py) and [interval thresholds](phase124/interval_cut.py).
- [Independent elimination](phase124/test_interval.py) and [two-gap checks](phase124/stress.py)
  covering 54,864 threshold decisions.
- [Observation comparisons](phase124/controls.py) on 48 numerical tube-flow records.
- [Archived targets](phase124/expected) for six bytewise comparisons.
  Timing tables are historical measurements and are excluded from equality tests.

## Citation and licensing

Cite Ling Qiu, Yu Zhang and Sisi Xu, *Attainable excursion counts under
asymmetric rate bounds with an application to sonic transitions*, software
and numerical data, version v1.0.0. Use the archived version DOI when available.

[Software](LICENSE) is distributed under MIT. [CSV and NPZ data](LICENSE-DATA.md)
are distributed separately under CC BY 4.0.
