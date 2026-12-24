Reproducing attainable excursion counts, v23

Keep the sibling directories together. In a clean copy of the data archive run
shasum -a 256 -c SHA256SUMS.txt
sh phase124/reproduce.sh

The second command regenerates local tables and samples. Use a POSIX shell,
cmp, c++ with C++17 and signed 128-bit integers, and Python at
$HOME/.codex/tools/scientific-python/bin/python. For another installation,
set SCIENTIFIC_PYTHON to its absolute executable. Test environment:
macOS arm64, Python 3.14.8, NumPy 2.5.5, pytest 9.2.0. Optional redrawing
with figures.py from phase124 requires Matplotlib and Arial (not distributed).
Numerical tests need neither network access nor the manuscript.

Inputs in phase111/cases.csv, stress_cases.csv and local.csv specify 24 regular,
8 perturbed and 16 targeted cases. A,Q give the left state, K,B and Kr,Br
specify stiffness and reference area on each side, T sets the period, amp and
release scale the forcing. All variables are dimensionless.
The build assembles the experiment under tmp from the sibling source folders.
stress.csv records two-gap enumeration. controls.csv and anchors.csv compare
count bounds at spacing 2^(-b). paths.csv, turns.csv and samples.npz describe
realizations for L15 and L16. critical.csv and interval.csv contain thresholds.
The expected directory stores fixed comparison tables. Byte comparison is
strict. Investigate platform differences before interpreting results.
Timing tables are archived measurements, not equality targets. Repeat timings
separately using cost.py and long_cost.py after reconstruction. The filter
benchmark scripts reside in phase113. All results concern numerical records.
