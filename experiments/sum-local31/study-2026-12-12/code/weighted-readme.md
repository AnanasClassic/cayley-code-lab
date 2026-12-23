# Information sets with local dependencies in minimum-weight search

The draft in weighted.pdf describes experiments and proofs. This archive contains the five test panels and their development data, C++17 sources, independent Python checks, all improving words and summary tables. No worker binaries are needed. All panel inputs are synthetic binary parity-check matrices. The short fixed-input calculation also uses the matrix AJ_95. Its data license is in source/Webster-data-LICENSE.

## Checking the results

Use a POSIX system with Python 3.12 and NumPy. The checks were tested with NumPy 2.5.5. Run from this directory. Leave Python assertions enabled. The full audit also requires a C++17 compiler and a temporary directory that supports symlinks.

```sh
python3 verify.py
python3 verify.py --full
```

The default command checks file and protocol hashes, matrix ranks, reduced row echelon forms, the execution plan, thread assignments, every reported support and every stated weight. The full command also rebuilds the tables and parameter choices in a temporary directory. It checks the small exact calculations and compiles an independent test of the projection code. It reads recorded trajectories and need not repeat the large experiment. On a different processor or NumPy release tiny differences in bootstrap quantiles are possible.

## Repeating measurements

```sh
python3 repeat.py protecthold 0 --list
python3 repeat.py protecthold 0 --arm 0 --bases 4
python3 repeat.py costhold 0 --arm 0
```

The two indices refer to the zero-based group and arm in results/PANEL/plan.json. The script compiles into a fresh temporary directory. Omitting the arm runs the full group in its recorded order. The optional basis override is for debugging. It changes the search budget. Elapsed-time results depend on the machine, compiler and load. On Linux the script uses the first permitted logical CPU. Timed runs include process startup and all input-specific work. Validation outside the solver is separate. At a wall deadline the score uses just the improvements logged by the deadline, even when the solver continues to a work quota.

## Panels

| Group | Matrices | Starts | Arms | Seconds | Purpose |
| --- | ---: | ---: | ---: | ---: | --- |
| bundledev | 65 | 2 | 68 | 0.65 | Tune repeated positions |
| bundlehold | 192 | 3 | 19 | 3 | Fix repeated positions |
| guardhold | 270 | 3 | 14 | 1.5 | Protect words near repetitions |
| localdev | 78 | 2 | 76 | 0.72 | Tune the local search |
| localhold | 234 | 3 | 29 | 3 | Choose information positions |
| costdev | 78 | 2 | 96 | 0.72 | Tune record selection on the same development cases |
| costhold | 288 | 3 | 30 | 2.5 | Choose records at fixed list size |
| protecthold | 360 | 3 | 22 | 1.75 | Delete an independent set in the local closure |

There are 127,994 trajectories. They are paired within groups and are not independent statistical observations. Test comparisons use matrices as units. Each file in results/PANEL ending in json.gz gives one matrix and seed block. Events are triples of time, weight and one-based support. Matrix files in inputs have one check per line, in the same coordinate order as the supports. The main comparisons are in tables/PANEL-primary.csv. The protocol files in docs are local records, without external registration. The code names and exact options are in the corresponding plan scripts. The PDF sources in tex require XeLaTeX with Libertinus, Source Sans 3 and Latin Modern fonts.

The calculated weights on the large panels are upper bounds. An inserted word is a test target, and a complete local enumeration is a certificate for that restricted set only. The distribution of insertions strongly affects the relative performance of the methods.
