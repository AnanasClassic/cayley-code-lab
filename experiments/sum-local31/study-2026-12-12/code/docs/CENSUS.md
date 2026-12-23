# Low-weight words in five quasi-cyclic codes

All five inputs are from K. Kumar, [Candidate binary linear codes](https://generalised.si/research/candidate-binary-codes), GSI-R-0017, 16 November 2026. We use numerical generators, with first block the identity. The values in generators.json specify the complete matrices and give URL and SHA-256 for each original JSON file. The programs in this archive are separate implementations. The codes and their distance claims are due to Kumar. No claim is made about priority of the additional counts.

## Running

Python 3.10+ suffices for an offline audit. Keep assertions enabled.

    python3 verify.py

This checks file digests, reconstructs the original generators and H, checks both sets of recorded enumeration logs and all reported orbits, and computes ranks and automorphism group bounds again. It checks all completed branch counts and final sets. Logs alone do not prove that a program executed every iteration correctly. To repeat the actual exhaustive enumerations, use a C++17 compiler (GCC or Clang on a 64-bit Unix-like system).

    python3 verify.py --small --full

The full command builds five programs in a temporary directory, enumerates the words again using two methods, checks a small exhaustive test suite and compares the recomputed tables. Each method uses one CPU thread. Expect several minutes including compilation, possibly more on older processors. The longest single loop checks tens of billions of block messages. Run from a locally extracted copy. Use --cxx clang++ if required. The compact generator may optionally be compared directly to a directory of original JSON files with --original DIRECTORY. Nothing is downloaded or uploaded by the verification script.

## Reading the results

* tables/kumar-results.csv and kumar-adjacent.csv give the minimum weight and the next nonempty weight, with both multiplicities.
* kumar-affine.csv gives one message per orbit of the shift and multiplier. kumar-rotations.csv gives one per cyclic orbit and the full support. In these files bit zero is the first position and message labels are hexadecimal, without a prefix. Explicit support positions are one-based. kumar-both.csv lists both weights.
* kumar-group.csv and kumar-extra-group.csv give point-stabilizer bounds on the full permutation group. The extra rows refer to parity extensions and even subcodes. The augmented rank is computed by adjoining a column of ones to the matrix of minimum words.
* kumar-runs.csv and kumar-times.csv give individual runs and summaries. The comparator anchored uses the published anchor principle with our own counting kernel. All settings except proof also count the minimum words. Results are from the same user-space binary with the exception of the explicitly labelled scalar build. The 180-second ceiling is counted as 180 seconds for unfinished runs. Timings are descriptive, do not mix these five fixed codes with the independent panel.
* The C++ pair blockwave.cpp and spectrum.cpp uses the first lightest block and a cyclic prefix test, with modes for controlled comparisons. The gap programs start from the published generator polynomials and independently use a longest zero run. The separate Python checks use integer arithmetic. The first pair takes H. The gap programs receive the verification threshold as well.
* Software has been checked on small inputs including short rotation orbits. A full replay needs 64-bit support, the usual GCC or Clang builtins and unsigned 128-bit integers. All inputs in this archive are small enough for the native counters. These specialized programs assume 2 to 6 contiguous simultaneous cyclic information blocks of equal length up to 64. The independent gap checker handles 3 or 4 blocks of length below 64.

The included log data and analysis support research verification. No third-party solver, model or linked library is distributed.
## Theory and controlled comparisons

The working paper is cyclic-census.pdf. The LaTeX entry point is tex/census.tex and uses XeLaTeX with Libertinus, Source Sans 3 and Latin Modern fonts. All files for the exact enumerations use only the Python standard library and C++17.

The default audit also runs orbitcost.py. It checks the integer identities, computes exact class spectra from the factors of X^m+1, compares all small instances to direct enumeration, and reconstructs tables/kumar-cost.csv. The column affine_parity is an idealized count for the larger group, not a time estimate. The fixed-target results and adaptive timings are separate.

    python3 verify.py --panels

The optional analyses of the two synthetic experiments require NumPy (tested with 2.5.5). The command rechecks each trajectory, compressed logs, answers, completed layers, work counters and tables. It can be combined with --small --full. These flags compile and execute five programs, including the additional control binary. No external data or cluster access is needed to audit the recorded runs. The CSV files are unchanged by this command.

The protocol documents in docs are in Russian. Data designate the first panel by cisgrid and the second by credit. For the latter, the last digit of each method selects the increment applied to the bound in block j, using indices from zero. The values 0, 1, 2 and 3 select zero, j, 2j and twice ceil(j/2), respectively. The two panels use separate draws for every family. The three strides per matrix are dependent replicates. The two prerecords of hashes are local records, with no external registration.

Timing drivers are supplied as a record of the environment. The .sh launchers expect a Linux Slurm allocation, a Python interpreter at the path given in the script and GCC on x86-64. The main sources can also be run locally in a separate directory. For example, inside a fresh copy of the archive,

    c++ -std=c++17 -O3 -march=native credit.cpp -o test-credit
    ./test-credit inputs/kumar111.txt 2 2 3 1 1 0 1234 300 0

The file contains one binary string per parity-check row, with no header. Positional arguments select the cyclic prefix rule, the increment 2j, up to three tabulated positions, counting, unit stride, forward order, random seed, time allowance in seconds and a default clock origin. The final line beginning with R gives the status, n, k, lower and upper weights, number of patterns, batches, elapsed seconds, number of minimum words, number of shift orbits and number of hits. The last three fields are present on completion. The example should give distance 27 and 4292 words.
