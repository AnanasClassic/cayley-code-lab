# Controlled stopping for binary linear codes

This package accompanies risk.pdf. Work from the unpacked risk directory. Python 3.12 with NumPy and a C++17 compiler on Linux or macOS suffice for verification. The solver itself uses the standard libraries. Do not enable Python assertion removal.

    python3 verify.py
    python3 verify.py --full

The first command checks SHA256SUMS and the frozen protocol. The second regenerates all 360 inputs and their independent ground truth, checks all 14,400 trajectories and rank-changing witnesses, recomputes all four CSVs, runs the finite mathematical tests, builds the two C++ checks and the solver, and exercises the Python driver. It does not time the whole experiment again. Lists of candidates omitted from a timing log are not reconstructed for large tests. The small exhaustive tests instead check the enumerators directly. Set CXX to the compiler executable if needed.

## One input

Use a nonempty rectangular file of binary rows without separators, at most 1024 columns, first character in column 1. Redundant rows are allowed. A zero-dimensional search space is rejected.

    c++ -std=c++17 -O3 -march=native separate.cpp -o separate
    python3 certify.py inputs/assurehold1000.txt --exe ./separate --space kernel --goal minimum --D 8 --pack pick --seed 10 --log --output example.json

The example has distance 8. The search target here is the kernel. For the different task of recovering a basis of all words up to a cutoff use --goal span. The option --space row chooses row space instead. Quotient skipping via --skip 2 applies only to span. The higher cost can exceed the gain. Use --goal profile for joint spans at all weights through D.

## Interpretation

* best and columns_1based report a verified nonzero word or no word through D. No inference of optimality follows from an upper bound alone.
* In minimum mode lower is the lower confidence endpoint. exact_lower is the deterministic endpoint. Only matching deterministic lower and upper bounds give an exact distance. A lower bound of D+1 settles the cutoff, not the value above D.
* The risk bound in the paper assumes new conditionally uniform random permutations. With fixed numeric seeds the runs are reproducibility experiments. Without --seed the executable uses the implementation of std::random_device supplied by the platform. This does not certify its randomness. A separate risk budget is needed for simultaneous claims over independent inputs or methods.
* The stopping risk is charged to a single run, including decisions based on its intermediate outcomes. The experiment used 1/100000 per run. A limit can leave a partial result. Read the bounds even when the program exits successfully.

## Reproduction files

The local pre-test plan is docs/ASSUREHOLD.md with checksums in docs/ASSUREHOLD.sha256. It was not externally registered. The inputs and provenance are in inputs/ and assurehold.json. The randomized order is in results/assurehold/plan.json. Each numbered gzip file holds all methods for that input and seed. Tables report a capped elapsed cost, averaging three starts per input before inference. The original Slurm job script assure.sh depends on the authors' machine configuration. Adapt the Python executable and scheduler to rerun on another system and work in a separate copy without the old numbered outputs. The independent audit above needs no scheduler.

Typeset the manuscript from tex/ with two passes of XeLaTeX. The supplied paper PDF matches the separately distributed risk.pdf.
