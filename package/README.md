# Verification programs for "Where chaos becomes permanent in the Lorenz equations"

The programs prove the inequalities that the paper takes from computation (the propositions marked "computed", Table 1 and the numbers in Sections 11 and 12). Everything else in the paper is proved by hand. Appendix A of the paper maps each inequality to a file and a function.

| Statement in the paper | Program in `src/` | Records |
|---|---|---|
| Propositions 2.1, 2.4: cycle, stable curve, gap | `crisis/run.cpp` | `crisis18`, `crisis20` |
| Propositions 3.1, 3.2: caps, first returns, entrance and exit at the origin | `crisis/run.cpp` | `crisis18`, `crisis20` |
| Proposition 5.1: capture by the steady states | `crisis/run.cpp` | `crisis18`, `crisis20` |
| The interval (24.057900388010, 24.057900388011) for r* | `second/tight.py` | `second_tight` |
| Proposition 9.2: continuation to r = 24.741 | `range/main.cpp`, `range/ends.cpp` | `cover_*`, `ends_*` |
| Second route: what is used of Propositions 2.1 to 5.1 | `second/*.cpp` | `second_cycle` to `second_sink` |
| Second route: what is used of Proposition 9.2 | `second/range/*.cpp` | `second_range_*` |
| Propositions 11.1, 11.2: r = 24.0578 | `finite/sharp.cpp`, `finite/tight.cpp` | `sharp`, `growth12`, `growth20` |
| Inequalities between numbers | `scalars.py`, `second/inequalities.py`, `second/range/inequalities.py` | `scalars`, `second_inequalities`, `second_range_inequalities` |

## Two routes

The first program (`crisis`, `range`, `finite`) proves the bounds in the form in which the paper prints them, and is the only one that covers r = 24.0578 (Section 11). The second program (`second`) is a separate implementation of everything needed for Theorems A to D. It is the shorter one to read: one integrator in `ball.hpp` and `flow.hpp`, and one short file for each statement. It also gives the better margins on the continuation.

The two programs share no code for arithmetic, integration, events or covers. They share the mathematical reduction: charts, strips, reference curves, cones and the list of inequalities. So their agreement supports the computed propositions and not the arguments in the paper. The second program is an independent recalculation by the producers of the first, not a replication by others.

## Run

Requirements: a C++17 compiler for a machine with IEEE binary64 arithmetic, Python 3.9 or later, and [python-flint](https://pypi.org/project/python-flint/) (used by `second/tight.py` only).

    python3 check_records.py            # check the stored records, a few seconds, nothing recomputed
    python3 run_all.py --quick          # a selection, a few minutes
    python3 run_all.py --threads 2      # everything, about 40 minutes of processor time in all

`CXX=g++ python3 run_all.py` selects the compiler. New files are written to `work/`, or to the directory given with `--out`; an existing directory is never overwritten. The last line of a complete run is `ALL COMPUTATIONS AND CHECKS SUCCEEDED`.

## What success establishes

Each C++ program stops with an error unless its inequalities hold on every box of the region it covers. It then prints the hull of the enclosures. `checks.py` requires, in exact fractions, the bounds quoted in the paper. Some of these are stronger than the ones the C++ program itself enforces; the paper's Appendix A says which. For the continuation these are A > 56, du < 3.6 and exit derivative > 0.25 in the first program, and A > 57.06, du < 3.555 and 0.27149 in the second.

`--quick` omits the sweeps of the continuation, the degree-20 repetition and the long covers of the second program. It proves nothing by itself about the full parameter range.

The programs do not prove the theorems. They supply the hypotheses of the arguments in the paper. They have not been verified formally, and correctness also depends on the compiler and the processor.

## Records

`records/` holds the complete output of one run. Each file begins with the command, a digest of all source files, a digest of the compiled program, the exit status and a digest of the output. Digests of compiled programs depend on the compiler, and CPU times differ between runs.

What the checker tests on a stored record:

- the header, the digest of the output, the exit status, and that all C++ and Python sources are the ones in `src/`
- the number, the order and the form of the lines
- every bound printed there that a statement of the paper uses, for each region separately
- that the numbers of accepted, tried and excluded boxes fit a bisection that starts from the known cover

What it cannot test: whether the output was produced by the program. A record in which numbers have been changed consistently, within the bounds, is accepted. The digest of the compiled program is only compared when `run_all.py` has just compiled it; in a stored record any digest of the right form passes. A new run is the only test of the numbers themselves. Lines that serve only for diagnosis are tested for their form, not their values.

## Controls

`controls.py` makes 116 damaged copies of records and requires that each is rejected: values moved just past a bound (among them the expansion of single bands lowered below the value used for r = 24.0578), box counts that fit no bisection, lines removed, repeated, exchanged or added, headers altered. Four further programs compare different ways of computing the same quantities: `crisis/crosscheck.cpp`, `range/compare.cpp`, `second/controls.cpp` and `second/range/controls.cpp`. The first two and the last must also detect a wrong sign or an excessive bound. The last one also shows that the strip of the continuation is not invariant before it is cut. All checks raise exceptions; none uses `assert`, so they also work under `python3 -O`.

## Arithmetic

The first program uses binary64 intervals; after each operation the ends are moved outwards by one number. Compile without `-ffast-math` and with `-ffp-contract=off`, as `run_all.py` does. The second program uses centres with radii. `second/tight.py` uses Arb balls with 405 bits. Details are in Section 12 and Appendix B of the paper.

## Files

- `run_all.py`, `check_records.py`, `checks.py`, `controls.py`: driver, checker, bounds, controls
- `src/crisis`: near the threshold; `src/range`: continuation; `src/finite`: r = 24.0578; `src/second`: second route, with its continuation in `src/second/range`
- `figures/`: data and script for the figures (NumPy, Matplotlib)
- `numerical/`: floating-point estimates of the mean lifetime (needs Boost and MPFR). They are not part of any proof.
- `SHA256SUMS`: digests of all files

Used so far on:

| System | Compiler | Run |
|---|---|---|
| macOS, arm64, Python 3.14 | Apple clang 21 | all computations; checker and controls run on the finished records |
| macOS, arm64, Python 3.14 | GCC 16.1 | `--quick` |
| Linux (Debian), arm64 (aarch64), Python 3.14.11, python-flint 0.9.0 | GCC 14.2 | all computations, checker and controls in one run |
