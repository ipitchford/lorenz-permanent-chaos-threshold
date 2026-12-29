# Environment

- A C++17 compiler for a machine with IEEE binary64 arithmetic. `run_all.py` uses `-O3 -fno-fast-math -ffp-contract=off`. No C++ library beyond the standard one is needed for the proof.
- Python 3.9 or later. Only `package/src/second/tight.py` needs a package: python-flint (runs were made with 0.9.0).
- `package/figures/` (NumPy, Matplotlib) and `package/numerical/` (Boost, MPFR) are not part of the proof and are not run by `run_all.py`.
- Complete runs were made on an Apple silicon laptop with macOS (arm64, Apple clang 21) and on Linux (aarch64, Debian, GCC 14.2); see `REPLAY_RECEIPT.md`. The research CI makes the quick selection on GitHub's `ubuntu-24.04` (x86-64).
- Time: about 40 minutes of processor time in all; `--threads N` divides it. The quick selection takes a few minutes, the check of the stored records a few seconds.
- No network access is needed after python-flint is installed. This is not a locked container.

## Platform differences

A run is accepted by exit status 0 and the last line of the driver. The programs prove one-sided inequalities with outward rounding, and the checker compares the printed bounds with the bounds that the paper uses. It does
not compare them digit by digit with the stored records. Printed bounds, numbers of boxes and digests of compiled programs may differ between compilers and processors.
