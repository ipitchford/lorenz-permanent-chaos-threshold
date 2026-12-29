# Replay receipt

All runs were made by the producer. They are not an independent reproduction.

| Run | System | Result |
|---|---|---|
| Complete run whose output is stored in `package/records/` | macOS, arm64, Python 3.14, Apple clang 21 | all 48 computations; the checker and the controls accept the finished records |
| Complete run of `run_all.py` before publication | Linux (Debian), aarch64, CPython 3.14.11, GCC 14.2, python-flint 0.9.0 | `ALL COMPUTATIONS AND CHECKS SUCCEEDED`, exit status 0 |
| `check_records.py` and `run_all.py --quick` on the files unpacked from the ZIP of version 0.1.0-candidate, in which `package/` is identical to the folder here | macOS, arm64, CPython 3.14.7 | made before that version was published; the result is in its release notes on GitHub |
| Digests, `check_records.py` and `run_all.py --quick` by the research CI | Linux, x86-64, CPython 3.14 | on every push |

The Linux run was made on the final programs, records and data, before the sentence in `package/README.md` about Linux was changed (see `PROVENANCE.md`).
