#!/usr/bin/env python3
"""Compile the programs, run them, and check the records they write.

    python3 run_all.py            every computation used in the paper
    python3 run_all.py --quick    a selection taking a few minutes. It does not prove the theorems.

Options: --threads N (default 1), --out DIRECTORY (must not exist, default work/full or work/quick).
The compiler is taken from the environment variable CXX (default c++).
"""
import argparse
import os
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.dont_write_bytecode = True
import checks
import controls

FLAGS = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-fno-fast-math", "-ffp-contract=off"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    checks.check_plan()
    print(f"{checks.check_files()} files agree with SHA256SUMS", flush=True)

    out = (a.out or checks.ROOT / "work" / ("quick" if a.quick else "full")).resolve()
    checks.need(not out.exists(), f"{out} exists. Choose another directory with --out.")
    for d in ("bin", "records", "tmp"):
        (out / d).mkdir(parents=True)
    env = dict(os.environ, TMPDIR=str(out / "tmp"), PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", LC_ALL="C")
    plan = checks.plan()
    names = checks.QUICK if a.quick else list(plan)
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    print(subprocess.run([*cxx, "--version"], capture_output=True, text=True, check=True).stdout.split("\n")[0], flush=True)

    def build(program):
        source, extra = checks.PROGRAMS[program]
        exe = out / "bin" / program
        p = subprocess.run([*cxx, *FLAGS, *extra, str(checks.SRC / source), "-o", str(exe)], env=env,
                           capture_output=True, text=True)
        checks.need(p.returncode == 0, f"{program} does not compile\n{p.stderr}")
        return program, checks.digest(exe.read_bytes())

    def job(name):
        program, args = plan[name]
        if program.endswith(".py"):
            source = checks.SRC / program
            command, exe, cwd = [sys.executable, "-B", source.name], digests[program], source.parent
        else:
            command, exe, cwd = [str(out / "bin" / program)], digests[program], out / "tmp"
        t = time.time()
        p = subprocess.run([*command, *map(str, args)], cwd=cwd, env=env, capture_output=True, text=True)
        checks.write_record(out / "records" / (name + ".txt"), name, program, args, exe, p.returncode, p.stdout)
        checks.need(p.returncode == 0, f"{name} failed with status {p.returncode}\n{p.stderr[-2000:]}")
        print(f"  {name:28} {time.time() - t:8.1f} s", flush=True)

    with ThreadPoolExecutor(max(1, a.threads)) as pool:
        used = sorted({plan[n][0] for n in names})
        digests = dict(pool.map(build, [p for p in used if not p.endswith(".py")]))
        digests.update({p: checks.digest((checks.SRC / p).read_bytes()) for p in used if p.endswith(".py")})
        print(f"{len(used)} programs ready, {len(names)} computations", flush=True)
        list(pool.map(job, names))

    for k, v in checks.check_all(out / "records", names, digests).items():
        if v:
            print(f"{v:8} boxes: {k}")
    print(f"{controls.run(out / 'records', names)} damaged records rejected")
    if a.quick:
        print("QUICK SELECTION SUCCEEDED. This selection does not prove the theorems.")
    else:
        print("ALL COMPUTATIONS AND CHECKS SUCCEEDED")


if __name__ == "__main__":
    try:
        main()
    except (checks.Rejected, subprocess.CalledProcessError, OSError) as e:
        sys.exit(f"FAILED: {e}")
