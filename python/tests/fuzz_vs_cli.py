#!/usr/bin/env python3
"""Fuzz pyapproxmc against the approxmc binary.

Usage: fuzz_vs_cli.py [--approxmc BIN] [--module DIR] [-n NUM] [--seed S] [-j JOBS]
"""
import argparse
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from array import array
from collections import Counter as Tally
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
APIS = ["add_clause", "list", "generator", "array-i", "array-l", "array-q"]


def gen_clauses(rnd, nvars):
    def lits(k):
        return [v * rnd.choice((1, -1)) for v in rnd.sample(range(1, nvars + 1), min(k, nvars))]

    clauses = []
    for _ in range(rnd.randint(0, int(nvars * rnd.choice((0.2, 1, 2))))):
        kind = rnd.random()
        if kind < 0.75:
            clauses.append(lits(rnd.choice((1, 2, 2, 3, 3, 3, 4, 8))))
        elif kind < 0.85 and nvars >= 3:
            a, b, c = lits(3)
            clauses += [[a, b, c], [a, -b, -c], [-a, b, -c], [-a, -b, c]]
        elif kind < 0.95 and nvars >= 3:
            out, a, b = lits(3)
            clauses += [[-out, a], [-out, b], [out, -a, -b]]
        elif clauses:
            clauses.append(list(rnd.choice(clauses)))
    # Python only learns about variables from clauses, the CLI from the header
    if not any(abs(l) == nvars for cl in clauses for l in cl):
        clauses.append([nvars] + [l for l in lits(2) if abs(l) != nvars])
    rnd.shuffle(clauses)
    return clauses


def gen_case(rnd):
    nvars = rnd.choice((rnd.randint(1, 10), rnd.randint(5, 30), rnd.randint(20, 100)))
    clauses = gen_clauses(rnd, nvars)
    kind = rnd.random()
    if kind < 0.35:
        proj = None
    elif kind < 0.40:
        proj = []
    elif kind < 0.50:
        proj = list(range(1, nvars + 1))
    else:
        proj = rnd.sample(range(1, nvars + 1), rnd.randint(1, nvars))
    opts = [rnd.randint(0, 2**31), rnd.choice((0.8, 0.8, 0.5, 1.5)), rnd.choice((0.2, 0.2, 0.1))]
    return nvars, clauses, proj, opts, rnd.choice(APIS)


def write_cnf(path, nvars, clauses, proj):
    with open(path, "w") as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        if proj is not None:
            f.write("c p show " + " ".join(map(str, proj + [0])) + "\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl + [0])) + "\n")


def count_one(cnf, seed, epsilon, delta, api):
    from pyapproxmc import Counter
    proj, clauses = None, []
    for line in Path(cnf).read_text().splitlines():
        if line.startswith("c p show"):
            proj = [int(x) for x in line.split()[3:-1]]
        elif not line.startswith("p"):
            clauses.append([int(x) for x in line.split()[:-1]])

    c = Counter(seed=int(seed), epsilon=float(epsilon), delta=float(delta))
    if api == "add_clause":
        for cl in clauses:
            c.add_clause(cl)
    elif api == "list":
        c.add_clauses(clauses)
    elif api == "generator":
        c.add_clauses(iter(cl) for cl in clauses)
    else:
        c.add_clauses(array(api[-1], [l for cl in clauses for l in cl + [0]]))
    print("RESULT", *(c.count() if proj is None else c.count(proj)))


def run(cmd, timeout, env=None):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        return "", "timeout"
    return p.stdout, None if p.returncode == 0 else f"exit code {p.returncode}: {p.stderr[-500:]}"


def run_case(i, args, env, tmp):
    rnd = random.Random(f"{args.seed}-{i}")
    nvars, clauses, proj, (seed, epsilon, delta), api = gen_case(rnd)
    cnf = Path(tmp) / f"fuzz-{args.seed}-{i}.cnf"
    write_cnf(cnf, nvars, clauses, proj)
    cli_cmd = [args.approxmc, "-s", str(seed), "-e", str(epsilon), "-d", str(delta), str(cnf)]
    py_cmd = [sys.executable, __file__, "--count-one", str(cnf), str(seed), str(epsilon), str(delta), api]

    cli_out, cli_err = run(cli_cmd, args.timeout)
    py_out, py_err = run(py_cmd, args.timeout, env)
    if "timeout" in (cli_err, py_err):
        status = "timeout (both)" if cli_err == py_err else "timeout (cli)" if cli_err else "timeout (python)"
        detail = ""
    elif cli_err or py_err:
        status, detail = "CRASH", f"cli: {cli_err}\npython: {py_err}"
    else:
        cells, hashes, mult = map(int, re.findall(r"solutions is: (\d+)\*2\*\*(\d+)\*(\d+)", cli_out)[0])
        py_cells, py_hashes = map(int, re.findall(r"RESULT (\d+) (\d+)", py_out)[0])
        if cells * 2**hashes * mult != py_cells * 2**py_hashes:
            status = "MISMATCH"
        else:
            status = "identical, approximate" if hashes else "identical, exact"
        detail = f"cli: {cells}*2**{hashes}*{mult}   python: {py_cells}*2**{py_hashes}"

    if status in ("MISMATCH", "CRASH"):
        args.out.mkdir(parents=True, exist_ok=True)
        saved = str(shutil.copy(cnf, args.out))
        print(f"{status} case {i}\n{detail}")
        for cmd in (cli_cmd, py_cmd):
            print("  " + " ".join(saved if c == str(cnf) else c for c in cmd))
        sys.stdout.flush()
    cnf.unlink()
    return status


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--approxmc", default=str(ROOT / "build/approxmc"), help="default: %(default)s")
    ap.add_argument("--module", help="directory of the built pyapproxmc .so; default: the installed package")
    ap.add_argument("-n", "--num", type=int, default=1000, help="number of cases; default: %(default)s")
    ap.add_argument("--seed", type=int, default=random.randrange(2**31), help="default: random")
    ap.add_argument("-j", "--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--timeout", type=float, default=20, help="seconds per count; default: %(default)s")
    ap.add_argument("--out", type=Path, default=ROOT / "build/fuzz-python", help="where failing CNFs are saved")
    args = ap.parse_args()

    env = dict(os.environ)
    if args.module:
        env["PYTHONPATH"] = os.path.abspath(args.module)
    info = subprocess.run([sys.executable, "-c", "import pyapproxmc as p; print(p.__file__, p.__version__)"],
                          env=env, capture_output=True, text=True)
    if info.returncode:
        sys.exit(f"cannot import pyapproxmc, use --module or install it:\n{info.stderr}")
    if not os.access(args.approxmc, os.X_OK):
        sys.exit(f"no approxmc binary at {args.approxmc}, use --approxmc")
    print(f"python: {info.stdout.strip()}\ncli:    {args.approxmc}\nseed:   {args.seed}", flush=True)

    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(args.jobs) as pool:
        tally = Tally(pool.map(lambda i: run_case(i, args, env, tmp), range(args.num)))
    for status, num in tally.most_common():
        print(f"{num:7d} {status}")
    sys.exit(1 if tally["MISMATCH"] or tally["CRASH"] else 0)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--count-one"]:
        count_one(*sys.argv[2:])
    else:
        main()
