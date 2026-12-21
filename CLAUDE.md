# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with
code in this repository.

## Project

ApproxMC is a C++ approximate model counter for CNF formulas with PAC (Probably
Approximately Correct) guarantees. It counts satisfying assignments using
random XOR-based hashing. Provides a C++ library, CLI binary, and Python
bindings (pyapproxmc).

## Build Commands

Out-of-source CMake build (from a `build/` directory inside the repo root):

```bash
cmake -DENABLE_TESTING=ON ..
make -j4
ctest        # run tests
```

Key CMake options:
- `-DENABLE_TESTING=ON` — enables Google Test suite
- `-DBUILD_SHARED_LIBS=OFF` — static linking (default is ON for shared)
- `-DNOZLIB=ON` — disable zlib/gzip support
- `-DSANITIZE=ON` — enable address/UB sanitizers

Requires C++20. Dependencies: CryptoMiniSat5, Arjun, GMP. Optional: Zlib.

## Architecture

- **`src/approxmc.h` / `src/approxmc.cpp`** — Public API. `AppMC` is the facade
  class exposing `count()`, clause/variable management, and configuration.
- **`src/counter.h` / `src/counter.cpp`** — Core `Counter` class implementing
  the approximate counting algorithm (bounded solution counting, XOR hash
  addition, iteration logic).
- **`src/appmcconfig.h`** — Configuration struct (epsilon, delta, seed,
  verbosity, sparse mode).
- **`src/appmc_constants.h` / `.cpp`** — Pre-computed probability tables for
  sparse XOR hashing.
- **`src/main.cpp`** — CLI binary with argument parsing (uses bundled
  `argparse.hpp`).
- **`python/`** — Python bindings via C extension (`pyapproxmc.cpp`).
- **`tests/simpletest.cpp`** — Google Test suite (gtest is a git submodule in
  `tests/gtest`).

The library wraps CryptoMiniSat as the underlying SAT solver and uses Arjun for
sampling set determination. The counting algorithm adds random XOR constraints
and uses binary search over hash counts to estimate the model count.

## Rules

- NEVER disable CryptoMiniSat's XOR recovery (`xor=0`) by default, even if
  benchmarks show a speedup. Many users count problems with XORs in the CNF
  that only ApproxMC can count (Ganak cannot), and those rely on it.

## Python Bindings

```bash
pip install pyapproxmc
```

Or build from source — `setup.py` compiles the C++ sources directly into a
Python extension module.

## Releasing

Release in dependency order: CryptoMiniSat → Arjun → ApproxMC → Ganak. A project
can only pin a release tag that exists, so each waits for the one before it to
be tagged. Every release, of every one of them:
- Pins: every dependency `CMakeLists.txt` fetches from GitHub points at its
  newest release tag (`release/vX.Y.Z`), or at a commit SHA for repos that have
  no releases. Never `master`/`main`: a release must build the same code forever.
- Nix: `nix flake update <inputs>` (outside the sandbox), so `flake.lock` locks
  the same releases as the pins. Commit `flake.lock`.
- Bump the version (`CMakeLists.txt`, and `pyproject.toml` if there is one).
- PR develop → master; wait for ALL CI (Intel macOS, Windows, ARM, wheels, Nix);
  merge; annotated tag `release/vX.Y.Z` on the merge commit, message "<Name> X.Y.Z".
  The tag builds the binaries (`release.yml`) and, where there is a Python
  module, publishes wheels + sdist to PyPI (`python-wheels.yml`). Then replace
  the generated release notes (`gh release edit TAG --notes-file ...`).
- Here: `declare_pinned_deps()` in `CMakeLists.txt` pins cryptominisat, arjun,
  cadical, cadiback, sbva and EvalMaxSAT. Flake inputs: cryptominisat, arjun,
  cadiback, sbva, treedecomp.
