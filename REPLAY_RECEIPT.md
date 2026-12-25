# Release replay

The frozen candidate package (204 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files, before the release was assembled. `run.sh` writes only to `out/MODE/` inside the extraction; the replay
never ran in the repository tree.

The released files differ from the replayed bytes only as follows. Added: this receipt, `RESEARCH_GATES.json`,
`requirements.txt` and `.github/workflows/verify.yml`; `README.md` (Layout and Requirements) and `AI_INDEX.md` (Where
things are) name them. `README.md` (How to rerun) and `ENVIRONMENT.md` gained a sentence each: `plus_check.py`
prints the interpreter version, the comparator compares that line exactly, and under a Python release other than
3.13.5 five lines differ. At publication a short "Data and code availability" section giving the version, the DOI and
the address of the GitHub repository was added to `paper/main.tex` before the references, and
`paper/implosion-nondegeneracy-condition.pdf` was rebuilt from that source with three passes of `pdflatex` (pdfTeX
1.40.29, 41 pages); only its last two pages changed. `README.md` gained a citation section with the version and the
DOI, `AI_INDEX.md` and `CLAIM_BINDING.md` a line with the version and the DOI, and `CITATION.cff` and `.zenodo.json`
the DOI, the release date and the repository and page addresses. `SHA256SUMS` (every file except itself) and
`MANIFEST.sha256` (every file except itself and `SHA256SUMS`) were regenerated. No program, run script or reference
output changed: every file of `code/` and `expected/` and `run.sh`, `run_quick.sh` and `run_full.sh` are
byte-identical to the replayed files.

- Replayed ZIP (205 files): SHA-256 `8fa9ea6972499bf0c3147c4ce1bbd4239236679e8ce5422648bf9f02974293db`.
- Started 2026-12-25T10:19:42Z; ended 2026-12-25T10:48:20Z (UTC).
- Machine: Apple M2, 8 cores, 16 GB, macOS 27.3; 1-minute load average 8.85 at the start (other jobs were running).
- Interpreter: `python --version` printed `Python 3.13.5` (CPython); python-flint 0.9.0, SymPy 1.14.0, mpmath 1.3.0.
- Threads: `run.sh` runs one step at a time; the OpenMP, OpenBLAS, MKL, vecLib and NumExpr thread counts were set to 1.
- Command: `PY=<that interpreter> ./run.sh full`, in the extraction.

## Results

1. `SHA256SUMS` matched all 204 listed files before the run (`shasum -a 256 -c` exit 0).
2. `./run.sh full` exited 0 after 1717.7 s of wall time (1718 s by its own clock; 1697 s at the freeze) and printed
   `RUN (full): PASS -- every step ended as expected, the comparator controls passed and the outputs match
   expected/full`. All 81 steps ended with their expected exit status (`STATUS.txt` equal to
   `expected/full/STATUS.txt`, 81 lines), the comparator's 2 positive and 8 negative controls behaved as required
   (`comparator controls failed: 0 of 10`), and `files compared: 82   mismatching lines: 0   missing files: 0`. The
   largest resident set reported by `/usr/bin/time -l` was 0.18 GB.
3. None of the 14 Python files of the package contains an `assert` statement, so no check can be disabled by
   `python -O`.
4. The run changed no file of the extraction outside `out/`: the hashes of all 205 files were identical before and
   after it.

## Other runs

Before anything was pushed to GitHub, the steps of the research CI (`.github/workflows/verify.yml`: install of the
pinned wheels with `--only-binary=:all:`, `sha256sum -c --strict SHA256SUMS`, then `PY=python ./run.sh quick` on a
`git archive HEAD` export) were run in containers on the same Mac.

- With CPython 3.13.18 (`python:3.13-slim`, Debian 13) on Linux arm64, and on x86-64 under emulation, with
  python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0 from their manylinux wheels, every step ended with its expected
  exit status and the comparator controls passed, but the comparison reported 5 mismatching lines: line 2 of
  `control_NCP5.out`, `control_NCP5_plain.out`, `control_NCP6.out`, `plus_check.out` and `plus_check_plain.out`,
  where `plus_check.py` prints the interpreter version (`python 3.13.18` in place of `python 3.13.5`). Every other
  line, including every label, threshold and enclosure end point, was identical on both architectures.
- The workflow therefore pins CPython 3.13.5, the interpreter of the reference outputs, and `README.md` and
  `ENVIRONMENT.md` state the fact.
- On a commit that differed from the released tree only in that this receipt and `RESEARCH_GATES.json` were not yet
  added (so the two checksum files differ) and that the workflow file gave the same install command on one line, the
  same steps with CPython 3.13.5 (`python:3.13.5-slim`, Debian 12) passed on
  Linux arm64 (246 s) and on x86-64 under emulation (511 s): `sha256sum -c --strict` reported every line OK,
  `files compared: 52   mismatching lines: 0   missing files: 0` and `RUN (quick): PASS`. `./run.sh quick` with
  CPython 3.13.5 on macOS, on a fresh export of the same commit, passed as well (223 s).

This is a replay by the producer, not an independent reproduction.
