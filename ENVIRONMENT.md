# Environment

The reference outputs in `expected/` were produced, and the packaged quick and full runs were passed, with:

| Component | Version |
|---|---|
| Python | 3.13.5 |
| python-flint (Arb/FLINT ball arithmetic) | 0.9.0 |
| SymPy | 1.14.0 |
| matplotlib (only for `code/make_figure.py`) | 3.10.8 |
| TeX (only to build the paper) | pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026 |
| Operating system | macOS 27.3, arm64 |
| Machine | Apple M2, 16 GB memory |

Every other import is from the Python standard library (`fractions`, `decimal`, `math`, `argparse`, `json`,
`re`, `os`, `sys`, `time`, `tempfile`, `shutil`, `importlib`, `traceback`).

Run settings fixed by `run.sh`: `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`,
`VECLIB_MAXIMUM_THREADS=1`, `PYTHONDONTWRITEBYTECODE=1`; one process at a time. The interpreter is taken from
the environment variable `PY`.

Precision: the certificates use 1024-bit balls by default (`--prec`); `plus_check.py` part D uses 1600 bits.
The printed digits of the enclosures depend on the precision and on the ball arithmetic library; another
version of python-flint may print different trailing digits of the same certified enclosures, in which case the
comparator reports mismatches although each certificate still passes on its own. The exit statuses recorded in
`STATUS.txt` are the primary result; the line-by-line comparison guards against silent changes.

Interpreter version: `plus_check.py` prints it and the comparator compares it exactly, so under a Python release
other than 3.13.5 line 2 of `control_NCP5.out`, `control_NCP5_plain.out`, `control_NCP6.out`, `plus_check.out`
and `plus_check_plain.out` differs from the reference; every other line must still match.

Measured times (one thread, reference machine) are in `expected/quick/TIMING.txt` and
`expected/full/TIMING.txt`.
