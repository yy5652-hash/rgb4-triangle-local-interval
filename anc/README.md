# Ancillary files: RGB4 local model on [21/sqrt(562), u0]

These programs check Theorem 1 of `PAPER_rgb4.tex` (30 November 2026): for every
u in [21/sqrt(562), u0], u0 = sqrt(x0), 4 x0^3 + 9 x0 - 9 = 0 (u0 = 0.8860040989...),
the RGB4 triangle-network distribution has a triangle-local model with three i.i.d.
seven-state sources and deterministic responses (Table 1 of the paper).

| File | What it checks | Method |
|---|---|---|
| `check_witness_field.py` | all 64 ordered outputs at u = 21/sqrt(562); positivity of all weights; mirror qubit order; two altered models rejected | exact arithmetic with Python `Fraction` in Q(sqrt 562) and in the tower Q(3^(1/3))(sqrt Delta); rigorous rational interval signs; no CAS |
| `check_interval_symbolic.py` | the 64 identities for every u (ideal membership, Groebner basis over Q); rational bounds for admissibility on [1-u0^2, 121/562]; closed forms, minimal polynomials; the u0 vs u0^2 formula remark | SymPy 1.14.0, exact |
| `check_numeric_crosscheck.py` | sanity check only: six-qubit state vector vs model at u0, midpoint, witness; T < 0 just above u0 | mpmath, 60 digits |
| `out/*.txt` | recorded outputs | |
| `run_all.sh` | verifies `SHA256SUMS`, runs the three programs, compares with `out/` | |

Run (any Python >= 3.9 with sympy and mpmath; recorded with Python 3.12, sympy 1.14.0, mpmath 1.3.0, macOS arm64):

    OMP_NUM_THREADS=1 sh run_all.sh /path/to/python

Total run time is about one second; memory use is small.

Conventions: source i joins parties i and i+1 (mod 3) and emits (|01>+|10>)/sqrt2; party i
measures (qubit from source i-1, qubit from source i) in the basis |00>, u|01>+v|10>,
v|01>-u|10>, |11>, with v = sqrt(1-u^2). The reversed qubit order is also checked.

These programs were written by Claude (Anthropic, Claude Opus 5.5 in Claude Code) for this
note; they do not import the scripts of the earlier working record. They are AI-written
and AI-run checks, not human peer review.
