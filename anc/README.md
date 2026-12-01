# RGB4 v2 reproducibility

The [verification report](../REPORT.md) maps the results to replay commands and to the relevant lines of recorded output. [REPLAY.tsv](REPLAY.tsv) lists all commands and their recorded elapsed times in seconds. The proof of unrestricted nonlocality and its inflation appendix in the [manuscript](../PAPER_rgb4.pdf) explain how the certificates fit together.

## Certificate index

All entries are arguments to `bash run_check.sh`.

| Result | Replay arguments |
| --- | --- |
| Theorem 1, seven-state witness and closed interval | `check_witness_field`, `check_interval_symbolic` |
| Theorem 2, continuous locality bridge and algebraic endpoint | `round2_bounds`, `round3_bounds`, `round6_local`, `round11_certificate`, `check_endpoints` |
| Theorem 3, weighted-count slabs | `round4_certificate` |
| Theorem 3, coupled two-copy and single-direction inflations | `round7_replay`, `round8_nonlocal_replay`, `round14_replay`, `round15_replay` |
| Theorem 3, slack branches and calibrated anchor | `round17_check_slab --independent`, `round18_endpoint --independent`, `round20_transport`, `round20_replay` |
| Theorem 3, final sharper transport crossing and interval joins | `round26_bounds`, `round26_replay`, `check_endpoints` |
| Theorem 4, reduction to one binary direction | `round27_bounds`, `round27_replay` |
| Theorem 5, source-support exclusions | `round5_certificate`, `round19_check_product`, `round22_stream`, `round23_run`, `round29_referee` |
| Theorem 6, visibility witnesses and raw-four bracket | `round20_visibility`, `round30_witness`, `round30_replay` |

The low-angle parity bridge is proved in the manuscript. The published middle interval and the high-angle nonlocality result are cited there. For the subsidiary results and the independent cross-checks, see the full verification report.

## Replay

From this directory, choose a Python interpreter and run the suite locally.

```sh
export PYTHON=python3.12
bash run_all.sh
```

`run_all.sh` checks `SHA256SUMS` before running the commands. To verify the files without replaying the suite, run `shasum -a 256 -c SHA256SUMS` from this directory. The manifest covers the release files in the parent directory as well as the ancillary files.

Each invocation clears `PYTHONOPTIMIZE`, requires Python assertions to be enabled, and caps the numerical libraries at one thread. The recorded environment used Python 3.12.15, SymPy 1.14.0, mpmath 1.3.0, NumPy 2.5.5, SciPy 1.18.1 and Apple clang 21.0.0. The count and support enumerators compile with C++17. The weighted-count cover and zero-doubleton replay can take over a minute each. See [REPLAY.tsv](REPLAY.tsv) for timings.

The serialized duals and weights are fixed inputs to the corresponding replays. In `round4_tilt.cpp`, a floating-point proposer tries separating planes during subdivision. The verifier checks each accepted plane with exact integer inequalities and fails if a cell is unresolved. Proposal and leaf counts can vary across builds. Acceptance requires complete coverage and exact separation. The binary-edge stream likewise checks generated scores with a separate integer verifier. The verification report identifies the high-precision numerical Born comparisons.

## Build

With a populated Tectonic cache, compile from the directory containing the TeX source.

```sh
tectonic -C --keep-logs PAPER_rgb4.tex
```

The release PDF uses Tectonic 0.17.0 in cache-only mode.
