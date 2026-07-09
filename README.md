# CALVADOS REMD Release

Clean release repository derived from the thesis working repository `calvados-remd` at commit `d12a90b` (`thesis-submission-2026-07-09`).

This repository contains only the maintained pieces intended for review and reuse:

- patched CALVADOS source in `calvados/`
- persistent REMD launcher in `scripts/REMD/launch_replicas_persistent.py`
- minimal T-REMD example in `examples/tremd_NUP98/`
- minimal H-REMD example in `examples/hremd_NUP98/`
- the standard upstream CALVADOS pytest suite in `tests/`

Historical thesis scripts, generated trajectories, old parallel-pair launcher variants, and custom analysis workflows remain in the thesis repository.

## Installation

Create and activate a CALVADOS/OpenMM environment, then install this checkout in editable mode:

```bash
pip install -e .
```

For the standard CALVADOS tests, install the dependencies normally used by CALVADOS, including OpenMM, MDTraj, MDAnalysis, NumPy, pandas, Biopython, PyYAML, and pytest.

## Tests

The test suite is copied from upstream CALVADOS. Run it from the repository root:

```bash
python -m pytest
```

Custom REMD validation tests are intentionally not included yet.

## T-REMD Example

Prepare replica folders:

```bash
cd examples/tremd_NUP98
python prepare_minimal_replica_exchange_NUP.py --platform CPU
```

Launch persistent REMD from the repository root:

```bash
python scripts/REMD/launch_replicas_persistent.py \
  --sysname NUP98 \
  --path examples/tremd_NUP98/tremd-test_NUP98 \
  --platform CPU
```

## H-REMD Example

Prepare replica folders:

```bash
cd examples/hremd_NUP98
python prepare_minimal_replica_exchange_NUP.py --platform CPU
```

Launch persistent REMD from the repository root:

```bash
python scripts/REMD/launch_replicas_persistent.py \
  --sysname NUP98 \
  --path examples/hremd_NUP98/hremd-test_NUP98 \
  --platform CPU
```

For GPU runs, use `--platform CUDA` and optionally `--total-gpus N` on the launcher.

## Provenance

Source thesis repository: `C:\calvados-remd`
Frozen thesis tag: `thesis-submission-2026-07-09`
Source commit: `d12a90b`
