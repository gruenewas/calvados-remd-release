# CALVADOS REMD Patch

Clean release repository derived from the thesis working repository `calvados-remd` at commit `d12a90b` (`thesis-submission-2026-07-09`).

This repository is meant to be used as a patch/overlay on top of a normal CALVADOS installation. It does not try to document or reinstall the full CALVADOS dependency stack; install official CALVADOS first, then replace the installed package with this patched checkout.

This repository contains only the maintained pieces intended for review and reuse:

- patched CALVADOS source in `calvados/`
- persistent REMD launcher in `scripts/REMD/launch_replicas_persistent.py`
- minimal T-REMD example in `examples/tremd_NUP98/`
- minimal H-REMD example in `examples/hremd_NUP98/`
- the standard upstream CALVADOS pytest suite in `tests/`

Historical thesis scripts, generated trajectories, old parallel-pair launcher variants, university/HPC-specific launch scripts, and custom analysis workflows remain in the thesis repository.

## Installation

### 1. Install official CALVADOS

Follow the official CALVADOS installation instructions first:

https://github.com/KULL-Centre/CALVADOS

A typical setup is:

```bash
conda create -n calvados python=3.10
conda activate calvados
# Install OpenMM and the other CALVADOS dependencies as described upstream.
git clone https://github.com/KULL-Centre/CALVADOS.git
cd CALVADOS
pip install -e .
```

Check that the default installation works:

```bash
python -c "import calvados; print(calvados.__file__)"
python -m pytest
```

### 2. Apply this patched version

Clone this repository and install it into the same activated CALVADOS environment:

```bash
git clone <this-repository-url>
cd calvados-remd-release
pip uninstall -y calvados
pip install -e .
```

Verify that Python imports CALVADOS from this checkout:

```bash
python -c "import calvados; print(calvados.__file__)"
```

The printed path should point inside `calvados-remd-release`, not the upstream CALVADOS checkout or `site-packages`.

## Tests

The test suite is copied from upstream CALVADOS. Run it from the repository root after applying the patch:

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
