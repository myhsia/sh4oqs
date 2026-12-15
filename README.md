# sh4oqs

Reference **surface-hopping** dynamics for the spin-boson model used by the MKCT manuscript:
fewest-switches surface hopping (FSSH) and the mapping approach to surface hopping (MASH), both
enabled, with classical bath nuclei, covering the quantum/classical and harmonic/anharmonic cases
with linear and linear-quadratic coupling.

## Install

```bash
conda env create -f source/environment.yaml
conda activate sh
```

## Run

From `source/`:

```bash
python sh.py A-base_line -method mash                    # all four cases, one archive
python sh.py A-base_line -method mash -n_traj 480000 -N 3200 -dt 0.01   # production point
```

The four cases run as parallel processes (`-nproc`, default 4) and, when there are spare cores,
each case splits its ensemble over inner workers (`-njobs`, default -1: share the cores).

Results are written to `output/data/<prefix>/corrmat_<method>[_<label>].npz` — one basis
correlation matrix per case (`t_<case>` plus a `(nt, 4, 4)` matrix), the same schema as the MKCT
archives.  The five observables are contractions of that matrix, computed at plot time.

## Data generation and releases

Data are generated on the HPC cluster (reachable only on the campus network), not by
GitHub Actions; the old data workflow was retired.  CI only runs the tests and builds
frozen binaries.  A verified run is not a release: publish data only when explicitly asked.

```bash
bash tools/release-data.sh --plan       # validate and list the seven scenarios
bash tools/release-data.sh --pack       # build dist/data-YYYYMMDD/ + SHA256SUMS
bash tools/release-data.sh --release    # publish the data-YYYYMMDD release
bash tools/fetch-data.sh                # fetch newest data-* release locally
```

Only scenarios `A-base_line` ... `G-linear_quad` are packed (test prefixes and labelled
experiment archives excluded); each scenario is one `<scenario>.zip` holding its canonical
`corrmat*.npz` archives plus `SHA256SUMS` beside the zips.  Data releases are separate from
the `bin-<sha7>` binary releases.

## Regression suite

```bash
python library/surface_hopping/validation.py
```

## Shared pieces

`source/reference.py`, `source/config/`, `source/FIG0@corrmat.py`, `source/FIG4@robustness.py` and
`source/library/{qutils,fsutils,pltools,extended_deom,mre,corrmat}.py` are copies of
the canonical files in the private `mkct4oqs` repository.  After a change there, run
`bash tools/sync_from_mkct.sh` and commit (the public
[dmrg4oqs](https://github.com/myhsia/dmrg4oqs) mirror does the same).

## Environment

`conda env create -f source/environment.yaml` builds the `sh` environment (pinned interpreter,
unpinned `requirements.txt`).
