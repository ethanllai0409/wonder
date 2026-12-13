# Body size and cancer in zoo mammals

Independent Wonder analysis by Pink. See [REPORT.md](REPORT.md) for estimates, checks and limitations. This folder stands alone. It leaves the earlier agent's work in the adjacent folder unchanged.

## Reproduce

Use Python 3.12 in a fresh virtual environment. Run from this folder. Allow HTTPS access to raw.githubusercontent.com for the five checksum-pinned public files listed in sources.json. Only data are downloaded. No GitHub credentials are needed.

```sh
python -m pip install numpy==2.3.5 scipy==1.18.1 biopython==1.88
python inputs.py data
python fit.py data laplace.json
python profiles.py data
python validate.py data
python simulate.py data centered.jsonl 299 2 mortality malignancy neoplasia malignancy_gestation malignancy_path fraction
```

Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 before starting for speed. The final command takes much longer than the fits. Use an empty output path for a new simulation. Reusing the same path resumes the same design. The JSON files include reference fits. Small optimizer and simulation differences across platforms are expected.

## What to inspect

- inputs.py verifies the sources and constructs two representations of the same tree.
- fit.py independently checks the Laplace approximation reported in Wonder R3.
- prune.py integrates over tree branches with centered Gaussian convolutions.
- profiles.py estimates slopes and likelihood intervals. Each endpoint JSON includes the full parameters, two profile endpoints and a denser grid comparison.
- validate.py checks covariance, independent-species integrals, two-species quadrature and grid convergence.
- simulate.py checks the null distribution with simulated counts, refitting variance components in each replicate.

Only species summaries are available here. The analysis cannot resolve age at diagnosis, recording bias, true lifetime incidence or causal mechanisms. The original data retain their respective terms.
