# WREN-Core (`wren-core` v1.0.0)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24932870.svg)](https://doi.org/10.5281/zenodo.24932870)

Unified Metric-Conjugate Susceptibility and Sign-Split Schur-Dyson Resolvent Operator (Layers 0, 1, and 2) for perturbation biology, nonlinear physical systems, and zero-leakage drug-combination readout.

## Frozen Core Integrity

Verify the unmodified v1.0.0 operator before running any benchmark:

```bash
sha256sum wren_core.py
# Expected: 8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1
```

## Installation & Invariant Tests

```bash
pip install -e .[dev]
pytest -v
```

## Quickstart

```python
import numpy as np
from wren_core import (
    build_wren_context,
    denoise_layer0,
    WRENCoreModel,
    fit_track_a_dose_rays,
    fit_track_b_pairs,
)

# 1. Build shared orthonormal coordinate basis U_r from single-perturbation responses
ctx = build_wren_context(single_deltas, rank=14)

# 2. Layer 0: Empirical-Bayes Wiener + James-Stein denoising
d_clean, snr = denoise_layer0(single_deltas, ctx, sem2)

# 3. Layer 2: Fit invertible conjugation Phi_theta from single-agent dose rays (0 pairs touched)
model = WRENCoreModel(ctx, diffeo_mode="sinh1", resolvent_tier="global")
fit_track_a_dose_rays(model, rays_4dose, known_scales=np.array([10.0, 100.0, 1000.0, 10000.0]))

# 4. Predict pair interactions and compute sign-correct scattering discordance
pred_ab = model.predict_delta_pair(d_a, d_b)
disc = model.scattering_discordance(d_a, d_b)
```

## Preprint, Figures, & Reproduction Bundle

- Zenodo Archive (DOI): https://doi.org/10.5281/zenodo.24932870
- Compiled Preprint PDF: `paper/wren_core_v1_preprint.pdf`
- Canonical Manuscript & Typst Source: `paper/wren_core_preprint_draft.md`, `paper/wren_core_v1_preprint.typ`
- Publication Figures (300-DPI PNG + Vector PDF): `paper/figures/` (`fig1_synthetic_validation`, `fig2_hardware_sysid`, `fig3_single_gene_transfer`, `fig4_combinatorial_pharmacology`)
- Public Sanitized Benchmark JSONs (`results/`):
  - `results/synthetic_and_combo_benchmarks.json`: 13 synthetic ODE/PDE worlds, Norman 2019 (5-fold CV), and 12-cell-line combinatorial drug panel.
  - `results/hardware_sysid_benchmarks.json`: UCI Gas (`Ethylene_CO`, `Ethylene_Methane`) and `nonlinearbenchmark.org` (`Silverbox`, `WienerHammerstein`, `CascadedTanks`).
  - `results/single_gene_transfer_cpu_v2.json`: 7-line CPU LOLO ladder, strict `10x 3p + Flex -> 10x 5p` holdouts, and `>= 1`-reference stress tests.
  - `results/single_gene_transfer_vs_cellgemma.json`: Final `n = 5,578` CRISPRi evaluation across 6,324 CellGemma E4B tasks and `CellularAI` (`full_6019` and `strict_intersection`).
  - `results/drugcomb_sciplex_pilot.json`: SciPlex x DrugComb pilot (99 consensus pairs, 26 drugs) and GTEx v11 Layer 1/2 target-mapping audit.
  - `results/drugcomb_tahoe_benchmark.json`: Tahoe-100M x DrugComb v1.5 (1,666 pairs), NCI-ALMANAC (436 pairs), and 2-layer GTEx v11 selectivity tiers.

## Prior-Art Timestamp

- Public cryptographic prior-art commitment for the sealed offline GTEx-selective top-30 DrugComb candidate set (`SHA-256: b382acbef9c69cfbf209c2597cd891aee3d6f0bad2f8aaecfd2b5b1464a84402`): `ip_seal/top30_sealed_sha256.txt` and `ip_seal/top30_sealed_sha256.txt.ots`.

Verify the OpenTimestamps proof:

```bash
ots verify ip_seal/top30_sealed_sha256.txt.ots
```

## License

Apache License 2.0 (see `LICENSE`).
