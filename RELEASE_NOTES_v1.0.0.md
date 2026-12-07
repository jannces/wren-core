# WREN-Core v1.0.0 Release Notes

- **Frozen Operator (`wren_core.py`) SHA-256:** `8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1`
- **Invariant Verification:** `6/6` tests passing in `tests/test_invariants.py` (exact SHA-256 check, zero-identity `< 1e-14`, exact Layer 1 group cocycle & cross-chemistry scale invariance `< 1e-14`, adversarial `1e6` spectral stability floor `>= 0.15`, nonnegativity & undirected commutativity `< 1e-14`).

## Architecture Summary

1. **Layer 0 (Measurement Denoising):** Empirical-Bayes Wiener shrinkage and per-gene James-Stein shrinkage in the shared orthonormal subspace `U_r`, preserving exact zero identity.
2. **Layer 1 (Fractional Resting-Susceptibility Transport):** Subspace-restricted fractional resting-covariance transport with unit-mean-eigenvalue normalization for zero-shot cross-platform/cross-chemistry transfer.
3. **Layer 2 (Conjugated Sign-Split Schur-Dyson Resolvent):** $C^1$-bijective odd conjugation (`sinh1` / `asym_sinh`) coupled to sign-split PSD saturation and Frobenius-bounded synergy kernels with an analytical spectral stability floor.

## Verified Benchmarks (`v1.0.0`)

- **Synthetic Dynamical Systems (`13` ODE/PDE Systems):** Exact deranged-null collapse (`0.0`), pooled scattering discordance correlation `rho_rel = +0.6026` (`Burgers +51.31%`, `Duffing +50.28%`, `ThreeBody +28.32%`, `QuantumBCH +26.06%`).
- **Physical Hardware System Identification:** UCI Dynamic Gas Mixtures (`Ethylene_CO +11.36%` pair CV, `+14.09%` chron drift; `Ethylene_Methane +20.49%`) and SysID `CascadedTanks` (`+1.26%` vs `BLA`), with honest Volterra comparisons on weak smooth nonlinearities (`Silverbox`, `WienerHammerstein`).
- **Single-Gene Perturbation Transfer (`7` Cell Lines, `3` Chemistries, `n = 5,578`):** `WREN_Core_ChemNorm` achieves Overall VCC `+0.1494` (`full_6019`) vs `CellularAI_Public` `+0.0829` (`+0.06653`, `p=1.0`) and `CellGemma E4B` `+0.0271` NTC-unit-matched / `+0.0095` raw (`+0.12240` / `+0.13995`, `p=1.0`), with positive context-specific `weighted_slope_arc` (`+0.0412`) and `weighted_r_ctx` (`+0.1652`).
- **Drug-Combination Sensitivity, Synergy, & 2-Layer GTEx v11 Safety (`Tahoe-100M x DrugComb v1.5`, `NCI-ALMANAC`):** Significant held-out pair (`+0.0638` Bliss, `+0.0755` ZIP vs `SA_Features_Only`, `p=1.0`) and `NCI-ALMANAC` (`+0.1537` Bliss, `+0.1624` ZIP, `p=1.0`) gains, plus positive pure-transcriptomic Leave-Cell-Lines-Out transfer (`css_ri r = +0.2462` vs `-0.2422`) and honest unseen-drug boundary documentation.

## Public IP Prior-Art Timestamp

- **Sealed Private Candidate Set (`top30_sealed_private.json`, kept offline):**
  `SHA-256: b382acbef9c69cfbf209c2597cd891aee3d6f0bad2f8aaecfd2b5b1464a84402`
- **Verify OpenTimestamps Proof:**
  ```bash
  ots verify ip_seal/top30_sealed_sha256.txt.ots
  ```
