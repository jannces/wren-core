#set page(
  paper: "us-letter",
  margin: (x: 0.85in, y: 0.85in),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 8pt, fill: rgb("#555555"))
      #grid(
        columns: (1fr, auto),
        [Bueno (2026) | WREN-Core v1.0.0 Preprint],
        [#counter(page).display()],
      )
      #line(length: 100%, stroke: 0.4pt + rgb("#CCCCCC"))
    ]
  },
)

#set text(font: ("Georgia", "Liberation Serif", "Times New Roman"), size: 10pt, fill: rgb("#111111"))
#set par(justify: true, leading: 0.62em, spacing: 0.72em)
#set heading(numbering: none)
#show heading.where(level: 1): it => {
  v(0.8em)
  text(size: 12pt, weight: "bold", fill: rgb("#0B2545"), it.body)
  v(0.25em)
}
#show heading.where(level: 2): it => {
  v(0.55em)
  text(size: 10.5pt, weight: "bold", fill: rgb("#1D3557"), it.body)
  v(0.15em)
}
#show table: set text(size: 7.5pt)
#show raw.where(block: false): it => text(font: ("Consolas", "DejaVu Sans Mono"), size: 8.8pt, it)

// Title Block
#align(center)[
  #text(size: 15.5pt, weight: "bold", fill: rgb("#0B2545"))[
    Metric-Conjugate Susceptibility Transport and Sign-Split Schur-Dyson Resolvent Operators for Perturbation and Combination Response
  ]
  #v(0.5em)
  #text(size: 11pt, weight: "bold")[Jannces Bueno] \
  #text(size: 9.5pt, style: "italic", fill: rgb("#333333"))[Isabela State University, Echague, Philippines | Correspondence: #link("mailto:jannces.g.bueno@isu.edu.ph")[jannces.g.bueno\@isu.edu.ph]] \
  #v(0.35em)
  #text(size: 8.2pt, fill: rgb("#444444"))[
    Frozen Reference Operator (`wren_core.py` v1.0.0, Apache-2.0): `SHA-256: 8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1`
  ]
]

#v(0.4em)
#rect(width: 100%, fill: rgb("#F6F8FA"), stroke: 0.5pt + rgb("#D0D7DE"), inset: 9pt)[
  #text(size: 9.5pt, weight: "bold")[Abstract.] #text(size: 9.3pt)[
    Predicting how coupled biological and physical systems respond to unseen perturbations, platform shifts, and pairwise interventions requires operators that respect zero-input boundaries, cross-context covariance geometry, and spectral stability without high-dimensional overparameterization. We introduce a compact, deterministic operator family (`wren_core.py`, frozen v1.0.0, SHA-256 `8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1`) combining Empirical-Bayes Wiener and James-Stein denoising (Layer 0), subspace-restricted fractional resting-susceptibility transport (Layer 1), and a Lipschitz-bounded odd conjugation coupled to a sign-split Schur-Dyson resolvent with an analytical Frobenius stability floor (Layer 2). Across 13 synthetic ODE and PDE benchmarks, the 15-parameter `sinh1` conjugation achieves +51.31% RMSE reduction on Burgers (advective), +50.28% on Duffing oscillator, +28.32% on Three-body, and +25.44% on FitzHugh-Nagumo (2-body advective), while trailing linear superposition slightly on Non-reciprocal (-0.86%) and Lotka-Volterra (-0.78%). On physical hardware, `sinh1` cuts RMSE relative to DenoisedLin by +11.36% and +14.09% on UCI Gas `Ethylene_CO` and +20.49% on `Ethylene_Methane` (5-fold pair CV), and beats BLA by +1.26% on `CascadedTanks`, whereas `Poly2Volterra` outperforms `sinh1` by 9.41% to 93.32% across `Silverbox`, `WienerHammerstein`, and `CascadedTanks`. Across $n = 5,578$ single-gene CRISPRi perturbations over 7 cell lines and 3 single-cell chemistries, 4-scalar-parameter `WREN_Core_ChemNorm` achieves Overall VCC = `+0.14945` (`full_6019`), beating `CellGemma_NTCUnitMatched` (`+0.02705`, gain `+0.12240`, $p = 1.0$) and `CellularAI_Public` (`+0.08292`, gain `+0.06653`, $p = 1.0$), while tying `SimpleRefMean` (`+0.15126`, diff `-0.00181`, $p = 0.0524$) with lower MAE (`0.050094` vs `0.054609`) and nonzero context-specific slope (`weighted_slope_arc = +0.04123` vs `0.00000`). In combinatorial biology, the operator reduces RMSE by +12.52% on Norman 2019 (+1.19% over scalar-damped linear) and +50.84% on unseen lines of a 12-cell-line drug panel (+36.06% over denoised linear). In phenotypic screening (Tahoe-100M x DrugComb v1.5, $n = 1,666$ pairs; NCI-ALMANAC, $n = 436$ pairs), adding transcriptomics improves held-out synergy over single-agent potency features (`+0.0638` Bliss, `+0.0755` ZIP, $p = 1.0$), and `WREN_Core_Plus_SA` reaches $r = +0.5291$ on NCI-ALMANAC ZIP (`+0.0429` over linear transcriptomics plus single-agent features, $p = 0.9754$), whereas zero-shot synergy on disjoint unseen drug pairs remains near floor ($r = +0.0660$ Bliss, $r = +0.0471$ ZIP) below single-agent features alone (`+0.1960`, `+0.2446`). All drug-combination sensitivity, synergy, and vital-organ selectivity outputs are retrospective computational predictions requiring prospective experimental validation prior to any translational or clinical claim.
  ]
]

= 1. Introduction

Predicting the response of a coupled dynamical system to unseen single or pairwise perturbations remains a central problem in computational biology and nonlinear system identification [1, 2]. Linear superposition breaks down under saturating receptors, epistasis, chemical sensor cross-sensitivity, and hydrodynamic shock steepening. High-capacity neural sequence models and foundation transformers can memorize expression patterns within training cell lines, yet their predictions frequently degrade when evaluated zero-shot across unseen cell lineages, altered single-cell capture chemistries (`10x 3p v3`, `10x GEM-X 5p v3`, `10x Flex`), or held-out intervention pairs [3, 4, 5].

Three structural obstacles govern generalization in this setting. First, single-cell perturbation deltas contain substantial measurement variance that varies across genes and modes. Passing noisy raw deltas directly into a curved nonlinear map induces Jensen bias and inflates apparent interaction curvature. Second, transferring a perturbation effect from a reference context $c_0$ to a target context $c$ by inverting high-dimensional ambient covariance matrices amplifies finite-sample noise and breaks path consistency across multiple contexts. Third, unconstrained polynomial or neural interaction heads contain thousands of free parameters that can produce unbounded poles on strong inputs or catastrophic negative $R^2$ values when extrapolating to unseen drug classes.

To address these obstacles under strict parameter parsimony, we formulate a three-layer operator (`wren_core.py`, frozen v1.0.0) built around three falsifiable hypotheses. Hypothesis 1 states that separating Empirical-Bayes Wiener and James-Stein denoising (Layer 0) from nonlinear coordinate warping eliminates noise-driven bias while preserving exact zero-input identity. Hypothesis 2 states that projecting resting unperturbed fluctuations onto a single shared orthonormal subspace $U_r$ and defining per-context regularized fractional covariance powers (Layer 1) produces an exact zero-holonomy group cocycle that improves zero-shot cross-context and cross-chemistry transfer over unaligned baselines and deranged-covariance nulls. Hypothesis 3 states that combining a Lipschitz-bounded odd conjugation with a sign-split Schur-Dyson resolvent under an analytical Frobenius norm bound (Layer 2) guarantees a strictly positive spectral stability floor while capturing saturating and synergistic pair interactions across dynamical systems, physical hardware, and biological perturbation screens.

We test these hypotheses across four empirical domains without modifying the frozen v1.0.0 core between benchmarks: 13 synthetic ODE and PDE systems, two real physical hardware suites (UCI Gas metal-oxide sensor arrays [15] and `nonlinearbenchmark.org` system identification datasets [16]), a 5,578-perturbation single-gene transfer benchmark spanning 7 human cell lines and 3 sequencing chemistries against CellGemma E4B [4] and CellularAI [5], and multi-scale combinatorial biology spanning Norman 2019 [6], a 12-cell-line combinatorial drug panel, SciPlex [7], Tahoe-100M [8, 9], DrugComb v1.5 [10], NCI-ALMANAC [11], and GTEx v11 [12]. Every benchmark includes deranged null controls, 10,000-resample paired bootstrap confidence intervals, and explicit failure-boundary reporting.

= 2. Mathematical Formulation

Let $Delta in RR^G$ denote a perturbation response vector relative to resting state $x_(c,"rest") in RR^G$. Given training single-perturbation responses $S in RR^(N_"ref" times G)$ (or a pre-computed resting eigenbasis $V_"override"$), we construct a single shared orthonormal basis $U_r in RR^(G times r)$ ($U_r^top U_r = I_r$) used identically across all three layers. Every delta decomposes orthogonally as $z = U_r^top Delta in RR^r$ and $o = Delta - U_r z in RR^G$, with positive normalization scales $s_"mode" in RR_+^r$ (per-mode training RMS plus $10^(-6)$) and $s_"orth" in RR_+$ (orthogonal RMS plus $10^(-6)$).

== Layer 0: Separated Empirical-Bayes Wiener and James-Stein Denoising

When per-gene measurement error variances $sigma_"err"^2 in RR_+^(N times G)$ (perturbation squared standard error plus control variance, floored at $10^(-8)$) are available, Layer 0 denoises raw deltas before any nonlinear conjugation. Let $Sigma_"obs" = frac(1, max(N_"ref" - 1, 1)) Z_"ref"^top Z_"ref"$ be the empirical modal second-moment matrix of reference singles and $Sigma_"err,diag" = U_r^top "diag"(overline(sigma)_"err"^2) U_r$ be the diagonal measurement covariance in $U_r$. If a resting context covariance $Sigma_(c,"sub")$ is supplied, $Sigma_"err"$ blends $0.5 Sigma_"err,diag" + 0.5 ("tr"(Sigma_"err,diag") / "tr"(Sigma_(c,"sub"))) Sigma_(c,"sub")$, projected onto the positive semidefinite (PSD) cone plus $10^(-6) I_r$. Setting $Sigma_"sig" = [Sigma_"obs" - Sigma_"err"]_+$, the modal Wiener filter and subsequent modal and orthogonal James-Stein shrinkages are

$ W_"wiener" = Sigma_"sig" (Sigma_"sig" + Sigma_"err" + 10^(-6) I_r)^(-1), quad z_w = W_"wiener" z_"obs", $
$ z_"clean" = z_w dot.o frac("snr"_z^2, "snr"_z^2 + 1), quad o_"clean" = o_"raw" dot.o frac("snr"_g^2, "snr"_g^2 + 1.5) $

where $"snr"_z^2 = max(0, (z_w^2 - 0.5 v_(z,"err")) / (v_(z,"err") + 10^(-8)))$ with $v_(z,"err") = sigma_"err"^2 (U_r dot.o U_r) + 10^(-8)$, and $"snr"_g^2 = max(0, (o_"raw"^2 - sigma_"err"^2) / (sigma_"err"^2 + 10^(-8)))$. Because both shrinkage factors multiply $z_w$ and $o_"raw"$ directly, $Delta = 0$ maps identically to $0$ [13]. When $sigma_"err"^2$ is absent (deterministic ODE/PDE or hardware trajectories), Layer 0 acts as the exact identity with 0 parameters.

== Layer 1: Subspace-Restricted Fractional Resting-Susceptibility Transport

For each context $c$, project the resting unperturbed covariance into $U_r$ and symmetrize onto the PSD cone to obtain $Sigma_(c,"sub") = [U_r^top Sigma_(c,"rest") U_r]_+ in SS_+^r$ with mean eigenvalue $overline(lambda)_c = frac(1, r) "tr"(Sigma_(c,"sub"))$. With relative ridge $lambda_"rel" > 0$, fractional exponent $alpha in RR$, and orthogonal transfer weight $beta_perp in [0, 1]$ (3 core Layer 1 parameters), define the per-context ridge $lambda_c = lambda_"rel" overline(lambda)_c$ and context factor

$ A_c = (Sigma_(c,"sub") + lambda_c I_r)^alpha, quad T_(c_0 -> c)(alpha, lambda_"rel", beta_perp) = U_r (A_c A_(c_0)^(-1)) U_r^top + beta_perp (I_G - U_r U_r^top) $

where $beta_perp = 1.0$ whenever $c = c_0$. In multi-reference single-gene transfer (`WREN_Core_ChemNorm` and `WREN_Core_RawTrace`), a 4th scalar parameter $tau_"sim"$ sets the softmax inverse temperature over reference-line resting cosine similarity (yielding 4 scalar Layer 1 parameters total). Under cross-platform chemistry shifts (`10x 3p v3`, `10x GEM-X 5p v3`, `10x Flex`), `WREN_Core_ChemNorm` passes unit-mean-eigenvalue covariances $hat(Sigma)_c = Sigma_(c,"sub") / overline(lambda)_c$ into $A_c$, removing independent sequencing-depth scaling across platforms. For same-context combination scaling, let $d_"ref" = overline(lambda)_"train" (1 + lambda_"rel")$ be the training-context reference scale; then $S_(c,"FDT") = A_c / d_"ref"^alpha$, $S_(c,"FDT")^(-1/2) = ((Sigma_(c,"sub") + lambda_c I_r) / d_"ref")^(-alpha / 2)$, and scalar orthogonal factor $s_(c,"FDT") = ((overline(lambda)_c + lambda_c) / d_"ref")^(-alpha)$ couple modal and orthogonal fluctuation scales identically [14]. When modeling non-negative expression ($log(1 + "CP10k")$), predicted deltas are clamped elementwise via $hat(Delta x)_(c,g) <- max(hat(Delta x)_(c,g), -x_(c,"rest",g))$.

Continuum spatial advection for 1D PDEs is kept strictly outside Layer 1 inside a separate module (`ContinuumAdvectionModule`, disabled by default). When enabled, a single scalar advection coefficient $tau$ is fitted from single-perturbation dose rays via periodic linear-interpolated shifts and accepted only if spatial neighbor coherence exceeds $0.30$, MSE improves over $tau = 0$ ($L(tau) < 0.99 L(0)$), and directional asymmetry holds ($L(tau) < 0.98 L(-tau)$).

== Layer 2: Odd Bijective Conjugation and Sign-Split Schur-Dyson Resolvent

Normalized coordinates $tilde(z) = z div s_"mode"$ and $tilde(o) = o / s_"orth"$ pass through an explicit coordinate conjugation $Phi_theta$ with zero silent model swaps. The primary `sinh1` bijection ($r + 1$ parameters: $r$ modal curvature parameters $beta_j in [-3, 3]$ and one orthogonal parameter $beta_o$) applies the Lipschitz-bounded $C^1$ odd warp $psi_beta (x)$ coordinatewise: for $beta > 10^(-4)$ with $s = sqrt(beta)$ and cutoff $T = 2.0$,

$ psi_beta (x) = cases(
  sinh(s x) / s \, & |s x| <= T \,,
  "sgn"(x) (sinh T + cosh T (|s x| - T)) / s \, & |s x| > T \,,
) $

with $psi_beta (x) = x + frac(beta, 6) x^3$ for $|beta| <= 10^(-4)$, and exact inverse $psi_beta^(-1)(u) = psi_(-beta)(u)$ (defining the $beta < -10^(-4)$ branch via $"arcsinh"$ with linear tails beyond $sinh T$). An asymmetric variant `asym_sinh` ($2r + 1$ parameters) composes $psi_beta$ with a global $C^1$-bijective log-exp warp $psi_gamma$ linear outside $gamma x in [-1, 4]$, while a polynomial baseline `quad_cubic` ($r(2r + r(r+1)/2) = 1,862$ parameters at $r = 14$) uses damped Jacobian Newton-Raphson inversion.

Let $u_A = Phi_theta^"mod"(tilde(z)_A)$, $u_B = Phi_theta^"mod"(tilde(z)_B)$, $w_A = S_(c,"FDT") u_A$, $w_B = S_(c,"FDT") u_B$, and orthogonal coordinates $u_(o,A), u_(o,B)$. Using the $C^oo$ zero-preserving magnitude surrogate $phi_delta (x) = sqrt(x^2 + delta^2) - delta$ ($delta = 10^(-4)$), Layer 2 forms nonnegative diagonal interaction terms from $g_"abs" = phi_delta (w_A) dot.o phi_delta (w_B)$, $g_"pos" = bold(1)_(w_A w_B > 0) phi_delta (w_A w_B)$, $g_"opp" = bold(1)_(w_A w_B < 0) phi_delta (-w_A w_B)$, energy product $e_(a b) = phi_delta (||w_A||_2) phi_delta (||w_B||_2)$, and harmonic-balance overlaps gated by the amplitude envelope $e_"env" = e_"rms" / (e_"rms" + tau_"lin"^2)$ ($tau_"lin" = 0.05$, $e_"rms" = sqrt(n_(A,f) n_(B,f)) / G$). In the `modal_lowrank` tier (rank $m = 2$), nonnegative per-mode diagonal deviations $d_+, d_- in RR_+^r$ and low-rank PSD cross-mode factors $sum_(q=1)^m h_(+,q) ell_(+,q) ell_(+,q)^top$ and $sum_(q=1)^m h_(-,q) ell_(-,q) ell_(-,q)^top$ ($h_(plus.minus,q) = phi_delta (w_A^top ell_(plus.minus,q)) phi_delta (w_B^top ell_(plus.minus,q)) >= 0$) yield symmetric PSD kernels $cal(K)_"sat"^+ succ.eq 0$ and $cal(K)_"syn"^- succ.eq 0$. For directed systems (`is_directed=True`), an antisymmetric shear term $cal(K)_"skew" = gamma_"dir"(w_A w_B^top - w_B w_A^top)$ adds 1 parameter.

To ensure strict invertibility everywhere without hard eigenvalue clipping, the synergy kernel is bounded smoothly in Frobenius norm (with $epsilon_"min" = 0.15$):

$ tilde(cal(K))_"syn"^- = frac(cal(K)_"syn"^-, 1 + ||cal(K)_"syn"^-||_F / (1 - epsilon_"min")), quad tilde(k)_"orth"^- = frac(k_"orth"^-, 1 + k_"orth"^- / (1 - epsilon_"min")) $

and modal and orthogonal pair coordinates are solved via

$ R = I_r + S_(c,"FDT")^(-1/2) cal(K)_"sat"^+ S_(c,"FDT")^(-1/2) - tilde(cal(K))_"syn"^- + cal(K)_"skew", $
$ u_(A B) = R^(-1)(u_A + u_B), quad u_(o,A B) = frac(u_(o,A) + u_(o,B), 1 + s_(c,"FDT") k_"orth"^+ - tilde(k)_"orth"^-) $

followed by $Phi_theta^(-1)$ and reconstruction in $RR^G$. Parameter manifests are logged explicitly: at $r = 14, m = 2$, `sinh1` with `modal_lowrank` uses 3 Layer 1, 15 conjugation, and 103 undirected (104 directed) resolvent parameters (121 or 122 total), whereas `quad_cubic` uses 1,862 conjugation parameters (1,968 total).

== Theoretical Guarantees

*Theorem 1 (Exact Zero-Identity, Undirected Commutativity, and Small-Amplitude Scaling).* _For all parameter settings of `WRENCoreModel` with $tau_"lin" > 0$ and $x_(c,"rest") >= 0$: (a) $cal(W)(0, 0) = 0$, $cal(W)(Delta_A, 0) = Delta_A$, and $cal(W)(0, Delta_B) = Delta_B$ (when $Delta_A >= -x_(c,"rest")$); (b) for `is_directed=False`, $cal(W)(Delta_A, Delta_B) = cal(W)(Delta_B, Delta_A)$; and (c) as $eta -> 0$, $||cal(K)_c (eta u_A, eta u_B)||_F = O(eta^2)$._

_Proof._ Since $phi_delta (0) = 0$ and $psi_beta (0) = psi_gamma (0) = 0$, setting $Delta_B = 0$ yields $u_B = 0$, $w_B = 0$, and $u_(o,B) = 0$. Every multiplicative factor in $cal(K)_"sat"^+$, $cal(K)_"syn"^-$, $cal(K)_"skew"$, $k_"orth"^+$, and $k_"orth"^-$ vanishes identically, giving $R = I_r$ and orthogonal denominator $1$. By bijectivity of $Phi_theta$, $Phi_theta^(-1)(Phi_theta (tilde(z)_A) + 0) = tilde(z)_A$, and clamping $max(Delta_A, -x_(c,"rest"))$ leaves $Delta_A = 0$ invariant because $x_(c,"rest") >= 0$. Under `is_directed=False`, $cal(K)_"skew" = 0$ and every remaining term is symmetric in $(w_A, w_B)$ and $(u_(o,A), u_(o,B))$, yielding exact swap invariance. Finally, as inputs scale by $eta -> 0$, $g_"abs", g_"pos", g_"opp", e_(a b), h_plus.minus$ scale as $O(eta^2)$ while bounded harmonic ratios are multiplied by $e_"env" = e_"rms" / (e_"rms" + tau_"lin"^2) = O(eta^2)$ since $e_"rms" prop eta^2$. Numerically, zero-identity errors are $2.22 times 10^(-16)$ (`identity`, `quad_cubic`) and $4.44 times 10^(-16)$ (`sinh1`, `asym_sinh`), swap error is $0.0$, and $10 times$ input amplification yields kernel ratio $99.62$ (relative prediction ratio $104.18$, matching theoretical $10^2 = 100$).

*Theorem 2 (Exact Subspace Group Cocycle, Scale Covariance, and Cross-Chemistry Scale Invariance).* _For invertible per-context factors $A_c = (Sigma_(c,"sub") + lambda_"rel" overline(lambda)_c I_r)^alpha$, the subspace transport matrices $M_(c_0 -> c) = A_c A_(c_0)^(-1)$ satisfy $M_(c -> c) = I_r$, $M_(c -> c_0) = M_(c_0 -> c)^(-1)$, $M_(c_1 -> c_2) M_(c_0 -> c_1) = M_(c_0 -> c_2)$, and simultaneous scale covariance $M_(c_0 -> c)(s Sigma_(c_0), s Sigma_c) = M_(c_0 -> c)(Sigma_(c_0), Sigma_c)$ for all $s > 0$. Under unit-mean-eigenvalue normalization $hat(Sigma)_c = Sigma_(c,"sub") / overline(lambda)_c$, $M_(c_0 -> c)$ is invariant to independent positive rescalings $s_0 Sigma_(c_0,"sub")$ and $s_1 Sigma_(c,"sub")$._

_Proof._ Associativity gives $(A_(c_2) A_(c_1)^(-1))(A_(c_1) A_(c_0)^(-1)) = A_(c_2) A_(c_0)^(-1)$, and setting $c_2 = c_0$ gives exact inversion. Under simultaneous scaling by $s > 0$, $overline(lambda)_c |-> s overline(lambda)_c$, so $A_c |-> s^alpha A_c$ and $A_(c_0)^(-1) |-> s^(-alpha) A_(c_0)^(-1)$, canceling $s^alpha s^(-alpha) = 1$. Dividing each $Sigma_(c,"sub")$ by its own $overline(lambda)_c$ cancels arbitrary independent $s_0, s_1 > 0$ prior to forming $A_c$. Measured errors are $1.78 times 10^(-15)$ (identity), $1.91 times 10^(-15)$ (inverse), $1.89 times 10^(-15)$ (holonomy), $1.78 times 10^(-15)$ (simultaneous $10 times$ scale), and $2.89 times 10^(-15)$ (independent cross-chemistry rescaling).

*Theorem 3 (Analytical Spectral Stability Floor).* _For all inputs, all nonnegative saturation and synergy kernels, any $cal(K)_"skew" = -cal(K)_"skew"^top$, and $epsilon_"min" in (0, 0.99)$, the symmetric part $"Sym"(R) = frac(1, 2)(R + R^top)$ satisfies $lambda_"min"("Sym"(R)) >= epsilon_"min" > 0$, and the orthogonal denominator satisfies $1 + s_(c,"FDT") k_"orth"^+ - tilde(k)_"orth"^- >= epsilon_"min" > 0$._

_Proof._ Congruence by $S_(c,"FDT")^(-1/2)$ preserves positive semidefiniteness of $cal(K)_"sat"^+$, and $"Sym"(cal(K)_"skew") = 0$. Therefore $"Sym"(R) succ.eq I_r - tilde(cal(K))_"syn"^-$. By Cauchy-Schwarz between spectral and Frobenius norms, $||tilde(cal(K))_"syn"^-||_2 <= ||tilde(cal(K))_"syn"^-||_F = frac(||cal(K)_"syn"^-||_F, 1 + ||cal(K)_"syn"^-||_F / (1 - epsilon_"min")) < 1 - epsilon_"min"$, implying $lambda_"min"("Sym"(R)) > 1 - (1 - epsilon_"min") = epsilon_"min"$. Identically, $k_"orth"^- / (1 + k_"orth"^- / (1 - epsilon_"min")) < 1 - epsilon_"min"$ while $s_(c,"FDT") k_"orth"^+ >= 0$, bounding the orthogonal denominator strictly above $epsilon_"min"$. Adversarial verification at $epsilon_"min" = 0.15$ measures modal minimum eigenvalue $0.15022$ and orthogonal minimum denominator $0.1500005$.

== Three-Tier Identifiability and Do-No-Harm Calibration

Parameters are estimated in three nested tiers. Tier 1 identifies $U_r$ and $Sigma_(c,"sub")$ strictly from unperturbed resting distributions. Tier 2 (Track A) estimates $Phi_theta$ (and optional PDE $tau$) from single-perturbation dose rays via self-composition without touching pair labels, yielding the zero-pair baseline $hat(Delta x)_(A+B)^((0)) = Phi_theta^(-1)(Phi_theta (Delta_A) + Phi_theta (Delta_B))$. Tier 3 (Track B) fits cross-scattering couplings via a 3-fold inner-CV Do-No-Harm ladder (`Linear -> Base(Track A) -> Core (5p) -> Global -> ModalLowRank`), advancing to a higher stage only when grouped inner-CV RMSE improves by a strict relative margin ($0.998$ for `Base` and `Core`; $0.995$ for `Global` and `ModalLowRank`). For scalar phenotypic drug-combination endpoints (CSS, Bliss, ZIP, Loewe), frozen `wren_core.py` features feed a separate log-bounded zero-init residual `PhenotypeReadoutHead` gated by grouped inner-CV Do-No-Harm selection.

= 3. Results

== 3.1 Synthetic Dynamical Systems Validation

Across 13 synthetic ODE and PDE benchmarks (460.2s on CPU), frozen `WRENCoreModel` (`sinh1`, rank 14, 121 undirected or 122 directed total parameters) achieves statistically positive RMSE reductions over linear superposition on 8 worlds (Burgers (advective), Duffing oscillator, Three-body, Quantum BCH, FitzHugh-Nagumo (2-body advective), Michaelis-Menten, Power grid, Coupled oscillators), neutral gains on 3 worlds (Gray-Scott (no adv.), Gray-Scott (adv.), Burgers (no adv.)), and small negative differences with confidence intervals spanning zero on Non-reciprocal (-0.86%) and Lotka-Volterra (-0.78%). Under deranged pair permutations across Duffing oscillator, Three-body, Norman 2019, and the 12-cell-line combinatorial panel, null gain equals 0.0% in all four tests. Across the 12 worlds with discordance metrics, scattering discordance correlates with true nonlinear excess (pooled $rho = +0.6026$, $p = 0.0$; mean $rho = +0.3443$), and predicted excess magnitude correlates positively on all 12 worlds (pooled $rho = +0.6054$, $p = 0.0$; mean $rho = +0.5618$).

#table(
  columns: (auto, auto, auto, auto, auto),
  align: (left, right, left, right, right),
  stroke: (x, y) => if y == 0 { (top: 0.8pt, bottom: 0.5pt) } else { none },
  table.header(
    [*Dynamical System*], [*Gain vs Linear (%)*], [*95% Bootstrap CI (%)*], [*Discordance $rho$*], [*Excess Mag $rho$*]
  ),
  [Burgers (advective)], [+51.31], [[+46.33, +56.16]], [+0.8279], [+0.7959],
  [Duffing oscillator], [+50.28], [[+49.26, +51.31]], [+0.6358], [+0.5390],
  [Three-body], [+28.32], [[+26.02, +30.36]], [N/A], [N/A],
  [Quantum BCH], [+26.06], [[+24.65, +27.46]], [+0.1534], [+0.7150],
  [FitzHugh-Nagumo (2-body advective)], [+25.44], [[+18.14, +31.83]], [+0.6580], [+0.7002],
  [Michaelis-Menten], [+7.98], [[+6.20, +9.69]], [-0.1116], [+0.3228],
  [Power grid], [+6.74], [[+4.43, +8.80]], [+0.2316], [+0.5978],
  [Coupled oscillators], [+3.85], [[+2.53, +5.14]], [+0.3318], [+0.6888],
  [Gray-Scott (no advective)], [+1.13], [[-9.91, +9.58]], [+0.6110], [+0.7375],
  [Gray-Scott (advective)], [+1.13], [[-9.91, +9.58]], [+0.6110], [+0.7375],
  [Burgers (no advective)], [+0.00], [[+0.00, +0.00]], [+0.0514], [+0.1247],
  [Lotka-Volterra], [-0.78], [[-2.67, +1.03]], [+0.1472], [+0.2889],
  [Non-reciprocal], [-0.86], [[-2.25, +0.40]], [-0.0426], [+0.2321],
)

Explicit PDE advection scope testing confirms the boundary between static covariance transport and shock advection. On Burgers (no advective), static Layer 1 plus Layer 2 yields +0.00% gain, whereas enabling `ContinuumAdvectionModule` (Burgers (advective)) raises RMSE reduction to +51.31% ([+46.33, +56.16]). On symmetric reaction-diffusion fields (Gray-Scott), the directional asymmetry gate rejects spurious 1D shifts, yielding identical +1.13% outputs with and without advection. Explicit parameter accounting at $r = 14$ confirms that `sinh1` (15 conjugation parameters, 121 total) beats `asym_sinh` (29 / 135, +38.28%) and `quad_cubic` (1,862 / 1,968, +39.28%) on Duffing oscillator (+50.28%), whereas `quad_cubic` reaches +11.51% versus +7.67% (`sinh1`) and +6.87% (`asym_sinh`) on Michaelis-Menten.

#figure(
  image("figures/fig1_synthetic_validation.png", width: 98%),
  caption: [Synthetic ODE/PDE generalization across 13 worlds (a) and scattering discordance calibration across 12 worlds (b).],
)

== 3.2 Physical Hardware System Identification

We next evaluated the identical frozen operator on two physical hardware suites (139.97s on CPU): 16-sensor metal-oxide gas arrays from UCI Gas (`Ethylene_CO` and `Ethylene_Methane`) [15] and three nonlinear electrical and hydraulic benchmarks from `nonlinearbenchmark.org` (`Silverbox`, `WienerHammerstein`, `CascadedTanks`) [16].

On UCI Gas, zero-pair Track A alone reduces RMSE over `DenoisedLin` by +12.22% ([+8.41, +17.70], $p = 1.0$) on `Ethylene_CO` 5-fold pair CV ($n = 80$), +8.25% ([+1.98, +20.98], $p = 0.9992$) on `Ethylene_CO` 60/40 chronological drift ($n = 14$), and +19.59% ([+9.87, +30.30], $p = 1.0$) on `Ethylene_Methane` 5-fold pair CV ($n = 53$). Full `sinh1` achieves +11.36%, +14.09%, and +20.49% over `DenoisedLin` on those three splits, with 0.00% deranged null gain. Against stronger parametric baselines on UCI Gas, `sinh1` ties `ScalarDampedLin` (+0.75% [-2.01, +3.70] on `Ethylene_CO` CV; -0.75% on drift; -3.40% [-9.95, +1.18] on `Ethylene_Methane` CV) and trails `RidgeQuad` on `Ethylene_CO` chronological drift (-12.20% [-18.58, -7.08], $p = 0.0002$). On the small `Ethylene_Methane` chronological drift split ($n = 9$), both Track A (-7.65%) and `sinh1` (-12.50% [-63.01, +10.27]) lose to `DenoisedLin` with wide intervals.

On `CascadedTanks` (`official_test`, $n = 977$ windows), `sinh1` (RMSE = `1.21468`) beats the Best Linear Approximation `BLA` (`1.23022`) by +1.26% ([+0.28, +2.20], $p = 0.9948$) and `ScalarDampedBLA` by +1.45% ([+0.54, +2.32], $p = 0.9994$), while `asym_sinh` (`1.20764`) improves over `BLA` by +1.84% ([+0.49, +3.13], $p = 0.9967$), accompanied by strong scattering discordance correlation ($rho = +0.5429$, $p = 5.50 times 10^(-76)$). On `Silverbox` (`multisine`, `arrow_full_extrap`, `arrow_no_extrap`) and `WienerHammerstein` (`official_test`), the 3-fold inner-CV guard selects `linear_guarded`, matching `BLA` exactly (+0.00% gain, zero regression). Across all three `nonlinearbenchmark.org` systems, `Poly2Volterra` achieves substantially lower RMSE than `sinh1` (-9.41% to -20.17% on `Silverbox` and `WienerHammerstein`, and -93.32% on `CascadedTanks`, where `Poly2Volterra` reaches RMSE = `0.62831`). Because `Poly2Volterra` fits explicit quadratic cross-lag products on scalar time-series windows ($L_"fir" = 32$ or $64$) whereas `sinh1` uses odd modal conjugation without even-order self-products, this gap cleanly delineates the physical regime where polynomial Volterra expansions remain superior.

#table(
  columns: (1.55in, auto, auto, auto, auto, auto),
  align: (left, left, left, right, right, right),
  stroke: (x, y) => if y == 0 { (top: 0.8pt, bottom: 0.5pt) } else { none },
  table.header(
    [*Hardware Benchmark & Split*], [*`sinh1` vs Base [95% CI]*], [*`asym_sinh` vs Base [95% CI]*], [*vs `ScalarDamped`*], [*vs `RidgeQuad`/`Poly2`*], [*Null (%)*]
  ),
  [UCI Gas `Ethylene_CO` (5-fold CV, n = 80)], [+11.36% [+7.49, +16.88]], [+10.38% [+6.41, +16.05]], [+0.75%], [+1.33% (`RidgeQuad`)], [0.00],
  [UCI Gas `Ethylene_CO` (60/40 drift, n = 14)], [+14.09% [+6.92, +28.87]], [+12.27% [+6.05, +24.14]], [-0.75%], [-12.20% (`RidgeQuad`)], [0.00],
  [UCI Gas `Ethylene_Methane` (5-fold CV, n = 53)], [+20.49% [+9.37, +32.47]], [+17.00% [+5.70, +28.38]], [-3.40%], [-4.91% (`RidgeQuad`)], [0.00],
  [UCI Gas `Ethylene_Methane` (60/40 drift, n = 9)], [-12.50% [-63.01, +10.27]], [-13.78% [-67.17, +11.36]], [-1.23%], [-1.01% (`RidgeQuad`)], [0.00],
  [`CascadedTanks` (`official_test`, n = 977)], [+1.26% [+0.28, +2.20]], [+1.84% [+0.49, +3.13]], [+1.45%], [-93.32% (`Poly2Volterra`)], [0.00],
  [`Silverbox` (`multisine`, n = 1,351)], [+0.00% [-0.00, +0.00]], [+0.00% [-0.00, +0.00]], [-0.04%], [-9.41% (`Poly2Volterra`)], [0.00],
  [`Silverbox` (`arrow_full_extrap`, n = 2,525)], [+0.00% [-0.00, +0.00]], [+0.00% [-0.00, +0.00]], [-0.11%], [-17.41% (`Poly2Volterra`)], [0.00],
  [`Silverbox` (`arrow_no_extrap`, n = 1,996)], [+0.00% [-0.00, +0.00]], [+0.00% [-0.00, +0.00]], [-0.06%], [-14.26% (`Poly2Volterra`)], [0.00],
  [`WienerHammerstein` (`official_test`, n = 4,921)], [+0.00% [-0.00, +0.00]], [+0.00% [-0.00, +0.00]], [+0.11%], [-20.17% (`Poly2Volterra`)], [0.00],
)

#figure(
  image("figures/fig2_hardware_sysid.png", width: 98%),
  caption: [Physical hardware system identification gains (a) and regime boundary against quadratic Volterra baselines (b).],
)

== 3.3 Zero-Shot Cross-Context and Cross-Chemistry Single-Gene Perturbation Transfer

We evaluated Layer 0 plus Layer 1 zero-shot transfer across $n = 5,578$ single-gene perturbations spanning 7 cell lines and 3 single-cell chemistries (`10x 3p v3`: `K562` $n = 1,169$, `RPE1` $n = 1,237$, `HepG2` $n = 1,106$, `Jurkat` $n = 1,259$; `10x 5p v3`: `HCT116` $n = 672$, `HEK293T` $n = 74$; `10x Flex`: `H1_hESC` $n = 61$) under primary leave-one-line-out (LOLO, $>= 2$ reference lines per target) against CellGemma E4B [4] (evaluated across 6,324 decoder tasks with first-seen token deduplication removing 5,862 duplicate tokens), CellularAI [5], `SimpleRefMean`, `NoChange`, an $alpha = 0$ transport ablation (`WREN_Core_Ablation_a0_v2`), and two context-deranged nulls (`Deranged_Sigma_Null`, `Deranged_FullContext_Null`). Here `WREN_Core_ChemNorm` and `WREN_Core_RawTrace` use 4 scalar Layer 1 parameters: the 3 core transport parameters ($alpha, lambda_"rel", beta_perp$) plus the reference-line similarity softmax temperature $tau_"sim"$. All models were scored on both the full 6,019-gene intersection (`full_6019`) and the 5,707-gene primary-decoder intersection (`strict_intersection`) using MAE, Perturbation Discrimination Score (PDS), Differential Expression Score (DES), composite Overall VCC, context-specific slope (`weighted_slope_arc`), and context-specific residual correlation (`weighted_r_ctx`) [3].

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  align: (left, right, right, right, right, right, right),
  stroke: (x, y) => if y == 0 { (top: 0.8pt, bottom: 0.5pt) } else { none },
  table.header(
    [*Model (`full_6019`, Pooled n = 5,578)*], [*MAE*], [*PDS*], [*DES*], [*Overall VCC*], [*`slope_arc`*], [*`r_ctx`*]
  ),
  [`SimpleRefMean`], [0.054609], [0.67446], [0.18672], [+0.15126], [0.00000], [0.00000],
  [`WREN_Core_ChemNorm` (4 scalar params)], [0.050094], [0.63504], [0.17276], [+0.14945], [+0.04123], [+0.16516],
  [`WREN_Core_RawTrace` (4 scalar params)], [0.049485], [0.62303], [0.18455], [+0.14942], [+0.04638], [+0.17884],
  [`WREN_Core_Ablation_a0_v2` ($alpha = 0$)], [0.050539], [0.62843], [0.16857], [+0.14073], [+0.02525], [+0.11849],
  [`Deranged_Sigma_Null`], [0.050337], [0.62270], [0.16600], [+0.13733], [+0.03015], [+0.12670],
  [`Deranged_FullContext_Null`], [0.050775], [0.62031], [0.16434], [+0.13234], [+0.02597], [+0.10736],
  [`CellularAI_Public`], [0.049453], [0.54183], [0.14777], [+0.08292], [+0.02468], [+0.11129],
  [`CellGemma_NTCUnitMatched`], [0.051457], [0.50300], [0.09803], [+0.02705], [+0.00431], [+0.02190],
  [`CellGemma_Raw`], [0.054945], [0.50434], [0.11015], [+0.00949], [+0.00533], [+0.02308],
  [`NoChange`], [0.051466], [0.50000], [0.02492], [0.00000], [0.00000], [0.00000],
)

Pooled across all 7 cell lines on `full_6019`, `WREN_Core_ChemNorm` beats `CellGemma_NTCUnitMatched` by `+0.12240` (`[+0.11637, +0.12846]`, $p = 1.0$), `CellGemma_Raw` by `+0.13995` (`[+0.13234, +0.14768]`, $p = 1.0$), `CellularAI_Public` by `+0.06653` (`[+0.06163, +0.07146]`, $p = 1.0$), the $alpha = 0$ ablation by `+0.00872` (`[+0.00764, +0.00982]`, $p = 1.0$), `Deranged_Sigma_Null` by `+0.01211` (`[+0.01077, +0.01350]`, $p = 1.0$), and `Deranged_FullContext_Null` by `+0.01711` (`[+0.01550, +0.01881]`, $p = 1.0$). Against `SimpleRefMean`, `WREN_Core_ChemNorm` reduces MAE by `0.00451` (`[+0.00443, +0.00460]`, $p = 1.0$) and captures genuine context specificity (`weighted_slope_arc = +0.04123`, `weighted_r_ctx = +0.16516` versus `0.00000`), while trailing on PDS (`-0.03943`) and DES (`-0.01395`), producing a statistical tie on pooled Overall VCC (`-0.00181 [-0.00400, +0.00035]`, $p = 0.0524$). Rankings remain identical on `strict_intersection` (5,707 genes): `WREN_Core_ChemNorm` (`+0.14693`) beats `CellularAI_Public` (`+0.08019`, `+0.06673`, $p = 1.0$), `CellGemma_NTCUnitMatched` (`+0.02595`, `+0.12097`, $p = 1.0$), and `CellGemma_Raw` (`+0.00697`, `+0.13995`, $p = 1.0$), and ties `SimpleRefMean` (`+0.14743`, `-0.00051 [-0.00274, +0.00175]`, $p = 0.3340$).

Stratifying by CellGemma E4B pretraining exposure clarifies generalization across unseen contexts. On the five lines present in CellGemma pretraining (`in_pretraining_5`, $n = 4,832$), `WREN_Core_ChemNorm` attains Overall VCC = `+0.15754` (`weighted_slope_arc = +0.04233`) versus `+0.08061` for `CellularAI_Public` (`+0.07693`, $p = 1.0$) and `+0.03405` for `CellGemma_NTCUnitMatched` (`+0.12349`, $p = 1.0$). On the two unseen `10x 5p` lines (`unseen_by_cellgemma_2`, $n = 746$: `HCT116` and `HEK293T`), `CellGemma_NTCUnitMatched` collapses negative (`-0.02332`, PDS = `0.50016`, DES = `0.00820`, `weighted_slope_arc = +0.00067`; `CellGemma_Raw = -0.03305`) even under best-of-two decoder selection (`vcc` chosen over `k562`, which scored `-0.07053` on `HCT116` and `-0.09945` on `HEK293T`). `WREN_Core_ChemNorm` holds `+0.07368` (`+0.09700 [+0.08180, +0.11317]`, $p = 1.0$ over `CellGemma_NTCUnitMatched`; `+0.01005 [+0.00391, +0.01607]`, $p = 0.9995$ over `SimpleRefMean` at `+0.06362`). On these two unseen lines, `CellularAI_Public` edges `WREN_Core_ChemNorm` on Overall VCC (`+0.09410` vs `+0.07368`, diff `-0.02042 [-0.03733, -0.00259]`, $p = 0.0113$) via lower MAE (`0.035316` vs `0.041542`) and higher DES (`0.22518` vs `0.10017`), whereas `WREN_Core_ChemNorm` leads on PDS (`0.66514` vs `0.54284`, `+0.12231`, $p = 1.0$) and `weighted_slope_arc` (`+0.03413` vs `+0.01155`; `WREN_Core_RawTrace` reaches `+0.08044` VCC and `+0.05369` `weighted_slope_arc`).

Two stricter stress tests expose exact Layer 1 failure boundaries. First, under strict cross-chemistry transfer (`10x 3p + Flex -> 10x 5p`, holding out both `10x 5p` lines simultaneously), unit-mean-eigenvalue normalization raises `HCT116` ($n = 661$) from `-0.00490` (`WREN_Core_RawTrace`) to `+0.03694` (`WREN_Core_ChemNorm`, gain `+0.04184 [+0.03528, +0.04873]`, $p = 1.0$) and beats `Deranged_Sigma_Null` (`+0.01182`, `+0.02512`, $p = 1.0$), yet trails `WREN_Core_Ablation_a0_v2` (`+0.08721`), `SimpleRefMean` (`+0.06787`), and `CellularAI_Public` (`+0.12614`). On `HEK293T` ($n = 63$), `WREN_Core_ChemNorm` improves over `WREN_Core_RawTrace` (`-0.02583` vs `-0.03740`, $p = 0.8623$) with positive `r_ctx = +0.08838`, but remains negative because inner CV tuned an overly strong exponent ($alpha = 0.75$) without `10x 5p` calibration (`WREN_Core_Ablation_a0_v2 = +0.03437`, `CellularAI_Public = +0.09291`). Second, in the single-reference regime ($>= 1$ ref: `HEK293T` $n = 3,289$, `H1_hESC` $n = 116$), all tested models score negative Overall VCC relative to `NoChange`, with `WREN_Core_ChemNorm` (`-0.59714` on `HEK293T`, `-0.06510` on `H1_hESC`) outperforming `SimpleRefMean` (`-0.79457`, `-0.13292`) while trailing `CellularAI_Public` (`-0.32312`, `-0.04165`).

#figure(
  image("figures/fig3_single_gene_transfer.png", width: 98%),
  caption: [Zero-shot single-gene perturbation transfer across 7 human cell lines and 3 capture chemistries (`n = 5,578`, `full_6019`).],
)

== 3.4 Combinatorial Perturbation and Drug-Combination Sensitivity, Synergy, and Vital-Organ Selectivity

We first tested transcriptomic pair prediction directly using frozen `wren_core.py` on Norman 2019 [6] and a 12-cell-line multi-context combinatorial drug panel. On Norman 2019 (5-fold held-out-pair CV), Track B reduces RMSE from `0.11020` (plain linear) to `0.09640` (+12.52% `[+10.02, +15.05]`, $p = 1.0$) and beats `ScalarDampedLin` (`0.09756`) by +1.19% (`[+0.46, +2.03]`, $p = 0.9994$), maintaining positive gains across `both_seen` (+16.80% `[+12.06, +21.40]`), `one_unseen` (+7.65% `[+4.97, +10.29]`), and `both_unseen` (+15.28% `[+10.53, +20.09]`) subsets. On the 12-cell-line combinatorial panel, Tier 1 and Layer 0 denoising alone (`DenoisedLin`, per-line $Sigma_0$) reduces RMSE by +22.67% (`[+21.95, +23.40]`) over plain linear, whereas zero-pair Track A $Phi_theta$ gains +15.57% over plain linear while trailing `DenoisedLin` by -9.18% (`[-10.69, -7.67]`); standalone Track A dose-ray extrapolation stays near zero on SciPlex (-0.18% `[-3.25, +2.44]`) and Tahoe (+0.58% `[-0.14, +1.43]`). Adding the 5-parameter core Layer 2 resolvent with per-line resting covariance scaling (Track B) yields +50.84% (`[+49.92, +51.73]`) over plain linear, +36.06% (`[+34.70, +37.38]`) over denoised linear, +0.48% (`[+0.20, +0.75]`, $p = 0.9997$) over `ScalarDampedDenoisedLin`, and +1.54% (`[+0.98, +2.10]`) over zero prediction on Leave-4-Lines-Out ($alpha = 1.000$), with consistent gains on Leave-Drug-Cluster-Out (+50.67% / +36.21% / +0.68% `[+0.36, +1.00]`, $alpha = 0.960$) and Double-Blind (+50.59% / +35.75% / +0.63% `[+0.36, +0.91]`, $alpha = 0.880$).

Next, we evaluated phenotypic drug-combination sensitivity (`css_ri`) and excess synergy (`synergy_bliss`, `synergy_zip`, `synergy_loewe`) by coupling frozen `wren_core.py` outputs into a separate `PhenotypeReadoutHead`. An initial unguarded pilot on SciPlex x DrugComb (99 consensus pairs across 26 drugs in 3 disjoint clusters of 9, 9, and 8 drugs; 1,018.8s) demonstrated held-out synergy signal (`WREN_Core_Plus_SingleAgent` Bliss $r = +0.5665$, ZIP $r = +0.6081$ vs `Best_Single_Agent` `+0.1960` and `+0.2030`) but exposed catastrophic out-of-distribution extrapolation on `disjoint_both_unseen` ($n = 50$, unguarded `WREN_Core_TxOnly` `css_ri` $R^2 = -5.3463$). Introducing a log-bounded zero-init residual readout head with grouped inner-CV Do-No-Harm gating eliminated this blow-up in the scaled `PIE_tahoe100m` x DrugComb v1.5 benchmark (198 drugs, 1,666 unique pairs, 38,868 combination rows; 6,340 exact-cell rows across 555 pairs and 17 lines; 436 NCI-ALMANAC pairs; 1,169.39s on CPU).

#table(
  columns: (auto, auto, auto, auto, auto, auto, auto),
  align: (left, right, right, right, right, right, right),
  stroke: (x, y) => if y == 0 { (top: 0.8pt, bottom: 0.5pt) } else { none },
  table.header(
    [*Split & Target*], [*`Best_Single` (r)*], [*`SA_Only` (r/$R^2$)*], [*`Lin+SA` (r/$R^2$)*], [*`WREN+SA` (r/$R^2$)*], [*`WREN_Tx` (r)*], [*Null (20s r)*]
  ),
  [`held_out_pair` `css_ri` (1,666)], [+0.9009], [+0.9007 / +0.811], [+0.9104 / +0.829], [+0.9100 / +0.828], [+0.5184], [+0.0072],
  [`held_out_pair` `synergy_bliss`], [+0.0167], [+0.3753 / +0.141], [+0.4449 / +0.198], [+0.4391 / +0.192], [+0.2946], [+0.0057],
  [`held_out_pair` `synergy_zip`], [-0.0044], [+0.3640 / +0.133], [+0.4479 / +0.200], [+0.4395 / +0.192], [+0.3078], [+0.0065],
  [`held_out_pair` `synergy_loewe`], [+0.1020], [+0.2039 / +0.042], [+0.2068 / +0.041], [+0.2045 / +0.038], [+0.0689], [-0.0006],
  [`nci_almanac` `css_ri` (436)], [+0.8786], [+0.9102 / +0.829], [+0.9305 / +0.866], [+0.9304 / +0.865], [+0.5939], [+0.0060],
  [`nci_almanac` `synergy_bliss`], [+0.2311], [+0.3520 / +0.124], [+0.4691 / +0.220], [+0.5058 / +0.250], [+0.2435], [-0.0080],
  [`nci_almanac` `synergy_zip`], [+0.1850], [+0.3667 / +0.134], [+0.4862 / +0.233], [+0.5291 / +0.279], [+0.2719], [-0.0011],
  [`nci_almanac` `synergy_loewe`], [+0.4241], [+0.5859 / +0.343], [+0.6330 / +0.400], [+0.6356 / +0.404], [+0.2353], [+0.0022],
  [`leave_lines_out` `css_ri` (6,340)], [+0.8098], [+0.8323 / +0.693], [+0.8268 / +0.646], [+0.8335 / +0.629], [+0.2462], [+0.0009],
  [`leave_lines_out` `synergy_bliss`], [+0.1980], [+0.3023 / +0.091], [+0.3033 / +0.030], [+0.3073 / +0.059], [+0.0523], [+0.0005],
  [`leave_lines_out` `synergy_zip`], [+0.0332], [+0.2709 / +0.073], [+0.2938 / +0.021], [+0.2647 / +0.028], [+0.1159], [+0.0004],
  [`leave_lines_out` `synergy_loewe`], [+0.0955], [+0.3834 / +0.147], [+0.4112 / +0.040], [+0.4004 / +0.157], [+0.1367], [+0.0007],
  [`disjoint_both` `css_ri` (1,419)], [+0.9103], [+0.9090 / +0.732], [+0.8726 / +0.649], [+0.9037 / +0.789], [-0.0328], [-0.0100],
  [`disjoint_both` `synergy_bliss`], [-0.0080], [+0.1960 / -0.000], [+0.1154 / -0.079], [+0.0660 / -0.098], [-0.0395], [+0.0023],
  [`disjoint_both` `synergy_zip`], [-0.0321], [+0.2446 / +0.007], [+0.1455 / -0.068], [+0.0471 / -0.131], [-0.0468], [+0.0024],
  [`disjoint_both` `synergy_loewe`], [-0.1162], [-0.0071 / -0.214], [-0.0007 / -0.012], [-0.0072 / -0.039], [-0.0102], [-0.0148],
)

Apples-to-apples controls using the identical residual head isolate the exact contribution of transcriptomics and nonlinear scattering. On `held_out_pair_5fold`, `WREN_Core_Plus_SA` beats `SA_Features_Only` on `css_ri` (`+0.0094 [+0.0059, +0.0130]`, $p = 1.0$), `synergy_bliss` (`+0.0638 [+0.0393, +0.0887]`, $p = 1.0$), and `synergy_zip` (`+0.0755 [+0.0503, +0.1008]`, $p = 1.0$), while tying `Plain_Linear_Plus_SA` (`-0.0004`, `-0.0058`, `-0.0084`, $p = 0.0697$ to $0.3328$). On `nci_almanac_5fold` ($n = 436$), `WREN_Core_Plus_SA` beats `SA_Features_Only` across all four endpoints (`css_ri` `+0.0201`, Bliss `+0.1537 [+0.0668, +0.2519]`, ZIP `+0.1624 [+0.0868, +0.2461]`, Loewe `+0.0497 [+0.0138, +0.0840]`, all $p >= 0.9971$) and outperforms `Plain_Linear_Plus_SA` on `synergy_zip` (`+0.0429 [+0.0001, +0.0855]`, $p = 0.9754$) while trending ahead on `synergy_bliss` (`+0.0366 [-0.0108, +0.0851]`, $p = 0.9349$). On `leave_cell_lines_out_5fold` (17 unseen cancer lines), `WREN_Core_Plus_SA` beats `Best_Single_Agent` on all four endpoints ($p >= 0.9999$), yet `SA_Features_Only` already accounts for most of the variance once single-agent kill curves are measured (Bliss diff `+0.0051`, $p = 0.6632$; ZIP `-0.0062`, $p = 0.3588$; Loewe `+0.0170`, $p = 0.9419$). Before single-agent potency is measured, pure transcriptomic `WREN_Core_TxOnly` beats `Plain_Linear_Delta` on unseen lines for `css_ri` (`+0.2462` vs `-0.2422`, `+0.4884 [+0.4049, +0.5665]`, $p = 1.0$), `synergy_bliss` (`+0.0523` vs `0.0000`, $p = 0.9997$), and `synergy_loewe` (`+0.1367` vs `+0.0646`, $p = 0.9991$). On `disjoint_both_unseen` (1,419 pairs) and `disjoint_at_least_one_unseen` (1,666 pairs), the Do-No-Harm guard preserves `css_ri` ($r = +0.9037$, $R^2 = +0.7889$, beating `Plain_Linear_Plus_SA` by `+0.0311`, $p = 1.0$), whereas `SA_Features_Only` (`+0.1960` Bliss, `+0.2446` ZIP) clearly outperforms both `Plain_Linear_Plus_SA` (`+0.1154`, `+0.1455`) and `WREN_Core_Plus_SA` (`+0.0660`, `+0.0471`) on unseen-drug synergy. Across all 20 split-target cells, 20-seed `Deranged_DrugPair_Null` collapses cleanly ($r = -0.0148$ to `+0.0083`).

To assess off-target organ risk across Heart, Liver, Brain, and Kidney, we applied a two-layer GTEx v11 selectivity filter combining Layer 1 full-transcriptome organ stress (18,151 genes in Tahoe-100M; 936 in SciPlex) with Layer 2 full-catalog (73,321-gene) drug-target vital-organ TPM [12]. In the SciPlex audit (99 pairs), 34 high-vital-TPM targets were absent from cancer variable-gene panels and caught solely by Layer 2, yielding 91 flagged, 7 caution, and 1 pass-selective pairs. Across all 1,666 Tahoe-100M pairs, the two-layer filter partitioned candidates into `369 PASS_SELECTIVE`, `547 CAUTION_TARGET_ORGAN`, and `750 FLAG_CYTOTOXIC_OR_HIGH_VITAL_TPM`. The top-30 `PASS_SELECTIVE` shortlist is retained privately offline under byte-verified SHA-256 `b382acbef9c69cfbf209c2597cd891aee3d6f0bad2f8aaecfd2b5b1464a84402` with zero individual drug names or filtering thresholds disclosed.

#figure(
  image("figures/fig4_combinatorial_pharmacology.png", width: 98%),
  caption: [DrugComb v1.5 and NCI-ALMANAC synergy (a), transcriptomic combination transfer (b), and 2-layer GTEx v11 selectivity tiers (c).],
)

= 4. Discussion & Limitations

Empirical testing across synthetic physics, physical hardware, single-gene transfer, and combinatorial pharmacology maps both the strengths and concrete failure boundaries of frozen `wren_core.py` (v1.0.0). Where system dynamics involve saturating or interacting modes across shifting resting covariances, enforcing zero-identity, exact subspace cocycles, and an analytical Frobenius stability floor yields consistent CPU performance without large neural networks. Where those structural assumptions do not match the data-generating mechanism, the operator fails predictably and transparently.

Five boundaries constrain the current v1.0.0 operator. First, when both drugs in a test combination come from held-out drug clusters (`disjoint_both_unseen`, 1,419 pairs), transcriptomic features overfit across drug classes and `WREN_Core_Plus_SA` trails `SA_Features_Only` on excess synergy (`+0.0660` vs `+0.1960` Bliss; `+0.0471` vs `+0.2446` ZIP) while preserving `css_ri` ($r = +0.9037$, $R^2 = +0.7889$). Generalizing excess synergy across completely unseen chemical scaffolds requires molecular structure or target-binding priors beyond single-agent gene expression. Second, on 1D physical time-series benchmarks with smooth weak nonlinearities or strong quadratic lag terms (`Silverbox`, `WienerHammerstein`, `CascadedTanks`), `Poly2Volterra` beats low-rank odd conjugation by 9.41% to 93.32% because exact odd bijections omit quadratic self-terms by construction. Third, in zero-shot single-gene transfer, `SimpleRefMean` matches pooled Overall VCC (`+0.15126` vs `+0.14945`) through higher PDS and DES despite zero context-specific slope (`weighted_slope_arc = 0.00000`), and `CellularAI_Public` outperforms `WREN_Core_ChemNorm` on `unseen_by_cellgemma_2` (`+0.09410` vs `+0.07368`), strict `10x 5p` cross-chemistry (`HEK293T` `+0.09291` vs `-0.02583`), and single-reference holdouts ($>= 1$ ref). Fourth, cancer-line highly variable gene panels omit canonical organ-toxicity markers (34 high-vital-TPM targets missed by Layer 1 in SciPlex), making full-catalog 73,321-gene GTEx v11 target mapping mandatory for selectivity screening. Fifth, all drug-combination sensitivity, synergy, and vital-organ selectivity outputs are retrospective computational predictions requiring prospective dose-matrix and primary-tissue toxicity validation prior to any translational or clinical claim.

Every core benchmark in this study executed on local CPU hardware without GPU acceleration (460.2s for all 13 synthetic ODE/PDE systems plus Norman 2019 and the 12-cell-line panel; 139.97s for physical hardware; 1,505.9s for the 7-line CPU transfer ladder and 330.77s for final scoring against CellGemma E4B; 1,018.8s for the SciPlex pilot; and 1,169.39s for the Tahoe-100M x DrugComb v1.5 evaluation). Only the external CellGemma E4B comparator required GPU inference across sharded evaluation tasks.

= 5. Methods & Reproducibility

== Operator Integrity and Software Verification

All results were produced using unmodified `wren_core.py` (v1.0.0, Apache-2.0, byte-verified SHA-256 `8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1`). Unit tests (`tests/test_invariants.py`, 6/6 passing) verify exact zero-identity ($<= 4.44 times 10^(-16)$), undirected swap symmetry ($0.0$), zero-initialized conditioning ($0.0$), non-negativity floor preservation ($0.0$), subspace group cocycle and inverse identities ($<= 1.91 times 10^(-15)$), simultaneous and cross-chemistry scale invariance ($1.78 times 10^(-15)$ and $2.89 times 10^(-15)$), adversarial spectral stability ($lambda_"min"("Sym"(R)) = 0.15022 >= 0.15$, orthogonal denominator $0.1500005 >= 0.15$), and $O(||u||^2)$ small-amplitude scaling ($99.62 times$ at $10 times$ input).

== Synthetic Systems and Physical Hardware Protocols

Synthetic systems (13 ODE and PDE worlds) were evaluated at subspace rank $r = 14$ (`lowrank_m = 2`, `eps_min = 0.15`, `tau_lin = 0.05`) using `sinh1`, `asym_sinh`, and `quad_cubic`, with `ContinuumAdvectionModule` tested side-by-side on Burgers and Gray-Scott. On UCI Gas (16 physical MOX sensors) [15], steady-state plateaus were partitioned into clean air, single gas A, single gas B, and mixtures (`Ethylene_CO`: 366 plateaus, 89/71/110/96; `Ethylene_Methane`: 341 plateaus, 97/74/88/82) and evaluated under 5-fold held-out-pair CV ($n = 80$, $n = 53$) and 60/40 chronological drift ($n = 14$, $n = 9$). On `nonlinearbenchmark.org` [16], windowed FIR inputs ($L_"fir" = 64$ for `Silverbox` and `WienerHammerstein`, $L_"fir" = 32$ for `CascadedTanks`; $G_"window" = 16$, exponential moving average factors `0.5962`, `0.3833`, `0.0595`) were evaluated on official test splits (`1,351`, `2,525`, `1,996`, `4,921`, and `977` test windows) against `BLA`, `ScalarDampedBLA`, and `Poly2Volterra`.

== Single-Gene Perturbation Transfer Protocol

Single-gene CRISPRi transfer evaluated $n = 5,578$ perturbations with $>= 2$ reference lines across 7 human cell lines (`K562`, `RPE1`, `HepG2`, `Jurkat`, `HCT116`, `HEK293T`, `H1_hESC`) over 6,019 shared genes (`full_6019`) and 5,707 primary-decoder genes (`strict_intersection`), plus secondary $>= 1$-reference holdouts (`HEK293T` $n = 3,289$, `H1_hESC` $n = 116$) and strict `10x 3p + Flex -> 10x 5p` holdouts (`HCT116` $n = 661$, `HEK293T` $n = 63$). Layer 1 hyperparameters (`l0_mode`, $r = 48$, $alpha$, $lambda_"rel"$, $beta_perp$, $tau_"sim"$) were tuned strictly on inner leave-one-reference-line-out folds without touching the held-out target line. `CellularAI` summary bundles used constant scale `0.15` across reference lines (because per-perturbation standard errors are unpublished in PIE). CellGemma E4B outputs (6,324 unique target-decoder tasks, 0 NaNs) were decoded with verified first-seen gene deduplication (5,862 duplicate tokens removed) and evaluated under both raw (`CellGemma_Raw`) and control-unit-matched (`CellGemma_NTCUnitMatched`) scaling, selecting the better decoder (`vcc` vs `k562`) on the two unseen lines.

== Combinatorial Biology, DrugComb Screening, and Statistical Inference

Norman 2019 [6] used 5-fold held-out-pair CV stratified into `both_seen`, `one_unseen`, and `both_unseen` pairs; the 12-cell-line combinatorial drug panel used Leave-4-Lines-Out, Leave-Drug-Cluster-Out, and Double-Blind splits. For phenotypic screening, `PIE_tahoe100m` (56,827 pseudobulk rows, 18,151 genes, 50 contexts, 361 normalized drugs) was streamed into a compact slice (198 overlapping drugs, 2,385 selected genes plus exact 18,151-gene GTEx v11 Layer-1 organ stress) joined to DrugComb v1.5 (38,868 combination rows, 1,666 unique pairs; 6,340 exact-cell rows across 555 pairs and 17 lines) [10] and NCI-ALMANAC (436 pairs across 11 matched lines) [11]. Pure transcriptomic models (`Plain_Linear_Delta`, `WREN_Core_TxOnly`) were strictly isolated from single-agent potency features; in `leave_cell_lines_out_5fold`, `wren_core.py` was fit solely on training-line deltas with zero test-line leakage; cross-cluster pairs in `disjoint_at_least_one_unseen` were assigned uniquely to `min(cluster(a), cluster(b))` without overwrite; and inner-CV Do-No-Harm gating was grouped by pair or cell line. All uncertainty intervals use 10,000-resample paired (or pair-clustered) bootstrap estimates (95% CI and empirical $p_"positive"$). Null controls use circular/deranged permutations (single-seed on deterministic systems; 20-seed mean $r$ on DrugComb).

== Code & Data Availability

#table(
  columns: (auto, auto, auto),
  align: (left, left, left),
  stroke: (x, y) => if y == 0 { (top: 0.8pt, bottom: 0.5pt) } else { none },
  table.header([*Artifact*], [*Purpose*], [*Location (`wren_core_release/`)*]),
  [Frozen operator (`v1.0.0`, Apache-2.0)], [Reference implementation (`8659bf58...`)], [`wren_core.py`],
  [Mathematical invariant test suite], [6/6 theorem & invariance checks], [`tests/test_invariants.py`],
  [Synthetic & combo validation report], [13 ODE/PDE systems, Norman 2019, 12-line panel], [`results/synthetic_and_combo_benchmarks.json`],
  [Physical hardware report], [UCI Gas (`Ethylene_CO`, `Ethylene_Methane`) & SysID], [`results/hardware_sysid_benchmarks.json`],
  [Single-gene CPU ladder & cross-chem], [7-line LOLO, strict `3p+Flex -> 5p`, `>= 1` ref], [`results/single_gene_transfer_cpu_v2.json`],
  [Single-gene vs CellGemma E4B report], [Final $n = 5,578$ / 6,324 tasks + 95% CIs], [`results/single_gene_transfer_vs_cellgemma.json`],
  [SciPlex x DrugComb pilot], [99 consensus pairs, 26 drugs, unguarded audit], [`results/drugcomb_sciplex_pilot.json`],
  [Tahoe-100M x DrugComb & ALMANAC], [1,666 pairs, 436 ALMANAC pairs, GTEx v11 tiers], [`results/drugcomb_tahoe_benchmark.json`],
  [Offline IP timestamp proof], [Public SHA-256 `b382acbe...` + OpenTimestamps `.ots`], [`ip_seal/top30_sealed_sha256.txt`],
)

= References

#set text(size: 8.8pt)
#set par(leading: 0.55em, spacing: 0.45em)

1. Lotfollahi, M. et al. Predicting cellular responses to complex perturbations in high-throughput screens. _Molecular Systems Biology_ *19*(6), e11517 (2023). DOI: #link("https://doi.org/10.15252/msb.202211517")[10.15252/msb.202211517].
2. Schoukens, J. & Ljung, L. Nonlinear system identification: A user-oriented road map. _IEEE Control Systems Magazine_ *39*(6), 28-99 (2019). DOI: #link("https://doi.org/10.1109/MCS.2019.2938121")[10.1109/MCS.2019.2938121].
3. Roohani, Y. H. et al. Virtual Cell Challenge: Toward a Turing test for the virtual cell. _Cell_ *188*(13), 3370-3374 (2025). DOI: #link("https://doi.org/10.1016/j.cell.2025.06.008")[10.1016/j.cell.2025.06.008].
4. Google DeepMind. CellGemma E4B (`google/cellgemma-e4b`). Hugging Face model card (2026). URL: #link("https://huggingface.co/google/cellgemma-e4b")[huggingface.co/google/cellgemma-e4b].
5. Illumina. CellularAI: Predicting single-cell responses to genetic perturbations. GitHub repository (2026). URL: #link("https://github.com/Illumina/CellularAI")[github.com/Illumina/CellularAI].
6. Norman, T. M. et al. Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. _Science_ *365*(6455), 786-793 (2019). DOI: #link("https://doi.org/10.1126/science.aax4438")[10.1126/science.aax4438].
7. Srivatsan, S. R. et al. Massively multiplex chemical transcriptomics at single-cell resolution. _Science_ *367*(6473), 45-51 (2020). DOI: #link("https://doi.org/10.1126/science.aax6234")[10.1126/science.aax6234].
8. Zhang, J. et al. Tahoe-100M: A giga-scale single-cell perturbation atlas for context-dependent gene function and cellular modeling. _bioRxiv_ (2025). DOI: #link("https://doi.org/10.1101/2025.02.20.639398")[10.1101/2025.02.20.639398].
9. Arc Institute. PIE: Generalizing perturbation effects across unseen perturbations, contexts and datasets. _bioRxiv_ (2026). DOI: #link("https://doi.org/10.64898/2026.10.02.756297")[10.64898/2026.10.02.756297].
10. Zheng, S. et al. DrugComb update: a more comprehensive drug sensitivity data repository and analysis portal. _Nucleic Acids Research_ *49*(W1), W174-W184 (2021). DOI: #link("https://doi.org/10.1093/nar/gkab438")[10.1093/nar/gkab438].
11. Holbeck, S. L. et al. The National Cancer Institute ALMANAC: A comprehensive screening resource for the detection of anticancer drug pairs with enhanced therapeutic activity. _Cancer Research_ *77*(13), 3564-3576 (2017). DOI: #link("https://doi.org/10.1158/0008-5472.CAN-17-0489")[10.1158/0008-5472.CAN-17-0489].
12. The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. _Science_ *369*(6509), 1318-1330 (2020). DOI: #link("https://doi.org/10.1126/science.aaz1776")[10.1126/science.aaz1776] (with GTEx Portal v11 release, #link("https://gtexportal.org")[gtexportal.org]).
13. James, W. & Stein, C. Estimation with quadratic loss. In _Proc. 4th Berkeley Symp. Math. Statist. Prob._, Vol. 1, pp. 361-379 (Univ. California Press, 1961).
14. Kubo, R. Statistical-mechanical theory of irreversible processes. I. General theory and simple applications to magnetic and conduction problems. _J. Phys. Soc. Jpn._ *12*(6), 570-586 (1957). DOI: #link("https://doi.org/10.1143/JPSJ.12.570")[10.1143/JPSJ.12.570].
15. Fonollosa, J., Sheik, S., Huerta, R. & Marco, S. Reservoir computing compensates slow response of chemosensor arrays exposed to fast varying gas concentrations in continuous monitoring. _Sensors and Actuators B: Chemical_ *215*, 618-629 (2015). DOI: #link("https://doi.org/10.1016/j.snb.2015.03.028")[10.1016/j.snb.2015.03.028].
16. Wigren, T. & Schoukens, J. Three free data sets for development and benchmarking in nonlinear system identification. _ECC 2013_, pp. 2933-2938 (2013). DOI: #link("https://doi.org/10.23919/ECC.2013.6669201")[10.23919/ECC.2013.6669201]; Schoukens, M. & Noel, J.-P. Three benchmarks addressing open challenges in nonlinear system identification. _IFAC-PapersOnLine_ *50*(1), 446-451 (2017). DOI: #link("https://doi.org/10.1016/j.ifacol.2017.08.071")[10.1016/j.ifacol.2017.08.071].
