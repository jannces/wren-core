"""WREN-Core v1: Unified Metric-Conjugate Susceptibility & Scattering Operator (Layers 0, 1, 2).

Layers:
  - Layer 0: Separated Wall-1 Empirical-Bayes / Wiener + James-Stein measurement denoising.
  - Layer 1: Subspace-restricted fractional resting susceptibility transport with per-context
             ridge lambda_c (exact group cocycle / zero holonomy) + orthogonal damping beta_perp.
             Continuum spatial advection is kept strictly separate for explicit PDE scope tests.
  - Layer 2: Explicit invertible conjugation Phi_theta (zero silent swaps) + Sign-Split Schur-Dyson
             Resolvent with smooth analytical Frobenius spectral floor (>= eps_min > 0) preserving
             < 1e-14 zero-identity, plus optional zero-initialized conditioning.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.optimize import minimize


# ---- Smooth Primitives & Scalar Bijections ----

def _softplus(x: np.ndarray | float) -> np.ndarray:
    xa = np.asarray(x, dtype=np.float64)
    return np.where(xa > 25.0, xa, np.log1p(np.exp(np.clip(xa, -40.0, 25.0))))


def _phi_delta(x: np.ndarray, delta: float = 1e-4) -> np.ndarray:
    """C^infty non-negative absolute-value surrogate with exact phi_delta(0) == 0."""
    xa = np.asarray(x, dtype=np.float64)
    return np.sqrt(xa * xa + delta * delta) - delta


def psi_beta(x: np.ndarray, alpha: np.ndarray | float) -> np.ndarray:
    """Lipschitz-bounded C^1-bijective odd warp on R."""
    x_arr = np.asarray(x, dtype=np.float64)
    b = np.broadcast_to(np.asarray(alpha, dtype=np.float64), x_arr.shape)
    out = np.empty_like(x_arr, dtype=np.float64)
    pos = b > 1e-4
    neg = b < -1e-4
    mid = ~(pos | neg)
    T = 2.0
    S_T, C_T = np.sinh(T), np.cosh(T)
    if np.any(pos):
        sp = np.sqrt(b[pos])
        xp = x_arr[pos]
        ax = np.abs(sp * xp)
        out[pos] = np.where(
            ax <= T,
            np.sinh(np.clip(sp * xp, -T, T)) / sp,
            np.sign(xp) * (S_T + C_T * (ax - T)) / sp,
        )
    if np.any(neg):
        sn = np.sqrt(-b[neg])
        xn = x_arr[neg]
        ax = np.abs(sn * xn)
        out[neg] = np.where(
            ax <= S_T,
            np.arcsinh(np.clip(sn * xn, -S_T, S_T)) / sn,
            np.sign(xn) * (T + (ax - S_T) / C_T) / sn,
        )
    if np.any(mid):
        out[mid] = x_arr[mid] + (b[mid] / 6.0) * (x_arr[mid] ** 3)
    return out


def psi_beta_inv(u: np.ndarray, alpha: np.ndarray | float) -> np.ndarray:
    return psi_beta(u, -np.asarray(alpha, dtype=np.float64))


def psi_asym(x: np.ndarray, gamma: np.ndarray | float) -> np.ndarray:
    """Global C^1-bijective asymmetric log-exp warp with exact psi_asym(0) == 0."""
    x_arr = np.asarray(x, dtype=np.float64)
    g = np.broadcast_to(np.asarray(gamma, dtype=np.float64), x_arr.shape)
    out = np.empty_like(x_arr, dtype=np.float64)
    mid = np.abs(g) <= 1e-4
    act = ~mid
    if np.any(mid):
        xm = x_arr[mid]
        out[mid] = xm + 0.5 * g[mid] * (xm * xm)
    if np.any(act):
        ga = g[act]
        xa = x_arr[act]
        gx = ga * xa
        e_m1, e_p4 = np.exp(-1.0), np.exp(4.0)
        out[act] = np.where(
            gx < -1.0,
            ((e_m1 - 1.0) + e_m1 * (gx + 1.0)) / ga,
            np.where(
                gx > 4.0,
                ((e_p4 - 1.0) + e_p4 * (gx - 4.0)) / ga,
                np.expm1(np.clip(gx, -1.0, 4.0)) / ga,
            ),
        )
    return out


def psi_asym_inv(u: np.ndarray, gamma: np.ndarray | float) -> np.ndarray:
    """Exact global C^1 inverse of psi_asym with exact psi_asym_inv(0) == 0."""
    u_arr = np.asarray(u, dtype=np.float64)
    g = np.broadcast_to(np.asarray(gamma, dtype=np.float64), u_arr.shape)
    out = np.empty_like(u_arr, dtype=np.float64)
    mid = np.abs(g) <= 1e-4
    act = ~mid
    if np.any(mid):
        um = u_arr[mid]
        out[mid] = um - 0.5 * g[mid] * (um * um)
    if np.any(act):
        ga = g[act]
        ua = u_arr[act]
        gu = ga * ua
        e_m1, e_p4 = np.exp(-1.0), np.exp(4.0)
        t_lo, t_hi = e_m1 - 1.0, e_p4 - 1.0
        out[act] = np.where(
            gu < t_lo,
            (((gu - t_lo) / e_m1) - 1.0) / ga,
            np.where(
                gu > t_hi,
                (((gu - t_hi) / e_p4) + 4.0) / ga,
                np.log1p(np.clip(gu, t_lo, t_hi)) / ga,
            ),
        )
    return out


def _shift_periodic(u: np.ndarray, shift: np.ndarray) -> np.ndarray:
    """Linear-interpolated periodic continuum advection with exact zero-shift identity."""
    N, G = u.shape
    grid = np.arange(G, dtype=np.float64)[None, :] - shift
    i0 = np.floor(grid).astype(np.int64) % G
    i1 = (i0 + 1) % G
    frac = grid - np.floor(grid)
    rows = np.arange(N)[:, None]
    return (1.0 - frac) * u[rows, i0] + frac * u[rows, i1]


def _smooth3(u: np.ndarray) -> np.ndarray:
    return 0.25 * np.roll(u, 1, axis=1) + 0.50 * u + 0.25 * np.roll(u, -1, axis=1)


# ---- Shared Coordinate Context ----

@dataclass
class WRENContext:
    U_r: np.ndarray  # (G, r) orthonormal shared basis for Layer 1 and Layer 2
    s_mode: np.ndarray  # (r,) positive modal scale
    s_orth: float  # positive orthogonal RMS scale
    singles_ref: np.ndarray  # (N_ref, G) training single deltas
    x_rest: np.ndarray | None = None  # (G,) resting non-negative baseline for floor
    sigma_sub_map: dict[str, np.ndarray] = field(default_factory=dict)  # ctx_id -> (r, r) PSD
    tr_ref: float | None = None  # mean(trace(Sigma_c,sub)/r) over training contexts only
    is_directed: bool = False
    basis_source: str = "singles_svd"

    @property
    def G(self) -> int:
        return int(self.U_r.shape[0])

    @property
    def r(self) -> int:
        return int(self.U_r.shape[1])

    def split(self, delta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        d = np.asarray(delta, dtype=np.float64)
        z = d @ self.U_r
        o = d - z @ self.U_r.T
        return z, o

    def merge(self, z: np.ndarray, o: np.ndarray) -> np.ndarray:
        return np.asarray(z, dtype=np.float64) @ self.U_r.T + np.asarray(o, dtype=np.float64)


def _sym_psd(M: np.ndarray) -> np.ndarray:
    S = 0.5 * (M + M.T)
    ev, Q = np.linalg.eigh(S)
    ev = np.maximum(ev, 0.0)
    return (Q * ev[None, :]) @ Q.T


def build_wren_context(
    single_deltas: np.ndarray,
    *,
    x_rest: np.ndarray | None = None,
    V_override: np.ndarray | None = None,
    sigma0_full: np.ndarray | None = None,
    sigma0_per_ctx: dict[str, np.ndarray] | None = None,
    sigma0_full_per_ctx: dict[str, np.ndarray] | None = None,
    train_ctx_ids: list[str] | None = None,
    rank: int = 14,
    is_directed: bool = False,
) -> WRENContext:
    """Build ONE shared orthonormal basis U_r and per-context PSD resting covariances."""
    sd = np.asarray(single_deltas, dtype=np.float64)
    N, G = sd.shape
    if V_override is not None:
        V_raw = np.asarray(V_override, dtype=np.float64)
        r = min(rank, V_raw.shape[1], G)
        Q_v, _ = np.linalg.qr(V_raw[:, :r], mode="reduced")
        U_r = Q_v[:, :r]
        basis_source = "resting_V"
    else:
        r = min(rank, max(N - 1, 1), G)
        _, _, Vt = np.linalg.svd(sd, full_matrices=False)
        U_r = Vt[:r].T
        basis_source = "singles_svd"

    z = sd @ U_r
    o = sd - z @ U_r.T
    s_mode = np.sqrt(np.mean(z * z, axis=0)) + 1e-6
    s_orth = float(np.sqrt(np.mean(o * o))) + 1e-6

    sigma_sub_map: dict[str, np.ndarray] = {}
    if sigma0_per_ctx is not None and V_override is not None:
        P = U_r.T @ np.asarray(V_override, dtype=np.float64)
        for cid, S_raw in sigma0_per_ctx.items():
            S_proj = P @ np.asarray(S_raw, dtype=np.float64) @ P.T
            sigma_sub_map[str(cid)] = _sym_psd(S_proj)
    elif sigma0_full_per_ctx is not None:
        for cid, S_full in sigma0_full_per_ctx.items():
            sigma_sub_map[str(cid)] = _sym_psd(U_r.T @ np.asarray(S_full, dtype=np.float64) @ U_r)
    elif sigma0_full is not None:
        sigma_sub_map["default"] = _sym_psd(U_r.T @ np.asarray(sigma0_full, dtype=np.float64) @ U_r)

    tr_ref = None
    if sigma_sub_map:
        ref_keys = [k for k in (train_ctx_ids or list(sigma_sub_map.keys())) if k in sigma_sub_map]
        if ref_keys:
            tr_ref = float(np.mean([np.trace(sigma_sub_map[k]) / r for k in ref_keys]))

    x_r = None if x_rest is None else np.asarray(x_rest, dtype=np.float64).copy()
    return WRENContext(
        U_r=U_r,
        s_mode=s_mode,
        s_orth=s_orth,
        singles_ref=sd,
        x_rest=x_r,
        sigma_sub_map=sigma_sub_map,
        tr_ref=tr_ref,
        is_directed=is_directed,
        basis_source=basis_source,
    )


# ---- Layer 0: Separated Wall-1 Measurement Denoiser ----

def denoise_layer0(
    d_raw: np.ndarray,
    ctx: WRENContext,
    sem2: np.ndarray | None,
    ctrl_var: np.ndarray | None = None,
    sigma_c_sub: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Empirical-Bayes Wiener + James-Stein denoiser in exact shared U_r basis.

    Zero-preserving: when d_raw == 0, output == 0 identically.
    When sem2 is None, returns (d_raw.copy(), ones) without altering deterministic inputs.
    """
    d_arr = np.asarray(d_raw, dtype=np.float64)
    r = ctx.r
    if sem2 is None:
        return d_arr.copy(), np.ones(r, dtype=np.float64)

    cv = np.zeros(ctx.G, dtype=np.float64) if ctrl_var is None else np.asarray(ctrl_var, dtype=np.float64)
    var_err = np.maximum(np.asarray(sem2, dtype=np.float64) + cv[None, :], 1e-8)

    z_obs, o_raw = ctx.split(d_arr)
    z_ref = ctx.singles_ref @ ctx.U_r
    Sigma_obs = (z_ref.T @ z_ref) / max(len(z_ref) - 1, 1)

    mean_var_err = np.mean(var_err, axis=0)
    Sigma_err_diag = (ctx.U_r.T * mean_var_err[None, :]) @ ctx.U_r
    if sigma_c_sub is not None:
        tr_r = float(np.trace(sigma_c_sub)) + 1e-12
        tr_e = float(np.trace(Sigma_err_diag)) + 1e-12
        Sigma_err = 0.5 * Sigma_err_diag + 0.5 * (sigma_c_sub * (tr_e / tr_r))
    else:
        Sigma_err = Sigma_err_diag
    Sigma_err = _sym_psd(Sigma_err) + 1e-6 * np.eye(r)

    Sigma_sig = _sym_psd(Sigma_obs - Sigma_err)
    W_wiener = Sigma_sig @ np.linalg.inv(Sigma_sig + Sigma_err + 1e-6 * np.eye(r))

    z_w = z_obs @ W_wiener.T
    var_z_err = (var_err @ (ctx.U_r * ctx.U_r)) + 1e-8
    snr2_z = np.maximum(0.0, (z_w * z_w - 0.5 * var_z_err) / (var_z_err + 1e-8))
    z_clean = z_w * (snr2_z / (snr2_z + 1.0))

    snr_mode = np.clip(np.diag(Sigma_sig) / (np.diag(Sigma_sig) + np.diag(Sigma_err) + 1e-8), 0.05, 1.0)
    snr2_g = np.maximum(0.0, (o_raw * o_raw - var_err) / (var_err + 1e-8))
    o_clean = o_raw * (snr2_g / (snr2_g + 1.5))
    return ctx.merge(z_clean, o_clean), snr_mode


# ---- Layer 1: Exact Cocycle Susceptibility Transport & Separate PDE Advection ----

class SusceptibilityTransport:
    """Subspace-restricted fractional resting susceptibility transport.

    Per-context ridge lambda_c = lambda_rel * trace(Sigma_{c,sub}) / r guarantees
    exact group cocycle (zero holonomy) and scale covariance.
    """

    def __init__(self, alpha: float = 0.0, lambda_rel: float = 0.25, beta_perp: float = 1.0) -> None:
        self.alpha = float(alpha)
        self.lambda_rel = float(lambda_rel)
        self.beta_perp = float(beta_perp)

    def context_factors(self, sigma_sub: np.ndarray, tr_ref: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
        """Return (A_c, A_c_inv, S_fdt, S_fdt_half_inv, s_fdt_scalar) with exact per-context ridge cocycle."""
        S = _sym_psd(np.asarray(sigma_sub, dtype=np.float64))
        ev, Q = np.linalg.eigh(S)
        ev = np.maximum(ev, 0.0)
        mean_ev = float(np.mean(ev))
        lam_c = (self.lambda_rel * mean_ev) if mean_ev > 0.0 else 1e-12
        ev_reg = ev + lam_c
        A_c = (Q * (ev_reg ** self.alpha)[None, :]) @ Q.T
        A_c_inv = (Q * (ev_reg ** (-self.alpha))[None, :]) @ Q.T
        denom = (tr_ref * (1.0 + self.lambda_rel)) if (tr_ref is not None and tr_ref > 0.0) else (mean_ev + lam_c)
        denom = max(denom, 1e-12)
        S_fdt = A_c / (denom ** self.alpha)
        S_fdt_half_inv = (Q * ((ev_reg / denom) ** (-0.5 * self.alpha))[None, :]) @ Q.T
        s_fdt_scalar = float(((mean_ev + lam_c) / denom) ** (-self.alpha))
        return A_c, A_c_inv, S_fdt, S_fdt_half_inv, s_fdt_scalar

    def transport_matrix(self, sigma_src: np.ndarray, sigma_tgt: np.ndarray) -> np.ndarray:
        _, A_src_inv, _, _, _ = self.context_factors(sigma_src)
        A_tgt, _, _, _, _ = self.context_factors(sigma_tgt)
        return A_tgt @ A_src_inv

    def transport_delta(
        self,
        delta: np.ndarray,
        ctx: WRENContext,
        sigma_src: np.ndarray | None,
        sigma_tgt: np.ndarray | None,
        *,
        same_context: bool = False,
    ) -> np.ndarray:
        d = np.asarray(delta, dtype=np.float64)
        if same_context or sigma_src is None or sigma_tgt is None or abs(self.alpha) < 1e-12:
            if same_context or abs(self.beta_perp - 1.0) < 1e-12:
                return d.copy()
        z, o = ctx.split(d)
        if sigma_src is not None and sigma_tgt is not None and not same_context and abs(self.alpha) >= 1e-12:
            M = self.transport_matrix(sigma_src, sigma_tgt)
            z = z @ M.T
        bp = 1.0 if same_context else self.beta_perp
        return ctx.merge(z, bp * o)


class ContinuumAdvectionModule:
    """Explicit continuum PDE spatial advection module (strictly separate from Layer 1 Sigma_rest)."""

    def __init__(self, enabled: bool = False) -> None:
        self.enabled = bool(enabled)
        self.tau: float = 0.0

    def combine2(self, d_a: np.ndarray, d_b: np.ndarray) -> np.ndarray:
        if not self.enabled or abs(self.tau) < 1e-12:
            return d_a + d_b
        sa = self.tau * _smooth3(d_b)
        sb = self.tau * _smooth3(d_a)
        return _shift_periodic(d_a, sa) + _shift_periodic(d_b, sb)

    def combine3(self, d_a: np.ndarray, d_b: np.ndarray, d_c: np.ndarray) -> np.ndarray:
        if not self.enabled or abs(self.tau) < 1e-12:
            return d_a + d_b + d_c
        sa = self.tau * _smooth3(d_b + d_c)
        sb = self.tau * _smooth3(d_a + d_c)
        sc = self.tau * _smooth3(d_a + d_b)
        return _shift_periodic(d_a, sa) + _shift_periodic(d_b, sb) + _shift_periodic(d_c, sc)

    def fit_from_rays(self, rays: np.ndarray, known_scales: np.ndarray | None) -> float:
        if not self.enabled or known_scales is None or rays.ndim != 3 or rays.shape[1] < 2:
            self.tau = 0.0
            return 0.0
        M = rays.shape[1]
        lo_l, hi_l, rat_l = [], [], []
        for m1 in range(M - 1):
            for m2 in range(m1 + 1, M):
                lo_l.append(rays[:, m1, :])
                hi_l.append(rays[:, m2, :])
                rat_l.append(np.full(len(rays), float(known_scales[m2] / known_scales[m1]), dtype=np.float64))
        d_lo = np.concatenate(lo_l, axis=0).astype(np.float64)
        d_hi = np.concatenate(hi_l, axis=0).astype(np.float64)
        ratios = np.concatenate(rat_l, axis=0)
        if len(d_lo) > 300:
            pick = np.random.default_rng(7).choice(len(d_lo), size=300, replace=False)
            d_lo, d_hi, ratios = d_lo[pick], d_hi[pick], ratios[pick]
        sm_lo = _smooth3(d_lo)
        r_fac = ratios[:, None] - 1.0
        if d_lo.shape[1] >= 4:
            a0, a1 = d_lo[:, :-1], d_lo[:, 1:]
            spatial_coh = float(np.sum(a0 * a1) / (np.sqrt(np.sum(a0 * a0) * np.sum(a1 * a1)) + 1e-12))
        else:
            spatial_coh = 0.0

        def obj(tau_v: np.ndarray) -> float:
            pred = ratios[:, None] * _shift_periodic(d_lo, float(tau_v[0]) * r_fac * sm_lo)
            return float(np.mean((d_hi - pred) ** 2))

        l0 = obj(np.array([0.0]))
        best_tau, best_err = 0.0, l0
        for t_init in (-10.0, -3.0, 3.0, 10.0):
            res = minimize(obj, np.array([t_init]), method="L-BFGS-B", bounds=[(-30.0, 30.0)], options={"maxiter": 25})
            if float(res.fun) < best_err:
                best_err = float(res.fun)
                best_tau = float(res.x[0])
        l_opp = obj(np.array([-best_tau]))
        self.tau = best_tau if (spatial_coh > 0.30 and best_err < 0.99 * l0 and best_err < 0.98 * l_opp) else 0.0
        return self.tau


# ---- Layer 2: Explicit Invertible Conjugations (Zero Silent Swaps) ----

class ConjugationMap:
    """Explicit coordinate conjugation Phi_theta operating in shared U_r basis + orthogonal channel."""

    def __init__(self, r: int, mode: str = "sinh1") -> None:
        if mode not in ("identity", "sinh1", "asym_sinh", "quad_cubic"):
            raise ValueError(f"Unsupported diffeo_mode: {mode}")
        self.r = int(r)
        self.mode = mode
        if mode == "identity":
            self._n_p = 0
        elif mode == "sinh1":
            self._n_p = self.r + 1  # r modal beta + 1 orthogonal beta_o
        elif mode == "asym_sinh":
            self._n_p = 2 * self.r + 1  # r beta + r gamma + 1 orthogonal beta_o
        else:
            # Exact quadratic + diagonal cubic feature count: r + r*(r+1)//2 + r
            self._d_feat = self.r + (self.r * (self.r + 1)) // 2 + self.r
            self._n_p = self.r * self._d_feat
        self.theta = np.zeros(self._n_p, dtype=np.float64)
        self._W_qc = np.zeros((self.r, self._d_feat), dtype=np.float64) if mode == "quad_cubic" else None

    def n_params(self) -> int:
        return self._n_p

    def set_params(self, th: np.ndarray) -> None:
        arr = np.asarray(th, dtype=np.float64).ravel()
        if arr.size != self._n_p:
            raise ValueError(f"Expected {self._n_p} diffeo params for {self.mode}, got {arr.size}")
        self.theta = arr.copy()
        if self.mode == "quad_cubic":
            self._W_qc = self.theta.reshape(self.r, self._d_feat)

    def _qc_feat(self, z: np.ndarray) -> np.ndarray:
        N = z.shape[0]
        iu, ju = np.triu_indices(self.r)
        quad = (z[:, iu] * z[:, ju]).reshape(N, -1)
        cub = z * z * z
        return np.hstack([z, quad, cub])

    def forward_modal(self, zn: np.ndarray) -> np.ndarray:
        if self.mode == "identity":
            return zn
        if self.mode == "sinh1":
            beta = np.clip(self.theta[: self.r], -3.0, 3.0)
            return psi_beta(zn, beta[None, :])
        if self.mode == "asym_sinh":
            beta = np.clip(self.theta[: self.r], -3.0, 3.0)
            gamma = np.clip(self.theta[self.r : 2 * self.r], -2.0, 2.0)
            return psi_asym(psi_beta(zn, beta[None, :]), gamma[None, :])
        return zn + self._qc_feat(zn) @ self._W_qc.T

    def inverse_modal(self, u: np.ndarray) -> np.ndarray:
        if self.mode == "identity":
            return u
        if self.mode == "sinh1":
            beta = np.clip(self.theta[: self.r], -3.0, 3.0)
            return psi_beta_inv(u, beta[None, :])
        if self.mode == "asym_sinh":
            beta = np.clip(self.theta[: self.r], -3.0, 3.0)
            gamma = np.clip(self.theta[self.r : 2 * self.r], -2.0, 2.0)
            return psi_beta_inv(psi_asym_inv(u, gamma[None, :]), beta[None, :])
        # Exact zero-preserving Jacobian Newton-Raphson inverse for quad_cubic
        z = np.clip(u.copy(), -8.0, 8.0)
        zero_mask = np.all(u == 0.0, axis=-1)
        N_r = z.shape[0]
        eps = 1e-6
        eye_r = np.eye(self.r, dtype=np.float64)
        for _ in range(12):
            f0 = self.forward_modal(z)
            res = f0 - u
            err = np.sum(res * res, axis=-1)
            if float(np.max(err)) < 1e-26:
                break
            J = np.empty((N_r, self.r, self.r), dtype=np.float64)
            for j in range(self.r):
                fj = self.forward_modal(z + eps * eye_r[j][None, :])
                J[:, :, j] = (fj - f0) / eps
            dz = np.linalg.solve(J + 1e-10 * eye_r[None, :, :], res[..., None])[..., 0]
            for step in (1.0, 0.5, 0.25):
                z_cand = np.clip(z - step * dz, -8.0, 8.0)
                err_cand = np.sum((self.forward_modal(z_cand) - u) ** 2, axis=-1)
                keep = err_cand < err
                if np.any(keep):
                    z[keep] = z_cand[keep]
                    err[keep] = err_cand[keep]
                    break
        if np.any(zero_mask):
            z[zero_mask] = 0.0
        return z

    def forward_orth(self, on: np.ndarray) -> np.ndarray:
        if self.mode in ("identity", "quad_cubic"):
            return on
        beta_o = float(np.clip(self.theta[-1], -3.0, 3.0))
        return psi_beta(on, beta_o)

    def inverse_orth(self, uo: np.ndarray) -> np.ndarray:
        if self.mode in ("identity", "quad_cubic"):
            return uo
        beta_o = float(np.clip(self.theta[-1], -3.0, 3.0))
        return psi_beta_inv(uo, beta_o)


# ---- Unified WREN-Core Operator ----

class WRENCoreModel:
    """Unified Metric-Conjugate Susceptibility & Sign-Split Schur-Dyson Resolvent Operator."""

    def __init__(
        self,
        ctx: WRENContext,
        *,
        diffeo_mode: str = "sinh1",
        resolvent_tier: str = "global",
        lowrank_m: int = 2,
        eps_min: float = 0.15,
        tau_lin: float = 0.05,
        use_spatial_advection: bool = False,
        enforce_nonneg: bool = False,
        cond_dim: int = 0,
    ) -> None:
        if resolvent_tier not in ("global", "modal_lowrank"):
            raise ValueError(f"Unsupported resolvent_tier: {resolvent_tier}")
        if not (0.0 < eps_min < 0.99):
            raise ValueError(f"eps_min must be in (0, 0.99), got {eps_min}")
        self.ctx = ctx
        self.r = ctx.r
        self.diffeo = ConjugationMap(self.r, mode=diffeo_mode)
        self.transport = SusceptibilityTransport(alpha=0.0, lambda_rel=0.25, beta_perp=1.0)
        self.advection = ContinuumAdvectionModule(enabled=use_spatial_advection)
        self.resolvent_tier = resolvent_tier
        self.lowrank_m = int(min(lowrank_m, self.r)) if resolvent_tier == "modal_lowrank" else 0
        self.eps_min = float(eps_min)
        self.tau_lin = float(tau_lin)
        self.enforce_nonneg = bool(enforce_nonneg)
        self.cond_dim = int(cond_dim)
        self.W_cond = np.zeros((self.cond_dim, self.r), dtype=np.float64) if self.cond_dim > 0 else None

        # Global resolvent params (19 undirected, 20 directed): init at 0.0 -> exact identity!
        self._n_global = 20 if ctx.is_directed else 19
        if resolvent_tier == "global":
            self._n_res = self._n_global
        else:
            # + 2*r (per-mode sat/syn diag deviations) + 2*r*m (PSD low-rank L_p, L_m)
            self._n_res = self._n_global + 2 * self.r + 2 * self.r * self.lowrank_m
        self.res_params = np.zeros(self._n_res, dtype=np.float64)

    def set_resolvent_params(self, p: np.ndarray) -> None:
        arr = np.asarray(p, dtype=np.float64).ravel()
        if arr.size != self._n_res:
            raise ValueError(f"Expected {self._n_res} resolvent params, got {arr.size}")
        self.res_params = arr.copy()

    def parameter_manifest(self) -> dict[str, object]:
        n_l1 = 3  # alpha, lambda_rel, beta_perp
        n_df = self.diffeo.n_params()
        n_rs = self._n_res
        n_cd = 0 if self.W_cond is None else int(self.W_cond.size)
        return {
            "basis_source": self.ctx.basis_source,
            "rank": self.r,
            "diffeo_mode": self.diffeo.mode,
            "resolvent_tier": self.resolvent_tier,
            "use_spatial_advection": self.advection.enabled,
            "layer0": 0,
            "layer1": n_l1,
            "layer2_diffeo": n_df,
            "layer2_resolvent": n_rs,
            "layer2_cond": n_cd,
            "total": n_l1 + n_df + n_rs + n_cd,
        }

    def _unpack_resolvent(self):
        rp = self.res_params
        c_p = np.maximum(rp[:6], 0.0)
        c_m = np.maximum(rp[6:11], 0.0)
        c_si = np.maximum(rp[11:19], 0.0)  # c_pair_p, c_rsame_p, c_ropp_p, c_pair_m, c_rsame_m, c_opair_p, c_gind_p, c_ogind_p
        gamma_dir = float(rp[19]) if self.ctx.is_directed else 0.0
        if self.resolvent_tier == "modal_lowrank":
            off = self._n_global
            d_p = np.maximum(rp[off : off + self.r], 0.0)
            d_m = np.maximum(rp[off + self.r : off + 2 * self.r], 0.0)
            L_p = rp[off + 2 * self.r : off + 2 * self.r + self.r * self.lowrank_m].reshape(self.r, self.lowrank_m)
            L_m = rp[off + 2 * self.r + self.r * self.lowrank_m :].reshape(self.r, self.lowrank_m)
        else:
            d_p = d_m = L_p = L_m = None
        return c_p, c_m, c_si, gamma_dir, d_p, d_m, L_p, L_m

    def _pair_kernel_terms(
        self,
        w_a: np.ndarray,
        w_b: np.ndarray,
        oa_n: np.ndarray,
        ob_n: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Compute K_sat^+ (>=0 PSD), K_syn_raw^- (>=0 PSD), K_skew, k_orth_p (>=0), k_orth_m (>=0)."""
        c_p, c_m, c_si, gamma_dir, d_p, d_m, L_p, L_m = self._unpack_resolvent()
        N, r = w_a.shape

        g_abs = _phi_delta(w_a) * _phi_delta(w_b)
        prod = w_a * w_b
        g_pos = np.where(prod > 0.0, _phi_delta(prod), 0.0)
        g_opp = np.where(prod < 0.0, _phi_delta(-prod), 0.0)
        e_ab = _phi_delta(np.linalg.norm(w_a, axis=-1)) * _phi_delta(np.linalg.norm(w_b, axis=-1))

        # Amplitude-gated harmonic balance & channel overlap (C^1, strictly O(||u||^2) as ||u||->0)
        wa2, wb2 = w_a * w_a, w_b * w_b
        na2, nb2 = np.sum(wa2, axis=-1), np.sum(wb2, axis=-1)
        oa2, ob2 = oa_n * oa_n, ob_n * ob_n
        na_f = na2 + np.sum(oa2, axis=-1)
        nb_f = nb2 + np.sum(ob2, axis=-1)
        e_rms = np.sqrt(na_f * nb_f) / max(self.ctx.G, 1)
        e_env = (e_rms / (e_rms + self.tau_lin * self.tau_lin)) if self.tau_lin > 0.0 else np.ones(N, dtype=np.float64)
        g_pair_full = (2.0 * np.sqrt(na_f * nb_f)) / (na_f + nb_f + 1e-12)
        g_pair_eff = g_pair_full * e_env
        g_ind_eff = (g_pair_full / (g_pair_full + 0.02)) * e_env
        rho_abs = (2.0 * np.abs(w_a) * np.abs(w_b)) / (wa2 + wb2 + 1e-12)
        s_pos = 0.5 * (1.0 + prod / np.sqrt(prod * prod + 1e-12))
        rho_same_eff = rho_abs * s_pos * e_env[:, None]
        rho_opp_eff = rho_abs * (1.0 - s_pos) * e_env[:, None]

        diag_p = (
            c_p[0] * g_abs + c_p[1] * g_pos + c_p[2] * g_opp + c_p[3] * e_ab[:, None]
            + c_si[0] * g_pair_eff[:, None] + c_si[1] * rho_same_eff + c_si[2] * rho_opp_eff
            + c_si[6] * g_ind_eff[:, None]
        )
        diag_m = (
            c_m[0] * g_abs + c_m[1] * g_pos + c_m[2] * g_opp + c_m[3] * e_ab[:, None]
            + c_si[3] * g_pair_eff[:, None] + c_si[4] * rho_same_eff
        )

        K_sat = np.zeros((N, r, r), dtype=np.float64)
        K_syn_raw = np.zeros((N, r, r), dtype=np.float64)
        idx = np.arange(r)
        if d_p is not None:
            diag_p = diag_p + d_p[None, :] * g_abs
            diag_m = diag_m + d_m[None, :] * g_abs
        K_sat[:, idx, idx] = diag_p
        K_syn_raw[:, idx, idx] = diag_m

        if L_p is not None and self.lowrank_m > 0:
            hp = _phi_delta(w_a @ L_p) * _phi_delta(w_b @ L_p)
            hm = _phi_delta(w_a @ L_m) * _phi_delta(w_b @ L_m)
            K_sat = K_sat + np.einsum("rm,nm,sm->nrs", L_p, hp, L_p)
            K_syn_raw = K_syn_raw + np.einsum("rm,nm,sm->nrs", L_m, hm, L_m)

        K_skew = np.zeros((N, r, r), dtype=np.float64)
        if self.ctx.is_directed and abs(gamma_dir) > 1e-12:
            K_skew = gamma_dir * (w_a[:, :, None] * w_b[:, None, :] - w_b[:, :, None] * w_a[:, None, :])

        # Orthogonal channel scalar couplings (strictly 0 when oa_n==0 or ob_n==0, O(||u||^2) at 0)
        o_prod = oa_n * ob_n
        o_abs = _phi_delta(oa_n) * _phi_delta(ob_n)
        o_pos = np.where(o_prod > 0.0, _phi_delta(o_prod), 0.0)
        rho_o_abs = (2.0 * np.abs(oa_n) * np.abs(ob_n)) / (oa2 + ob2 + 1e-12)
        so_pos = 0.5 * (1.0 + o_prod / np.sqrt(o_prod * o_prod + 1e-12))
        rho_o_same_eff = rho_o_abs * so_pos * e_env[:, None]
        o_nz = 1.0 - (oa2 + ob2 == 0.0)
        k_orth_p = (
            c_p[4] * o_abs + c_p[5] * e_ab[:, None] * o_abs
            + c_si[5] * g_pair_eff[:, None] * o_nz
            + c_si[1] * rho_o_same_eff
            + c_si[7] * g_ind_eff[:, None] * o_nz
        )
        k_orth_m = c_m[4] * o_pos
        return K_sat, K_syn_raw, K_skew, k_orth_p, k_orth_m

    def _bound_syn(self, K_syn_raw: np.ndarray) -> np.ndarray:
        """Lock #2: Smooth Frobenius normalization guaranteeing lambda_min >= eps_min > 0."""
        frob = np.linalg.norm(K_syn_raw, ord="fro", axis=(1, 2))
        return K_syn_raw / (1.0 + frob[:, None, None] / (1.0 - self.eps_min))

    def _bound_orth_syn(self, k_orth_m: np.ndarray) -> np.ndarray:
        return k_orth_m / (1.0 + k_orth_m / (1.0 - self.eps_min))

    def _metric_for_ctx(self, ctx_id: str | None) -> tuple[np.ndarray | None, np.ndarray, np.ndarray, float]:
        if ctx_id is not None and ctx_id in self.ctx.sigma_sub_map:
            S_sub = self.ctx.sigma_sub_map[ctx_id]
        elif "default" in self.ctx.sigma_sub_map:
            S_sub = self.ctx.sigma_sub_map["default"]
        else:
            eye_r = np.eye(self.r, dtype=np.float64)
            return None, eye_r, eye_r, 1.0
        _, _, S_fdt, S_fdt_half_inv, s_fdt_scalar = self.transport.context_factors(S_sub, tr_ref=self.ctx.tr_ref)
        return S_sub, S_fdt, S_fdt_half_inv, s_fdt_scalar

    def predict_delta_pair(
        self,
        d_a: np.ndarray,
        d_b: np.ndarray,
        *,
        ctx_id: str | None = None,
        src_ctx_id: str | None = None,
        cond_vec: np.ndarray | None = None,
        x_rest_override: np.ndarray | None = None,
    ) -> np.ndarray:
        da = np.asarray(d_a, dtype=np.float64)
        db = np.asarray(d_b, dtype=np.float64)
        if src_ctx_id is not None and ctx_id is not None and src_ctx_id != ctx_ctx_norm(ctx_id):
            s_src = self.ctx.sigma_sub_map.get(src_ctx_id)
            s_tgt = self.ctx.sigma_sub_map.get(ctx_id)
            da = self.transport.transport_delta(da, self.ctx, s_src, s_tgt, same_context=False)
            db = self.transport.transport_delta(db, self.ctx, s_src, s_tgt, same_context=False)

        za, oa = self.ctx.split(da)
        zb, ob = self.ctx.split(db)
        za_n, zb_n = za / self.ctx.s_mode[None, :], zb / self.ctx.s_mode[None, :]
        oa_n, ob_n = oa / self.ctx.s_orth, ob / self.ctx.s_orth

        ua = self.diffeo.forward_modal(za_n)
        ub = self.diffeo.forward_modal(zb_n)
        uoa = self.diffeo.forward_orth(oa_n)
        uob = self.diffeo.forward_orth(ob_n)

        _, S_fdt, S_fdt_half_inv, s_fdt_scalar = self._metric_for_ctx(ctx_id)
        wa = ua @ S_fdt.T
        wb = ub @ S_fdt.T

        K_sat, K_syn_raw, K_skew, k_op, k_om = self._pair_kernel_terms(wa, wb, uoa, uob)
        if abs(self.transport.alpha) >= 1e-12:
            K_sat = S_fdt_half_inv[None, :, :] @ K_sat @ S_fdt_half_inv[None, :, :]
            k_op = k_op * s_fdt_scalar
        K_syn_b = self._bound_syn(K_syn_raw)
        R = np.eye(self.r, dtype=np.float64)[None, :, :] + K_sat - K_syn_b + K_skew
        rhs = ua + ub
        if cond_vec is not None and self.W_cond is not None:
            c_arr = np.asarray(cond_vec, dtype=np.float64)
            gate = _phi_delta(np.linalg.norm(ua, axis=-1)) * _phi_delta(np.linalg.norm(ub, axis=-1))
            rhs = rhs + (gate[:, None] / (1.0 + gate[:, None])) * (c_arr @ self.W_cond)
        u_ab = np.linalg.solve(R, rhs[..., None])[..., 0]
        uo_ab = (uoa + uob) / (1.0 + k_op - self._bound_orth_syn(k_om))

        z_ab = self.diffeo.inverse_modal(u_ab) * self.ctx.s_mode[None, :]
        o_ab = self.diffeo.inverse_orth(uo_ab) * self.ctx.s_orth
        d_phi = self.ctx.merge(z_ab, o_ab)

        if self.advection.enabled and abs(self.advection.tau) >= 1e-12:
            d_tr = self.advection.combine2(da, db)
            d_phi = d_tr + (d_phi - (da + db))

        if self.enforce_nonneg:
            xr = self.ctx.x_rest if x_rest_override is None else np.asarray(x_rest_override, dtype=np.float64)
            if xr is not None:
                d_phi = np.maximum(d_phi, -xr[None, :])
        return d_phi

    def predict_delta_triple(
        self,
        d_a: np.ndarray,
        d_b: np.ndarray,
        d_c: np.ndarray,
        *,
        ctx_id: str | None = None,
    ) -> np.ndarray:
        da = np.asarray(d_a, dtype=np.float64)
        db = np.asarray(d_b, dtype=np.float64)
        dc = np.asarray(d_c, dtype=np.float64)
        za, oa = self.ctx.split(da)
        zb, ob = self.ctx.split(db)
        zc, oc = self.ctx.split(dc)

        ua = self.diffeo.forward_modal(za / self.ctx.s_mode[None, :])
        ub = self.diffeo.forward_modal(zb / self.ctx.s_mode[None, :])
        uc = self.diffeo.forward_modal(zc / self.ctx.s_mode[None, :])
        uoa = self.diffeo.forward_orth(oa / self.ctx.s_orth)
        uob = self.diffeo.forward_orth(ob / self.ctx.s_orth)
        uoc = self.diffeo.forward_orth(oc / self.ctx.s_orth)

        _, S_fdt, S_fdt_half_inv, s_fdt_scalar = self._metric_for_ctx(ctx_id)
        wa, wb, wc = ua @ S_fdt.T, ub @ S_fdt.T, uc @ S_fdt.T

        ks1, km1, kw1, op1, om1 = self._pair_kernel_terms(wa, wb, uoa, uob)
        ks2, km2, kw2, op2, om2 = self._pair_kernel_terms(wb, wc, uob, uoc)
        ks3, km3, kw3, op3, om3 = self._pair_kernel_terms(wa, wc, uoa, uoc)

        K_sat = ks1 + ks2 + ks3
        k_op = op1 + op2 + op3
        if abs(self.transport.alpha) >= 1e-12:
            K_sat = S_fdt_half_inv[None, :, :] @ K_sat @ S_fdt_half_inv[None, :, :]
            k_op = k_op * s_fdt_scalar
        K_syn_b = self._bound_syn(km1 + km2 + km3)
        R = np.eye(self.r, dtype=np.float64)[None, :, :] + K_sat - K_syn_b + (kw1 + kw2 + kw3)
        u_abc = np.linalg.solve(R, (ua + ub + uc)[..., None])[..., 0]
        uo_abc = (uoa + uob + uoc) / (1.0 + k_op - self._bound_orth_syn(om1 + om2 + om3))

        d_phi = self.ctx.merge(
            self.diffeo.inverse_modal(u_abc) * self.ctx.s_mode[None, :],
            self.diffeo.inverse_orth(uo_abc) * self.ctx.s_orth,
        )
        if self.advection.enabled and abs(self.advection.tau) >= 1e-12:
            d_tr = self.advection.combine3(da, db, dc)
            d_phi = d_tr + (d_phi - (da + db + dc))
        return d_phi

    def scattering_discordance(
        self,
        d_a: np.ndarray,
        d_b: np.ndarray,
        *,
        ctx_id: str | None = None,
        tau0: float = 1e-3,
    ) -> dict[str, np.ndarray]:
        """Sign-correct scattering discordance metrics (>= 0, never inverted)."""
        da = np.asarray(d_a, dtype=np.float64)
        db = np.asarray(d_b, dtype=np.float64)
        pred = self.predict_delta_pair(da, db, ctx_id=ctx_id)
        lin = da + db
        n_lin = np.linalg.norm(lin, axis=-1)
        n_pred = np.linalg.norm(pred, axis=-1)
        disc = np.linalg.norm(pred - lin, axis=-1) / (n_lin + tau0)
        signed_exc = (n_pred - n_lin) / (n_lin + tau0)

        za, oa = self.ctx.split(da)
        zb, ob = self.ctx.split(db)
        ua = self.diffeo.forward_modal(za / self.ctx.s_mode[None, :])
        ub = self.diffeo.forward_modal(zb / self.ctx.s_mode[None, :])
        _, S_fdt, S_fdt_half_inv, _ = self._metric_for_ctx(ctx_id)
        K_sat, K_syn_raw, _, _, _ = self._pair_kernel_terms(
            ua @ S_fdt.T,
            ub @ S_fdt.T,
            self.diffeo.forward_orth(oa / self.ctx.s_orth),
            self.diffeo.forward_orth(ob / self.ctx.s_orth),
        )
        if abs(self.transport.alpha) >= 1e-12:
            K_sat = S_fdt_half_inv[None, :, :] @ K_sat @ S_fdt_half_inv[None, :, :]
        K_syn_b = self._bound_syn(K_syn_raw)
        return {
            "discordance": disc,
            "excess_mag": np.linalg.norm(pred - lin, axis=-1),
            "signed_excess_ratio": signed_exc,
            "sat_trace": np.trace(K_sat, axis1=1, axis2=2),
            "syn_trace": np.trace(K_syn_b, axis1=1, axis2=2),
        }


def ctx_ctx_norm(c: str) -> str:
    return str(c)


# ---- Clean 3-Tier Fitting Routines ----

def fit_track_a_dose_rays(
    model: WRENCoreModel,
    rays: np.ndarray,
    *,
    known_scales: np.ndarray | None = None,
    ray_pairs: tuple[np.ndarray, np.ndarray] | None = None,
    maxiter: int = 35,
) -> dict[str, float]:
    """Tier 2 Identifiability: Fit ONLY Phi_theta (and optional PDE tau) from single-drug dose rays.
    Zero pair data is touched; Layer 2 resolvent remains at exact identity.
    """
    ctx = model.ctx
    if ray_pairs is None:
        model.advection.fit_from_rays(rays, known_scales)
        lo_l, hi_l, rat_l = [], [], []
        M = rays.shape[1]
        for m1 in range(M - 1):
            for m2 in range(m1 + 1, M):
                lo_l.append(rays[:, m1, :])
                hi_l.append(rays[:, m2, :])
                if known_scales is not None:
                    rat_l.append(np.full(len(rays), float(known_scales[m2] / known_scales[m1]), dtype=np.float64))
        d_lo = np.concatenate(lo_l, axis=0).astype(np.float64)
        d_hi = np.concatenate(hi_l, axis=0).astype(np.float64)
        ratios = np.concatenate(rat_l, axis=0) if known_scales is not None else None
    else:
        model.advection.tau = 0.0
        d_lo, d_hi = np.asarray(ray_pairs[0], dtype=np.float64), np.asarray(ray_pairs[1], dtype=np.float64)
        ratios = None

    if len(d_lo) > 500:
        pick = np.random.default_rng(42).choice(len(d_lo), size=500, replace=False)
        d_lo, d_hi = d_lo[pick], d_hi[pick]
        if ratios is not None:
            ratios = ratios[pick]

    if model.advection.enabled and abs(model.advection.tau) >= 1e-12 and ratios is not None:
        d_lo_eff = _shift_periodic(d_lo, model.advection.tau * (ratios[:, None] - 1.0) * _smooth3(d_lo))
    else:
        d_lo_eff = d_lo

    z_lo, o_lo = ctx.split(d_lo_eff)
    z_hi, o_hi = ctx.split(d_hi)
    zn_lo, zn_hi = z_lo / ctx.s_mode[None, :], z_hi / ctx.s_mode[None, :]
    on_lo, on_hi = o_lo / ctx.s_orth, o_hi / ctx.s_orth
    z_norm2 = float(np.mean(np.sum(zn_hi * zn_hi, axis=1))) + 1e-8

    if model.diffeo.mode == "quad_cubic" and ray_pairs is None and known_scales is not None and rays.shape[1] >= 4:
        X_l, Y_l = [], []
        M_r = rays.shape[1]
        for m1 in range(M_r - 1):
            for m2 in range(m1 + 1, M_r):
                r_sc = float(known_scales[m2] / known_scales[m1])
                zm1 = (rays[:, m1, :] @ ctx.U_r) / ctx.s_mode[None, :]
                zm2 = (rays[:, m2, :] @ ctx.U_r) / ctx.s_mode[None, :]
                X_l.append(model.diffeo._qc_feat(zm2) - r_sc * model.diffeo._qc_feat(zm1))
                Y_l.append(-(zm2 - r_sc * zm1))
        Xq, Yq = np.vstack(X_l), np.vstack(Y_l)
        tr_sc = float(np.trace(Xq.T @ Xq)) / Xq.shape[1] + 1e-8
        W = np.linalg.solve(Xq.T @ Xq + (1.0 * tr_sc) * np.eye(Xq.shape[1]), Xq.T @ Yq).T
        model.diffeo.set_params(W.ravel())
        return {"tau": float(model.advection.tau), "n_diffeo_params": model.diffeo.n_params()}

    if model.diffeo.n_params() > 0:
        th0 = np.zeros(model.diffeo.n_params(), dtype=np.float64)

        def loss_fn(th: np.ndarray) -> float:
            model.diffeo.set_params(th)
            u1 = model.diffeo.forward_modal(zn_lo)
            u2 = model.diffeo.forward_modal(zn_hi)
            if ratios is not None:
                sc = ratios[:, None]
            else:
                sc = np.clip(np.sum(u1 * u2, axis=1, keepdims=True) / (np.sum(u1 * u1, axis=1, keepdims=True) + 1e-6), 0.1, 100.0)
            zn_rec = model.diffeo.inverse_modal(sc * u1)
            mse = float(np.mean(np.sum((zn_hi - zn_rec) ** 2, axis=1)) / z_norm2)
            col = float(np.mean(np.sum((u2 - sc * u1) ** 2, axis=1) / (np.sum(u2 * u2, axis=1) + 1e-6)))
            if model.diffeo.mode in ("sinh1", "asym_sinh"):
                uo1 = model.diffeo.forward_orth(on_lo)
                uo2 = model.diffeo.forward_orth(on_hi)
                sc_o = ratios[:, None] if ratios is not None else np.clip(
                    np.sum(uo1 * uo2, axis=1, keepdims=True) / (np.sum(uo1 * uo1, axis=1, keepdims=True) + 1e-6), 0.1, 100.0
                )
                on_rec = model.diffeo.inverse_orth(sc_o * uo1)
                mse_o = float(np.mean((on_hi - on_rec) ** 2)) / (float(np.mean(on_hi ** 2)) + 1e-8)
            else:
                mse_o = 0.0
            return mse + 0.15 * col + 0.25 * mse_o + 2e-3 * float(np.mean(th * th))

        res = minimize(loss_fn, th0, method="L-BFGS-B", options={"maxiter": maxiter, "maxfun": 400, "ftol": 1e-5})
        model.diffeo.set_params(res.x)

    return {"tau": float(model.advection.tau), "n_diffeo_params": model.diffeo.n_params()}


_CORE_IDX = np.array([11, 12, 16, 17, 18], dtype=np.int64)


def _fit_pairs_once(
    model: WRENCoreModel,
    tr_da: np.ndarray,
    tr_db: np.ndarray,
    tr_dy: np.ndarray,
    *,
    tr_dc: np.ndarray | None = None,
    tr_ctx_ids: list[str] | None,
    fit_diffeo: bool,
    fit_alpha: bool,
    reg_res: float,
    stage: str = "global",
    maxiter: int = 25,
    maxfun: int = 200,
) -> None:
    if stage == "core":
        n_df = 0
        n_rs = len(_CORE_IDX)
    else:
        n_df = model.diffeo.n_params() if (fit_diffeo and model.diffeo.mode != "quad_cubic") else 0
        n_rs = model._n_global if stage == "global" else model._n_res
    n_al = 1 if fit_alpha else 0

    th_df0 = model.diffeo.theta.copy() if n_df > 0 else np.zeros(0, dtype=np.float64)
    if stage == "core":
        th_rs0 = model.res_params[_CORE_IDX].copy()
    else:
        th_rs0 = model.res_params[:n_rs].copy()
        if stage == "modal_lowrank" and model.resolvent_tier == "modal_lowrank" and model.lowrank_m > 0:
            l_off = model._n_global + 2 * model.r
            if float(np.max(np.abs(th_rs0[l_off:]))) < 1e-8:
                th_rs0[l_off:] = np.random.default_rng(17).normal(0.0, 0.05, size=n_rs - l_off)
    th_al0 = np.array([model.transport.alpha], dtype=np.float64) if n_al > 0 else np.zeros(0, dtype=np.float64)
    p0 = np.concatenate([th_df0, th_rs0, th_al0])

    bounds = []
    if n_df > 0:
        bounds.extend([(-2.5, 2.5)] * n_df)
    if stage == "core":
        bounds.extend([(0.0, 30.0)] * len(_CORE_IDX))
    else:
        bounds.extend([(0.0, 30.0)] * 19)
        if model.ctx.is_directed:
            bounds.append((-5.0, 5.0))
        if stage == "modal_lowrank" and model.resolvent_tier == "modal_lowrank":
            bounds.extend([(0.0, 10.0)] * (2 * model.r))
            bounds.extend([(-2.0, 2.0)] * (2 * model.r * model.lowrank_m))
    if n_al > 0:
        bounds.append((-1.0, 1.0))

    scale_y = float(np.mean(tr_dy ** 2)) + 1e-8
    ctx_groups = None
    if tr_ctx_ids is not None:
        uniq = sorted(set(tr_ctx_ids))
        ctx_groups = [(c, np.array([i for i, x in enumerate(tr_ctx_ids) if x == c], dtype=np.int64)) for c in uniq]

    def unpack_set(p: np.ndarray) -> None:
        off = 0
        if n_df > 0:
            model.diffeo.set_params(p[off : off + n_df])
            off += n_df
        rs_full = np.zeros(model._n_res, dtype=np.float64)
        if stage == "core":
            rs_full[_CORE_IDX] = p[off : off + n_rs]
        else:
            rs_full[:n_rs] = p[off : off + n_rs]
        model.set_resolvent_params(rs_full)
        off += n_rs
        if n_al > 0:
            model.transport.alpha = float(p[off])

    def loss_fn(p: np.ndarray) -> float:
        unpack_set(p)
        if tr_dc is not None:
            pred = model.predict_delta_triple(tr_da, tr_db, tr_dc)
        elif ctx_groups is None:
            pred = model.predict_delta_pair(tr_da, tr_db)
        else:
            pred = np.empty_like(tr_dy)
            for c, pos in ctx_groups:
                pred[pos] = model.predict_delta_pair(tr_da[pos], tr_db[pos], ctx_id=c)
        mse = float(np.mean((tr_dy - pred) ** 2)) / scale_y
        rs_p = p[n_df : n_df + n_rs]
        if stage == "core":
            reg_pen = 1e-5 * float(np.mean(rs_p * rs_p))
        else:
            reg_pen = 1e-4 * float(np.mean(rs_p[: model._n_global] ** 2))
            if reg_res > 0.0 and n_rs > model._n_global:
                extra = rs_p[model._n_global :]
                reg_pen += reg_res * float(np.mean(extra * extra))
        df_pen = 1e-3 * float(np.mean(p[:n_df] ** 2)) if n_df > 0 else 0.0
        return mse + reg_pen + df_pen

    res = minimize(loss_fn, p0, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxiter, "maxfun": maxfun, "ftol": 1e-6})
    unpack_set(res.x)


def fit_track_b_pairs(
    model: WRENCoreModel,
    tr_da: np.ndarray,
    tr_db: np.ndarray,
    tr_dy: np.ndarray,
    *,
    tr_dc: np.ndarray | None = None,
    tr_ctx_ids: list[str] | None = None,
    fit_diffeo: bool = True,
    fit_alpha: bool = False,
    maxiter: int = 30,
) -> dict[str, object]:
    """Tier 3 Identifiability: 3-fold inner CV Do-No-Harm guard across Base -> Core -> Global -> ModalLowRank."""
    da = np.asarray(tr_da, dtype=np.float64)
    db = np.asarray(tr_db, dtype=np.float64)
    dy = np.asarray(tr_dy, dtype=np.float64)
    dc = None if tr_dc is None else np.asarray(tr_dc, dtype=np.float64)

    init_df = model.diffeo.theta.copy()
    init_tau = float(model.advection.tau)
    init_al = float(model.transport.alpha)
    N = len(da)

    def _eval_pred(m: WRENCoreModel, d_a: np.ndarray, d_b: np.ndarray, d_c: np.ndarray | None, c_ids: list[str] | None) -> np.ndarray:
        if d_c is not None:
            return m.predict_delta_triple(d_a, d_b, d_c)
        if c_ids is None:
            return m.predict_delta_pair(d_a, d_b)
        pv = np.empty((len(d_a), model.ctx.G), dtype=np.float64)
        for c in set(c_ids):
            pm = np.array([x == c for x in c_ids], dtype=bool)
            pv[pm] = m.predict_delta_pair(d_a[pm], d_b[pm], ctx_id=c)
        return pv

    if N < 18:
        _fit_pairs_once(
            model, da, db, dy, tr_dc=dc,
            tr_ctx_ids=tr_ctx_ids, fit_diffeo=fit_diffeo, fit_alpha=fit_alpha,
            reg_res=0.0, stage="global", maxiter=maxiter, maxfun=220,
        )
        return {"stage_used": "global_smallN", "alpha": float(model.transport.alpha), "track_a_kept": True}

    if tr_ctx_ids is not None and len(set(tr_ctx_ids)) >= 3:
        uniq_c = sorted(set(tr_ctx_ids))
        c_map = {c: idx % 3 for idx, c in enumerate(uniq_c)}
        folds = np.array([c_map[c] for c in tr_ctx_ids], dtype=np.int64)
    else:
        folds = np.arange(N) % 3

    def inner_cv_rmse(tier_mode: str, reg_v: float = 0.0, warm_core: bool = False, df_start: np.ndarray | None = None, tau_start: float = 0.0) -> float:
        errs = []
        df_use = np.zeros_like(init_df) if df_start is None else df_start
        for f in range(3):
            tr_m, va_m = folds != f, folds == f
            m_tmp = WRENCoreModel(
                model.ctx,
                diffeo_mode=model.diffeo.mode,
                resolvent_tier=model.resolvent_tier,
                lowrank_m=model.lowrank_m,
                eps_min=model.eps_min,
                tau_lin=model.tau_lin,
                use_spatial_advection=model.advection.enabled,
                enforce_nonneg=model.enforce_nonneg,
            )
            m_tmp.advection.tau = 0.0 if tier_mode == "linear" else tau_start
            m_tmp.transport.alpha = 0.0 if tier_mode == "linear" else init_al
            m_tmp.transport.lambda_rel = model.transport.lambda_rel
            m_tmp.transport.beta_perp = model.transport.beta_perp
            m_tmp.diffeo.set_params(np.zeros_like(init_df) if tier_mode == "linear" else df_use)
            c_tr = None if tr_ctx_ids is None else [tr_ctx_ids[i] for i in np.where(tr_m)[0]]
            c_va = None if tr_ctx_ids is None else [tr_ctx_ids[i] for i in np.where(va_m)[0]]
            dc_tr = None if dc is None else dc[tr_m]
            dc_va = None if dc is None else dc[va_m]
            if tier_mode == "core" or (warm_core and tier_mode in ("global", "modal_lowrank")):
                _fit_pairs_once(
                    m_tmp, da[tr_m], db[tr_m], dy[tr_m], tr_dc=dc_tr,
                    tr_ctx_ids=c_tr, fit_diffeo=False, fit_alpha=fit_alpha,
                    reg_res=0.0, stage="core", maxiter=25, maxfun=120,
                )
            if tier_mode in ("global", "modal_lowrank"):
                _fit_pairs_once(
                    m_tmp, da[tr_m], db[tr_m], dy[tr_m], tr_dc=dc_tr,
                    tr_ctx_ids=c_tr, fit_diffeo=fit_diffeo, fit_alpha=fit_alpha,
                    reg_res=0.0, stage="global", maxiter=15, maxfun=100,
                )
            if tier_mode == "modal_lowrank":
                _fit_pairs_once(
                    m_tmp, da[tr_m], db[tr_m], dy[tr_m], tr_dc=dc_tr,
                    tr_ctx_ids=c_tr, fit_diffeo=False, fit_alpha=False,
                    reg_res=reg_v, stage="modal_lowrank", maxiter=15, maxfun=100,
                )
            pv = _eval_pred(m_tmp, da[va_m], db[va_m], dc_va, c_va)
            errs.append(float(np.mean((dy[va_m] - pv) ** 2)))
        return float(np.sqrt(np.mean(errs)))

    e_lin = inner_cv_rmse("linear")
    has_track_a = bool(np.any(init_df != 0.0) or abs(init_tau) > 1e-12)
    if has_track_a:
        e_base = inner_cv_rmse("base", df_start=init_df, tau_start=init_tau)
        if e_base < e_lin * 0.998:
            eff_df, eff_tau, use_track_a = init_df, init_tau, True
            best_choice = ("base", 0.0, e_base)
        else:
            eff_df, eff_tau, use_track_a = np.zeros_like(init_df), 0.0, False
            best_choice = ("linear", 0.0, e_lin)
    else:
        eff_df, eff_tau, use_track_a = np.zeros_like(init_df), 0.0, False
        best_choice = ("linear", 0.0, e_lin)

    e_core = inner_cv_rmse("core", df_start=eff_df, tau_start=eff_tau)
    warm_core = False
    if e_core < best_choice[2] * 0.998:
        best_choice = ("core", 0.0, e_core)
        warm_core = True
    e_glob = inner_cv_rmse("global", warm_core=warm_core, df_start=eff_df, tau_start=eff_tau)
    if e_glob < best_choice[2] * 0.995:
        best_choice = ("global", 0.0, e_glob)
        if model.resolvent_tier == "modal_lowrank":
            e_ml = inner_cv_rmse("modal_lowrank", 0.25, warm_core=warm_core, df_start=eff_df, tau_start=eff_tau)
            if e_ml < best_choice[2] * 0.995:
                best_choice = ("modal_lowrank", 0.25, e_ml)

    model.diffeo.set_params(eff_df)
    model.advection.tau = eff_tau
    model.set_resolvent_params(np.zeros(model._n_res, dtype=np.float64))
    model.transport.alpha = init_al
    if best_choice[0] in ("linear", "base"):
        if best_choice[0] == "linear":
            model.transport.alpha = 0.0
        return {"stage_used": f"{best_choice[0]}_guarded", "alpha": float(model.transport.alpha), "track_a_kept": use_track_a}

    if best_choice[0] == "core" or warm_core:
        _fit_pairs_once(
            model, da, db, dy, tr_dc=dc,
            tr_ctx_ids=tr_ctx_ids, fit_diffeo=False, fit_alpha=fit_alpha,
            reg_res=0.0, stage="core", maxiter=maxiter, maxfun=220,
        )
    if best_choice[0] == "core":
        return {"stage_used": "core", "alpha": float(model.transport.alpha), "track_a_kept": use_track_a}

    _fit_pairs_once(
        model, da, db, dy, tr_dc=dc,
        tr_ctx_ids=tr_ctx_ids, fit_diffeo=fit_diffeo, fit_alpha=fit_alpha,
        reg_res=0.0, stage="global", maxiter=maxiter, maxfun=220,
    )
    if best_choice[0] == "modal_lowrank":
        _fit_pairs_once(
            model, da, db, dy, tr_dc=dc,
            tr_ctx_ids=tr_ctx_ids, fit_diffeo=False, fit_alpha=False,
            reg_res=best_choice[1], stage="modal_lowrank", maxiter=maxiter, maxfun=220,
        )
        return {"stage_used": f"modal_lowrank(reg={best_choice[1]})", "alpha": float(model.transport.alpha), "track_a_kept": use_track_a}
    return {"stage_used": "global", "alpha": float(model.transport.alpha), "track_a_kept": use_track_a}
