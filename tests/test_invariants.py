"""Invariant and theorem verification tests for frozen wren_core.py."""

from __future__ import annotations

import hashlib
import pathlib
import sys

import numpy as np

RDIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RDIR))

from wren_core import (  # noqa: E402
    SusceptibilityTransport,
    WRENCoreModel,
    build_wren_context,
    denoise_layer0,
)

EXPECTED_SHA256 = "8659bf583df6e7cbdcfe94ffcd1636ec9cb52bc835817c0fbd2c650f19395de1"


def _make_spd(rng: np.random.Generator, dim: int, scale: float = 1.0) -> np.ndarray:
    A = rng.standard_normal((dim, dim))
    S = (A @ A.T) / dim + 0.25 * np.eye(dim)
    return scale * 0.5 * (S + S.T)


def test_frozen_sha256() -> None:
    digest = hashlib.sha256((RDIR / "wren_core.py").read_bytes()).hexdigest()
    assert digest == EXPECTED_SHA256


def test_zero_identity() -> None:
    rng = np.random.default_rng(7)
    singles = rng.normal(0.0, 0.5, size=(40, 64))
    ctx = build_wren_context(singles, rank=10)
    model = WRENCoreModel(ctx, diffeo_mode="sinh1", resolvent_tier="global")
    model.diffeo.set_params(rng.normal(0.0, 0.4, size=model.diffeo.n_params()))
    rp = np.abs(rng.normal(0.5, 0.3, size=model._n_res))
    model.set_resolvent_params(rp)

    d_a = rng.normal(0.0, 0.4, size=(6, 64))
    d_b = rng.normal(0.0, 0.4, size=(6, 64))
    z = np.zeros_like(d_a)

    assert np.max(np.abs(model.predict_delta_pair(d_a, z) - d_a)) < 1e-14
    assert np.max(np.abs(model.predict_delta_pair(z, d_b) - d_b)) < 1e-14
    assert np.max(np.abs(model.predict_delta_pair(z, z))) < 1e-14
    assert np.max(np.abs(model.predict_delta_triple(d_a, z, z) - d_a)) < 1e-14

    d_den, _ = denoise_layer0(z, ctx, np.ones_like(z) * 0.01)
    assert np.max(np.abs(d_den)) < 1e-14


def test_exact_cocycle_and_inverse() -> None:
    rng = np.random.default_rng(11)
    dim = 12
    S_a = _make_spd(rng, dim, scale=1.2)
    S_b = _make_spd(rng, dim, scale=0.7)
    S_c = _make_spd(rng, dim, scale=2.1)
    for alpha in (-0.5, 0.25, 0.5, 1.0):
        trp = SusceptibilityTransport(alpha=alpha, lambda_rel=0.25, beta_perp=0.8)
        T_ab = trp.transport_matrix(S_a, S_b)
        T_bc = trp.transport_matrix(S_b, S_c)
        T_ac = trp.transport_matrix(S_a, S_c)
        T_ba = trp.transport_matrix(S_b, S_a)
        assert np.max(np.abs(T_bc @ T_ab - T_ac)) < 1e-14
        assert np.max(np.abs(T_ab @ T_ba - np.eye(dim))) < 1e-14


def test_cross_chemistry_scale_invariance() -> None:
    rng = np.random.default_rng(19)
    dim = 12
    S_a = _make_spd(rng, dim, scale=1.0)
    S_b = _make_spd(rng, dim, scale=1.0)
    norm_a = S_a / (np.trace(S_a) / dim)
    norm_b = S_b / (np.trace(S_b) / dim)
    scaled_a = (0.07 * S_a) / (np.trace(0.07 * S_a) / dim)
    scaled_b = (13.5 * S_b) / (np.trace(13.5 * S_b) / dim)

    trp = SusceptibilityTransport(alpha=0.5, lambda_rel=0.25, beta_perp=0.75)
    T_ref = trp.transport_matrix(norm_a, norm_b)
    T_scaled = trp.transport_matrix(scaled_a, scaled_b)
    assert np.max(np.abs(T_ref - T_scaled)) < 1e-14


def test_adversarial_stability_floor() -> None:
    rng = np.random.default_rng(23)
    singles = rng.normal(0.0, 1.0, size=(30, 48))
    ctx = build_wren_context(singles, rank=10)
    eps_min = 0.15
    model = WRENCoreModel(ctx, diffeo_mode="sinh1", resolvent_tier="global", eps_min=eps_min)
    model.set_resolvent_params(np.full(model._n_res, 1e6, dtype=np.float64))

    d_a = rng.normal(0.0, 5.0, size=(8, 48))
    d_b = rng.normal(0.0, 5.0, size=(8, 48))
    za, oa = ctx.split(d_a)
    zb, ob = ctx.split(d_b)
    ua = model.diffeo.forward_modal(za / ctx.s_mode[None, :])
    ub = model.diffeo.forward_modal(zb / ctx.s_mode[None, :])
    K_sat, K_syn_raw, K_skew, k_op, k_om = model._pair_kernel_terms(
        ua, ub, model.diffeo.forward_orth(oa / ctx.s_orth), model.diffeo.forward_orth(ob / ctx.s_orth)
    )
    K_syn_b = model._bound_syn(K_syn_raw)
    R = np.eye(model.r)[None, :, :] + K_sat - K_syn_b + K_skew
    R_sym = 0.5 * (R + np.swapaxes(R, 1, 2))
    min_eig = float(np.min(np.linalg.eigvalsh(R_sym)))
    assert min_eig >= eps_min - 1e-12
    assert np.all(1.0 + k_op - model._bound_orth_syn(k_om) >= eps_min - 1e-12)


def test_nonnegativity_and_commutativity() -> None:
    rng = np.random.default_rng(31)
    singles = rng.normal(0.0, 0.5, size=(35, 50))
    x_rest = rng.uniform(0.0, 2.0, size=50)
    ctx = build_wren_context(singles, x_rest=x_rest, rank=8, is_directed=False)
    model = WRENCoreModel(ctx, diffeo_mode="sinh1", resolvent_tier="global", enforce_nonneg=True)
    rp = np.abs(rng.normal(0.3, 0.2, size=model._n_res))
    model.set_resolvent_params(rp)

    d_a = rng.normal(-0.8, 0.6, size=(5, 50))
    d_b = rng.normal(-0.8, 0.6, size=(5, 50))
    pred_ab = model.predict_delta_pair(d_a, d_b)
    pred_ba = model.predict_delta_pair(d_b, d_a)

    assert np.max(np.abs(pred_ab - pred_ba)) < 1e-14
    assert float(np.min(x_rest[None, :] + pred_ab)) >= -1e-14
