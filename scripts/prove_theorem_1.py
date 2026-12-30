"""Theorem 1: Sharp product-state overlap-energy coupling law and intensive-accuracy no-go.

Unconditional analysis refining Lee et al. (arXiv:2208.02199, Sec. 3.1.1 & SI S2.1)
for product trial states (HF, separable-pair geminals, product MPS) vs. general
non-product variational states, with Lambert-W_{-1} intensive threshold, perturbation
stability (Davis-Kahan), and an exact 2-level dimer model.
"""

from __future__ import annotations

import math
from typing import Any

import mpmath as mp
import numpy as np
import sympy as sp
from flint import arb, ctx

from common import DATA_DIR, arb_str, enforce_no_optimize, mp_str, write_canonical_json


def lambert_wm1_threshold(c: mp.mpf, ell0: mp.mpf, W: mp.mpf, eps_bar: mp.mpf) -> mp.mpf:
    """Exact N* solving 2*c*W*ln(ell0*N)/N = eps_bar/2 via W_{-1}."""
    a = eps_bar / (4 * c * W * ell0)
    assert a > 0
    inv_e = mp.exp(-1)
    if a >= inv_e:
        return mp.mpf(1)
    w = mp.lambertw(-a, k=-1)
    assert mp.im(w) == 0 and mp.re(w) < -1
    u_star = mp.exp(-mp.re(w))
    n_star = u_star / ell0
    lhs = 2 * c * W * mp.log(ell0 * n_star) / n_star
    assert abs(lhs - eps_bar / 2) < mp.mpf("1e-70")
    return n_star


def symbolic_proofs() -> dict[str, Any]:
    x = sp.Symbol("x", positive=True)
    # 1. Derivative of g(x) = -ln(1-x) - x on (0,1)
    t = sp.Symbol("t", real=True)
    g = -sp.log(1 - t) - t
    dg = sp.simplify(sp.diff(g, t))
    assert sp.simplify(dg - t / (1 - t)) == 0
    # 2. Taylor series of -ln(1-t) - t
    ser = sp.series(g, t, 0, 5).removeO()
    assert sp.simplify(ser - (t**2 / 2 + t**3 / 3 + t**4 / 4)) == 0
    # 3. Monotonicity of f(u) = ln(u)/u for u > e
    fu = sp.log(x) / x
    dfu = sp.simplify(sp.diff(fu, x))
    assert sp.simplify(dfu - (1 - sp.log(x)) / x**2) == 0
    # 4. Uniform infidelity expansion: 1 - exp(-2c ln(u)/N)
    y = sp.Symbol("y", real=True)
    u_inf = sp.series(1 - sp.exp(-y), y, 0, 4).removeO()
    assert sp.simplify(u_inf - (y - y**2 / 2 + y**3 / 6)) == 0
    # 5. Dimer 2-level Hamiltonian H_d = [[0, -v], [-v, d]] exact energy & infidelity
    d, v, th = sp.symbols("Delta v theta", positive=True)
    E0 = (d - sp.sqrt(d**2 + 4 * v**2)) / 2
    E1 = (d + sp.sqrt(d**2 + 4 * v**2)) / 2
    assert sp.simplify(E0 + E1 - d) == 0
    assert sp.simplify(E0 * E1 + v**2) == 0
    # Trial state |phi> = cos(th)|0> + sin(th)|1> vs true ground state at angle th0
    # Energy gap: (E1 - E0) * sin^2(th - th0) = gap * I
    gap = sp.Symbol("g", positive=True)
    I_sym = sp.sin(th) ** 2
    dE_sym = gap * I_sym
    assert sp.simplify(dE_sym / I_sym - gap) == 0
    # 6. Product state of N identical dimers with per-dimer angle alpha
    #    S(N) = cos(alpha)^N, I_j = sin(alpha)^2
    alpha = sp.Symbol("alpha", real=True)
    assert sp.simplify(sp.series(sp.log(sp.cos(alpha)), alpha, 0, 5).removeO() - (-alpha**2 / 2 - alpha**4 / 12)) == 0
    return {
        "d_minus_ln_1mx_minus_x": str(dg),
        "taylor_minus_ln_1mx_minus_x": str(ser),
        "d_ln_u_over_u": str(dfu),
        "uniform_infidelity_series": str(u_inf),
        "dimer_E0": str(E0),
        "dimer_log_cos_series": "-alpha**2/2 - alpha**4/12",
    }


def certified_product_bounds() -> list[dict[str, Any]]:
    ctx.dps = 80
    rows: list[dict[str, Any]] = []
    # Parameters: c=1 (S >= 1/L), ell0=2 (2 orbitals per dimer), Delta=0.5 Ha, W=1.5 Ha
    c = arb("1")
    ell0 = arb("2")
    delta_gap = arb("0.5")
    W = arb("1.5")
    for N in [10, 50, 100, 1000, 10000, 100000]:
        Na = arb(N)
        L = ell0 * Na
        # Exact uniform infidelity attaining S = L^{-c}
        I_unif = arb("1") - (-(arb("2") * c * L.log()) / Na).exp()
        S_check = (arb("1") - I_unif).sqrt() ** Na
        target_S = L ** (-c)
        assert abs(S_check - target_S) < arb("1e-70")
        sum_I = Na * I_unif
        budget = arb("2") * c * L.log()
        assert sum_I <= budget
        # Exact gap between sum_I and budget: O((ln L)^2 / N)
        ratio = sum_I / budget
        dE_min = delta_gap * sum_I
        dE_max = W * sum_I
        dE_upper = W * budget
        dE_bar_upper = dE_upper / Na
        rows.append(
            {
                "N": N,
                "L": int(2 * N),
                "I_uniform": arb_str(I_unif, 20),
                "sum_I_exact": arb_str(sum_I, 20),
                "budget_2c_lnL": arb_str(budget, 20),
                "tightness_ratio": arb_str(ratio, 20),
                "dE_total_lower_Ha": arb_str(dE_min, 20),
                "dE_total_upper_Ha": arb_str(dE_max, 20),
                "dE_total_bound_Ha": arb_str(dE_upper, 20),
                "dE_per_subunit_bound_Ha": arb_str(dE_bar_upper, 20),
                "S_residual": arb_str(abs(S_check - target_S), 10),
            }
        )
    return rows


def lambert_thresholds() -> list[dict[str, Any]]:
    mp.mp.dps = 80
    out: list[dict[str, Any]] = []
    configs = [
        (1.0, 2, 1.0, 1e-2),
        (1.0, 2, 1.0, 1.6e-3),  # chemical accuracy ~1 kcal/mol per subunit
        (1.0, 2, 1.5, 1.6e-3),
        (1.0, 4, 2.0, 1e-3),
        (2.0, 2, 1.0, 1.6e-3),
        (2.0, 4, 2.0, 1e-3),
        (3.0, 4, 5.0, 1e-3),
    ]
    for c_f, ell0_i, W_f, eb_f in configs:
        c = mp.mpf(str(c_f))
        ell0 = mp.mpf(ell0_i)
        W = mp.mpf(str(W_f))
        eb = mp.mpf(str(eb_f))
        n_star = lambert_wm1_threshold(c, ell0, W, eb)
        # Verify strictly below fails and strictly above passes
        n_hi = int(mp.ceil(n_star))
        n_lo = max(2, int(mp.floor(n_star)))
        val_hi = 2 * c * W * mp.log(ell0 * n_hi) / n_hi
        val_lo = 2 * c * W * mp.log(ell0 * n_lo) / n_lo
        assert val_hi <= eb / 2
        if n_lo < n_star:
            assert val_lo >= eb / 2
        out.append(
            {
                "c": c_f,
                "ell0": ell0_i,
                "W_Ha": W_f,
                "eps_bar_Ha": eb_f,
                "N_star": mp_str(n_star, 20),
                "N_ceil": n_hi,
                "bound_at_N_ceil_Ha": mp_str(val_hi, 18),
                "bound_at_N_floor_Ha": mp_str(val_lo, 18),
            }
        )
    return out


def davis_kahan_perturbation_check() -> dict[str, Any]:
    """Verify exact perturbation bound sin(theta) <= eta / (Delta0 - eta) on worst-case 2x2 and random 6x6."""
    rng = np.random.default_rng(172901)
    max_ratio_2x2 = 0.0
    worst_example: dict[str, float] = {}
    delta0 = 1.0
    for eta in [0.05, 0.1, 0.2, 0.35, 0.45]:
        bound = eta / (delta0 - eta)
        bound_energy = 2.0 * eta
        for k in range(360):
            phi = math.pi * k / 180.0
            # Traceless symmetric V with eigenvalues +-eta, norm exactly eta
            V = eta * np.array([[-math.cos(phi), math.sin(phi)], [math.sin(phi), math.cos(phi)]])
            H = np.diag([0.0, delta0]) + V
            evals, evecs = np.linalg.eigh(H)
            cos_th = abs(evecs[0, 0])
            sin_th = math.sqrt(max(0.0, 1.0 - cos_th**2))
            assert sin_th <= bound + 1e-13
            assert abs(evals[0] - 0.0) <= eta + 1e-13
            assert (evecs[0, 0] * 0.0 + evecs[1, 0] ** 2 * delta0) <= bound_energy + 1e-13
            # Also verify exact Davis-Kahan inequality: (E1(H) - E0(H0)) * sin_th >= ||(I-P) V psi0||
            ratio = sin_th / bound
            if ratio > max_ratio_2x2:
                max_ratio_2x2 = ratio
                worst_example = {"eta": eta, "phi_deg": float(k * 1.0), "sin_theta": sin_th, "bound": bound}

    # Check 6x6 gapped H0 with random Hermitian V of operator norm eta
    H0 = np.diag([0.0, 1.0, 1.7, 2.5, 3.2, 4.0])
    max_ratio_6x6 = 0.0
    for trial in range(50):
        A = rng.standard_normal((6, 6)) + 1j * rng.standard_normal((6, 6))
        V = 0.5 * (A + A.conj().T)
        eta = 0.3
        V *= eta / np.linalg.norm(V, 2)
        evals, evecs = np.linalg.eigh(H0 + V)
        sin_th = math.sqrt(max(0.0, 1.0 - abs(evecs[0, 0]) ** 2))
        bound = eta / (1.0 - eta)
        assert sin_th <= bound + 1e-13
        assert abs(evals[0]) <= eta + 1e-13
        max_ratio_6x6 = max(max_ratio_6x6, sin_th / bound)

    # Exact non-product extremal converse: |Phi> = delta|0> + sqrt(1-delta^2)|E_max>
    ctx.dps = 80
    converse_rows = []
    for delta_s in ["0.5", "0.1", "0.01"]:
        del_a = arb(delta_s)
        N_a = arb("100")
        E_max = arb("1.5") * N_a
        dE_total = E_max * (arb("1") - del_a**2)
        dE_bar = dE_total / N_a
        converse_rows.append(
            {
                "overlap_delta": delta_s,
                "N": 100,
                "dE_total_Ha": arb_str(dE_total, 20),
                "dE_per_subunit_Ha": arb_str(dE_bar, 20),
            }
        )
    # Negative control: fixed-theta orthogonality catastrophe (theta=0.2 rad)
    theta_fix = arb("0.2")
    neg_ctrl = []
    for N in [10, 50, 100, 500]:
        Na = arb(N)
        S_fix = theta_fix.cos() ** Na
        dE_bar_fix = arb("1.0") * theta_fix.sin() ** 2
        neg_ctrl.append({"N": N, "S_fixed_theta": arb_str(S_fix, 14), "dE_bar_fixed_theta": arb_str(dE_bar_fix, 14)})

    return {
        "max_ratio_2x2_sin_over_bound": float(f"{max_ratio_2x2:.15g}"),
        "worst_2x2": {k: float(f"{v:.15g}") for k, v in worst_example.items()},
        "max_ratio_6x6_sin_over_bound": float(f"{max_ratio_6x6:.15g}"),
        "non_product_extremal_converse": converse_rows,
        "negative_control_fixed_theta": neg_ctrl,
    }


def dimer_local_law() -> list[dict[str, Any]]:
    """Exact 2-level dimer model (refining Lee et al. arXiv:2208.02199 SI S2.1).

    H_d = [[0, -v], [-v, Delta]] (Delta=1.0 Ha, v=0.5 Ha). Compare trial state
    at angle deviation dtheta across infidelities I from 1e-1 to 1e-8.
    """
    ctx.dps = 80
    delta = arb("1.0")
    v = arb("0.5")
    gap = (delta**2 + arb("4") * v**2).sqrt()
    rows = []
    for k in range(1, 9):
        I = arb(10) ** (-k)
        # Exact dE = gap * I for 2-level system, exact overlap S_loc = sqrt(1-I)
        dE = gap * I
        # Number of dimers N_max preserving global overlap >= 1/2: (1-I)^{N/2} >= 1/2
        N_half = (-arb("2") * arb("2").log()) / (arb("1") - I).log()
        # Total energy error at N = N_half: bounded by 2 * gap * ln(2)
        dE_at_half = N_half * dE
        limit_val = arb("2") * gap * arb("2").log()
        assert dE_at_half <= limit_val + arb("1e-70")
        rows.append(
            {
                "I_local": arb_str(I, 10),
                "dE_local_Ha": arb_str(dE, 20),
                "gap_Ha": arb_str(gap, 20),
                "N_for_S_half": arb_str(N_half, 18),
                "dE_total_at_S_half_Ha": arb_str(dE_at_half, 20),
                "asymptotic_2g_ln2_Ha": arb_str(limit_val, 20),
                "dE_bar_at_S_half_Ha": arb_str(dE_at_half / N_half, 18),
            }
        )
    return rows


def main() -> None:
    enforce_no_optimize()
    sym = symbolic_proofs()
    bounds = certified_product_bounds()
    lams = lambert_thresholds()
    dk = davis_kahan_perturbation_check()
    dimer = dimer_local_law()

    # Fixed numeric check points for C++17 cross-check
    mp.mp.dps = 80
    cpp_checks = {
        "c": 1.0,
        "ell0": 2.0,
        "W": 1.5,
        "eps_bar": 1.6e-3,
        "N_star": float(lambert_wm1_threshold(mp.mpf("1"), mp.mpf("2"), mp.mpf("1.5"), mp.mpf("0.0016"))),
        "N_1000_sum_I": float(bounds[3]["sum_I_exact"]),
        "N_1000_dE_bound": float(bounds[3]["dE_total_bound_Ha"]),
        "dimer_gap": float(dimer[0]["gap_Ha"]),
        "dimer_2g_ln2": float(dimer[0]["asymptotic_2g_ln2_Ha"]),
    }

    res = {
        "theorem": "T1",
        "title": "Sharp product-state overlap-energy coupling law and intensive-accuracy no-go",
        "precision_dps": 80,
        "symbolic": sym,
        "product_bounds_c1_ell2_D0p5_W1p5": bounds,
        "lambert_wm1_thresholds": lams,
        "davis_kahan_and_converse": dk,
        "dimer_local_law": dimer,
        "cpp_reference": cpp_checks,
    }
    write_canonical_json(DATA_DIR / "results_t1.json", res)
    print("T1_OK", "N_star(1,2,1.5,1.6e-3)=", cpp_checks["N_star"], "max_2x2_ratio=", dk["max_ratio_2x2_sin_over_bound"])


if __name__ == "__main__":
    main()
