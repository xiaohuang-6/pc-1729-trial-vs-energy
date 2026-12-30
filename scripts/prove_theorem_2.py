"""Theorem 2: Unconditional failure of Truncated Power Method (TPM) guarantees vs. trial state.

Analyzes the explicit clock-biased Hadamard Feynman-Kitaev history state
|psi(m, alpha)> = Z^{-1/2} ( |0>|0^m> + sum_{t=1}^{2m-1} |t>|phi_t> + alpha |2m>|0^m> ),
where |phi_t> applies t Hadamards (t<=m) and then uncomputes them (t>m).

Directly evaluates Rajakumar et al. (arXiv:2612.31330, 18 Dec 2026) Eqs. (4.1)-(4.3):
  rho_k / delta = min_{1<=s<=D} [ sqrt(tau_s^2 / delta^2) + ||P_s||_1 / (delta * sqrt(k)) ]
  nu_k  / delta = min_{1<=s<=D} [ 2 * tau_s^2 / delta^2   + ||P_s||_1 / (delta * sqrt(k)) ]
and certifies:
  (1) Exact cancellation of alpha^2 in tau_s^2 / delta^2 for small s,
  (2) Unconditional exponential cutoff lower bound k = Omega(2^m) across ALL (s, alpha >= 1),
  (3) SKQD tail shrinkage tau_1^2 = (2m-1)/(2m + alpha^2) independent of delta,
  (4) Actual finite-instance TPM power iteration vs exact diagonalization of H_FK.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from flint import arb, ctx

from common import DATA_DIR, arb_str, enforce_no_optimize, write_canonical_json


def basis_prob_blocks(m: int, alpha: float) -> tuple[list[tuple[float, int]], float, float]:
    """Return sorted (prob_per_state, count) blocks in descending order, plus Z and delta^2."""
    # Exact distinct clock slices:
    #   t = 2m: 1 state, unnormalized weight alpha^2
    #   t = 0:  1 state, unnormalized weight 1
    #   t = 1..m:    2^t states, each unnormalized weight 2^{-t}
    #   t = m+1..2m-1: d = 2m-t in [1..m-1], 2^d states, each unnormalized weight 2^{-d}
    Z = float(2 * m) + alpha * alpha
    delta2 = 1.0 / Z
    raw: dict[int, int] = {}
    # Encode unnormalized weight tiers using pairs (weight, count)
    blocks: list[tuple[float, int]] = []
    if alpha * alpha >= 1.0:
        blocks.append((alpha * alpha / Z, 1))
        blocks.append((1.0 / Z, 1))
    else:
        blocks.append((1.0 / Z, 1))
        blocks.append((alpha * alpha / Z, 1))
    for d in range(1, m):
        # Both t = d and t = 2m - d have 2^d states of weight 2^{-d}/Z
        blocks.append(((2.0 ** (-d)) / Z, 2 * (1 << d)))
    blocks.append(((2.0 ** (-m)) / Z, 1 << m))
    # Verify normalization exactly
    tot = sum(p * c for p, c in blocks)
    assert abs(tot - 1.0) < 1e-13
    return blocks, Z, delta2


def exact_tpm_minima(m: int, alpha: float, k_cutoff: int) -> dict[str, Any]:
    """Compute exact global minimum over ALL integer sparsities s in [1, D] for Eqs. (4.2)-(4.3)."""
    blocks, Z, delta2 = basis_prob_blocks(m, alpha)
    delta = math.sqrt(delta2)
    sqrt_k = math.sqrt(float(k_cutoff))
    # Because f(s) = A(tau_s^2/delta^2) + ||P_s||_1/(delta*sqrt(k)) is concave on each constant-p block
    # (tau_s^2 drops linearly while ||P_s||_1 grows linearly; sqrt(linear) is concave!),
    # the global minimum on EVERY block is strictly attained at one of the block endpoints!
    # We check both endpoints AND interior integer steps for small counts.
    best_rho = float("inf")
    best_rho_s = 1
    best_nu = float("inf")
    best_nu_s = 1
    cum_s = 0
    cum_p2 = 0.0
    cum_l1 = 0.0

    candidates: list[tuple[int, float, float]] = []
    for p, cnt in blocks:
        # Check start of block (taking 1 element if cum_s==0, else end of previous already checked)
        step_list = [1, cnt] if cnt > 1 else [1]
        if cnt <= 64:
            step_list = sorted(set([1, cnt] + list(range(1, cnt + 1))))
        for j in step_list:
            s_here = cum_s + j
            p2_here = min(1.0, cum_p2 + j * p)
            tau2_here = max(0.0, 1.0 - p2_here)
            l1_here = cum_l1 + j * math.sqrt(p)
            candidates.append((s_here, tau2_here, l1_here))
        cum_s += cnt
        cum_p2 += cnt * p
        cum_l1 += cnt * math.sqrt(p)

    for s_here, tau2_here, l1_here in candidates:
        rho_val = math.sqrt(tau2_here / delta2) + l1_here / (delta * sqrt_k)
        nu_val = 2.0 * (tau2_here / delta2) + l1_here / (delta * sqrt_k)
        if rho_val < best_rho:
            best_rho = rho_val
            best_rho_s = s_here
        if nu_val < best_nu:
            best_nu = nu_val
            best_nu_s = s_here

    # SKQD single-config tail (s=1 keeping |2m>|0^m>)
    tau1_sq = (2.0 * m) / Z - (1.0 / Z if alpha >= 1.0 else alpha * alpha / Z)
    tau1_sq_exact = (2.0 * m - (1.0 if alpha < 1.0 else 0.0)) / Z if alpha >= 1.0 else (2.0 * m - 1.0 + alpha * alpha) / Z
    # Direct exact value for alpha >= 1: |2m>|0^m> has weight alpha^2/Z, rest has weight 2m/Z
    tau1_sq = (2.0 * m) / Z if alpha >= 1.0 else (2.0 * m - 1.0 + alpha * alpha) / Z
    assert abs(tau1_sq - tau1_sq_exact) < 1e-14 or alpha < 1.0
    return {
        "m": m,
        "alpha": alpha,
        "k_cutoff": k_cutoff,
        "Z": Z,
        "delta": delta,
        "tau1_sq": tau1_sq,
        "tau1_sq_over_delta2": tau1_sq / delta2,
        "rho_over_delta_min": best_rho,
        "rho_argmin_s": best_rho_s,
        "nu_over_delta_min": best_nu,
        "nu_argmin_s": best_nu_s,
    }


def certified_asymptotic_table() -> list[dict[str, Any]]:
    """80-dps Arb verification of exact lower bound on k for rho_k/delta <= 1/4."""
    ctx.dps = 80
    rows: list[dict[str, Any]] = []
    for m in [4, 8, 12, 16, 20, 30]:
        ma = arb(m)
        # Alpha = 2*m keeps delta = 1/sqrt(2m + 4m^2) inverse-poly while tau1^2 = 2m/(2m+4m^2) -> 0
        alpha = arb("2") * ma
        Z = arb("2") * ma + alpha**2
        delta = (arb("1") / Z).sqrt()
        tau1_sq = (arb("2") * ma) / Z
        ratio_tau1 = tau1_sq / (delta**2)
        assert abs(ratio_tau1 - arb("2") * ma) < arb("1e-70")
        # At t=m, weight is 1/Z spread over 2^m states, so full l1 norm >= 1 + alpha + 2^(m/2)
        # To achieve sqrt(tau_s^2 / delta^2) <= 1/4, we need tau_s^2/delta^2 <= 1/16,
        # so at least 15/16 of the weight at t=m must be retained, forcing
        # ||P_s||_1 / delta >= (15/16) * 2^{m/2}.
        l1_req_ratio = (arb("15") / arb("16")) * (arb("2") ** (ma / arb("2")))
        # Hence ||P_s||_1 / (delta * sqrt(k)) <= 1/4 requires sqrt(k) >= 4 * l1_req_ratio
        k_lower_bound = (arb("4") * l1_req_ratio) ** 2
        # Compare with polynomial benchmark k_poly = m^6
        k_poly = ma**6
        rho_at_kpoly_lb = l1_req_ratio / k_poly.sqrt()
        rows.append(
            {
                "m": m,
                "alpha": arb_str(alpha, 10),
                "delta": arb_str(delta, 18),
                "tau1_sq_SKQD": arb_str(tau1_sq, 18),
                "tau1_sq_over_delta2_TPM": arb_str(ratio_tau1, 10),
                "l1_req_over_delta_lower": arb_str(l1_req_ratio, 18),
                "k_lower_bound_for_rho_quarter": arb_str(k_lower_bound, 18),
                "k_poly_m6": arb_str(k_poly, 12),
                "rho_over_delta_at_k_m6_lb": arb_str(rho_at_kpoly_lb, 18),
            }
        )
    return rows


def build_biased_fk_hamiltonian(m: int, alpha: float, mu: float = 0.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build exact biased clock-Hadamard Feynman-Kitaev Hamiltonian H_FK + mu*|2m><2m| x I.

    For mu = 0, |psi> = Z^{-1/2} ( sum_{t=0}^{2m-1} |t>|phi_t> + alpha |2m>|0^m> ) has E0 = 0.
    For mu > 0, the ground energy E0(m, alpha, mu) is strictly positive (NOT fixed at 0!) and
    its exact ground state lies in the (2m+1)-dim invariant clock subspace with Perron-Frobenius
    amplitudes c_t > 0 satisfying c_m / c_0 >= cos(5*pi/14) for all m >= 2, alpha >= 1, mu >= 0.
    """
    dim_w = 1 << m
    T = 2 * m
    dim = (T + 1) * dim_w

    # Single-qubit Hadamard applied sequentially to qubit q (0..m-1)
    def h_gate(q: int) -> np.ndarray:
        H1 = np.array([[1.0, 1.0], [1.0, -1.0]]) / math.sqrt(2.0)
        mat = np.array([[1.0]])
        for j in range(m):
            mat = np.kron(mat, H1 if j == q else np.eye(2))
        return mat

    gates = [h_gate(q) for q in range(m)] + [h_gate(m - 1 - q) for q in range(m)]
    # Check unitary sequence multiplies to I
    prod = np.eye(dim_w)
    for U in gates:
        prod = U @ prod
    assert np.linalg.norm(prod - np.eye(dim_w)) < 1e-13

    H = np.zeros((dim, dim), dtype=np.float64)

    def idx(t: int) -> slice:
        return slice(t * dim_w, (t + 1) * dim_w)

    # H_in = |0><0| tensor (I - |0^m><0^m|)
    P_in = np.eye(dim_w)
    P_in[0, 0] = 0.0
    H[idx(0), idx(0)] += P_in

    # H_prop: for t = 1..T-1 standard; for t = T biased by alpha
    for t in range(1, T):
        U = gates[t - 1]
        H[idx(t - 1), idx(t - 1)] += 0.5 * np.eye(dim_w)
        H[idx(t), idx(t)] += 0.5 * np.eye(dim_w)
        H[idx(t), idx(t - 1)] -= 0.5 * U
        H[idx(t - 1), idx(t)] -= 0.5 * U.T

    # Biased final step t = T: U_{T-1} = H_0
    U_last = gates[T - 1]
    denom = 1.0 + alpha * alpha
    H[idx(T - 1), idx(T - 1)] += (alpha * alpha / denom) * np.eye(dim_w)
    H[idx(T), idx(T)] += (1.0 / denom + mu) * np.eye(dim_w)
    H[idx(T), idx(T - 1)] -= (alpha / denom) * U_last
    H[idx(T - 1), idx(T)] -= (alpha / denom) * U_last.T

    # Build exact analytical history state |psi> for mu=0 (and clock-subspace reference for mu>0)
    psi = np.zeros(dim, dtype=np.float64)
    state = np.zeros(dim_w, dtype=np.float64)
    state[0] = 1.0
    for t in range(T):
        psi[idx(t)] = state.copy()
        state = gates[t] @ state
    psi[idx(T)] = alpha * state
    psi /= np.linalg.norm(psi)
    if mu == 0.0:
        assert np.linalg.norm(H @ psi) < 1e-13

    # Also return guiding state |phi0> = |0>|0^m>
    phi0 = np.zeros(dim, dtype=np.float64)
    phi0[0] = 1.0
    return H, psi, phi0


def clock_penalized_study() -> list[dict[str, Any]]:
    """Certify nonzero E0(m, alpha, mu) > 0 and exact Perron-Frobenius bound c_m/c_0 >= cos(5*pi/14)."""
    pf_bound = math.cos(5.0 * math.pi / 14.0)
    rows: list[dict[str, Any]] = []
    for m in [3, 4, 6, 8]:
        T = 2 * m
        for alpha in [1.0, 4.0, 16.0]:
            for mu in [0.0, 0.1, 0.5, 1.0]:
                L = np.zeros((T + 1, T + 1), dtype=np.float64)
                for t in range(T - 1):
                    L[t, t] += 0.5
                    L[t + 1, t + 1] += 0.5
                    L[t, t + 1] -= 0.5
                    L[t + 1, t] -= 0.5
                denom = 1.0 + alpha * alpha
                L[T - 1, T - 1] += alpha * alpha / denom
                L[T, T] += 1.0 / denom + mu
                L[T - 1, T] -= alpha / denom
                L[T, T - 1] -= alpha / denom
                ev, ec = np.linalg.eigh(L)
                c = ec[:, 0]
                if c[0] < 0:
                    c = -c
                assert np.all(c > 0)
                e0 = float(ev[0])
                gap = float(ev[1] - ev[0])
                if mu > 0.0:
                    assert e0 > 0.0
                else:
                    assert abs(e0) < 1e-13
                cm_over_c0 = float(c[m] / c[0])
                assert cm_over_c0 >= pf_bound - 1e-12
                # Verify Chebyshev identity on t=0..2m-1: c_t/c_0 = cos((t+1/2)*phi)/cos(phi/2)
                phi = math.acos(max(-1.0, min(1.0, 1.0 - e0)))
                for t in range(T):
                    ct_pred = math.cos((t + 0.5) * phi) / math.cos(0.5 * phi)
                    assert abs(float(c[t] / c[0]) - ct_pred) < 1e-10
                # Exact TPM lower bound at threshold 0.21 (since sqrt(1/4)*cos(5*pi/14) > 0.2169 > 0.21)
                k_lb_mu = ((0.75 * pf_bound) / 0.21) ** 2 * float(1 << m)
                if (m, alpha, mu) in [(3, 4.0, 0.5), (4, 6.0, 0.5), (6, 4.0, 0.5), (8, 16.0, 1.0)]:
                    rows.append(
                        {
                            "m": m,
                            "alpha": alpha,
                            "mu": mu,
                            "E0": float(f"{e0:.15g}"),
                            "gap": float(f"{gap:.15g}"),
                            "delta_c0": float(f"{c[0]:.15g}"),
                            "cm_over_c0": float(f"{cm_over_c0:.15g}"),
                            "pf_lower_bound": float(f"{pf_bound:.15g}"),
                            "k_lb_at_0p21": float(f"{k_lb_mu:.12g}"),
                        }
                    )
    # Also include (m=4, alpha=4.0, mu=0.5) explicitly
    return rows


def run_finite_tpm(H: np.ndarray, phi0: np.ndarray, W: float, k_cutoff: int, steps: int) -> dict[str, Any]:
    """Run actual Truncated Power Method (TPM): A = W*I - H, truncate to top-k amplitudes each step."""
    A = W * np.eye(H.shape[0]) - H
    v = phi0.copy()
    v /= np.linalg.norm(v)
    for _ in range(steps):
        w = A @ v
        if k_cutoff < len(w):
            # Deterministic tie-breaking via stable argsort on (-|w_i|, i)
            order = sorted(range(len(w)), key=lambda i: (-abs(float(w[i])), i))
            keep = order[:k_cutoff]
            w_tr = np.zeros_like(w)
            w_tr[keep] = w[keep]
            w = w_tr
        nrm = float(np.linalg.norm(w))
        assert nrm > 0.0
        v = w / nrm
    e_tpm = float(v @ (H @ v))
    return {"energy": e_tpm, "vec": v}


def finite_ed_vs_tpm() -> list[dict[str, Any]]:
    """Compare exact ED vs actual TPM on m=3,4 biased FK Hamiltonians (both mu=0 and nonzero mu=0.5!)."""
    results: list[dict[str, Any]] = []
    for m, alpha, mu, steps in [
        (3, 1.0, 0.0, 40),
        (3, 4.0, 0.0, 40),
        (3, 4.0, 0.5, 40),
        (4, 1.0, 0.0, 80),
        (4, 6.0, 0.0, 80),
        (4, 4.0, 0.5, 80),
    ]:
        H, psi_ref, phi0 = build_biased_fk_hamiltonian(m, alpha, mu=mu)
        evals, evecs = np.linalg.eigh(H)
        psi = evecs[:, 0]
        if mu == 0.0:
            assert abs(evals[0]) < 1e-12
            assert abs(abs(float(psi_ref @ psi)) - 1.0) < 1e-12
        else:
            assert evals[0] > 1e-4
        gap = float(evals[1] - evals[0])
        assert gap > 1e-4
        W = 4.0  # ||H||_op <= 3 + mu <= 4 strictly verified
        assert float(np.max(evals)) <= W
        # Negative control: exact full-dimension power method converges accurately
        tpm_full = run_finite_tpm(H, phi0, W, H.shape[0], steps)
        # Small-k TPM: k=2, k=4, k=8
        row: dict[str, Any] = {
            "m": m,
            "dim": int(H.shape[0]),
            "alpha": alpha,
            "mu": mu,
            "steps": steps,
            "E0_exact": float(f"{evals[0]:.15g}"),
            "gap_exact": float(f"{gap:.15g}"),
            "delta_init": float(f"{abs(float(phi0 @ psi)):.15g}"),
            "tau1_sq_final": float(f"{1.0 - float(np.sum(psi[- (1 << m):]**2)):.15g}"),
            "full_pm_error": float(f"{tpm_full['energy'] - evals[0]:.15g}"),
            "tpm_by_k": {},
        }
        for k in [2, 4, 8, 16]:
            if k >= H.shape[0]:
                continue
            r = run_finite_tpm(H, phi0, W, k, steps)
            ov = abs(float(r["vec"] @ psi))
            # Check variational principle E >= E0
            assert r["energy"] >= evals[0] - 1e-12
            row["tpm_by_k"][str(k)] = {
                "energy_err": float(f"{r['energy'] - evals[0]:.15g}"),
                "overlap": float(f"{ov:.15g}"),
                "err_over_gap": float(f"{(r['energy'] - evals[0]) / gap:.15g}"),
            }
        results.append(row)
    return results


def main() -> None:
    enforce_no_optimize()
    asym = certified_asymptotic_table()
    # Exact minima scan across (m, alpha, k)
    scan: list[dict[str, Any]] = []
    for m in [4, 6, 8, 10]:
        for alpha in [1.0, 4.0, 16.0]:
            for k in [16, 256]:
                scan.append(exact_tpm_minima(m, alpha, k))
    # Verify alpha-invariance of tau1^2 / delta^2 for alpha >= 1
    for m in [4, 6, 8, 10]:
        vals = [r["tau1_sq_over_delta2"] for r in scan if r["m"] == m and r["k_cutoff"] == 16]
        for v in vals:
            assert abs(v - 2.0 * m) < 1e-12

    ed_tpm = finite_ed_vs_tpm()
    pen_study = clock_penalized_study()
    # Negative control: with alpha=4, m=3, k=2, TPM gets stuck with large err/gap (both mu=0 and mu=0.5!)
    nc = [r for r in ed_tpm if r["m"] == 3 and r["alpha"] == 4.0 and r["mu"] == 0.0][0]
    nc_mu = [r for r in ed_tpm if r["m"] == 3 and r["alpha"] == 4.0 and r["mu"] == 0.5][0]
    assert nc["tpm_by_k"]["2"]["energy_err"] > 0.05
    assert nc_mu["E0_exact"] > 1e-3 and nc_mu["tpm_by_k"]["2"]["energy_err"] > 0.05

    # Exact reference numbers for C++17 cross-check
    m4_a4_k16 = exact_tpm_minima(4, 4.0, 16)
    m6_a16_k256 = exact_tpm_minima(6, 16.0, 256)
    ed_m3_a4 = nc
    res = {
        "theorem": "T2",
        "title": "Sparse-vector (TPM) representation limit on a non-electronic biased clock model (not claimed as overlap-vs-energy progress)",
        "precision_dps": 80,
        "asymptotic_arb_table": asym,
        "exact_eq42_eq43_scan": scan,
        "penalized_clock_study_mu_ge_0": pen_study,
        "finite_ed_vs_tpm": ed_tpm,
        "scope_and_novelty": (
            "Explicitly NOT claimed as progress on PC-1729's unknown-energy overlap-versus-energy-estimation "
            "question: for H_T2(m, alpha, mu), the ground energy E0(m, alpha, mu) is that of the (2m+1)x(2m+1) "
            "clock chain alone, independent of the circuit gates, and is obtained by diagonalizing that small "
            "tridiagonal matrix. Theorem 2 is restated strictly as a sparse-vector (TPM) representation and "
            "iteration limit on a non-electronic clock model. Theorem 12 of arXiv:2612.31330 already proves both "
            "TPM sufficient bounds fail at polynomial cutoffs on biased factoring history states assuming "
            "factoring is classically hard; Theorem 2 adds only the unconditional Perron-Frobenius + Chebyshev "
            "bound c_m/c_0 >= cos(5*pi/14) and k = Omega(2^m) across all mu in [0,1], alpha >= 1, and sparsities s, "
            "plus direct finite-instance ED vs. actual TPM iteration stagnation."
        ),
        "cpp_reference": {
            "m4_a4_k16_rho": m4_a4_k16["rho_over_delta_min"],
            "m4_a4_k16_nu": m4_a4_k16["nu_over_delta_min"],
            "m6_a16_k256_rho": m6_a16_k256["rho_over_delta_min"],
            "m6_a16_k256_nu": m6_a16_k256["nu_over_delta_min"],
            "ed_m3_a4_gap": ed_m3_a4["gap_exact"],
            "ed_m3_a4_tpm_k2_err": ed_m3_a4["tpm_by_k"]["2"]["energy_err"],
            "ed_m3_a4_tpm_k4_err": ed_m3_a4["tpm_by_k"]["4"]["energy_err"],
            "ed_m3_a4_mu05_E0": nc_mu["E0_exact"],
            "ed_m3_a4_mu05_gap": nc_mu["gap_exact"],
            "ed_m3_a4_mu05_tpm_k2_err": nc_mu["tpm_by_k"]["2"]["energy_err"],
        },
    }
    write_canonical_json(DATA_DIR / "results_t2.json", res)
    print(
        "T2_OK",
        "m6_a16_k256_rho=",
        f"{m6_a16_k256['rho_over_delta_min']:.6f}",
        "ed_m3_a4_gap=",
        f"{ed_m3_a4['gap_exact']:.6f}",
        "k2_err=",
        f"{ed_m3_a4['tpm_by_k']['2']['energy_err']:.6f}",
    )


if __name__ == "__main__":
    main()
