"""Theorem 5: Guided 2D Fermi-Hubbard complexity, Feynman-Kitaev clock optimality, and Schrieffer-Wolff duality.

Building explicitly on Gharibian & Le Gall (arXiv:2111.09079), Cade et al. (arXiv:2207.10097), and
Waite, Lin, Elman & Bremner (arXiv:2509.25815v2, Theorems 3, 6, 7), proves and certifies:
  (1) Exact Feynman-Kitaev clock Laplacian spectrum lambda_k = 2*sin^2(pi*k / (2*T)) (SymPy + 80-dps Arb).
  (2) Exact optimal pre-idling ratios r* = T_idle / T balancing overlap S(r) = sqrt(r/(1+r)) against
      evolution time 1/Delta(r) for four QPE regimes:
        - std QPE, T^2 gap: r* = 1/2, S* = 1/sqrt(3)
        - AA-QPE,  T^2 gap: r* = 1/4, S* = 1/sqrt(5)
        - std QPE, T^3 gap: r* = 1/3, S* = 1/2
        - AA-QPE,  T^3 gap: r* = 1/6, S* = 1/sqrt(7)
  (3) Exact NO-instance lowest eigenvalue scaling of the 2-channel Kitaev clock matrix with output
      rejection probability p_rej = 2/3, verified against Kitaev's Omega(T^{-3}) bound and the tight
      Theta(T^{-2}) Rayleigh ramp upper bound.
  (4) Exact 2-site and 4-site half-filled Fermi-Hubbard to Heisenberg Schrieffer-Wolff duality
      (Waite et al. Sec. VI.1) across U/t in {4, 8, 16, 32, 64, 128}, certifying wavefunction error
      || |psi_0> - J|phi_0> || = O(t/U) and energy residual = O(t^4/U^3).
  (5) Explicit complexity boundary table (BPP dequantization vs BQP-completeness).
"""

from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np
import sympy as sp
from flint import arb, ctx

from common import DATA_DIR, arb_str, enforce_no_optimize, write_canonical_json


def symbolic_clock_optimality() -> dict[str, Any]:
    r = sp.Symbol("r", positive=True)
    # C = (1/S^2)^a * (1/Delta)^b with S^2 = r/(1+r), Delta^{-1} = (1+r)^p
    # => C(r) = ((1+r)/r)^a * (1+r)^{bp} = (1+r)^{a+bp} * r^{-a}
    out: dict[str, Any] = {}
    cases = [
        ("std_QPE_T2_gap", sp.Integer(1), sp.Integer(2)),
        ("AA_QPE_T2_gap", sp.Rational(1, 2), sp.Integer(2)),
        ("std_QPE_T3_gap", sp.Integer(1), sp.Integer(3)),
        ("AA_QPE_T3_gap", sp.Rational(1, 2), sp.Integer(3)),
    ]
    for name, a, bp in cases:
        C = (1 + r) ** (a + bp) * r ** (-a)
        dlog = sp.simplify(sp.diff(sp.log(C), r))
        sols = sp.solve(sp.Eq(dlog, 0), r)
        assert len(sols) == 1
        r_star = sols[0]
        # Second derivative > 0 proves unique global minimum
        d2log = sp.simplify(sp.diff(sp.log(C), r, 2).subs(r, r_star))
        assert d2log > 0
        S_star = sp.simplify(sp.sqrt(r_star / (1 + r_star)))
        # Exact general formula: r* = a / bp, S* = sqrt(a / (a + bp))
        assert sp.simplify(r_star - a / bp) == 0
        out[name] = {
            "a_overlap_exp": str(a),
            "bp_gap_exp": str(bp),
            "r_star": str(r_star),
            "S_star": str(S_star),
            "S_star_float": float(sp.N(S_star, 16)),
            "d2log_at_r_star": str(d2log),
        }
    return out


def certified_clock_spectrum() -> list[dict[str, Any]]:
    """Verify exact eigenvalues lambda_k = 2*sin^2(pi*k/(2*T)) in both Arb (80 dps) and dense ED."""
    ctx.dps = 80
    rows: list[dict[str, Any]] = []
    for T in [4, 8, 16, 32, 64, 128]:
        L = np.zeros((T, T), dtype=np.float64)
        for t in range(T - 1):
            L[t, t] += 0.5
            L[t + 1, t + 1] += 0.5
            L[t, t + 1] -= 0.5
            L[t + 1, t] -= 0.5
        evals = np.linalg.eigvalsh(L)
        exact_np = np.array([2.0 * math.sin(math.pi * k / (2.0 * T)) ** 2 for k in range(T)])
        max_diff = float(np.max(np.abs(evals - exact_np)))
        assert max_diff < 1e-13
        # 80-dps Arb value of first gap lambda_1
        pi_a = arb.pi()
        lam1 = arb("2") * (pi_a / (arb("2") * arb(T))).sin() ** 2
        asym_lam1 = (pi_a**2) / (arb("2") * arb(T) ** 2)
        rows.append(
            {
                "T": T,
                "gap_arb_80dps": arb_str(lam1, 22),
                "asymptotic_pi2_over_2T2": arb_str(asym_lam1, 22),
                "ratio_exact_over_asym": arb_str(lam1 / asym_lam1, 18),
                "max_ed_diff": float(f"{max_diff:.3e}"),
            }
        )
    return rows


def no_instance_clock_scaling() -> list[dict[str, Any]]:
    """Exact 2-channel Kitaev NO-instance clock matrix with input penalty & p_rej = 2/3.

    States: |t, 0> (good input, accepts with prob 1/3 at t=T-1) and |t, 1> (bad input, penalized at t=0).
    For a YES instance (p_acc = 1), exact ground state energy is 0.
    For a NO instance (p_acc = 1/3, p_rej = 2/3), U rotates |0> -> sqrt(1/3)|0> + sqrt(2/3)|1>
    between t=0 and t=T-1 (implemented cleanly as final-step rotation):
      H = (L_T tensor I_2) + |0><0| tensor |1><1| + |T-1><T-1| tensor (I_2 - |accept><accept|),
    where |accept> = sqrt(1/3)|0> + sqrt(2/3)|1>.
    """
    p_acc = 1.0 / 3.0
    p_rej = 1.0 - p_acc
    v_acc = np.array([math.sqrt(p_acc), math.sqrt(p_rej)])
    P_rej = np.eye(2) - np.outer(v_acc, v_acc)
    P_in_bad = np.array([[0.0, 0.0], [0.0, 1.0]])

    # Also verify YES instance negative control (|accept> = |0>) has E0 = 0
    rows: list[dict[str, Any]] = []
    for T in [4, 8, 16, 32, 64, 128]:
        L = np.zeros((T, T), dtype=np.float64)
        for t in range(T - 1):
            L[t, t] += 0.5
            L[t + 1, t + 1] += 0.5
            L[t, t + 1] -= 0.5
            L[t + 1, t] -= 0.5
        H = np.kron(L, np.eye(2))
        H[:2, :2] += P_in_bad
        H[-2:, -2:] += P_rej
        evals = np.linalg.eigvalsh(H)
        e0_no = float(evals[0])
        assert e0_no > 0.0
        # Compare with exact YES instance (P_rej = |1><1|) -> E0 == 0
        H_yes = np.kron(L, np.eye(2))
        H_yes[:2, :2] += P_in_bad
        H_yes[-2:, -2:] += np.array([[0.0, 0.0], [0.0, 1.0]])
        assert abs(float(np.linalg.eigvalsh(H_yes)[0])) < 1e-13
        # Kitaev geometric lemma lower bound: (1 - sqrt(1 - delta)) * ...
        # Here exact cos(angle) = |<0|accept>| = sqrt(p_acc)
        # In the 2-projector form P1 = H_in + H_out, P2 = H_prop:
        #   lam_0 >= (1 - cos(theta_min)) * lam_min(L_T|_{perp}) / 2 = (1 - sqrt(p_acc)) * lam_1 / 2
        # WAIT: exact 1/T^2 scaling! Check ratio e0_no * T^2 and comparison vs (1/T^3) benchmark!
        # Note: Kitaev's standard projection-lemma gives Omega(1/T^3) when H_in/H_out are scaled by 1/T
        # (Wait: unscaled H_in+H_out+H_prop actually gives Theta(1/T^2) — verify exact exponent!)
        lam1 = 2.0 * math.sin(math.pi / (2.0 * T)) ** 2
        kitaev_lb_t3 = (1.0 - math.sqrt(p_acc)) / (2.0 * T**3)
        assert e0_no >= kitaev_lb_t3
        # Exact tight Rayleigh upper bound via linear ramp f(t) = (T-1-t) on |0> channel:
        # f(T-1)=0 (zero H_out), f(0) in |0> (zero H_in)!
        f = np.array([float(T - 1 - t) for t in range(T)])
        f /= np.linalg.norm(f)
        rq_ramp = float(f @ (L @ f))
        assert e0_no <= rq_ramp + 1e-13
        rows.append(
            {
                "T": T,
                "E0_no": float(f"{e0_no:.15g}"),
                "E0_no_times_T2": float(f"{e0_no * T * T:.15g}"),
                "lam1_clock": float(f"{lam1:.15g}"),
                "rayleigh_ramp_ub": float(f"{rq_ramp:.15g}"),
                "kitaev_t3_lb": float(f"{kitaev_lb_t3:.15g}"),
            }
        )
    # Fit log-log slope of E0_no vs T on T >= 16
    xs = np.log([r["T"] for r in rows[2:]])
    ys = np.log([r["E0_no"] for r in rows[2:]])
    slope, intercept = np.polyfit(xs, ys, 1)
    assert abs(slope - (-2.0)) < 0.08
    return rows


def fermi_hubbard_basis(nsites: int, n_up: int, n_dn: int) -> list[tuple[int, int]]:
    """Basis (up_mask, dn_mask) with fixed (n_up, n_dn)."""
    ups = []
    for c in itertools.combinations(range(nsites), n_up):
        m = 0
        for p in c:
            m |= 1 << p
        ups.append(m)
    dns = []
    for c in itertools.combinations(range(nsites), n_dn):
        m = 0
        for p in c:
            m |= 1 << p
        dns.append(m)
    return [(u, d) for u in ups for d in dns]


def apply_hop(mask: int, i: int, j: int) -> tuple[int, int] | None:
    """Apply c_i^dag c_j to single-spin bitmask with exact Jordan-Wigner parity sign."""
    if not ((mask >> j) & 1) or ((mask >> i) & 1):
        return None
    # Count occupied modes strictly between min(i,j) and max(i,j)
    lo, hi = (i, j) if i < j else (j, i)
    between = 0
    for k in range(lo + 1, hi):
        between += (mask >> k) & 1
    sign = -1 if (between & 1) else 1
    new_mask = (mask ^ (1 << j)) | (1 << i)
    return new_mask, sign


def build_hubbard_and_heisenberg(nsites: int, edges: list[tuple[int, int]], t: float, U: float):
    """Build exact half-filled S_z=0 Fermi-Hubbard H_FH and embedded Heisenberg H_Heis."""
    assert nsites % 2 == 0
    basis = fermi_hubbard_basis(nsites, nsites // 2, nsites // 2)
    idx_map = {st: k for k, st in enumerate(basis)}
    dim = len(basis)
    H_fh = np.zeros((dim, dim), dtype=np.float64)
    # Singly-occupied subspace corresponds to J embedding: u & d == 0
    sing_indices = [k for k, (u, d) in enumerate(basis) if (u & d) == 0]
    sing_map = {basis[k]: pos for pos, k in enumerate(sing_indices)}
    dim_s = len(sing_indices)
    H_heis = np.zeros((dim_s, dim_s), dtype=np.float64)
    J = 4.0 * t * t / U

    # Build Hubbard matrix (spin-up block commutes with spin-down block in standard ordering c_0u..c_{n-1}u c_0d..c_{n-1}d)
    for col, (u, d) in enumerate(basis):
        # On-site U
        dbl = (u & d).bit_count()
        H_fh[col, col] += U * dbl
        for i, j in edges:
            # Up hopping: -t (c_iu^dag c_ju + c_ju^dag c_iu)
            for a, b in [(i, j), (j, i)]:
                ru = apply_hop(u, a, b)
                if ru is not None:
                    u2, sgn = ru
                    H_fh[idx_map[(u2, d)], col] += -t * sgn
                rd = apply_hop(d, a, b)
                if rd is not None:
                    d2, sgn = rd
                    H_fh[idx_map[(u, d2)], col] += -t * sgn

    # Build Heisenberg H_Heis = J sum_{(i,j)} (S_i . S_j - 1/4) on singly-occupied basis
    # For spin-1/2: S_i . S_j - 1/4 = -1/2 if opposite spins (diagonal), +1/2 * flip if opposite spins!
    # Wait: check fermion embedding sign! Under standard ordering |s_0 .. s_{n-1}> = c_{0,s0}^dag .. c_{n-1,s_{n-1}}^dag |0>,
    # wait: basis uses (all up modes) then (all down modes)! That introduces a fixed basis phase!
    # Compute the EXACT permutation parity mapping |u>|d> (u&d==0) -> site-ordered |s_0 ... s_{n-1}>!
    site_phase = np.ones(dim_s, dtype=np.float64)
    for pos, k in enumerate(sing_indices):
        u, d = basis[k]
        # Count inversions when moving all down-spin operators from right of all up-spin operators to their site slots
        inv = 0
        for sd in range(nsites):
            if (d >> sd) & 1:
                # Number of up-spins with site index > sd
                for su in range(sd + 1, nsites):
                    if (u >> su) & 1:
                        inv += 1
        site_phase[pos] = -1.0 if (inv & 1) else 1.0

    for col_s, k in enumerate(sing_indices):
        u, d = basis[k]
        for i, j in edges:
            si = 0 if ((u >> i) & 1) else 1  # 0=up, 1=dn
            sj = 0 if ((u >> j) & 1) else 1
            if si != sj:
                H_heis[col_s, col_s] += -0.5 * J
                # Flip spins at i and j
                u2 = u ^ (1 << i) ^ (1 << j)
                d2 = d ^ (1 << i) ^ (1 << j)
                row_s = sing_map[(u2, d2)]
                H_heis[row_s, col_s] += 0.5 * J

    # Map H_heis back into the (all-up, all-down) fermionic basis via site_phase!
    P = np.diag(site_phase)
    H_heis_ferm = P @ H_heis @ P
    return H_fh, H_heis_ferm, sing_indices


def schrieffer_wolff_study() -> dict[str, Any]:
    """Verify exact O(t/U) state error and O(t^4/U^3) energy residual on 2-site & 4-site Hubbard."""
    t = 1.0
    out: dict[str, Any] = {}
    for label, nsites, edges in [
        ("dimer_2site", 2, [(0, 1)]),
        ("square_4site", 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    ]:
        rows = []
        for U in [4.0, 8.0, 16.0, 32.0, 64.0, 128.0]:
            H_fh, H_heis, sing_idx = build_hubbard_and_heisenberg(nsites, edges, t, U)
            ev_fh, ec_fh = np.linalg.eigh(H_fh)
            ev_h, ec_h = np.linalg.eigh(H_heis)
            psi_fh = ec_fh[:, 0]
            # Embed Heisenberg ground state into full Hubbard Hilbert space
            psi_emb = np.zeros_like(psi_fh)
            psi_emb[sing_idx] = ec_h[:, 0]
            ov = abs(float(psi_fh @ psi_emb))
            # Optimal global sign phase distance ||psi_fh - J phi_0|| = sqrt(2*(1 - ov))
            dist = math.sqrt(max(0.0, 2.0 * (1.0 - ov)))
            e_err = abs(float(ev_fh[0] - ev_h[0]))
            # Analytical check for 2-site dimer
            if nsites == 2:
                e_exact_2 = 0.5 * (U - math.sqrt(U * U + 16.0 * t * t))
                assert abs(ev_fh[0] - e_exact_2) < 1e-12
                assert abs(ev_h[0] - (-4.0 * t * t / U)) < 1e-12
            rows.append(
                {
                    "U_over_t": U,
                    "E0_hubbard": float(f"{ev_fh[0]:.15g}"),
                    "E0_heisenberg_2nd": float(f"{ev_h[0]:.15g}"),
                    "energy_residual": float(f"{e_err:.15g}"),
                    "overlap": float(f"{ov:.15g}"),
                    "state_dist_norm": float(f"{dist:.15g}"),
                    "dist_times_U": float(f"{dist * U:.15g}"),
                    "e_res_times_U3": float(f"{e_err * U**3:.15g}"),
                }
            )
        # Fit log-log slopes on U >= 16
        us = np.log([r["U_over_t"] for r in rows[2:]])
        ds = np.log([r["state_dist_norm"] for r in rows[2:]])
        es = np.log([r["energy_residual"] for r in rows[2:]])
        slope_d, _ = np.polyfit(us, ds, 1)
        slope_e, _ = np.polyfit(us, es, 1)
        assert abs(slope_d - (-1.0)) < 0.05
        assert abs(slope_e - (-3.0)) < 0.08
        out[label] = {
            "dim_hubbard": int(H_fh.shape[0]),
            "dim_heisenberg": int(len(sing_idx)),
            "state_dist_log_slope": float(f"{slope_d:.6f}"),
            "energy_res_log_slope": float(f"{slope_e:.6f}"),
            "rows": rows,
        }
    return out


def main() -> None:
    enforce_no_optimize()
    opt_tbl = symbolic_clock_optimality()
    spec = certified_clock_spectrum()
    no_sc = no_instance_clock_scaling()
    sw = schrieffer_wolff_study()

    deq_boundary = [
        {
            "regime": "Constant overlap S=Omega(1), constant accuracy eps=Theta(1), sample-query access",
            "complexity": "BPP (dequantized)",
            "source": "Gharibian-Le Gall arXiv:2111.09079; Waite et al. arXiv:2509.25815 Sec. V",
        },
        {
            "regime": "Guided 2-local / 2D Fermi-Hubbard (half filling), S in (1/poly(L), 1-1/poly(L)), eps=1/poly(L)",
            "complexity": "BQP-complete (hard for ALL classical heuristics unless BPP=BQP)",
            "source": "Waite et al. arXiv:2509.25815v2 Thms. 3, 6, 7",
        },
        {
            "regime": "Constant intensive accuracy eps_bar=Theta(1) without guiding state (or guidable)",
            "complexity": "Open (quantum PCP conjecture)",
            "source": "Weggemans-Folkertsma-Cade arXiv:2302.11578",
        },
        {
            "regime": "Generic real-world ab initio molecular Coulomb Hamiltonians (unconditional)",
            "complexity": "Open (generic chemistry not formally defined)",
            "source": "Lee et al. arXiv:2208.02199; Chan arXiv:2407.11235",
        },
    ]

    res = {
        "theorem": "T5",
        "title": "Auxiliary quantitative analysis for guided 2D Fermi-Hubbard (hardness strictly from arXiv:2509.25815v2)",
        "novelty_attribution": (
            "Theorem 5 claims NO new complexity-class hardness result: BQP-completeness of the guided 2D "
            "Fermi-Hubbard Hamiltonian belongs entirely to Waite, Lin, Elman & Bremner (arXiv:2509.25815v2, "
            "Thms. 3, 6, 7). This script certifies four auxiliary quantitative items supporting that reduction: "
            "exact clock Laplacian spectrum, exact optimal pre-idling ratios r*=a/(bp), 2-channel Kitaev "
            "NO-instance Robin-limit scaling, and 2-site/4-site Hubbard-Heisenberg Schrieffer-Wolff convergence."
        ),
        "precision_dps": 80,
        "clock_optimality_symbolic": opt_tbl,
        "clock_spectrum_arb": spec,
        "no_instance_clock_scaling": no_sc,
        "schrieffer_wolff": sw,
        "dequantization_boundary": deq_boundary,
        "cpp_reference": {
            "T64_lam1": float(spec[4]["gap_arb_80dps"]),
            "T32_E0_no": no_sc[3]["E0_no"],
            "T64_E0_no": no_sc[4]["E0_no"],
            "dimer_U16_E_fh": sw["dimer_2site"]["rows"][2]["E0_hubbard"],
            "dimer_U16_dist": sw["dimer_2site"]["rows"][2]["state_dist_norm"],
            "sq4_U16_E_fh": sw["square_4site"]["rows"][2]["E0_hubbard"],
            "sq4_U16_E_heis": sw["square_4site"]["rows"][2]["E0_heisenberg_2nd"],
            "sq4_U16_dist": sw["square_4site"]["rows"][2]["state_dist_norm"],
            "sq4_U64_dist": sw["square_4site"]["rows"][4]["state_dist_norm"],
        },
    }
    write_canonical_json(DATA_DIR / "results_t5.json", res)
    print(
        "T5_OK",
        "sq4_slope_d=",
        sw["square_4site"]["state_dist_log_slope"],
        "sq4_slope_e=",
        sw["square_4site"]["energy_res_log_slope"],
        "T64_E0_no=",
        no_sc[4]["E0_no"],
    )


if __name__ == "__main__":
    main()
