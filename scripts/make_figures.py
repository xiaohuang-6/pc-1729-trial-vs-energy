"""Generate 3 deterministic publication-grade PNG figures for PC-1729."""

from __future__ import annotations

import json
import math
import os

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import DATA_DIR, FIG_DIR, enforce_no_optimize, ensure_dirs

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "figure.dpi": 150,
        "savefig.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.28,
    }
)


def make_fig1(t1: dict, t5: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left panel: Theorem 1 — total vs intensive energy error upper bounds (c=1, ell0=2, W=1.5 Ha)
    rows = t1["product_bounds_c1_ell2_D0p5_W1p5"]
    Ns = np.array([r["N"] for r in rows], dtype=float)
    dE_tot = np.array([float(r["dE_total_bound_Ha"]) for r in rows])
    dE_bar = np.array([float(r["dE_per_subunit_bound_Ha"]) for r in rows])
    ax1.loglog(Ns, dE_tot, "o-", color="#1f4e79", lw=2, label=r"Total bound $2cW\ln(\ell_0 N)$ (Ha)")
    ax1.loglog(Ns, dE_bar, "s-", color="#b22222", lw=2, label=r"Intensive bound $2cW\ln(\ell_0 N)/N$ (Ha)")
    ax1.axhline(1.6e-3, color="#2e8b57", ls="--", lw=1.4, label=r"$\bar{\epsilon}=1.6\times 10^{-3}$ Ha (1 kcal/mol)")
    ax1.set_xlabel("Number of subunits $N$ ($L = 2N$ orbitals)")
    ax1.set_ylabel("Energy error bound (hartree)")
    ax1.set_title("Theorem 1: Product-State Intensive No-Go")
    ax1.legend(loc="lower left")

    # Right panel: Theorem 5 — pre-idling ratio optimization C(r) normalized to min
    rs = np.logspace(-2, 1.3, 300)
    curves = [
        ("std QPE, $T^2$ gap ($r^*=1/2$)", 1.0, 2.0, "#1f4e79", 0.5),
        ("AA-QPE, $T^2$ gap ($r^*=1/4$)", 0.5, 2.0, "#e67e22", 0.25),
        ("std QPE, $T^3$ gap ($r^*=1/3$)", 1.0, 3.0, "#2e8b57", 1.0 / 3.0),
        ("AA-QPE, $T^3$ gap ($r^*=1/6$)", 0.5, 3.0, "#8e44ad", 1.0 / 6.0),
    ]
    for lab, a, bp, col, rstar in curves:
        vals = ((1.0 + rs) ** (a + bp)) * (rs ** (-a))
        vmin = ((1.0 + rstar) ** (a + bp)) * (rstar ** (-a))
        ax2.loglog(rs, vals / vmin, color=col, lw=1.9, label=lab)
        ax2.plot([rstar], [1.0], "o", color=col, ms=6)
    ax2.set_ylim(0.9, 12.0)
    ax2.set_xlabel(r"Pre-idling ratio $r = T_{\mathrm{idle}} / T$")
    ax2.set_ylabel(r"Normalized QPE cost $C(r) / C(r^*)$")
    ax2.set_title("Theorem 5: Optimal Pre-Idling Ratio")
    ax2.legend(loc="upper center")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_product_nogo_and_clock.png", metadata={"Software": None, "CreationDate": None})
    plt.close(fig)


def make_fig2(t2: dict, t3: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left panel: Theorem 2 — SKQD tail vs TPM ratio & exponential k lower bound
    asym = t2["asymptotic_arb_table"]
    ms = np.array([r["m"] for r in asym], dtype=float)
    k_lb = np.array([float(r["k_lower_bound_for_rho_quarter"]) for r in asym])
    k_poly = np.array([float(r["k_poly_m6"]) for r in asym])
    ax1.semilogy(ms, k_lb, "o-", color="#b22222", lw=2, label=r"TPM required cutoff $k_{\mathrm{LB}}(m)$ ($\rho_k/\delta \leq 1/4$)")
    ax1.semilogy(ms, k_poly, "s--", color="#1f4e79", lw=1.8, label=r"Polynomial benchmark $k = m^6$")
    ax1.set_xlabel(r"Circuit half-length $m$ (qubits)")
    ax1.set_ylabel(r"Truncated Power Method cutoff $k$")
    ax1.set_title(r"Theorem 2: Unconditional $k = \Omega(2^m)$ TPM Barrier")
    ax1.legend(loc="upper left")

    # Right panel: Theorem 3 — Exact SVD overlap vs Theorem 3 upper bound on Q3 (n=8), Petersen (n=10), and Gnp(10)
    q3 = [c for c in t3["history_state_eckart_young_checks"] if c["n"] == 8][0]
    pet = [c for c in t3["history_state_eckart_young_checks"] if c["n"] == 10][0]
    Ds = np.array([r["D"] for r in pet["by_D"]], dtype=float)
    q3_ex = np.array([r["exact_max_overlap"] for r in q3["by_D"]])
    q3_Ds = np.array([r["D"] for r in q3["by_D"]], dtype=float)
    pet_ex = np.array([r["exact_max_overlap"] for r in pet["by_D"]])
    pet_ub = np.array([r["theorem3_upper_bound"] for r in pet["by_D"]])
    ax2.plot(q3_Ds, q3_ex, "s-", color="#2e8b57", lw=2, label=f"Cube $Q_3$ (n=8, r={q3['cut_rank_gf2']}) exact SVD")
    ax2.plot(Ds, pet_ex, "o-", color="#1f4e79", lw=2, mfc="none", ms=7, mew=1.8, label=f"Petersen / G(10,1/2) (n=10, r={pet['cut_rank_gf2']}) exact SVD")
    ax2.plot(Ds, pet_ub, "^--", color="#b22222", lw=1.6, label=f"Petersen / G(10,1/2) Thm. 3 bound")
    ax2.axhline(math.sqrt(2.0 / 3.0), color="gray", ls=":", lw=1.3, label=r"Pre-hold ceiling $\sqrt{1-p} = \sqrt{2/3}$")
    ax2.set_xscale("log", base=2)
    ax2.set_xticks(Ds)
    ax2.set_xticklabels([str(int(d)) for d in Ds])
    ax2.set_xlabel("MPS bond dimension $D$")
    ax2.set_ylabel(r"Max overlap $|\langle \chi_D | \eta \rangle|$")
    ax2.set_title("Theorem 3: All-Ordering MPS Overlap Bound")
    ax2.legend(loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_tpm_and_mps_lb.png", metadata={"Software": None, "CreationDate": None})
    plt.close(fig)


def make_fig3(t4: dict, t5: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left panel: Theorem 4 — Pairing Hamiltonian M=4,6,8 HF p-CCD error/pair vs G
    cols = {"M4": "#1f4e79", "M6": "#e67e22", "M8": "#b22222", "M10": "#8e44ad"}
    for key in ["M4", "M6", "M8", "M10"]:
        rows = t4["curves"][key]
        gs = [r["G"] for r in rows if r["pccd"]["converged"]]
        errs = [abs(r["pccd"]["err_per_pair"]) for r in rows if r["pccd"]["converged"]]
        ax1.semilogy(gs, [max(e, 1e-8) for e in errs], "o-", ms=3.5, color=cols[key], lw=1.8, label=f"HF p-CCD {key}")
    # Mark exact bifurcation fold points for M8 and M10
    for b in t4["bifurcations"]:
        if b.get("G_bif_lo") is not None:
            g_b = 0.5 * (b["G_bif_lo"] + b["G_bif_hi"])
            key = f"M{b['M']}"
            ax1.axvline(g_b, color=cols[key], ls=":", lw=1.3, alpha=0.85)
    # Also overlay M=6 pUCCD variational error
    r6 = t4["curves"]["M6"]
    gu6 = [r["G"] for r in r6 if r.get("puccd")]
    eu6 = [max(abs(r["puccd"]["err_per_pair"]), 1e-8) for r in r6 if r.get("puccd")]
    ax1.semilogy(gu6, eu6, "k--", lw=1.5, label="pUCCD M6 (unitary)")
    ax1.set_xlabel("Pairing strength $G$ (level spacing $\\Delta\\epsilon = 1$)")
    ax1.set_ylabel(r"$|E - E_{\mathrm{FCI}}| / m$ per pair")
    ax1.set_title("Theorem 4: Connected Pairing HF p-CCD Breakdown")
    ax1.legend(loc="lower right", fontsize=8)

    # Right panel: Theorem 5 — Schrieffer-Wolff scaling on 2-site & 4-site Fermi-Hubbard
    for label, disp, col, mk in [
        ("dimer_2site", "2-site dimer", "#1f4e79", "o"),
        ("square_4site", "4-site ring", "#b22222", "s"),
    ]:
        rows = t5["schrieffer_wolff"][label]["rows"]
        Us = np.array([r["U_over_t"] for r in rows], dtype=float)
        dists = np.array([r["state_dist_norm"] for r in rows], dtype=float)
        eres = np.array([r["energy_residual"] for r in rows], dtype=float)
        ax2.loglog(Us, dists, marker=mk, color=col, lw=1.9, label=f"{disp} state dist ($O(t/U)$)")
        ax2.loglog(Us, eres, marker=mk, ls="--", color=col, lw=1.4, alpha=0.8, label=f"{disp} $|\\Delta E|$ ($O(t^4/U^3)$)")
    ax2.set_xlabel("Hubbard interaction ratio $U / t$")
    ax2.set_ylabel("Error (state norm or energy)")
    ax2.set_title("Theorem 5: Hubbard–Heisenberg SW Convergence")
    ax2.legend(loc="lower left", fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_pccd_bifurcation_and_sw.png", metadata={"Software": None, "CreationDate": None})
    plt.close(fig)


def main() -> None:
    enforce_no_optimize()
    ensure_dirs()
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((DATA_DIR / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((DATA_DIR / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((DATA_DIR / "results_t5.json").read_text(encoding="utf-8"))
    make_fig1(t1, t5)
    make_fig2(t2, t3)
    make_fig3(t4, t5)
    print("FIGURES_OK", 3)


if __name__ == "__main__":
    main()
