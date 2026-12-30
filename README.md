# PC-1729: Trial-State Overlap vs. Energy-Estimation Hardness in Ground-State Quantum Chemistry

**Problem:** [PC-1729 · Efficient classical trial states without efficient energy estimates in ground-state chemistry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1729) (`PC-001729`)

**Status:** **Partial result** (rigorous analytical, complexity-theoretic, and certified numerical results; the full question for *generic real-world ab initio chemical Hamiltonians* across *all* classical heuristics simultaneously remains strictly open).

## Relation to Prior Work (Zero Overlap)

We explicitly credit and avoid overlapping the single prior accepted community result on `PC-1729`:

- **Bo Chen (`#3004`, `PCR-3004`, Grade C, accepted 2026-12-19):** Constructed near-product helium-nuclei Coulomb Hamiltonians ($L = 4n$) and proved that whole-system linear variational CI (CISD) gives overlap $\ge 1/L$ while any linear combination of $M$ Slater determinants within $0.001\text{ Ha}$ total energy requires $M \ge 2^{\Omega((\log L)^2)}$. Review noted that fragment summation and size-extensive coupled cluster solve those instances efficiently, the bare reference determinant already achieves $1/L$ overlap, and energy-per-subunit (intensive) accuracy was not settled.

Every theorem below is **100% disjoint** from `#3004`. **Scope clarification (revision round 2, `#issuecomment-8221604698`):**
- **T1** (product-state intensive-accuracy no-go) and **T4** (connected-pairing `HF p-CCD` breakdown on a 2-body fermionic Hamiltonian) directly address `PC-1729` (with T4's integrability and `S_hf`-decay caveats noted).
- **T2** and **T3** are **explicitly restated as representation limits on sparse-vector (TPM) and all-ordering MPS approximations of non-electronic clock models**, **NOT** as progress on `PC-1729`'s unknown-energy overlap-versus-energy-estimation question, because their ground energies $E_0(m, \alpha, \mu)$ and $E_0(T, \mu)$ depend only on the $(2m+1)$ or $(T+1)$ tridiagonal clock chain (not on the circuit gates or graph $G$).
- **T5** is an **auxiliary quantitative companion** to `arXiv:2509.25815v2` (claiming **no** new $\mathsf{BQP}$-hardness theorem).

## Summary of Five Theorems and Novelty Relative to Prior Work

| Theorem | Statement (see [proof.md](proof.md)) | Scope / Relation to Prior Work | Key Verified Result |
| --- | --- | --- | --- |
| **T1** | Sharp product-state overlap–energy coupling law & intensive-accuracy no-go | Unconditional; directly addresses `PC-1729`; quantifies Lee et al. (`arXiv:2208.02199` Sec. 3.1.1 / SI S2.1) | $\sum I_j \le 2c\ln(\ell_0 N)$; Lambert-$W_{-1}$ threshold $N^*(1,2,1.5,1.6\times 10^{-3}) = 42570.2148$; Davis–Kahan $\sin\theta \le \eta/(\Delta_0-\eta)$; non-product extremal converse attains $\Delta\bar{E} = \Theta(1)$ |
| **T2** | Sparse-vector (TPM) representation limit on a non-electronic biased clock model $H_{\mathrm{T2}}(m,\alpha,\mu)$ | **Non-electronic clock-model limit ONLY (not claimed as overlap-vs-energy progress)**: $E_0(m,\alpha,\mu)$ is the $(2m+1)$ clock eigenvalue; distinct from factoring-conditional Thm. 12 of `arXiv:2612.31330` | $c_m/c_0 \ge \cos(5\pi/14) = 0.43388$; $k = \Omega(2^m)$ for all $\mu \in [0,1], \alpha \ge 1$; at $(m=3,\alpha=4,\mu=0.5)$: $E_0 = 0.03299$, full PM err `0.001241` vs. TPM $k=2$ err `0.28400` (`2.96x` gap); at $\mu=0, m=30$: $k_{\mathrm{LB}} = 1.51\times 10^{10} > 30^6$ |
| **T3** | All-ordering MPS representation limit on a non-electronic graph-state clock model $H_{\mathrm{T3}}(G, T_{\mathrm{idle}}, T_{\mathrm{hold}}, \mu)$ | **Non-electronic clock-model limit ONLY (not claimed as overlap-vs-energy progress)**: $E_0(T,\mu)$ is the $(T+1)$ clock eigenvalue (independent of $G$); parenthetical decision-circuit penalty removed | $E_0 T^2 \to \pi^2/8$, $\Delta T^2 \to \pi^2$, $p(\mu) \ge \frac{1}{3}-\frac{\sqrt{3}}{2\pi} \approx 0.05767$; Petersen ($n=10$): exact min $\mathbb{F}_2$ cut-rank $r=4$ across `126` cuts (`mu=0.5, T=48`: `E0=0.000503`, `p=0.06828`); union bound $2^{3m-m^2/4} < 1$ for $m \ge 13$ |
| **T4** | Size-extensive `HF p-CCD` breakdown vs. FCI & unitary `pUCCD` on connected pairing (`arXiv:1403.6818`) | Unconditional (integrable caveat noted); directly addresses `PC-1729` and closes `#3004`'s disconnected-dimer CC exactness loophole | Exact SymPy BCH proof; fold singularities $G_{\mathrm{bif}}(8) \in [0.8353820257, 0.8353820280]$ and $G_{\mathrm{bif}}(10) \in [0.6367365621, 0.6367365644]$ with overcorrelation up to `-1.5909/pair` while `S_hf = 0.5905`; exact `0.00e+00` error on disconnected dimers |
| **T5** | Auxiliary quantitative companion to guided 2D Fermi-Hubbard (`arXiv:2509.25815v2`) | **No new hardness theorem**: all $\mathsf{BQP}$-completeness belongs to `arXiv:2509.25815v2` (Thms. 3, 6, 7) | Exact clock gaps $\lambda_k = 2\sin^2(\pi k / 2T)$; optimal pre-idling $r^* \in \{1/2, 1/4, 1/3, 1/6\}$; NO-instance $E_0 T^2 \to \frac{1}{2}\arccos^2(\sqrt{1/3}) \approx 0.456315$; 4-site Hubbard SW slopes `-0.9768` (state) and `-2.9652` (energy) |

## Verification & Reproduction

Run `./verify.sh` (requires Python 3.11+ with `sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`, `matplotlib`, and `g++` with C++17):

- Strict refusal of `python3 -O` and `PYTHONOPTIMIZE=1` (literal exit code `2`).
- Recomputes all 5 theorems (`data/results_t1.json` through `data/results_t5.json`), dynamic literature audit (`data/audit_report.json`: `11` `checked_by_calculation` with `4` dynamically flagged, `0` hardcoded booleans, `20` `manual_reading_only`), and 3 PNG figures (`figures/`).
- Compiles and runs independent zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`).
- Runs `38/38` adversarial tamper tests (`scripts/tamper_tests.py`).
- Checks `PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters, and SHA-256 `manifest.json`.

When external primary-source PDF text caches are absent (e.g., in a clean clone), `scripts/audit_literature.py` switches to dynamic schema and residual-recomputation replay against `data/audit_report.json`. No third-party PDFs or `.tex` files are redistributed in this repository.

## License

Code: Apache-2.0. Prose, figures, and numerical data tables: CC BY 4.0 (see [LICENSE](LICENSE)).
