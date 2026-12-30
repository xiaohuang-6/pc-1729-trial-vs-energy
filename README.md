# PC-1729: Trial-State Overlap vs. Energy-Estimation Hardness in Ground-State Quantum Chemistry

**Problem:** [PC-1729 · Efficient classical trial states without efficient energy estimates in ground-state chemistry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1729) (`PC-001729`)

**Status:** **Partial result** (rigorous analytical, complexity-theoretic, and certified numerical results; the full question for *generic real-world ab initio chemical Hamiltonians* across *all* classical heuristics simultaneously remains strictly open).

## Relation to Prior Work (Zero Overlap)

We explicitly credit and avoid overlapping the single prior accepted community result on `PC-1729`:

- **Bo Chen (`#3004`, `PCR-3004`, Grade C, accepted 2026-12-19):** Constructed near-product helium-nuclei Coulomb Hamiltonians ($L = 4n$) and proved that whole-system linear variational CI (CISD) gives overlap $\ge 1/L$ while any linear combination of $M$ Slater determinants within $0.001\text{ Ha}$ total energy requires $M \ge 2^{\Omega((\log L)^2)}$. Review noted that fragment summation and size-extensive coupled cluster solve those instances efficiently, the bare reference determinant already achieves $1/L$ overlap, and energy-per-subunit (intensive) accuracy was not settled.

Every theorem below is **100% disjoint** from `#3004`, targeting product-state intensive accuracy, sparse Truncated Power Method (TPM) dynamics, ordering-independent MPS/DMRG bond dimension, size-extensive coupled cluster (`HF p-CCD`), and universal complexity on the 2D guided Fermi-Hubbard model.

## Summary of Five Theorems

| Theorem | Statement (see [proof.md](proof.md)) | Assumption | Key Verified Result |
| --- | --- | --- | --- |
| **T1** | Sharp product-state overlap–energy coupling law & intensive-accuracy no-go | Unconditional | $\sum I_j \le 2c\ln(\ell_0 N)$; Lambert-$W_{-1}$ threshold $N^*(1,2,1.5,1.6\times 10^{-3}) = 42570.2148$; Davis–Kahan $\sin\theta \le \eta/(\Delta_0-\eta)$; non-product extremal converse attains $\Delta\bar{E} = \Theta(1)$ |
| **T2** | Unconditional Truncated Power Method (TPM) convergence-bound breakdown vs. trial state (`arXiv:2612.31330`) | Unconditional | Exact $\alpha^2$ cancellation $\tau_1^2/\delta^2 = 2m$; exponential cutoff $k_{\mathrm{LB}}(m) = \Omega(2^m)$ ($1.51\times 10^{10}$ at $m=30$ vs $m^6 = 7.29\times 10^8$); finite ED vs TPM $k=2$ error `0.3170` (`68.9x` gap at $m=3,\alpha=4$) |
| **T3** | Unconditional all-ordering MPS/DMRG bond-dimension lower bound with $O(1)$-overlap $D=1$ trial state | Unconditional (stabilizer caveat noted) | Petersen ($n=10$): exact min balanced $\mathbb{F}_2$ cut-rank $r=4$ across all `126` cuts; exact union bound $2^{3m-m^2/4} < 1$ for $m \ge 13$ ($n \ge 26$); $|\langle\chi_D|\eta\rangle| \le \sqrt{1-p}+\sqrt{p D / 2^r}$ for any qubit order & clock split |
| **T4** | Size-extensive `HF p-CCD` breakdown vs. FCI & unitary `pUCCD` on connected pairing (`arXiv:1403.6818`) | Unconditional (integrable caveat noted) | Exact SymPy BCH proof; fold singularities $G_{\mathrm{bif}}(8) \in [0.8353820257, 0.8353820280]$ and $G_{\mathrm{bif}}(10) \in [0.6367365621, 0.6367365644]$ with overcorrelation up to `-1.5909/pair` while `S_hf = 0.5905`; exact `0.00e+00` error on disconnected dimers |
| **T5** | Guided 2D Fermi-Hubbard complexity, clock optimality, & Schrieffer–Wolff duality (`arXiv:2509.25815`) | Conditional on $\mathsf{BPP}\neq\mathsf{BQP}$ | Exact clock gaps $\lambda_k = 2\sin^2(\pi k / 2T)$; optimal pre-idling $r^* \in \{1/2, 1/4, 1/3, 1/6\}$; NO-instance $E_0 T^2 \to \frac{1}{2}\arccos^2(\sqrt{1/3}) \approx 0.456315$; 4-site Hubbard SW slopes `-0.9768` (state) and `-2.9652` (energy) |

## Verification & Reproduction

Run `./verify.sh` (requires Python 3.11+ with `sympy`, `python-flint`, `mpmath`, `numpy`, `scipy`, `matplotlib`, and `g++` with C++17):

- Strict refusal of `python3 -O` and `PYTHONOPTIMIZE=1` (literal exit code `2`).
- Recomputes all 5 theorems (`data/results_t1.json` through `data/results_t5.json`), dynamic literature audit (`data/audit_report.json`: `11` `checked_by_calculation` with `4` dynamically flagged, `0` hardcoded booleans, `20` `manual_reading_only`), and 3 PNG figures (`figures/`).
- Compiles and runs independent zero-dependency ISO C++17 cross-check (`cpp/crosscheck.cpp`, `-std=c++17 -O2 -Wall -Wextra -Werror`).
- Runs `36/36` adversarial tamper tests (`scripts/tamper_tests.py`).
- Checks `PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters, and SHA-256 `manifest.json`.

When external primary-source PDF text caches are absent (e.g., in a clean clone), `scripts/audit_literature.py` switches to dynamic schema and residual-recomputation replay against `data/audit_report.json`. No third-party PDFs or `.tex` files are redistributed in this repository.

## License

Code: Apache-2.0. Prose, figures, and numerical data tables: CC BY 4.0 (see [LICENSE](LICENSE)).
