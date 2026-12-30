# PC-1729 Chronological Log

- **Intake & Prior-Art Audit:**
  - Read Physics Commons page `PC-001729` and JSON record (`last checked: 2026-11-30`).
  - Searched `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-1729`, `PC-001729`, `2208.02199`, `2401.05306`, and `trial states chemistry`.
  - Identified accepted community result `#3004` (`PCR-3004`, Bo Chen, Grade C, 2026-12-19): whole-system linear variational CI (CISD) on near-product He-nuclei Coulomb Hamiltonians at fixed total accuracy `0.001 Ha`. Reviewer noted fragment summation and size-extensive coupled cluster solve those instances efficiently, the bare reference determinant attains `1/L`, and intensive accuracy was not analyzed.
  - Designed 5 completely disjoint theorems (`T1`-`T5`) targeting product intensive no-go, Truncated Power Method (`arXiv:2612.31330`), ordering-independent MPS/DMRG bond dimension, size-extensive HF p-CCD breakdown (`arXiv:1403.6818`), and guided 2D Fermi-Hubbard complexity/clock optimality/Schrieffer-Wolff (`arXiv:2509.25815`).

- **Primary Sources Collected (external cache only, never committed):**
  - Card sources: `arXiv:2208.02199` (Lee et al., *Nat. Commun.* 14, 1952, 2023), `arXiv:2401.05306` (Gratsea et al., 2024), `arXiv:2407.11235` (Chan, *Faraday Discuss.* 254, 11-52, 2024, `doi:10.1039/d4fd00141a`).
  - Settled FeMo-co benchmark: `arXiv:2601.04621` (Zhai et al., *Sci. Adv.* 12, `doi:10.1126/sciadv.aeg7106`, 23 Oct 2026).
  - Guided Local Hamiltonian & dequantization: `arXiv:2111.09079`, `arXiv:2207.10097`, `arXiv:2207.10250`, `arXiv:2302.11578`, `arXiv:2503.21041`, `arXiv:2509.25815`, `arXiv:2612.31330` (18 Dec 2026 — 18 days after `PC-1729` check date).
  - Pairing CC & rainbow entanglement: `arXiv:1403.6818`, `arXiv:1410.6529`, `arXiv:1407.3456`.
  - Crossref-verified DOIs: `10.1002/qua.560100802`, `10.1146/annurev.pc.32.100181.002043`, `10.1038/s41467-023-37587-6`, `10.1039/d4fd00141a`, `10.1126/sciadv.aeg7106`, `10.1103/PhysRevC.89.054305`, `10.1063/1.4904384`, `10.1088/1742-5468/2014/10/P10004`.

- **Caught & Fixed Bugs During Design/Implementation:**
  1. Initial DOI lookup for Henderson et al. (2014) hit `10.1103/PhysRevB.89.125115` (FeCrAs optical paper!); Crossref verification caught the mismatch and replaced it with verified `10.1103/PhysRevC.89.054305` (`arXiv:1403.6818`) and `10.1063/1.4904384` (`arXiv:1410.6529`).
  2. Initial arXiv ID guesses `2207.10550` and `2312.00865` were unrelated papers (trapped ions and accelerating black holes); discarded prior to extraction and replaced with verified `2207.10097`, `2207.10250`, and `2302.11578`.
  3. In Theorem 4 `pccd_residual_and_energy`, caught potential confusion between `(t @ t.T @ t)` (cubic!) and `sum_{j,b} t_{ib} t_{ja} = (sum_b t_{ib})(sum_j t_{ja})` (quadratic!). Verified symbolically against exact matrix `e^{-T} H e^T` for `M=4, m=2` in SymPy and numerically for `M=6, m=3`.
  4. In Theorem 5 clock pre-idling optimization, caught an initial scratch-note error `C_std ~ (1+r)^2/r` (`r*=1`) instead of `(1/S^2)(1/Delta) ~ ((1+r)/r)(1+r)^2 = (1+r)^3/r` (`r*=1/2`, `S*=1/sqrt(3)`), verified symbolically for all 4 QPE regimes.
  5. In Theorem 3, caught that bipartite `K_{3,3}` has balanced GF(2) cut-rank `1` across its parts (kept as an explicit null control!) rather than high cut-rank, and proved an exact counting union bound for `G(2m, 1/2)` showing `r >= m/2` with strictly positive probability for all `m >= 13` (`n >= 26`).
  6. In `audit_literature.py`, separated `AUD-08` (`1403.6818` SU(2) commutator) and `AUD-11` (`2509.25815` 2-site Hubbard SW discrepancy at `U/t=16`) so every entry dynamically pairs its own extracted snippet with its computed residual.
  7. Cancelled two redundant PDF extraction Slurm jobs (`64190285`, `64190301`) in favor of consolidated job `64190628`.
  8. On Slurm job `64190628` (packed inside `dbgPackH 64190799`), all 5 theorems, live printed-PDF audit (`11` checked, `4` flagged, `20` manual), 3 PNG figures, and zero-warning ISO C++17 cross-check (`T1=3.375e-14`, `T2=5.490e-16`, `T3=0.000e+00`, `T4=7.105e-14`, `T5=7.613e-14`) passed on first execution; caught a double-negation wrapper bug in `scripts/tamper_tests.py` (`expect_reject` caught the exception and returned cleanly while `run_test` required an exception to count as rejected, giving `2/36`), fixed `run_test` semantics and `T01`/`T02`/`T32` contracts.
  9. Corrected `AUD-11` prose note (`1.54%` exact relative shift vs `1.56%` 4th-order-only estimate), polished `fig1` legend placement, `fig2` distinct `Q3` / hollow Petersen markers, and `fig3` vertical bifurcation markers at `G_bif(M8)=0.835382` and `G_bif(M10)=0.636737`.
  10. On Slurm job `64191606` (`pc1729-v2`), `35/36` tamper tests rejected; `T10` tested `m=20` where `k_lb = 1.47e7 < 20^6 = 6.4e7` (exponential crossover lies near `m=24`); switched `T10` to `m=30` (`k_lb = 1.51e10 > 30^6 = 7.29e8`).
  11. Slurm job `64191772` (`dbgPackJ`, `rc=0`) passed `VERIFY_ALL_PASS`, `36/36` tamper tests, `MANIFEST_OK 28 files`, and `DOUBLE_RUN_BYTE_IDENTICAL=PASS`. On fresh remote clean-clone replay `64192344` (`dbgPackL`), caught `AUD-07` (`6.48e-13` vs `0.0`) and `AUD-09` (`2.19e-12` vs `0.0`) rounding mismatch in `audit_literature.py` replay assertion (`computed_value` rounded to `.12g`); fixed by saving `.16g` / `.12e` and comparing with `1e-12 + 1e-6 * recomp`.
