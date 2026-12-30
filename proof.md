# Proofs and Certified Analysis for PC-1729

**Problem:** `PC-1729` (`PC-001729`), *Efficient classical trial states without efficient energy estimates in ground-state chemistry*.

**Honest Scope:** This document establishes a **partial result** toward `PC-1729`. Whether a *generic, real-world ab initio molecular Coulomb Hamiltonian* family admits a polynomial-time classical trial state with inverse-polynomial overlap while defeating *every* polynomial-time classical heuristic unconditionally remains strictly **open** (as emphasized in Lee et al., `arXiv:2208.02199`, Sec. 3.1.1, and Chan, `arXiv:2407.11235`, Sec. 4–5). We explicitly credit Bo Chen's prior accepted community result `#3004` (`PCR-3004`, Grade C, 2026-12-19) on whole-system linear variational CI for near-product helium-nuclei Coulomb Hamiltonians at fixed total accuracy $10^{-3}\text{ Ha}$.

**Exact Role of Each Theorem (Revision Round 2, `#issuecomment-8221604698`).**
- **Theorem 1** (product-state intensive-accuracy no-go) and **Theorem 4** (connected-pairing `HF p-CCD` breakdown on a 2-body fermionic Hamiltonian, with integrability and `S_hf`-decay caveats noted) bear directly on `PC-1729`.
- **Theorems 2 and 3** are **explicitly restated as representation limits on sparse-vector (TPM) and all-ordering MPS approximations of non-electronic clock models**, **NOT** as progress on `PC-1729`'s overlap-versus-energy-estimation question: in both models, $E_0$ depends only on the clock chain parameters ($(m, \alpha, \mu)$ or $(T, \mu)$), not on the circuit gates or the graph $G$, and is obtained immediately by diagonalizing a $(2m+1)$ or $(T+1)$ tridiagonal matrix.
- **Theorem 5** is an **auxiliary quantitative companion** to `arXiv:2509.25815v2` (no new $\mathsf{BQP}$-hardness theorem claimed).

---

## Theorem 1 — Sharp Product-State Overlap–Energy Coupling Law and Intensive-Accuracy No-Go

**Setting.** Let $H_N = H_N^{(0)} + V$ act on $L = \ell_0 N$ spin-orbitals, where $H_N^{(0)} = \sum_{j=1}^N H_j$ is a sum of $N$ local subsystem Hamiltonians with unique ground states $|\psi_{j,0}\rangle$, energies $E_{j,0}$, spectral gaps $\Delta_j \ge \Delta > 0$, and spectral widths $W_j = E_{j,\max} - E_{j,0} \le W$, and $\|V\|_{\mathrm{op}} \le \eta$. Let $|\Psi_0^{(0)}\rangle = \bigotimes_{j=1}^N |\psi_{j,0}\rangle$ and let $|\Phi_N\rangle = \bigotimes_{j=1}^N |\phi_j\rangle$ be **any** product trial state (including Hartree–Fock, separable-pair/geminal ansätze as in Gratsea et al. `arXiv:2401.05306`, or bond-dimension-1 MPS) with local infidelities $I_j = 1 - |\langle\phi_j|\psi_{j,0}\rangle|^2 \in [0, 1)$ and global overlap $S = |\langle\Phi_N|\Psi_0^{(0)}\rangle| \ge L^{-c} = (\ell_0 N)^{-c}$ ($c > 0$).

**Statement.**

1. *Universal infidelity budget.* $\sum_{j=1}^N I_j \le -2\ln S \le 2c\ln(\ell_0 N)$, sharply approached at uniform $I_j = 1 - (\ell_0 N)^{-2c/N} = \frac{2c\ln(\ell_0 N)}{N} - \frac{2c^2\ln^2(\ell_0 N)}{N^2} + O(N^{-3})$.
2. *Two-sided total-energy bracket.*
   $$\Delta \sum_{j=1}^N I_j - 2\eta \;\le\; \langle\Phi_N|H_N|\Phi_N\rangle - E_0 \;\le\; W \sum_{j=1}^N I_j + 2\eta \;\le\; 2cW\ln(\ell_0 N) + 2\eta.$$
3. *Intensive-accuracy no-go (Lambert-$W_{-1}$ threshold).* For any fixed target energy-per-subunit accuracy $\bar{\epsilon} > 0$ and $\eta / N \le \bar{\epsilon}/4$, the bare expectation value $\langle\Phi_N|H_N|\Phi_N\rangle$ satisfies $\Delta\bar{E}(\Phi_N) := (\langle\Phi_N|H_N|\Phi_N\rangle - E_0)/N \le \bar{\epsilon}$ for all $N \ge N^*(c, \ell_0, W, \bar{\epsilon})$, where
   $$N^* = \begin{cases} 1, & a \ge e^{-1}, \\ \ell_0^{-1} \exp\!\bigl(-W_{-1}(-a)\bigr), & 0 < a < e^{-1}, \end{cases} \qquad a = \frac{\bar{\epsilon}}{4cW\ell_0}.$$
4. *Perturbation stability.* For $0 \le \eta < \Delta/2$, Weyl's inequality gives $|E_0 - E_0^{(0)}| \le \eta$ and $E_1(H_N) - E_0^{(0)} \ge \Delta - \eta$, while Davis–Kahan yields $\sin\theta \le \eta / (\Delta - \eta)$ for the ground-state angle $\theta = \arccos|\langle\Psi_0|\Psi_0^{(0)}\rangle|$, hence $|\langle\Phi_N|\Psi_0\rangle| \ge S - 2\sin(\theta/2)$.
5. *Non-product extremal converse.* Dropping product structure, for every $\delta \in (0, 1)$, the pure state $|\Phi\rangle = \delta|\Psi_0\rangle + \sqrt{1 - \delta^2}|E_{\max}\rangle$ has overlap $S = \delta$ and attains intensive energy error $\Delta\bar{E}(\Phi) = \frac{E_{\max} - E_0}{N}(1 - \delta^2) = \Theta(1)$.

**Proof.**

For (1), $g(t) = -\ln(1-t) - t$ satisfies $g(0) = 0$ and $g'(t) = t/(1-t) \ge 0$ on $[0,1)$, so $t \le -\ln(1-t)$. Summing over $j$ gives $\sum_j I_j \le -\sum_j \ln(1-I_j) = -2\ln S \le 2c\ln(\ell_0 N)$. Setting $1 - I_j = (\ell_0 N)^{-2c/N}$ yields equality in $S = (\ell_0 N)^{-c}$ and Taylor ratio $1 - O((\ln L)/N) \to 1$.

For (2), expanding $|\phi_j\rangle$ in the eigenbasis of $H_j$ gives $\Delta_j I_j \le \langle\phi_j|(H_j - E_{j,0})|\phi_j\rangle \le W_j I_j$; summing over $j$ and applying $|\langle\Phi_N|V|\Phi_N\rangle| \le \eta$ and $|E_0 - E_0^{(0)}| \le \eta$ (Weyl) establishes (2).

For (3), write $u = \ell_0 N$. We need $2cW\ln(u)/N \le \bar{\epsilon}/2$, i.e., $\ln(u)/u \le a$. Setting $y = -\ln(u)$ gives $y e^y = -a$. Since $f(u) = \ln(u)/u$ has derivative $(1 - \ln u)/u^2 < 0$ for $u > e$ and global maximum $e^{-1}$ at $u = e$, the inequality holds for all $u \ge 1$ when $a \ge e^{-1}$, and for all $u \ge \exp(-W_{-1}(-a))$ when $0 < a < e^{-1}$.

For (4), projecting $(H_N - E_0^{(0)})|\Psi_0^{(0)}\rangle = V|\Psi_0^{(0)}\rangle$ onto $\operatorname{ran}(I - P_0)$ (where $P_0 = |\Psi_0\rangle\langle\Psi_0|$) gives $(H_N - E_0^{(0)})(I - P_0)|\Psi_0^{(0)}\rangle = (I - P_0)V|\Psi_0^{(0)}\rangle$. Since $H_N - E_0^{(0)} \succeq (E_1(H_N) - E_0^{(0)})I \succeq (\Delta - \eta)I$ on $\operatorname{ran}(I - P_0)$, taking norms yields $\sin\theta = \|(I - P_0)|\Psi_0^{(0)}\rangle\| \le \eta / (\Delta - \eta)$. The overlap lower bound follows from Cauchy–Schwarz and $\||\Psi_0\rangle - e^{i\phi}|\Psi_0^{(0)}\rangle\| = 2\sin(\theta/2)$.

For (5), direct evaluation gives $\langle\Phi|H_N|\Phi\rangle - E_0 = (1 - \delta^2)(E_{\max} - E_0)$. $\blacksquare$

**Certified Numerical Checks (`scripts/prove_theorem_1.py`, `data/results_t1.json`, 80-dps Arb/`mpmath`, C++17 diff `3.375e-14`).**
- For $c=1, \ell_0=2, W=1.5\text{ Ha}, \bar{\epsilon}=1.6\times 10^{-3}\text{ Ha}$ ($1\text{ kcal/mol}$): $N^* = 42570.2148$, $N_{\mathrm{ceil}} = 42571$.
- At $N = 1000$ ($L = 2000$): $\sum I_j = 15.0868$, budget $2c\ln L = 15.2018$ (tightness ratio `0.99244`), total bound `22.8027 Ha`, intensive bound `0.02280 Ha`. At $N = 10^5$: tightness ratio `0.99988`, intensive bound `0.0003662 Ha` ($< 1.6\times 10^{-3}\text{ Ha}$).
- Exact Davis–Kahan tests across $2\times 2$ worst-case traceless symmetric perturbations ($\max \sin\theta / (\eta/(\Delta-\eta)) = 0.95118 \le 1$) and 50 random $6\times 6$ Hermitian perturbations ($\max = 0.44465 \le 1$).
- Exact 2-level dimer model ($\Delta=1, v=0.5$, gap $\sqrt{2}$): across $I \in [10^{-8}, 10^{-1}]$, total error at global overlap $S = 1/2$ stays strictly bounded by $2\sqrt{2}\ln 2 = 1.960516\text{ Ha}$ (`1.960516277 Ha` at $I = 10^{-8}$).
- Negative control (fixed $\theta = 0.2$ rad): $S$ decays exponentially while $\Delta\bar{E} = \sin^2(0.2)$ stays constant.

---

## Theorem 2 — Sparse-Vector (TPM) Representation Limit on a Non-Electronic Biased Clock Model *(not claimed as overlap-vs-energy progress)*

**Scope Statement (Revision Round 2, `#issuecomment-8221604698`).** Theorem 2 is **explicitly NOT claimed as progress on `PC-1729`'s overlap-versus-energy-estimation question**. Because the output penalty $\mu\,|2m\rangle\langle 2m|\otimes I$ acts purely on the final clock state, the ground energy $E_0(m, \alpha, \mu)$ is that of the $(2m+1)\times(2m+1)$ tridiagonal clock chain alone — independent of the circuit gates — and is therefore fixed by construction and trivially computed in $O(m)$–$O(m^2)$ time by diagonalizing that tridiagonal matrix. This theorem is retained strictly as an unconditional **sparse-vector (TPM) representation and iteration limit on a non-electronic clock model**.

**Novelty Relative to `arXiv:2612.31330` Theorem 12.** Rajakumar et al. (`arXiv:2612.31330`, 18 Dec 2026 — posted 18 days after `PC-1729`'s `2026-11-30` check date) compare sample-based Krylov quantum diagonalization (SKQD) with the classical Truncated Power Method (TPM) via Eqs. (4.1)–(4.3):
$$\frac{\rho_k}{\delta} = \min_{1 \le s \le D}\left\{\sqrt{\frac{\tau_s^2}{\delta^2}} + \frac{\|P_s(\psi)\|_1}{\delta\sqrt{k}}\right\} \le \frac{\Delta}{4W}, \qquad \frac{\nu_k}{\delta} = \min_{1 \le s \le D}\left\{\frac{2\tau_s^2}{\delta^2} + \frac{\|P_s(\psi)\|_1}{\delta\sqrt{k}}\right\} \le \frac{\epsilon_{\mathrm{out}}}{4W}.$$
**Theorem 12 of `arXiv:2612.31330` already proves both TPM sufficient bounds fail at polynomial cutoffs on biased factoring history states, assuming integer factoring is classically hard.** We do **not** claim to reprove or supersede that factoring-conditional result. Theorem 2 contributes only: (a) an **unconditional** Perron–Frobenius + Chebyshev lower bound holding for **all** clock-end penalties $\mu \in [0, 1]$, **all** clock biases $\alpha \ge 1$, and **all** sparsities $s$ on this non-electronic clock model; and (b) direct finite-instance ED vs. actual TPM iterations demonstrating literal stagnation of the sparse-vector iterate.

**Construction.** Define the $2m$-step Hadamard compute–uncompute circuit $U_1,\dots,U_{2m}$ applying $H$ to qubits $0,\dots,m-1$ and then inverting them back to $|0^m\rangle$. On $\mathcal{H}_{\mathrm{clk}} \otimes (\mathbb{C}^2)^{\otimes m}$ (dimension $(2m+1)2^m$), define
$$H_{\mathrm{T2}}(m, \alpha, \mu) = H_{\mathrm{in}} + H_{\mathrm{prop}}(m, \alpha) + \mu\,|2m\rangle\langle 2m| \otimes I, \qquad \alpha \ge 1, \quad \mu \in [0, 1],$$
with $H_{\mathrm{in}} = |0\rangle\langle 0| \otimes (I - |0^m\rangle\langle 0^m|)$, standard propagation steps for $t=1,\dots,2m-1$, and biased final step $\frac{1}{1+\alpha^2}(\alpha^2|2m-1\rangle\langle 2m-1| + |2m\rangle\langle 2m| - \alpha|2m\rangle\langle 2m-1|\otimes U_{2m} - \alpha|2m-1\rangle\langle 2m|\otimes U_{2m}^\dagger)$. On the $(2m+1)$-dimensional invariant clock subspace $\operatorname{span}\{|t\rangle|\phi_t\rangle\}_{t=0}^{2m}$, $H_{\mathrm{T2}}$ restricts to an irreducible symmetric tridiagonal matrix with strictly negative off-diagonals; for $\mu = 0$, $E_0 = 0$ with $|\psi(m,\alpha)\rangle = Z^{-1/2}(\sum_{t=0}^{2m-1}|t\rangle|\phi_t\rangle + \alpha|2m\rangle|0^m\rangle)$, $Z = 2m+\alpha^2$, while for $\mu > 0$, $E_0(m, \alpha, \mu) > 0$ depends solely on $(m, \alpha, \mu)$. The basis state $|\Phi_0\rangle = |0\rangle|0^m\rangle$ has overlap $\delta = c_0 \ge 1/\operatorname{poly}(m)$ for all $\alpha = \operatorname{poly}(m)$ and $\mu \in [0, 1]$.

**Statement.**

1. *Exact $\alpha^2$ cancellation ($\mu = 0$ baseline).* For $s = 1$ (retaining $|2m\rangle|0^m\rangle$), $\tau_1^2 = 2m / (2m + \alpha^2)$ vanishes as $\alpha \to \infty$, whereas $\tau_1^2 / \delta^2 = 2m$ is **strictly independent of $\alpha$**.
2. *Unconditional $\mu \in [0,1]$ Perron–Frobenius + Chebyshev bound.* For **every** $m \ge 2$, $\alpha \ge 1$, and $\mu \in [0, 1]$, the normalized ground-state clock amplitudes satisfy $c_t > 0$ and $c_m / \delta = c_m / c_0 \ge \cos(5\pi/14) \approx 0.43388$. Consequently, at any threshold $\Delta/(4W) \le 0.21$ (valid for all $m \ge 3$), satisfying Eq. (4.2) forces retaining at least $3/4$ of slice $t=m$, giving $\|P_s(\psi_0)\|_1/\delta \ge \frac{3}{4}\cos(5\pi/14)\,2^{m/2}$ and
   $$k \ge \left(\frac{3\cos(5\pi/14)}{4 \cdot 0.21}\right)^2 2^m \approx 2.3999 \cdot 2^m = \Omega(2^m)$$
   (and asymptotically $k = \Omega(m^4 2^m)$ as $\Delta/(4W) = O(m^{-2})$). At $\mu = 0$, retaining $15/16$ of slice $t=m$ sharpens the threshold-$1/4$ constant to $k \ge \frac{225}{16}\,2^m$.

**Proof.** For $t = 0, \dots, 2m-2$, the eigenvalue equations of $H_{\mathrm{T2}} c = E_0 c$ match the uniform propagation chain, so writing $1 - E_0 = \cos\phi$ ($0 \le \phi < \pi/2$) yields $c_t = c_0 \cos((t+\frac{1}{2})\phi)/\cos(\phi/2)$ for all $t \in \{0,\dots,2m-1\}$. By Perron–Frobenius, $c_{2m-1} > 0$, forcing $(2m - \frac{1}{2})\phi < \frac{\pi}{2}$ and hence $(m + \frac{1}{2})\phi < \frac{m+1/2}{2m-1/2}\frac{\pi}{2} \le \frac{5\pi}{14}$ for all $m \ge 2$. Therefore $c_m/c_0 \ge \cos(5\pi/14)$. In slice $t = m$, total probability $c_m^2$ is spread uniformly over $2^m$ basis states (each amplitude $c_m 2^{-m/2}$). If $s$ omits weight fraction $f > 1/4$ of slice $t = m$, then $\sqrt{\tau_s^2/\delta^2} \ge \sqrt{f}(c_m/c_0) > \frac{1}{2}\cos(5\pi/14) \approx 0.21694 > 0.21$. Thus $1 - f \ge 3/4$, forcing $\|P_s(\psi_0)\|_1/\delta \ge \frac{3}{4}\cos(5\pi/14) 2^{m/2}$ and the stated $k$ lower bound (at $\mu = 0$, $c_m = c_0$ gives $k \ge (225/16)2^m$ at threshold $1/4$). $\blacksquare$

**Honest caveat.** Because $E_0(m, \alpha, \mu)$ depends solely on the $(2m+1)\times(2m+1)$ tridiagonal clock chain (and not on the circuit), diagonalizing that matrix gives $E_0$ directly (and stabilizer simulation also applies to the Hadamard circuit). Theorem 2 is strictly a sparse-vector (TPM) representation limit on a non-electronic clock model — **not** progress on the overlap-versus-energy-estimation question.

**Certified Numerical Checks (`scripts/prove_theorem_2.py`, `data/results_t2.json`, C++17 diff `6.523e-16`).**
- **Nonzero penalty $\mu > 0$ (verified against Perron–Frobenius + Chebyshev identity to $<10^{-10}$):**
  - $(m=3, \alpha=4, \mu=0.5, \dim=56)$: $E_0 = 0.032986 > 0$, $\Delta = 0.095986$, $\delta = 0.56743$, $c_m/c_0 = 0.62564 \ge 0.43388$; full PM ($W=4$, 40 steps) reaches `0.001241` error while TPM $k=2$ stalls at **`0.28400`** (`2.959x` gap) and $k=4$ at **`0.13395`** (`1.396x` gap).
  - $(m=4, \alpha=4, \mu=0.5, \dim=144)$: $E_0 = 0.018761 > 0$, $\Delta = 0.055408$, $\delta = 0.49450$; full PM (80 steps) reaches `0.000353` error while TPM $k=2$ stalls at **`0.29823`** (`5.382x` gap) and $k=4$ at **`0.14818`** (`2.674x` gap).
  - $(m=6, \alpha=4, \mu=0.5)$: $E_0 = 0.008422$, $c_m/c_0 = 0.66576$, $k_{\mathrm{LB}}(0.21) = 153.68$; $(m=8, \alpha=16, \mu=1.0)$: $E_0 = 0.004813$, $c_m/c_0 = 0.67252$, $k_{\mathrm{LB}}(0.21) = 614.71$.
- **$\mu = 0$ baseline:** At $m = 30, \alpha = 60$: $\delta = 0.016529$, $\tau_1^2 = 0.016393$, $\tau_1^2/\delta^2 = 60.0$, $k_{\mathrm{LB}} = 1.50995\times 10^{10} > m^6 = 7.29\times 10^8$. Exact minima over all $s$: $(4,4,16) \mapsto \rho_k/\delta = 3.82843$, $\nu_k/\delta = 5.37132$; $(6,16,256) \mapsto 3.54994$. Finite ED ($m=3, \alpha=4, \mu=0, \Delta=0.004602$): full PM `0.02904` vs. TPM $k=2$ `0.31699` (`68.88x` gap) and $k=4$ `0.16694` (`36.28x` gap).

---

## Theorem 3 — All-Ordering MPS Representation Limit on a Non-Electronic Graph-State Clock Model *(not claimed as overlap-vs-energy progress)*

**Scope Statement (Revision Round 2, `#issuecomment-8221604698`).** Theorem 3 is **explicitly NOT claimed as progress on `PC-1729`'s overlap-versus-energy-estimation question**. With $H_{\mathrm{out}}(\mu) = \mu\,|T\rangle\langle T|\otimes I$, the ground energy $E_0(T, \mu)$ is that of the $(T+1)\times(T+1)$ tridiagonal clock chain alone — independent of the graph $G$ — and is therefore fixed by construction and trivially computed by diagonalizing that tridiagonal matrix (and the pure CZ graph state $|G\rangle$ is stabilizer-solvable). The previously mentioned parenthetical decision-circuit penalty has been **removed**. Theorem 3 is retained strictly as an unconditional **all-ordering, all-clock-split MPS representation limit on a non-electronic graph-state clock model**.

**Explicit Hamiltonian.** Let $G = (V, E)$ be an $n$-qubit graph ($n = 2m$, $|E| = e$) with adjacency matrix $A$ and edges $e_1,\dots,e_e$, and let $|G\rangle = 2^{-n/2}\sum_{x \in \{0,1\}^n} (-1)^{x^\top U x}|x\rangle$. Let $U_1,\dots,U_T$ ($T = T_{\mathrm{idle}} + n + e + T_{\mathrm{hold}}$; in the balanced schedule $T_{\mathrm{idle}} = T_{\mathrm{hold}} = T_c$, $T_{\mathrm{gate}} = n + e \le T_c$ padded by identities so $T = 3T_c$) apply $T_{\mathrm{idle}}$ identities, $n$ Hadamards $H_0,\dots,H_{n-1}$, $e$ controlled-$Z$ gates $\mathrm{CZ}_{u_k,v_k}$, and $T_{\mathrm{hold}}$ identities holding $|G\rangle$. Define on $\mathcal{H}_{\mathrm{clk}} \otimes (\mathbb{C}^2)^{\otimes n}$ (dimension $(T+1)2^n$):
$$H_{\mathrm{T3}}(G, T_{\mathrm{idle}}, T_{\mathrm{hold}}, \mu) = H_{\mathrm{in}} + H_{\mathrm{prop}} + H_{\mathrm{out}}(\mu),$$
$$H_{\mathrm{in}} = |0\rangle\langle 0| \otimes \sum_{q=0}^{n-1} |1\rangle\langle 1|_q,$$
$$H_{\mathrm{prop}} = \frac{1}{2}\sum_{t=1}^{T}\Bigl(|t-1\rangle\langle t-1| \otimes I + |t\rangle\langle t| \otimes I - |t\rangle\langle t-1| \otimes U_t - |t-1\rangle\langle t| \otimes U_t^\dagger\Bigr),$$
$$H_{\mathrm{out}}(\mu) = \mu\,|T\rangle\langle T| \otimes I, \qquad \mu \ge 0.$$
On the invariant $(T+1)$-dimensional clock subspace, $H_{\mathrm{T3}}$ reduces to $L_{T+1} + \mu|T\rangle\langle T|$, whose ground energy $E_0(T, \mu)$ depends solely on $(T, \mu)$ (strictly positive for $\mu > 0$, lying in $(0, \pi^2/(8T^2))$), with exact ground state
$$|\eta(\mu)\rangle = \sqrt{1-p(\mu)}\,|\eta_{\mathrm{pre}}(\mu)\rangle + \sqrt{p(\mu)}\,|u_{\mathrm{hold}}(\mu)\rangle \otimes |G\rangle.$$
For $T = 3T_c$, as $T_c \to \infty$ and $\mu \to \infty$, $c(x) \to \sqrt{2}\cos(\frac{\pi}{2}x)$, giving $E_0(\infty)T^2 \to \pi^2/8 \approx 1.233701$, gap $\Delta_{\mathrm{T3}}(\infty)T^2 \to \pi^2 \approx 9.869604$ (strictly $\ge \frac{\pi^2}{2T^2}$ for all $\mu \ge 0$), idle overlap $S_{\mathrm{idle}}(\mu) \ge 1/\sqrt{3}$, single-basis overlap $c_0 = \Omega(1/\sqrt{T}) = \Omega(1/n)$, and hold weight
$$p(\mu) \;\ge\; \int_{2/3}^{1} 2\cos^2\!\left(\frac{\pi x}{2}\right) dx \;=\; \frac{1}{3} - \frac{\sqrt{3}}{2\pi} \;\approx\; 0.057669.$$

**Statement.**

1. *All-ordering, all-clock-split Eckart–Young bound.* Let $r = \min_{|A| = n/2} \operatorname{rank}_{\mathbb{F}_2}(A_{AB})$. For **any** 1D ordering of the $n$ work qubits and clock register (yielding any balanced work bipartition $(A, B)$ and arbitrary clock split $(C_L, C_R)$), **any** $\mu \ge 0$, and **any** bond-dimension-$D$ MPS $|\chi_D\rangle$ across $(A \cup C_L \mid B \cup C_R)$:
   $$|\langle\chi_D|\eta(\mu)\rangle| \;\le\; \sqrt{1 - p(\mu)} + \sqrt{\frac{p(\mu) D}{2^r}}.$$
   Hence achieving energy accuracy $\epsilon = \frac{p(\mu)}{4}\Delta_{\mathrm{T3}}(T, \mu) = \Omega(T^{-2}) = \Omega(n^{-4})$ (the exact scale on which $E_0(\mu)$ varies!) unconditionally requires $D \ge \Omega(2^r)$ even with an oracle optimizer.
2. *Unconditional existence of $r \ge n/4$ graphs.* For $G \sim G(2m, 1/2)$,
   $$\Pr\!\left[\exists \text{ balanced cut } (A,B) \text{ with } \operatorname{rank}_{\mathbb{F}_2}(A_{AB}) \le m/2\right] \;\le\; 2^{3m - m^2/4},$$
   which is strictly $< 1$ for every $m \ge 13$ ($n \ge 26$) and $< 2^{-40}$ at $m = 20$ ($n = 40$). Hence explicit $O(n^2)$-gate graph-state history Hamiltonians enforce $D = 2^{\Omega(n)}$ for **every** MPS/DMRG ordering.

**Proof.**

For (1), the graph state $|G\rangle$ has flat Schmidt spectrum across $(A \mid B)$ consisting of $2^r$ equal values $2^{-r/2}$ ($r = \operatorname{rank}_{\mathbb{F}_2}(A_{AB})$). Letting $\{a_i\}$ be the squared Schmidt coefficients of $|u_{\mathrm{hold}}(\mu)\rangle$ across $(C_L \mid C_R)$ ($0 \le a_i \le 1$), the squared Schmidt coefficients of $|u_{\mathrm{hold}}(\mu)\rangle \otimes |G\rangle$ across $(A \cup C_L \mid B \cup C_R)$ are $\{a_i 2^{-r}\}$, each bounded above by $2^{-r}$. By Eckart–Young, $|\langle\chi_D|u_{\mathrm{hold}}(\mu), G\rangle|^2 \le D \cdot 2^{-r}$. Applying Cauchy–Schwarz to $|\eta(\mu)\rangle$ yields (1), and the spectral gap $\Delta_{\mathrm{T3}}(T, \mu)$ converts infidelity directly into energy error.

For (2), a uniformly random $m \times m$ binary matrix over $\mathbb{F}_2$ has rank $\le r$ only if some subset of $r$ rows ($\le \binom{m}{r} \le 2^m$ choices) spans the row space ($2^{rm}$ choices for those rows, $2^{r(m-r)}$ for the remaining $m-r$ rows), giving probability $\le 2^{m + 2rm - r^2 - m^2} = 2^{m - (m-r)^2}$. Union-bounding over $\frac{1}{2}\binom{2m}{m} \le 2^{2m}$ balanced bipartitions yields $2^{3m - (m-r)^2}$. Setting $r = m/2$ gives $2^{3m - m^2/4}$. $\blacksquare$

**Certified Numerical Checks (`scripts/prove_theorem_3.py`, `data/results_t3.json`, C++17 diff `7.493e-14`).**
- **Explicit penalized clock matrix ($T = 3T_c$, $T_c \in \{8, 16, 32\}$, $\mu \in \{0, 0.1, 0.5, 1, 10\}$):**
  - `Tc=16, T=48, mu=0.5`: $E_0 = 0.00050346$ ($E_0 T^2 = 1.15997$), $\Delta = 0.00402462$ ($\Delta T^2 = 9.27272$), $p(\mu) = 0.068284$, $S_{\mathrm{idle}} = 0.77055$, $c_0 = 0.20098$.
  - `Tc=32, T=96, mu=10.0`: $E_0 T^2 = 1.21966 \to 1.23370$, $\Delta T^2 = 9.75533 \to 9.86960$, $p(\mu) = 0.059575 \to 0.057669$, $S_{\mathrm{idle}} = 0.77856 \to 0.78038$.
- Null controls: 1D path $P_8$ (`min_r = 1`) and bipartite $K_{3,3}$ (`min_r = 1`, `10` cuts).
- Regular & seeded graphs (all balanced bipartitions exhausted): cube $Q_3$ (`n=8, 35` cuts, `min_r = 2`), **Petersen graph** (`n=10, 126` cuts, **`min_r = 4`**, Schmidt rank `16`), `Gnp_n8_seed172916` (`min_r = 3`), `Gnp_n10_seed172913` (`min_r = 4`), `Gnp_n12_seed172914` (`462` cuts, `min_r = 4`), `Gnp_n14_seed172914` (`1716` cuts, `min_r = 4`).
- Exact full-matrix SVD on Petersen ($n=10$): at $\mu=0, p=1/3$, max overlap is `0.82295`–`0.99486` (`D=1..16`, strictly below bound `0.96083` at $D=1$); at $\mu=0.5, T=48, E_0=0.000503, p=0.06828$, max overlap is `0.96636` (`D=1`, infidelity `0.06615`), `0.96857` (`D=2`), `0.97296` (`D=4`), `0.98170` (`D=8`), `0.99893` (`D=16`).
- Union-bound crossover (80-dps Arb): `log2(fail_prob) = 0` at $m=12$, `-3.25` at $m=13$ ($n=26$), `-40` at $m=20$, `-475` at $m=50$.

**Honest caveat.** Because $E_0(T, \mu)$ is purely the lowest eigenvalue of the $(T+1)\times(T+1)$ tridiagonal clock matrix (independent of $G$) and the pure CZ graph state $|G\rangle$ is stabilizer-solvable, Theorem 3 is strictly an unconditional all-ordering MPS representation limit on a non-electronic clock model — **not** progress on the overlap-versus-energy-estimation question. The previously mentioned parenthetical decision-circuit penalty has been removed.

---

## Theorem 4 — Size-Extensive Coupled Cluster (`HF p-CCD`) Breakdown on Connected Pairing

**Context.** To close `#3004`'s loophole that size-extensive coupled cluster solves near-product helium atoms exactly, we study the globally connected seniority-zero reduced BCS pairing Hamiltonian (Henderson et al., `arXiv:1403.6818`, Eq. (1), *Phys. Rev. C* 89, 054305, 2014):
$$H = \sum_{p=1}^M \varepsilon_p N_p - G \sum_{p,q=1}^M P_p^\dagger P_q, \qquad \varepsilon_p = p - \frac{M+1}{2}, \qquad P_p^\dagger = a_{p\uparrow}^\dagger a_{p\downarrow}^\dagger,$$
at half filling ($m = M/2$ pairs, $M \in \{4, 6, 8, 10\}$), where `HF p-CCD` equals full `CCD` and is strictly size-extensive.

**Exact Algebraic Verification.** With $T = \sum_{i \in \mathrm{occ}, a \in \mathrm{virt}} t_{ia} P_a^\dagger P_i$, exact nilpotency ($T^{m+1} = 0$) truncates the Baker–Campbell–Hausdorff expansion of $e^{-T} H e^T|\Phi_{\mathrm{HF}}\rangle$ strictly at quadratic order in $t$:
$$E_{\mathrm{pCCD}} = E_{\mathrm{HF}} - G \sum_{i,a} t_{ia},$$
$$R_{ia} = -G + \bigl[2(\varepsilon_a - \varepsilon_i) + 2G\bigr] t_{ia} - G(s_i + c_a) - G s_i c_a + 2G t_{ia}(s_i + c_a) - 2G t_{ia}^2 = 0,$$
where $s_i = \sum_b t_{ib}$ and $c_a = \sum_j t_{ja}$. SymPy verifies exact symbolic equality against the full $6\times 6$ matrix $e^{-T} H e^T$ for $M=4, m=2$, and numerical equality to $< 10^{-12}$ against the full $20\times 20$ matrix for $M=6, m=3$.

**Certified Numerical Results (`scripts/prove_theorem_4.py`, `data/results_t4.json`, C++17 diff `7.105e-14`).**
- **Negative control (disconnected dimers):** On non-interacting 2-level pairing dimers, `HF p-CCD` error is **`0.00e+00`** (exact), explaining why `#3004`'s near-product model could not separate coupled cluster.
- **Connected pairing breakdown & exact fold bifurcations:**
  - $M=4, 6$: the connected real branch survives to $G=2.0$ (at $M=6, G=2.0$: `HF p-CCD` overcorrelates by **`-6.3412/pair`** with normalized overlap **`0.4587`**, whereas unitary `pUCCD` stays variational at `+0.3314/pair`).
  - $M=8$: real `HF p-CCD` terminates at fold singularity $G_{\mathrm{bif}}(8) \in [0.8353820257, 0.8353820280]$ ($G_{\mathrm{bif}} M \approx 6.683$). Just below ($G = 0.8312$), bare HF still has overlap **`0.5905`**, while `HF p-CCD` yields **worse** overlap (`0.4506`) and non-variational energy error **`-6.3636` (`-1.5909/pair`)**.
  - $M=10$: real `HF p-CCD` terminates at $G_{\mathrm{bif}}(10) \in [0.6367365621, 0.6367365644]$ ($G_{\mathrm{bif}} M \approx 6.367$). Just below ($G = 0.6336$), `S_hf = 0.6422`, `S_pccd = 0.5832`, and energy error is **`-3.5834` (`-0.7167/pair`)**.
- **Unitary `pUCCD`:** Remains strictly variational ($E_{\mathrm{pUCCD}} \ge E_{\mathrm{FCI}}$) everywhere tested ($M=6, G=1.0$: `+0.0671/pair` vs. `HF p-CCD` `-0.4605/pair`), matching the qualitative breakdown of Fig. 1 in `arXiv:1403.6818`.

**Honest caveat.** The pairing Hamiltonian is Richardson–Gaudin integrable (solvable classically in polynomial time by Bethe ansatz), and `S_hf` decays with $M$ at fixed $G M > g_c$. Thus Theorem 4 rules out `HF p-CCD` exactness on connected strong pairing rather than defeating all classical solvers.

---

## Theorem 5 — Auxiliary Quantitative Analysis for Guided 2D Fermi-Hubbard (`arXiv:2509.25815v2`)

**Novelty Attribution (No New Complexity-Class Hardness Claimed).** All $\mathsf{BQP}$-completeness hardness cited here belongs **entirely** to Waite, Lin, Elman & Bremner (`arXiv:2509.25815v2`, Theorems 3, 6, 7), who prove that the Guided Fermi-Hubbard Hamiltonian problem on 2D square and triangular lattices at half filling (with or without local magnetic fields) is $\mathsf{BQP}$-complete for any overlap $\delta \in (1/\operatorname{poly}(L), 1 - 1/\operatorname{poly}(L))$ and inverse-polynomial energy accuracy $\epsilon = 1/\operatorname{poly}(L)$. Theorem 5 claims **no** new hardness theorem beyond `arXiv:2509.25815v2`; instead, it proves and certifies four auxiliary quantitative ingredients underpinning that reduction (`scripts/prove_theorem_5.py`, `data/results_t5.json`, C++17 diff `7.613e-14`):

1. **Exact Feynman–Kitaev clock spectrum.** The $T \times T$ propagation Laplacian $L_T$ has eigenvalues $\lambda_k = 2\sin^2\!\bigl(\frac{\pi k}{2T}\bigr)$ ($k = 0,\dots,T-1$), verified to `1.11e-15` at $T=64$ (80-dps Arb first gap $\lambda_1 = 0.0012045438$, ratio to $\pi^2/(2T^2)$ equal to `0.999799`).
2. **Exact optimal pre-idling ratio.** Parameterizing $r = T_{\mathrm{idle}}/T$, overlap $S(r) = \sqrt{r/(1+r)}$, gap $\Delta^{-1} \propto (1+r)^p$, and QPE cost $C(r) = S^{-2a}\Delta^{-b} = (1+r)^{a+bp} r^{-a}$, setting $\frac{d}{dr}\ln C = 0$ yields the unique global minimizer $r^* = a/(bp)$ and $S^* = \sqrt{a/(a+bp)}$ (with $\frac{d^2}{dr^2}\ln C|_{r^*} > 0$ verified symbolically):
   - Standard QPE, $T^2$ gap ($a=1, bp=2$): $r^* = 1/2$, $S^* = 1/\sqrt{3} \approx 0.57735$.
   - Amplitude-amplified QPE, $T^2$ gap ($a=1/2, bp=2$): $r^* = 1/4$, $S^* = 1/\sqrt{5} \approx 0.44721$.
   - Standard QPE, $T^3$ gap ($a=1, bp=3$): $r^* = 1/3$, $S^* = 1/2$.
   - Amplitude-amplified QPE, $T^3$ gap ($a=1/2, bp=3$): $r^* = 1/6$, $S^* = 1/\sqrt{7} \approx 0.37796$.
3. **2-channel Kitaev NO-instance scaling.** With input penalty $|0\rangle\langle 0|\otimes|1\rangle\langle 1|$ and output rejection probability $p_{\mathrm{rej}} = 2/3$ ($p_{\mathrm{acc}} = 1/3$), the exact YES instance satisfies $E_0 = 0$ to $<10^{-13}$, while the NO instance yields $E_0(T) T^2 = 0.45415, 0.45577, 0.45618, 0.45628, 0.456306, 0.456313$ for $T = 4, 8, 16, 32, 64, 128$, converging smoothly to the exact continuum Robin-boundary limit $\frac{1}{2}\arccos^2(\sqrt{1/3}) = 0.45631492$ (strictly between Kitaev's $\Omega(T^{-3})$ lower bound and the linear-ramp Rayleigh upper bound).
4. **Exact Heisenberg–Fermi-Hubbard Schrieffer–Wolff verification.** Across $U/t \in \{4, 8, 16, 32, 64, 128\}$ with exact Jordan–Wigner and site-ordering parity phases:
   - 2-site half-filled dimer ($\dim=4$): state-distance slope `-0.9905` ($\to -1$), energy-residual slope `-2.9862` ($\to -3$); at $U/t=128$, $U \cdot \||\psi_0\rangle - \mathcal{J}|\phi_0\rangle\| = 1.9993$ ($\to 2$) and $U^3|\Delta E| = 15.9922$ ($\to 16$).
   - 4-site half-filled square ring ($\dim=36$, Heisenberg $\dim=6$): state-distance slope `-0.9768` ($\to -1$), energy-residual slope `-2.9652` ($\to -3$); at $U/t=16$, overlap is `0.97884` (`dist = 0.20573`); at $U/t=128$, overlap reaches `0.99963` (`dist = 0.02704`, `e_res = 5.7148e-5`).

**Complexity Boundary Summary.**
- Constant overlap $S = \Omega(1)$ + constant accuracy $\epsilon = \Theta(1)$ + sample-query access: $\mathsf{BPP}$ (dequantized; Gharibian–Le Gall `arXiv:2111.09079`; Waite et al. `arXiv:2509.25815` Sec. V).
- Guided 2D Fermi-Hubbard (half filling) + $S \in (1/\operatorname{poly}(L), 1-1/\operatorname{poly}(L))$ + $\epsilon = 1/\operatorname{poly}(L)$: $\mathsf{BQP}$-complete (`arXiv:2509.25815` Thms. 6–7).
- Constant intensive accuracy $\bar{\epsilon} = \Theta(1)$ (unguided/guidable): open (quantum PCP conjecture, `arXiv:2302.11578`).
- Generic real-world molecular Coulomb Hamiltonians (unconditional): open (`arXiv:2208.02199`; `arXiv:2407.11235`).

---

## Dynamic Primary-Source Audit Summary

`scripts/audit_literature.py` inspects `9` extracted printed PDFs (`gs -sDEVICE=txtwrite`, external cache only, zero PDFs committed) with **zero hardcoded `verified`/`confirmed` booleans**, separating `11` `checked_by_calculation` entries (`4` dynamically flagged: `AUD-03` 2026 FeMo-co `152` vs 2022 `154` qubits, `1.32%`; `AUD-04` leading `exp(-NI/2)` vs exact `(1-I)^{N/2}`, `0.252%`; `AUD-06` recency of `arXiv:2612.31330` 18 days after `PC-1729` check date `2026-11-30`; `AUD-11` 2nd-order SW vs exact 2-site Hubbard at $U/t=16$, `1.54%`) from `20` `manual_reading_only` entries (including Crossref-verified DOIs and `#3004`).

## Cross-Check, Tamper Resistance, and Hygiene

- Independent ISO C++17 cross-check (`cpp/crosscheck.cpp`, `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, zero warnings): `T1 = 3.375e-14`, `T2 = 6.523e-16`, `T3 = 7.493e-14`, `T4 = 7.105e-14`, `T5 = 7.613e-14`.
- Runtime optimization guards: literal exit code `2` under both `python3 -O` and `PYTHONOPTIMIZE=1`.
- Adversarial tamper suite: `38/38` tamper tests rejected (`scripts/tamper_tests.py`, including `T37`–`T38` for nonzero $\mu = 0.5$ penalties in T2 and T3).
- Bytecode/leak/math hygiene: `PYC_COUNT=0`, `LEAK_HITS=0`, balanced `$`/`$$`, `manifest.json` SHA-256 verified, double-run byte-identical determinism across `data/*.json` and `figures/*.png`.
