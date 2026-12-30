# Proofs and Certified Analysis for PC-1729

**Problem:** `PC-1729` (`PC-001729`), *Efficient classical trial states without efficient energy estimates in ground-state chemistry*.

**Honest Scope:** This document establishes a **partial result** toward `PC-1729`. Whether a *generic, real-world ab initio molecular Coulomb Hamiltonian* family admits a polynomial-time classical trial state with inverse-polynomial overlap while defeating *every* polynomial-time classical heuristic unconditionally remains strictly **open** (as emphasized in Lee et al., `arXiv:2208.02199`, Sec. 3.1.1, and Chan, `arXiv:2407.11235`, Sec. 4–5). We explicitly credit Bo Chen's prior accepted community result `#3004` (`PCR-3004`, Grade C, 2026-12-19) on whole-system linear variational CI for near-product helium-nuclei Coulomb Hamiltonians at fixed total accuracy $10^{-3}\text{ Ha}$, and prove five completely disjoint theorems addressing the exact open dimensions highlighted in `#3004`'s review and the literature.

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

## Theorem 2 — Unconditional Failure of Truncated Power Method (TPM) Guarantees vs. Trial State

**Context.** Rajakumar et al. (`arXiv:2612.31330`, 18 Dec 2026 — posted 18 days after `PC-1729`'s `2026-11-30` check date) compare sample-based Krylov quantum diagonalization (SKQD) with the classical Truncated Power Method (TPM) via Eqs. (4.1)–(4.3):
$$\frac{\rho_k}{\delta} = \min_{1 \le s \le D}\left\{\sqrt{\frac{\tau_s^2}{\delta^2}} + \frac{\|P_s(\psi)\|_1}{\delta\sqrt{k}}\right\} \le \frac{\Delta}{4W}, \qquad \frac{\nu_k}{\delta} = \min_{1 \le s \le D}\left\{\frac{2\tau_s^2}{\delta^2} + \frac{\|P_s(\psi)\|_1}{\delta\sqrt{k}}\right\} \le \frac{\epsilon_{\mathrm{out}}}{4W}.$$

**Construction.** Define the $2m$-step Hadamard compute–uncompute circuit $U_1,\dots,U_{2m}$ applying $H$ to qubits $0,\dots,m-1$ and then inverting them back to $|0^m\rangle$. Form the clock-biased Feynman–Kitaev Hamiltonian $H_{\mathrm{FK}}(m, \alpha)$ with final step weighted by $\alpha \ge 1$, whose unique zero-energy ground state is
$$|\psi(m,\alpha)\rangle = Z^{-1/2}\left(\sum_{t=0}^{2m-1} |t\rangle|\phi_t\rangle + \alpha |2m\rangle|0^m\rangle\right), \qquad Z = 2m + \alpha^2.$$
The trivial single-basis trial state $|\Phi_0\rangle = |0\rangle|0^m\rangle$ is generated in $O(m)$ time with exact overlap $\delta = Z^{-1/2} \ge 1/\operatorname{poly}(m)$ for any $\alpha = \operatorname{poly}(m)$.

**Statement.**

1. *Exact $\alpha^2$ cancellation.* For $s = 1$ (retaining $|2m\rangle|0^m\rangle$), the SKQD tail probability $\tau_1^2 = 2m / (2m + \alpha^2)$ vanishes as $\alpha \to \infty$ (e.g., $\alpha = 2m \implies \tau_1^2 = 2m/(2m+4m^2) = O(1/m)$), whereas the TPM ratio $\tau_1^2 / \delta^2 = 2m$ is **strictly independent of $\alpha$**.
2. *Unconditional exponential cutoff lower bound.* Across **every** sparsity $s \in [1, D]$ and **every** $\alpha \ge 1$, satisfying $\rho_k/\delta \le 1/4$ forces retaining at least $15/16$ of the probability mass $1/Z$ spread uniformly across the $2^m$ basis states of slice $t = m$. Hence $\|P_s(\psi)\|_1 / \delta \ge \frac{15}{16} 2^{m/2}$, forcing
   $$k \ge \left(4 \cdot \frac{15}{16} 2^{m/2}\right)^2 = \frac{225}{16}\, 2^m = \Omega(2^m).$$
   No polynomial cutoff $k = \operatorname{poly}(m)$ satisfies either Eq. (4.2) or Eq. (4.3).

**Proof.** On each distinct clock slice $t \in \{1,\dots,2m-1\}$, $|\phi_t\rangle$ is uniform over $2^{d(t)}$ distinct computational basis states ($d(t) = \min(t, 2m-t)$), each carrying probability $2^{-d(t)}/Z$ and $\ell_1$ amplitude $2^{-d(t)/2}/\sqrt{Z}$. Because all clock slices are mutually orthogonal, sorting probabilities in descending order places $|2m\rangle|0^m\rangle$ first, $|0\rangle|0^m\rangle$ second, then slices with $d = 1, 2, \dots, m-1$, and finally the $2^m$ states of $t = m$. If $s$ omits a fraction $f > 1/16$ of slice $t = m$, then $\tau_s^2/\delta^2 \ge f > 1/16$ and $\sqrt{\tau_s^2/\delta^2} > 1/4$. Thus $1 - f \ge 15/16$, giving $\|P_s(\psi)\|_1/\delta \ge (15/16) 2^m \cdot 2^{-m/2} = (15/16) 2^{m/2}$. Requiring $\|P_s(\psi)\|_1 / (\delta\sqrt{k}) \le 1/4$ immediately yields $k \ge (225/16) 2^m$. $\blacksquare$

**Certified Numerical Checks (`scripts/prove_theorem_2.py`, `data/results_t2.json`, C++17 diff `5.490e-16`).**
- At $m = 30, \alpha = 60$: $\delta = 0.016529$, $\tau_1^2 = 0.016393$, $\tau_1^2/\delta^2 = 60.0$, $k_{\mathrm{LB}} = 1.50995\times 10^{10} > m^6 = 7.29\times 10^8$.
- Exact global minima over all integer $s$: at $(m=4, \alpha=4, k=16)$, $\rho_k/\delta = 3.82843$, $\nu_k/\delta = 5.37132$; at $(m=6, \alpha=16, k=256)$, $\rho_k/\delta = \nu_k/\delta = 3.54994$.
- Finite exact diagonalization vs. actual TPM ($W=3$): at $(m=3, \alpha=4, \dim=56, \Delta = 0.004602)$, full-dimension PM achieves `0.02904` error after 40 steps, whereas TPM $k=2$ stalls at error `0.31699` (`68.88x` gap) and $k=4$ stalls at `0.16694` (`36.28x` gap). At $(m=4, \alpha=6, \dim=144, \Delta = 0.001613)$, $k=2$ stalls at `0.31699` (`196.55x` gap) vs. full PM `0.01693`.

---

## Theorem 3 — Unconditional All-Ordering MPS/DMRG Bond-Dimension Lower Bound

**Construction.** Let $G = (V, E)$ be an $n$-qubit graph ($n = 2m$) with adjacency matrix $A$, and let $|G\rangle = 2^{-n/2}\sum_{x \in \{0,1\}^n} (-1)^{x^\top U x}|x\rangle$ be its graph state (prepared by $n$ Hadamards and $|E| \le n(n-1)/2$ CZ gates). Consider the clock-plus-hold history state
$$|\eta\rangle = \sqrt{1-p}\,|\eta_{\mathrm{pre}}\rangle + \sqrt{p}\,|u_{\mathrm{hold}}\rangle \otimes |G\rangle,$$
where $|u_{\mathrm{hold}}\rangle$ is supported on orthogonal hold clock states and $p \in (0,1)$ (e.g., $T_{\mathrm{idle}} = T = T_{\mathrm{hold}} \implies p = 1/3$, so the $D=1$ product state $|\Phi_{\mathrm{idle}}\rangle$ has constant overlap $S = 1/\sqrt{3}$, and even $|0\rangle|0^n\rangle$ has overlap $\Omega(1/n)$).

**Statement.**

1. *All-ordering, all-clock-split Eckart–Young bound.* Let $r = \min_{|A| = n/2} \operatorname{rank}_{\mathbb{F}_2}(A_{AB})$. For **any** 1D ordering of the $n$ work qubits and clock register (yielding any balanced work bipartition $(A, B)$ and arbitrary clock split $(C_L, C_R)$), and **any** bond-dimension-$D$ MPS $|\chi_D\rangle$ across $(A \cup C_L \mid B \cup C_R)$:
   $$|\langle\chi_D|\eta\rangle| \;\le\; \sqrt{1 - p} + \sqrt{\frac{p D}{2^r}}.$$
   Thus achieving fidelity $1 - \epsilon$ with $\epsilon < p/2$ requires $D \ge \Omega(2^r)$.
2. *Unconditional existence of $r \ge n/4$ graphs.* For $G \sim G(2m, 1/2)$,
   $$\Pr\!\left[\exists \text{ balanced cut } (A,B) \text{ with } \operatorname{rank}_{\mathbb{F}_2}(A_{AB}) \le m/2\right] \;\le\; 2^{3m - m^2/4},$$
   which is strictly $< 1$ for every $m \ge 13$ ($n \ge 26$) and $< 2^{-40}$ at $m = 20$ ($n = 40$). Hence explicit $O(n^2)$-gate graph-state history Hamiltonians enforce $D = 2^{\Omega(n)}$ for **every** MPS/DMRG ordering.

**Proof.**

For (1), the graph state $|G\rangle$ has flat Schmidt spectrum across $(A \mid B)$ consisting of $2^r$ equal values $2^{-r/2}$ (where $r = \operatorname{rank}_{\mathbb{F}_2}(A_{AB})$). Let $\{a_i\}$ be the squared Schmidt coefficients of $|u_{\mathrm{hold}}\rangle$ across $(C_L \mid C_R)$, satisfying $0 \le a_i \le 1$. Then the squared Schmidt coefficients of $|u_{\mathrm{hold}}\rangle \otimes |G\rangle$ across $(A \cup C_L \mid B \cup C_R)$ are $\{a_i 2^{-r}\}$, each bounded above by $2^{-r}$. By Eckart–Young, any unit state $|\chi_D\rangle$ of Schmidt rank $\le D$ satisfies $|\langle\chi_D|u_{\mathrm{hold}}, G\rangle|^2 \le D \cdot 2^{-r}$. Applying Cauchy–Schwarz / triangle inequality to $|\eta\rangle = \sqrt{1-p}\,|\eta_{\mathrm{pre}}\rangle + \sqrt{p}\,|u_{\mathrm{hold}}\rangle|G\rangle$ gives $|\langle\chi_D|\eta\rangle| \le \sqrt{1-p} + \sqrt{p D / 2^r}$.

For (2), a uniformly random $m \times m$ binary matrix over $\mathbb{F}_2$ has rank $\le r$ only if some subset of $r$ rows ($\le \binom{m}{r} \le 2^m$ choices) spans the row space ($2^{rm}$ choices for those rows, $2^{r(m-r)}$ for the remaining $m-r$ rows), giving probability $\le 2^{m + 2rm - r^2 - m^2} = 2^{m - (m-r)^2}$. Union-bounding over $\frac{1}{2}\binom{2m}{m} \le 2^{2m}$ balanced bipartitions yields $2^{3m - (m-r)^2}$. Setting $r = m/2$ gives $2^{3m - m^2/4}$. $\blacksquare$

**Certified Numerical Checks (`scripts/prove_theorem_3.py`, `data/results_t3.json`, C++17 diff `0.000e+00`).**
- Null controls: 1D path $P_8$ (`min_r = 1`) and bipartite $K_{3,3}$ (`min_r = 1`, `10` cuts).
- Regular & seeded graphs (all balanced bipartitions exhausted): cube $Q_3$ (`n=8, 35` cuts, `min_r = 2`), **Petersen graph** (`n=10, 126` cuts, **`min_r = 4`**, Schmidt rank `16`), `Gnp_n8_seed172916` (`min_r = 3`), `Gnp_n10_seed172913` (`min_r = 4`), `Gnp_n12_seed172914` (`462` cuts, `min_r = 4`), `Gnp_n14_seed172914` (`1716` cuts, `min_r = 4`).
- Exact full-matrix SVD verification on Petersen ($n=10, p=1/3$): at $D=1, 2, 4, 8, 16$, exact max overlap is `0.82295, 0.83551, 0.86008, 0.90724, 0.99486`, strictly below Theorem 3's upper bound (`0.96083` at $D=1$, `1.0` for $D \ge 2$).
- Union-bound crossover (80-dps Arb): `log2(fail_prob) = 0` at $m=12$, `-3.25` at $m=13$ ($n=26$), `-40` at $m=20$, `-475` at $m=50$.

**Honest caveat.** Pure CZ/Clifford graph-state instances are efficiently solved by stabilizer (Gottesman–Knill) simulation; Theorem 3 isolates an unconditional all-ordering MPS/DMRG barrier. Eliminating *every* classical algorithm simultaneously requires universal $T$-doped circuits (Theorem 5).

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

## Theorem 5 — Guided 2D Fermi-Hubbard Complexity, Clock Optimality, and Schrieffer–Wolff Duality

**Conditional Resolution of All-Heuristic Hardness.** Waite, Lin, Elman & Bremner (`arXiv:2509.25815v2`, Theorems 3, 6, 7) prove that the Guided Fermi-Hubbard Hamiltonian problem on 2D square and triangular lattices at half filling (with or without local magnetic fields) is $\mathsf{BQP}$-complete for any overlap $\delta \in (1/\operatorname{poly}(L), 1 - 1/\operatorname{poly}(L))$ and inverse-polynomial energy accuracy $\epsilon = 1/\operatorname{poly}(L)$, given a succinct, efficiently preparable fermionic guiding state. Assuming $\mathsf{BPP} \neq \mathsf{BQP}$, **no** polynomial-time classical heuristic (including fragment summation, coupled cluster, DMRG, QMC, or orbital rotation) can estimate $E_0(L)$ to accuracy $1/\operatorname{poly}(L)$ on this family, whereas the classical guiding state is produced and prepared in polynomial time.

We prove and certify four quantitative ingredients underpinning this reduction (`scripts/prove_theorem_5.py`, `data/results_t5.json`, C++17 diff `7.613e-14`):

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

- Independent ISO C++17 cross-check (`cpp/crosscheck.cpp`, `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, zero warnings): `T1 = 3.375e-14`, `T2 = 5.490e-16`, `T3 = 0.000e+00`, `T4 = 7.105e-14`, `T5 = 7.613e-14`.
- Runtime optimization guards: literal exit code `2` under both `python3 -O` and `PYTHONOPTIMIZE=1`.
- Adversarial tamper suite: `36/36` tamper tests rejected (`scripts/tamper_tests.py`).
- Bytecode/leak/math hygiene: `PYC_COUNT=0`, `LEAK_HITS=0`, balanced `$`/`$$`, `manifest.json` SHA-256 verified, double-run byte-identical determinism across `data/*.json` and `figures/*.png`.
