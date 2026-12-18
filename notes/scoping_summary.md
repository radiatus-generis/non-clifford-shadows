# Scoping Summary: PC-090162 (PC-90162) — Non-Clifford Middle Unitary for Two-Sided Classical Shadows

**Sources audited (read-only, 2026-12-17T21:23:00Z)**:
- Issue [#1833](https://github.com/OpenRSI-Foundation/physics-commons/issues/1833) (`notes/issue_1833.json`) & pinned materials `DelicateNorman/pc-open-questions-20261216@35d54b8c672430cfa514f366c099f01966461c9c/shadow`
- Issue [#2067](https://github.com/OpenRSI-Foundation/physics-commons/issues/2067) (`notes/issue_2067.json`) & pinned materials `DelicateNorman/pc-90162@c7210b59039a241593bf4609a659d869c5adf838`
- Issue [#2157](https://github.com/OpenRSI-Foundation/physics-commons/issues/2157) (`notes/issue_2157.json`) & review archive `QingyunQian/OpenProblemHunter@1739c1740c86766a53bb3490bdf2fc370d569889/problems/PC-090162-review-2067`

---

## (a) Exact Mathematical Statement of PC-090162

- **Hilbert space & architecture**: $k$ qubits ($\dim \mathcal{H} = 2^k$). Each measurement shot applies, in time order:
  1. Independent uniform single-qubit Clifford gates at each of the $k$ sites,
  2. A fixed middle unitary $U \in U(2^k)$ (no ancillas, no modification to the random 1-qubit Clifford layers),
  3. Another independent layer of uniform single-qubit Clifford gates at each site,
  4. Computational-basis readout.
- **Target observables**: Full-support Pauli strings $P \in \mathcal{F}_k = \{X, Y, Z\}^{\otimes k}$ (nonidentity at every site). Let $\mathcal{P}_k = \{I, X, Y, Z\}^{\otimes k}$ (Hermitian Paulis without extra phases) and $\mathrm{wt}(Q)$ be the number of nonidentity tensor factors of $Q$.
- **Objective / shadow norm metric**:
  $$R_U(Q, P) = 2^{-k} \operatorname{Tr}(Q U P U^\dagger) \in \mathbb{R}, \qquad S_k(U) = \sum_{P \in \mathcal{F}_k} \sum_{Q \in \mathcal{P}_k} 3^{k - \mathrm{wt}(Q)} R_U(Q, P)^2.$$
  The canonical squared shadow norm for each target $P \in \mathcal{F}_k$ is $9^k / S_k(U)$ (Nie et al., `arXiv:2610.04621v2`, Appendix E). Maximizing $S_k(U)$ minimizes the squared shadow norm.
- **Open conjecture ($k \ge 8$)**: Prove or disprove that for every integer $k \ge 8$ and every $U \in U(2^k)$,
  $$S_k(U) \le s_k = \begin{cases} (3 \cdot 5^k + 3^k - 6)/4, & k \text{ odd}, \\ (3 \cdot 5^k - 3^k + 2)/4, & k \text{ even}. \end{cases}$$
  At $k = 8$, $s_8 = 291329$. Equality is attained by the Clifford unitary $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$.
- **Prior regimes**: Nie et al. (`arXiv:2610.04621v2`) proved Clifford optimality for all $k$ and certified $S_k(U) \le s_k$ over all $U \in U(2^k)$ for $k \le 7$ (requiring a 3-copy relaxation at $k=7$ because the 2-copy relaxation already has slack there).
- **Acceptance / certification criteria**:
  - **Disproof**: One size $k \ge 8$ and a certified **strict** excess $S_k(U) > s_k$. Although #2067 carries the `no-checker` label (submissions are judged by human/community review), #1833 provides an exact rational-arithmetic reference checker (`shadow/candidate.py`) accepting circuits of Pauli rotations $(aI + ibP)/\sqrt{a^2+b^2}$ with integers $a, b$ not both zero, plus equality control `shadow/dual8.json` ($S_8(U_*) = 291329$). By density and continuity, such circuits suffice in principle to witness any strict excess.
  - **Proof**: Must hold for all $k \ge 8$ and all $U \in U(2^k)$; finite-$k$ optima or local Hessian tests do not suffice.

---

## (b) What #2067 Proved / Solved

- **Solved family**: Arbitrary $2^k$-parameter diagonal phase unitaries $D_f = \mathrm{diag}(f(t))_{t \in \{0,1\}^k}$ ($|f(t)|=1$, unrestricted phases) followed by either:
  1. A collective $X$-string rotation $C_\theta = \exp(i\theta X^{\otimes k}/2)$ for any real $\theta$ and $k \ge 5$, or
  2. The permutation $\Pi_L$ complementing odd-weight strings (with $L = L^T = L^{-1}$) for even $k \ge 6$.
- **Exact optima**:
  $$\max_{D_f} S_k(C_\theta D_f) = d_k \cos^2\theta + s_k \sin^2\theta \quad (k \ge 5),$$
  where $d_k = (5^k + 3^k)/2 - (k \bmod 2)$ is the diagonal-only optimum ($d_8 = 198593$, $s_8 = 291329$). For $\Pi_L D_f$ (even $k \ge 6$), the maximum is $s_k$.
- **Equality classification (rigidity)**:
  - For $C_\theta D_f$ ($k \ge 5$): The maximizing diagonals are **exactly** the product of all pairwise CZ gates times one-site $Z$-phases and a global phase ($f_*(t) = i^{|t|}(-i)^{|t|\bmod 2}$ up to local phases).
  - For $\Pi_L D_f$ (even $k \ge 6$): Same diagonal structure with additional freedom of one-site output phases ($g(t) = c_0 \prod_i a_i^{t_i} b_i^{(Lt)_i}$).
- **Proof mechanism & limitations**:
  - Uses Walsh-Hadamard / Fourier analysis on $\{0,1\}^k$ and proves no interference occurs at the final $C_\theta$ layer because distinct $r$ yield distinct $Z$-labels $y = z + r$ while $C_\theta$ preserves $y$.
  - Rigidity for $k \ge 5$ comes from a charging bound where every charging price satisfies $2^{-|s|}/(d-1) < 1/4$ strictly (at $k=4$, $2^{-1}/(3-1)=1/4$ is tight, and dropping a CZ gate still attains $s_4=449$).
  - **Key limitation**: Assumes the post-diagonal layer is strictly collective ($C_\theta$) or $\Pi_L$; it does not cover non-collective post-diagonal unitaries, multi-layer non-diagonal entanglers, or general $U \in U(2^k)$.

---

## (c) What #1833 and #2157 Add, Clarify, or Leave Open

- **#1833 (Proposal & Baseline Notes)**:
  - Supplies `shadow/local.md` and `shadow/verify.py`: proves strict local optimality of $U_*$ modulo local unitaries for all $k \ge 7$ with the sharp transverse quadratic loss.
  - Supplies `shadow/circuits.md`: global bounds for restricted circuit classes, including arbitrary Cliffords interleaved with at most 3 extra Pauli rotations at arbitrary angles.
- **#2157 (Community Audit of #2067, Verdict: Confirmed correct)**:
  - Independently verified #2067's proof line-by-line, replayed all author scripts byte-for-byte, and ran an independent verification suite (`independent_check.py`, 26.27s).
  - Confirmed sharpness of the $k \ge 5$ rigidity threshold: at $k=4$ (`pi/2`), multi-start L-BFGS-B found 12/12 non-product maximizers (e.g., dropping one CZ gate still gives $S_4 = 449$).
  - Ran multi-start analytic-gradient L-BFGS-B over all $2^k$ unrestricted diagonal phases at $k=4,5,6,7$ (`diag`, `pi/2`, `theta=0.7`, and `Pi_L` at $k=4,6$): zero violations, and `non_family = 0` for all $k \ge 5$.
  - Confirmed Haar-random $U \in U(2^4)$ scores $382.09 < 449$, and verified the non-disjoint failure of the quadratic sign rule $(-1)^{|x||s|}$.
- **What remains open**:
  - Unrestricted $U \in U(2^k)$ for $k \ge 8$—specifically any circuit or unitary outside: (i) local neighborhoods of $U_*$, (ii) Cliffords + $\le 3$ Pauli rotations, and (iii) $C_\theta D_f$ / $\Pi_L D_f$.

---

## (d) Assessment of 3 Less-Symmetric Numerical Ansätze for $k=8$ (2 vCPU / 4 GB RAM)

Available Python stack: `numpy 2.2.6`, `scipy 1.15.3`, `mpmath 1.3.0` (`pymanopt`/`torch`/`jax` not installed). At $k=8$ ($2^8 = 256$), we must **not** materialize the $4^8 \times 4^8$ Pauli superoperator ($\sim 34\text{ GB}$); all evaluations should operate on $256 \times 256$ matrices ($\sim 1\text{ MB}$) using factorized single-qubit contractions.

| Ansatz | Structure ($k=8$) | Param Count | Symmetry Breaking vs. #2067 | Compute Cost (2 vCPU / 4 GB RAM) | `mpmath` / `candidate.py` Extraction Plausibility |
|---|---|---|---|---|---|
| **1. Diagonal + Non-Collective Local/Entangling Layers** | $D_{f_2} \left(\bigotimes_{j=1}^8 U_j\right) D_{f_1}$ or $e^{i(\sum_j \theta_j X_j + \sum_{j<\ell} \phi_{j\ell} X_j X_\ell)} D_f$ | ~280 (1 diag + local $SU(2)^{\otimes 8}$) to ~536 (2 diags + local) | Breaks $C_\theta$'s $Z$-label preservation, creating multi-path interference across $Z$-labels while retaining full $2^8=256$ non-Clifford phase freedom | Low memory ($<50\text{ MB}$). 20–50 L-BFGS-B restarts feasible in minutes if analytic gradient is used | **High** if phases settle on rational/algebraic angles; requires Walsh-Hadamard expansion of $D_f$ into $\le 255$ $Z$-rotations for `candidate.py` |
| **2. Asymmetric Brick-Wall Circuit** | $L \in \{2,3,4\}$ layers of alternating even/odd 2-qubit $ZZ(\theta_{j\ell})$ (or $SU(4)$) + site-dependent $SU(2)$ rotations | 72 ($R_y R_z + ZZ$, $L=3$) to 180 (brick-wall $SU(4)$, $L=3$) | Breaks qubit-permutation symmetry, breaks diagonal structure, and exceeds #1833's $\le 3$ extra Pauli rotations limit | Very low memory ($<50\text{ MB}$). Fast gate-level propagation; 50–100 L-BFGS-B restarts feasible in minutes | **Very high**: already parameterized as 1- and 2-qubit Pauli rotations; rational-circle rounding via `mpmath` plugs directly into `candidate.py` |
| **3. Unrestricted $U(256)$ Manifold Optimization** | $U \in U(256)$ via Cayley/QR retraction or $U_0 e^{iH}$ ($H=H^\dagger$), seeded from Haar, $U_*$, and Ansätze 1–2 | $256^2 = 65,536$ real params | Zero symmetry constraints; probes arbitrary non-circuit unitaries far from $U_*$ and $C_\theta D_f$ | Moderate memory ($\sim 20\text{ MB}$ for $m=10$ L-BFGS); heavier per-step cost. 5–20 restarts feasible | **Low–moderate** from raw $256\times 256$ matrix unless optimum has recognizable sparse/algebraic structure to refine in `mpmath` |

**Recommended probing order**: Start with **Ansatz 2** (72–180 params, fastest restarts, direct `candidate.py` compatibility) and **Ansatz 1** (280–536 params, directly breaks #2067's collective-post-layer assumption), then use **Ansatz 3** (unrestricted $U(256)$ L-BFGS with Cayley retraction) to test whether any unconstrained local/global optima exceed $s_8 = 291329$.
