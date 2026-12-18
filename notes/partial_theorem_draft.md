# Partial-Result Proof Draft for PC-090162: Middle-Hadamard Bounds, Exact $k \ge 5$ Local Optimality, and 1-Parameter Interpolation

**Problem**: PC-090162 (`#1833`, building on `#2067` / `#2157`)  
**Status**: Self-contained partial-result proof package + independent exact verification (`src/verify_partial_theorems.py`, `results/verify_partial_theorems.json`)  
**Date**: 2026-12-18

---

## 0. Notation and Preliminaries

Let $k \ge 1$ be the number of qubits and $N = 2^k$. Denote by $\mathcal{P}_k = \{I, X, Y, Z\}^{\otimes k}$ the unsigned Hermitian Pauli strings and by $\mathcal{F}_k = \{X, Y, Z\}^{\otimes k}$ the full-support Pauli strings. In symplectic coordinates, each $P \in \mathcal{P}_k$ is written uniquely as $P(a, b) = i^{a\cdot b} X^a Z^b$ for $a, b \in \{0,1\}^k$, with Pauli weight $\mathrm{wt}(P) = |a \lor b|$ (Hamming weight of bitwise OR). Full-support strings satisfy $a \lor b = \mathbf{1}$ (equivalently $b|_{\bar{a}} = \mathbf{1}_{\bar{a}}$, where $\bar{a} = \mathbf{1} \oplus a$ denotes the complement).

For any unitary $U \in U(2^k)$, the two-sided classical shadow score is
$$R_U(Q, P) = 2^{-k} \operatorname{Tr}(Q U P U^\dagger) \in \mathbb{R}, \qquad S_k(U) = \sum_{P \in \mathcal{F}_k} \sum_{Q \in \mathcal{P}_k} 3^{k - \mathrm{wt}(Q)} R_U(Q, P)^2.$$
Note that $S_k(V_L U V_R) = S_k(U)$ for all single-qubit product unitaries $V_L, V_R \in U(2)^{\otimes k}$. The Clifford benchmark is
$$s_k = \begin{cases} (3\cdot 5^k + 3^k - 6)/4, & k \text{ odd}, \\ (3\cdot 5^k - 3^k + 2)/4, & k \text{ even}, \end{cases}$$
attained by $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$. Let $D_{\mathrm{CZ}} = \prod_{1 \le i < j \le k} \mathrm{CZ}_{ij} = \mathrm{diag}(f_{\mathrm{CZ}}(t))_{t \in \{0,1\}^k}$ with $f_{\mathrm{CZ}}(t) = (-1)^{\binom{|t|}{2}}$, and define $U_{\mathrm{CZH}} := D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$.

For any diagonal phase unitary $D_f = \mathrm{diag}(f(t))$ ($|f(t)| = 1$), define the shift autocorrelation, its normalized Walsh-Hadamard transform, power spectrum, and character mean:
$$h_{f, a}(t) := f(t)\overline{f(t \oplus a)}, \qquad \widehat{h}_{f, a}(r) := 2^{-k} \sum_{t \in \{0,1\}^k} (-1)^{r\cdot t} h_{f, a}(t),$$
$$p_f(a, r) := |\widehat{h}_{f, a}(r)|^2, \qquad H_f(a, u) := \sum_{r \in \{0,1\}^k} (-1)^{u\cdot r} p_f(a, r) = 2^{-k} \sum_{t \in \{0,1\}^k} f(t)\overline{f(t\oplus a)}\,\overline{f(t\oplus u)}f(t\oplus a\oplus u).$$
By Parseval, $\sum_r p_f(a, r) = 1$, so $p_f(a, \cdot)$ is a probability distribution on $\{0,1\}^k$. Moreover $H_f(a, u) = H_f(u, a) \in [-1, 1]$, $H_f(\emptyset, u) = H_f(a, \emptyset) = 1$, and for disjoint $a, u \in \{0,1\}^k$ ($a \land u = 0$), writing $f = f_{\mathrm{CZ}} g$ yields the exact quadratic sign rule (verified directly from $\binom{|t\oplus a\oplus u|}{2} - \binom{|t\oplus a|}{2} - \binom{|t\oplus u|}{2} + \binom{|t|}{2} \equiv |a|\cdot |u| \pmod 2$ for disjoint $a, u$):
$$H_{f_{\mathrm{CZ}} g}(a, u) = (-1)^{|a|\cdot |u|} H_g(a, u) \qquad (a \land u = 0). \tag{0.1}$$

### Lemma 0 (Exact Local-Clifford Equivalence of $U_{\mathrm{CZH}}$ and $U_*$)
For every $k \ge 1$, $U_{\mathrm{CZH}} = D_{\mathrm{CZ}} H^{\otimes k} D_{\mathrm{CZ}}$ lies in the symmetric single-qubit Clifford orbit of $U_*$: there exist single-qubit Cliffords $L_k, R_k$ and a global phase $e^{i\phi_k}$ such that $U_{\mathrm{CZH}} = e^{i\phi_k} L_k^{\otimes k} U_* R_k^{\otimes k}$.

*Proof*. Conjugate the Pauli generators $X_j, Z_j$ ($j \in \{1, \dots, k\}$). Using $D_{\mathrm{CZ}} Z_j D_{\mathrm{CZ}} = Z_j$ and $D_{\mathrm{CZ}} X_j D_{\mathrm{CZ}} = X_j Z_{\bar{j}}$:
- $U_{\mathrm{CZH}} Z_j U_{\mathrm{CZH}}^\dagger = D_{\mathrm{CZ}} X_j D_{\mathrm{CZ}} = X_j Z_{\bar{j}}$.
- $U_{\mathrm{CZH}} X_j U_{\mathrm{CZH}}^\dagger = D_{\mathrm{CZ}} (Z_j X_{\bar{j}}) D_{\mathrm{CZ}} = Z_j \prod_{m \ne j} (X_m Z_{\bar{m}})$, which equals $(-1)^{(k-2)/2} I_j X_{\bar{j}}$ for even $k$ and $\pm Z_j Y_{\bar{j}}$ for odd $k$ (since $Z_j$ appears $k$ times total and each $Z_\ell$, $\ell \ne j$, appears $k - 2$ times).

Meanwhile, for $U_* = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$:
- Even $k$: $U_* Z_j U_*^\dagger = Y_j X_{\bar{j}}$, $U_* X_j U_*^\dagger = Y_j Z_{\bar{j}}$, $U_* Y_j U_*^\dagger = -I_j Y_{\bar{j}}$. Choosing $L_k: (X,Y,Z)\mapsto(+Y,-X,+Z)$ ($S$ gate) and $R_k: (X,Y,Z)\mapsto(-Y,-Z,+X)$ matches all generator images up to global phase.
- Odd $k$: $U_* Z_j U_*^\dagger = Y_j X_{\bar{j}}$, $U_* Y_j U_*^\dagger = -X_j Z_{\bar{j}}$, $U_* X_j U_*^\dagger = \pm Z_j Y_{\bar{j}}$. Choosing $L_k = I$ and $R_k: (X,Y,Z)\mapsto(+X,-Z,+Y)$ ($k \equiv 1 \bmod 4$) or $(-X,+Z,+Y)$ ($k \equiv 3 \bmod 4$) matches all generator images identically. By uniqueness of Clifford unitaries from their Pauli conjugation action, $U_{\mathrm{CZH}} = e^{i\phi_k} L_k^{\otimes k} U_* R_k^{\otimes k}$. $\square$

---

## 1. Theorem 1: One-Sided Middle-Hadamard Bound and Rigidity

### Lemma 1.1 (Zero-Interference Transfer Identity for $D_{f_2} H^{\otimes k} D_{f_1}$)
For any $f_1, f_2 : \{0,1\}^k \to U(1)$, let $U = D_{f_2} H^{\otimes k} D_{f_1}$. Then for every $P(a, b) \in \mathcal{F}_k$ and $Q(x, z) \in \mathcal{P}_k$,
$$R_U\big(Q(x, z), P(a, b)\big)^2 = p_{f_1}(a, b \oplus x)\, p_{f_2}(x, a \oplus z), \tag{1.1}$$
and consequently
$$S_k(D_{f_2} H^{\otimes k} D_{f_1}) = \sum_{a, x \in \{0,1\}^k} A_{f_1}(a, x)\, B_{f_2}(x, a) = \sum_{\substack{a \land u = 0 \\ x \land w = 0}} 2^{|a|-|x|-|w|} (-1)^{|u| + u\cdot x + w\cdot a} H_{f_1}(a, u)\, H_{f_2}(x, w), \tag{1.2}$$
where
$$A_{f_1}(a, x) := 2^{|a|-k} \sum_{u \subseteq \bar{a}} (-1)^{|u| + u\cdot x} H_{f_1}(a, u) = \Pr_{r \sim p_{f_1}(a,\cdot)}[r|_{\bar{a}} = \bar{x}|_{\bar{a}}],$$
$$B_{f_2}(x, a) := \sum_{w \subseteq \bar{x}} 2^{|\bar{x}| - |w|} (-1)^{w\cdot a} H_{f_2}(x, w) = \sum_{s \in \{0,1\}^k} 3^{|\{j \notin x : s_j = a_j\}|} p_{f_2}(x, s).$$

*Proof*. Conjugate $X^a Z^b$ step by step:
1. $D_{f_1} X^a Z^b D_{f_1}^\dagger = \mathrm{diag}(h_{f_1,a}) X^a Z^b = \sum_r \widehat{h}_{f_1,a}(r) Z^r X^a Z^b$.
2. Applying $H^{\otimes k}$ sends $Z^r X^a Z^b \mapsto X^r Z^a X^b = (-1)^{a\cdot b} X^{b\oplus r} Z^a$ (using $X^r Z^a = (-1)^{r\cdot a} Z^a X^r$ and $Z^a X^{r\oplus b} = (-1)^{a\cdot(r\oplus b)} X^{r\oplus b} Z^a$).
3. Substituting $x = b \oplus r$ (uniquely fixing $r = b \oplus x$) and conjugating by $D_{f_2}$ yields
   $$U X^a Z^b U^\dagger = (-1)^{a\cdot b} \sum_{x \in \{0,1\}^k} \widehat{h}_{f_1,a}(b \oplus x) \sum_{s \in \{0,1\}^k} \widehat{h}_{f_2,x}(s) (-1)^{s\cdot x} X^x Z^{a \oplus s}.$$
Since $(x, z) = (x, a \oplus s)$ uniquely determines both $r = b \oplus x$ and $s = a \oplus z$, no two terms share the same Pauli $Q(x, z)$, proving (1.1). Summing (1.1) over $b$ with $b|_{\bar{a}} = \mathbf{1}_{\bar{a}}$ gives $A_{f_1}(a, x)$; summing $3^{k - |x \lor z|} p_{f_2}(x, a\oplus z)$ over $z$ and writing $3^{\mathbf{1}_{s_j = a_j}} = 2 + (-1)^{s_j \oplus a_j}$ for $j \notin x$ yields $B_{f_2}(x, a)$ and (1.2). $\square$

### Theorem 1 (One-Sided Middle-Hadamard Global Optimum and Rigidity)
For every integer $k \ge 1$ and every diagonal phase unitary $D_{f_1} = \mathrm{diag}(f_1(t))$ ($|f_1(t)| = 1$),
$$S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \le s_k, \tag{1.3}$$
with equality attained by $f_1 = f_{\mathrm{CZ}}$. Moreover, the complete rigidity and charging profile is:
- **$k \in \{1, 2\}$ (identically constant / non-rigid)**: $S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \equiv s_k$ is identically constant in $f_1$ ($s_1 = 3$, $s_2 = 17$).
- **$k = 3$ (strictly rigid)**: Equality holds if and only if $f_1(t) = c_0\, f_{\mathrm{CZ}}(t) \prod_{j=1}^k a_j^{t_j}$ ($c_0, a_j \in U(1)$), with termwise non-positivity (charging price $0$).
- **$k = 4$ (bound holds, tight charging price $1$, non-rigid)**: $S_4(D_{\mathrm{CZ}} H^{\otimes 4} D_{f_1}) \le 449 = s_4$ holds with tight charging price $1$ (the residual budget factor vanishes at $|u| = 1$), and equality is also attained by non-product $g$ (e.g., dropping any single $\mathrm{CZ}_{ij}$ gate from $D_{\mathrm{CZ}}$ still yields $S_4 = 449 = s_4$).
- **All $k \ge 5$ (strictly rigid, charging price $\le 1/2$)**: Equality holds if and only if $f_1(t) = c_0\, f_{\mathrm{CZ}}(t) \prod_{j=1}^k a_j^{t_j}$ for constants $c_0, a_1, \dots, a_k \in U(1)$ (i.e., $D_{f_1}$ equals $D_{\mathrm{CZ}}$ up to 1-qubit $Z$-phases and a global phase), with charging price $0$ for odd $k \ge 5$ and charging price $\le 1/2$ for all even $k \ge 6$.

*Proof*. Fix $f_2 = f_{\mathrm{CZ}}$. By (0.1), $H_{f_{\mathrm{CZ}}}(x, w) = (-1)^{|x|\cdot |w|}$ for $w \subseteq \bar{x}$, so
$$B_{f_{\mathrm{CZ}}}(x, a) = \prod_{j \notin x} \big(2 + (-1)^{a_j + |x|}\big) = \begin{cases} 3^{|\bar{x} \cap \bar{a}|}, & |x| \text{ even}, \\ 3^{|\bar{x} \cap a|}, & |x| \text{ odd}. \end{cases}$$
Substituting into (1.2) expresses $S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) = \sum_{a \land u = 0} C_1(a, u) H_{f_1}(a, u)$, where
$$C_1(a, u) = 2^{|a| - k - 1} (-1)^{|u|} \sum_{x \in \{0,1\}^k} (-1)^{u\cdot x} \Big[ (1 + (-1)^{|x|}) 3^{|\bar{x}\cap\bar{a}|} + (1 - (-1)^{|x|}) 3^{|\bar{x}\cap a|} \Big].$$
Partitioning the $k$ coordinates into the three disjoint sets $a$, $u$, and $v = \overline{a \cup u}$, each of the four sums factorizes site-by-site:
1. $\sum_x (-1)^{u\cdot x} 3^{|\bar{x}\cap\bar{a}|} = 2^{|a|} 2^{|u|} 4^{|v|} = 4^k 2^{-|a|-|u|}$,
2. $\sum_x (-1)^{|x| + u\cdot x} 3^{|\bar{x}\cap\bar{a}|} = 0^{|a|} 4^{|u|} 2^{|v|} = \mathbf{1}_{a=\emptyset}\, 2^{k+|u|}$,
3. $\sum_x (-1)^{u\cdot x} 3^{|\bar{x}\cap a|} = 4^{|a|} 0^{|u|} 2^{|v|} = \mathbf{1}_{u=\emptyset}\, 2^{k+|a|}$,
4. $-\sum_x (-1)^{|x| + u\cdot x} 3^{|\bar{x}\cap a|} = -2^{|a|} 2^{|u|} 0^{|v|} = -\mathbf{1}_{u=\bar{a}}\, 2^k$.

Multiplying by $2^{|a|-k-1}(-1)^{|u|}$ yields the exact coefficient formula:
$$C_1(a, u) = (-1)^{|u|} 2^{k-1-|u|} + \mathbf{1}_{a=\emptyset}(-1)^{|u|} 2^{|u|-1} + \mathbf{1}_{u=\emptyset}\, 2^{2|a|-1} - \mathbf{1}_{u=\bar{a}}(-1)^{|u|} 2^{|a|-1}. \tag{1.4}$$
In particular, whenever $a \ne \emptyset$ and $u \ne \emptyset$:
$$C_1(a, u) = \begin{cases} (-1)^{|u|} 2^{k-1-|u|}, & u \subsetneq \bar{a}, \\ 0, & u = \bar{a}. \end{cases} \tag{1.5}$$
For $k \in \{1, 2\}$, no nonempty disjoint pair $(a, u)$ satisfies $u \subsetneq \bar{a}$, so all $f_1$-dependent terms vanish and $S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) \equiv S_k(U_{\mathrm{CZH}}) = s_k$ identically.

Now assume $k \ge 3$. Write $f_1 = f_{\mathrm{CZ}} g$ and $D(a, u) := 1 - H_g(a, u) \in [0, 2]$ (symmetric: $D(a, u) = D(u, a)$). Using $S_k(U_{\mathrm{CZH}}) = s_k$ (Lemma 0) and $H_{f_1}(\emptyset, u) = H_{f_1}(a, \emptyset) = 1$, the deficit $\Delta_k(g) := S_k(D_{\mathrm{CZ}} H^{\otimes k} D_{f_1}) - s_k$ equals
$$\Delta_k(g) = \sum_{\substack{u \ne \emptyset,\, a \ne \emptyset \\ a \subsetneq \bar{u}}} (-1)^{|u|} 2^{k-1-|u|} \big(H_{f_1}(a, u) - H_{f_{\mathrm{CZ}}}(a, u)\big). \tag{1.6}$$
Recall the Fourier identity $\sum_{a \subseteq \bar{u}} H_{f_1}(a, u) = \sum_r \big(\sum_{a \subseteq \bar{u}} (-1)^{a\cdot r}\big) p_{f_1}(u, r) = 2^{k-|u|} \Pr_{r \sim p_{f_1}(u,\cdot)}[r|_{\bar{u}} = 0]$. Subtracting $a = \emptyset$ and $a = \bar{u}$ gives
$$\sum_{\emptyset \ne a \subsetneq \bar{u}} H_{f_1}(a, u) = 2^{k-|u|} \Pr_u[r|_{\bar{u}} = 0] - 1 - H_{f_1}(\bar{u}, u). \tag{1.7}$$

**Case 1: $k \ge 3$ odd.**
- For even $|u|$ ($2 \le |u| \le k-2$), $H_{f_{\mathrm{CZ}}}(a, u) = 1$, so $H_{f_1}(a, u) - H_{f_{\mathrm{CZ}}}(a, u) = -D(a, u) \le 0$.
- For odd $|u|$ ($1 \le |u| \le k-2$), $|\bar{u}| = k - |u|$ is even, so $H_{f_{\mathrm{CZ}}}(\bar{u}, u) = +1$, $H_{f_1}(\bar{u}, u) = 1 - D(\bar{u}, u)$, and $\Pr_{f_{\mathrm{CZ}}}[r|_{\bar{u}} = 0] = 0$. By (1.7),
  $$-2^{k-1-|u|} \sum_{\emptyset \ne a \subsetneq \bar{u}} \big(H_{f_1}(a, u) - H_{f_{\mathrm{CZ}}}(a, u)\big) = -2^{k-1-|u|}\Big(2^{k-|u|}\Pr_u[r|_{\bar{u}} = 0] + D(\bar{u}, u)\Big) \le 0.$$
Hence every single term in $\Delta_k(g)$ is non-positive, proving $\Delta_k(g) \le 0$ termwise with zero charging:
$$\Delta_k(g) = -\sum_{\substack{|u|\text{ even} \\ 2 \le |u| \le k-2}} 2^{k-1-|u|} \sum_{\emptyset \ne a \subsetneq \bar{u}} D(a, u) - \sum_{\substack{|u|\text{ odd} \\ 1 \le |u| \le k-2}} 2^{k-1-|u|} \Big(2^{k-|u|}\Pr_u[r|_{\bar{u}}=0] + D(\bar{u}, u)\Big) \le 0. \tag{1.8}$$

**Case 2: $k \ge 4$ even.**
- For even $|u|$ ($2 \le |u| \le k-2$), the contribution is again $-2^{k-1-|u|} \sum_{\emptyset \ne a \subsetneq \bar{u}} D(a, u) \le 0$.
- For odd $|u|$ ($1 \le |u| \le k-3$), $d := |\bar{u}| = k - |u| \ge 3$ is odd, so $H_{f_{\mathrm{CZ}}}(\bar{u}, u) = -1$ and $H_{f_1}(\bar{u}, u) = -H_g(\bar{u}, u) = D(\bar{u}, u) - 1$. Let $Z := |r|_{\bar{u}}| \in \{0, \dots, d\}$ for $r \sim p_{f_1}(u, \cdot)$. Then $H_{f_1}(\bar{u}, u) = \mathbb{E}[(-1)^Z]$, so $D(\bar{u}, u) = 2\Pr[Z\text{ even}]$. Since $d$ is odd, $Z = d$ is odd, whence
  $$D(\bar{u}, u) - 2^d \Pr[Z = 0] = 2\Pr[0 < Z < d,\ Z\text{ even}] - (2^d - 2)\Pr[Z = 0] \le 2\Pr[0 < Z < d] - (2^d - 2)\Pr[Z = 0]. \tag{1.9}$$
- For every weight-2 pair $p \subseteq \bar{u}$, $D(p, u) = 1 - \mathbb{E}[(-1)^{p\cdot r}] = 2\Pr[p\cdot r = 1]$. Summing over all $\binom{d}{2}$ pairs $p \subseteq \bar{u}$ counts pairs of bits in $r|_{\bar{u}}$ that differ:
  $$\sum_{\substack{|p|=2 \\ p \subseteq \bar{u}}} D(p, u) = 2\,\mathbb{E}[Z(d - Z)] \ge 2(d - 1)\Pr[0 < Z < d]. \tag{1.10}$$
  Since $D(p, u) = D(u, p)$ and $u \subsetneq \bar{p}$ (as $d \ge 3$), each $D(u, p)$ appears in the $|p|=2$ negative sum of $\Delta_k(g)$ with available budget $2^{k-3}$. Combining (1.9) and (1.10) gives
  $$\Delta_k(g) \le -\sum_{\substack{|p|=2 \\ \emptyset \ne u \subsetneq \bar{p},\ |u|\text{ odd}}} \left(2^{k-3} - \frac{2^{k-1-|u|}}{k-|u|-1}\right) D(u, p) - \sum_{\substack{|u|\text{ odd} \\ 1 \le |u| \le k-3}} 2^{k-1-|u|}(2^{k-|u|}-2)\Pr_u[r|_{\bar{u}}=0] - \text{(other } D \ge 0\text{)}. \tag{1.11}$$
  Check the residual budget factor $1 - \frac{4}{2^{|u|}(k - |u| - 1)}$:
  - At $k = 4$ ($|u| = 1$): $1 - \frac{4}{2\cdot 2} = 0$, proving $\Delta_4(g) \le 0$ (non-strict on $D(u, p)$).
  - For all even $k \ge 6$: if $|u| = 1$, $\frac{4}{2(k-2)} \le \frac{1}{2} < 1$; if $|u| \ge 3$, $k - |u| - 1 \ge 2$ and $2^{|u|} \ge 8$, so $\frac{4}{2^{|u|}(k-|u|-1)} \le \frac{1}{4} < 1$. Thus every coefficient in (1.11) is strictly negative!

**Equality / Rigidity Proof ($k = 3$ and all $k \ge 5$)**:
Whenever $\Delta_k(g) = 0$ (for $k = 3$ via (1.8) where $\bar{e}_i$ has weight 2; for odd $k \ge 5$ via (1.8); and for even $k \ge 6$ via (1.11)), we must have BOTH:
(i) $D(e_i, p) = 0$ (i.e., $H_g(e_i, p) = 1$) for every $i \in [k]$ and every weight-2 $p \subseteq \bar{e}_i$, and
(ii) $\Pr_{r \sim p_{f_1}(e_i, \cdot)}[r|_{\bar{e}_i} = 0] = 0$ for every $i \in [k]$.

Normalize $g(0) = 1$ by dividing by $c_0 = g(0)$ and put $\delta_i(t) := g(t \oplus e_i)/g(t) \in U(1)$. From $H_g(e_i, p) = 2^{-k} \sum_t \overline{\delta_i(t)}\delta_i(t\oplus p) = 1$ and $|\overline{\delta_i(t)}\delta_i(t\oplus p)| = 1$, we get $\delta_i(t \oplus p) = \delta_i(t)$ for all $t$ and all weight-2 $p$ with $p_i = 0$. Since weight-2 strings generate the even-weight subgroup of $\{0,1\}^{\bar{i}}$ (as $k - 1 \ge 2$), $\delta_i(t)$ on $\{t : t_i = 0\}$ takes only two values: $a_i$ when $|t|$ is even, and $b_i$ when $|t|$ is odd. Comparing the two paths $0 \to e_i \to e_i \oplus e_j$ and $0 \to e_j \to e_i \oplus e_j$ gives $a_i b_j = a_j b_i$, so $\omega := b_i / a_i \in U(1)$ is independent of $i$. Inducting on $|t|$ yields
$$g(t) = \omega^{\lfloor |t|/2 \rfloor} \prod_{j=1}^k a_j^{t_j} = u^{|t|\bmod 2} \prod_{j=1}^k \tilde{a}_j^{t_j},$$
where $u = \omega^{-1/2} \in U(1)$ and $\tilde{a}_j = a_j \omega^{1/2}$ (using $\lfloor |t|/2 \rfloor = \frac{1}{2}(|t| - (|t|\bmod 2))$). Finally, for $f_1 = f_{\mathrm{CZ}} g$ and any $i \in [k]$,
$$h_{f_1, e_i}(t) = (-1)^{\bar{e}_i \cdot t}\, \tilde{a}_i^{2t_i - 1}\, \big(\operatorname{Re}(u) - i \operatorname{Im}(u)(-1)^{|t|}\big) = \operatorname{Re}(u)\tilde{a}_i^{2t_i - 1}(-1)^{\bar{e}_i\cdot t} - i\operatorname{Im}(u)\tilde{a}_i^{2t_i - 1}(-1)^{t_i}.$$
The first term is supported entirely on $r|_{\bar{e}_i} = \mathbf{1}_{\bar{e}_i} \ne 0$, while the second depends only on $t_i$ and is supported entirely on $r|_{\bar{e}_i} = 0$. By Parseval on $t_i$, $\Pr_{e_i}[r|_{\bar{e}_i} = 0] = (\operatorname{Im} u)^2$. Condition (ii) forces $\operatorname{Im}(u) = 0$, hence $u = \pm 1$; absorbing $u^{|t|\bmod 2} = \prod_j u^{t_j}$ into $\tilde{a}_j$ yields $g(t) = c_0 \prod_{j=1}^k (u \tilde{a}_j)^{t_j}$. $\square$

---

## 2. Theorem 2: Exact Diagonal Pauli Hessian and Strict Local Optimality for All $k \ge 5$

### Theorem 2 (Exact Riemannian Hessian Spectrum at $U_*$ and $U_{\mathrm{CZH}}$)
Let $U$ be any Clifford unitary in the local-Clifford orbit of $U_*$ (including $U_*$ and $U_{\mathrm{CZH}}$ by Lemma 0), and parameterize $U(t) = e^{itH} U$ with Hermitian $H = \sum_{K \in \mathcal{P}_k} h_K K$ ($h_K \in \mathbb{R}$). Then:
1. **Exact diagonalization**: The Riemannian Hessian of $S_k$ at $U$ is strictly diagonal in the Pauli basis $\mathcal{P}_k$:
   $$\left.\frac{d^2}{dt^2} S_k(e^{itH} U)\right|_{t=0} = \sum_{K \in \mathcal{P}_k} \lambda_K h_K^2, \qquad \lambda_K = 8 \sum_{\substack{P \in \mathcal{F}_k \\ \{K, Q_P\} = 0}} \Big(3^{k - \mathrm{wt}(K Q_P)} - 3^{k - \mathrm{wt}(Q_P)}\Big), \tag{2.1}$$
   where $Q_P = \pm U P U^\dagger \in \mathcal{P}_k$ is the unsigned Clifford image of $P$. (In the Riemannian metric $\langle H, H\rangle = \operatorname{Tr}(H^2) = 2^k \sum_K h_K^2$, the normalized eigenvalues are $\mu_K = \lambda_K / 2^k$.)
2. **Gauge kernel**: The $6k + 1$ gauge directions $K \in \{I^{\otimes k}\} \cup \{K : \mathrm{wt}(K)=1\} \cup \{Q_P : \mathrm{wt}(P)=1\}$ (for $k \ge 3$) satisfy $\lambda_K = 0$.
3. **Strict local optimality for all $k \ge 5$**: For every integer $k \ge 5$, all $4^k - (6k+1)$ transverse Pauli directions satisfy $\lambda_K < 0$ strictly (zero flat or positive transverse modes), sharpening `#1833`'s $k \ge 7$ analytic threshold down to the exact $k = 5$ rigidity boundary. *(Hybrid proof/verification structure: the bulk regime $M := \max(n_I,n_X,n_Y,n_Z) \le k - 4$, $k \ge 11$ is proved algebraically; the $146$ non-gauge boundary families for $d = k - M \in \{0, 1, 2, 3\}$ ($k \ge 5$) and the finite base $5 \le k \le 10$ ($M \le k - 4$) are certified by exact integer/rational arithmetic in `src/verify_partial_theorems.py`.)*
4. **Sharpness at $k = 4$**: At $k = 4$, besides the 25 gauge zero modes, there are **exactly 18 flat transverse modes** ($\lambda_K = 0$) and 213 strictly negative modes. At $U_*$, the 18 flat transverse modes are precisely the three permutation orbits of count-types $(n_I, n_X, n_Y, n_Z) \in \{(2,2,0,0), (2,0,0,2), (0,2,0,2)\}$ (the 6 weight-2 $XX$ pairs, 6 weight-2 $ZZ$ pairs, and 6 weight-4 $XXZZ$ strings).
5. **Exact soft mode for even $k \ge 8$**: At $U_*$ for even $k$, the global mode $K = Y^{\otimes k}$ has exact eigenvalue $\lambda_{Y^{\otimes k}} = -8(3^k - 1)$ ($\mu_{Y^{\otimes k}} = -8((3/2)^k - 2^{-k})$), which is the unique softest transverse mode for all even $k \ge 8$ (whereas at $k = 6$ the softest mode is $(4,1,0,1)$ with $\lambda = -3712$, softer than $\lambda_{Y^{\otimes 6}} = -5824$).

*Proof*.
**Part 1 (Diagonalization)**: Expand $A_P(t) = e^{itH} Q_P e^{-itH} = Q_P + it[H, Q_P] - \frac{t^2}{2}[H,[H,Q_P]] + O(t^3)$ (the sign $\pm 1$ squares out).
- For $Q = Q_P$: $2^{-k}\operatorname{Tr}(Q_P [H, Q_P]) = 0$. For any $K, K' \in \mathcal{P}_k$, if $\{K, Q_P\} = 0$ and $\{K', Q_P\} = 0$, then $[K, Q_P] = 2 K Q_P$ and $2^{-k}\operatorname{Tr}(Q_P [K, [K', Q_P]]) = 2^{-k}\operatorname{Tr}([Q_P, K][K', Q_P]) = 4 \cdot 2^{-k}\operatorname{Tr}(K K') = 4\delta_{K, K'}$ (and $0$ if either commutes with $Q_P$). Thus $(2^{-k}\operatorname{Tr}(Q_P A_P(t)))^2 = (1 - 2t^2 \sum_{\{K, Q_P\}=0} h_K^2)^2 + O(t^3) = 1 - 4t^2 \sum_{\{K, Q_P\}=0} h_K^2 + O(t^3)$.
- For $Q \ne Q_P$: $2^{-k}\operatorname{Tr}(Q [K, Q_P])$ is nonzero iff $\{K, Q_P\} = 0$ and $K$ equals the unique unsigned Pauli $Q \cdot Q_P$ (giving $\pm 2i$). Hence $(2^{-k}\operatorname{Tr}(Q A_P(t)))^2 = 4t^2 h_{Q\cdot Q_P}^2 \mathbf{1}_{\{Q, Q_P\}=0} + O(t^3)$.

Summing over $Q \in \mathcal{P}_k$ weighted by $3^{k-\mathrm{wt}(Q)}$ and over $P \in \mathcal{F}_k$ removes all cross terms $h_K h_{K'}$ ($K \ne K'$) and gives $\left.\frac{d^2}{dt^2} S_k\right|_{t=0} = \sum_K \lambda_K h_K^2$ with (2.1).

**Part 2 (Gauge kernel)**: Left/right 1-qubit unitaries leave $S_k$ invariant, so their generators ($I^{\otimes k}$, weight-1 $K$, and $Q_P$ for weight-1 $P$) all have $\lambda_K = 0$. For $k \ge 3$, $U_*$ maps weight-1 Paulis to weight $k-1 \ge 2$ or $k$, so the left and right sets are disjoint, giving $1 + 3k + 3k = 6k + 1$ gauge zero modes.

**Part 3 (Closed-form count representation at $U_*$ and proof of $\lambda_K < 0$ for all $k \ge 5$)**:
By permutation symmetry of $U_*$, $\lambda_K$ depends only on the Pauli count-tuple $(n_I, n_X, n_Y, n_Z)$ of $K$ ($n_I + n_X + n_Y + n_Z = k$). Applying $e^{i\pi Z^{\otimes k}/4}$ then $e^{i\pi X^{\otimes k}/4}$ to $P \in \mathcal{F}_k$ partitions the image $\mathcal{Q}_k = \{Q_P : P \in \mathcal{F}_k\}$ into four disjoint parity-constrained product sets:
1. $Q \in \{X, Y, Z\}^{\otimes k}$: $n_X + n_Y$ even, $n_Y + n_Z$ even;
2. $Q \in \{I, Y, Z\}^{\otimes k}$: $n_I + n_Z$ even, $n_Y + n_Z$ odd;
3. $Q \in \{I, X, Y\}^{\otimes k}$: $n_X + n_Y$ odd, $n_Y$ even;
4. $Q \in \{I, X, Z\}^{\otimes k}$: $n_I + n_Z$ odd, $n_Z$ odd.

Imposing each parity condition by $\frac{1 \pm (-1)^{\dots}}{2}$ and $\mathbf{1}_{\{K, Q\}=0} = \frac{1 - (-1)^{\mathrm{ac}(K,Q)}}{2}$ reduces (2.1) exactly (factor $8/8 = 1$) to a 52-monomial sum $\lambda_K(n_I, n_X, n_Y, n_Z) = L_0 + T_I + T_X + T_Y + T_Z + T_0$:
- **Leading term $L_0$** (5 monomials):
  $$L_0 = 5^k \left(-3 + \left(\frac{3}{5}\right)^{n_I} + \left(\frac{3}{5}\right)^{n_X} + \left(\frac{3}{5}\right)^{n_Y} + \left(\frac{3}{5}\right)^{n_Z}\right).$$
- **Single-slot base-5 terms $T_I, T_X, T_Y, T_Z$** (6 monomials each):
  - $T_I = 2\cdot 5^{n_I}(\mathbf{1}_{n_X\text{ odd}} 3^{n_Y+n_Z} + \mathbf{1}_{n_Y\text{ odd}} 3^{n_X+n_Z} + \mathbf{1}_{n_Z\text{ odd}} 3^{n_X+n_Y}) \le 2\cdot 5^{n_I} 3^{k-n_I}$,
  - $T_X = -2\mathbf{1}_{n_I+n_Y+n_Z\text{ even}} 5^{n_X} 3^{n_Y+n_Z} + 2\cdot 3^{n_I} 5^{n_X}(\mathbf{1}_{n_Z\text{ even}} 3^{n_Z} - \mathbf{1}_{n_Y\text{ even}} 3^{n_Y}) \le 2\cdot 5^{n_X} 3^{k-n_X}$,
  - $T_Y \le 4\cdot 5^{n_Y} 3^{k-n_Y}$ and $T_Z \le 4\cdot 5^{n_Z} 3^{k-n_Z}$ (by triangle inequality on their paired sign terms).
- **Base-$\le 3$ remainder $T_0$** (23 monomials, sum of absolute coefficients $= 27$): $|T_0| \le 27\cdot 3^k$.

Now let $M := \max(n_I, n_X, n_Y, n_Z)$ and split into three exhaustive regimes:
- **Regime A (Bulk interior: $k \ge 11$ and $M \le k - 4$)**:
  On the polytope $\mathcal{S} = \{n_r \ge 0,\ \sum_r n_r = k,\ n_r \le k - 4\}$, both $x \mapsto (3/5)^x$ and $x \mapsto (5/3)^x$ are convex, hence maximized at the extreme point $(k-4, 4, 0, 0)$. Therefore:
  $$L_0 \le 5^k \left(-3 + 2 + \left(\frac{3}{5}\right)^4 + \left(\frac{3}{5}\right)^{k-4}\right) = 5^k \left(-\frac{544}{625} + \left(\frac{3}{5}\right)^{k-4}\right),$$
  $$T_I + T_X + T_Y + T_Z + T_0 \le 4\sum_r 5^{n_r} 3^{k-n_r} + 27\cdot 3^k \le 5^k\left(\frac{324}{625} + \left(4\left(\frac{5}{3}\right)^4 + 35\right)\left(\frac{3}{5}\right)^k\right).$$
  Adding the two bounds gives, for all $k \ge 11$ and $M \le k - 4$:
  $$\frac{\lambda_K}{5^k} \le -\frac{44}{125} + \frac{5960}{81}\left(\frac{3}{5}\right)^k \le -\frac{44}{125} + \frac{5960}{81}\left(\frac{3}{5}\right)^{11} \approx -0.08505 < 0.$$
- **Regime B (Boundary families: $k \ge 5$ and $M = k - d$ with $d \in \{0, 1, 2, 3\}$)**:
  Fixing the dominant slot $r \in \{I, X, Y, Z\}$, the three remaining counts $(a, b, c)$ with $a + b + c = d \le 3$, and the parity of $k$ yields $2 \times 4 \times (1 + 3 + 6 + 10) = 160$ symbolic families ($14$ gauge zero modes and $146$ non-gauge families). In each family, $\lambda_K(k) = C_5\cdot 5^k + C_3\cdot 3^k + C_1$ with exact rational coefficients $(C_5, C_3, C_1)$. Exact rational verification (`src/verify_partial_theorems.py`) establishes that across all $146$ non-gauge families:
  - $145$ families satisfy $C_5 < 0$ and $|C_5| 5^{k_{\min}} > \max(0, C_3) 3^{k_{\min}} + \max(0, C_1)$ at $k_{\min} = 5$ (odd) / $6$ (even), hence $\lambda_K(k) < 0$ for all $k \ge k_{\min}$ (since $5^k$ grows strictly faster than $3^k$ and $1$).
  - The sole remaining family with $C_5 = 0$ is $K = Y^{\otimes k}$ for even $k$, where $(C_5, C_3, C_1) = (0, -8, +8)$, i.e., $\lambda_{Y^{\otimes k}} = -8(3^k - 1) < 0$ for all even $k \ge 2$.
- **Regime C (Finite base $5 \le k \le 10$ and $M \le k - 4$)**:
  Verified exhaustively over all $\binom{k+3}{3} \le 286$ count-types in exact integer arithmetic (`src/verify_partial_theorems.py`), with zero nonnegative transverse eigenvalues.

**Part 4 ($k = 4$ sharpness)**: At even $k$, evaluating the three boundary families yields exact formulas sharing the common factor $(5^{k-2} - 3^{k-1} + 2)$:
$$\lambda_{(k-2,2,0,0)} = \lambda_{(k-2,0,0,2)} = -16\,(5^{k-2} - 3^{k-1} + 2), \qquad \lambda_{(0,k-2,0,2)} = -18\,(5^{k-2} - 3^{k-1} + 2),$$
all three of which vanish at $k = 4$ ($25 - 27 + 2 = 0$, producing $6 + 6 + 6 = 18$ flat transverse modes) and are strictly negative for all even $k \ge 6$. $\square$

---

## 3. Proposition 3: Exact 1-Parameter Interpolation $U(\theta) = D_{\mathrm{CZ}} R_y(\theta)^{\otimes k} D_{\mathrm{CZ}}$

### Proposition 3
For every integer $k \ge 1$ and real $\theta \in [0, \pi]$, let $U(\theta) = D_{\mathrm{CZ}} \big(\bigotimes_{j=1}^k R_y(\theta)\big) D_{\mathrm{CZ}}$ and $u = \cos(2\theta) = \cos^2\theta - \sin^2\theta \in [-1, 1]$. Then $S_k(U(\theta)) = \frac{1}{4} P_k(u)$, where
$$P_k(u) = \begin{cases}
2\cdot 5^k + 3^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - (1+4u)^k, & k \text{ even}, \\
2\cdot 5^k + 3^k - 4 + 2(2-u)^k + (4-u)^k - (4+u)^k + 2(1+2u)^k - 2(1-2u)^k - (1+4u)^k, & k \text{ odd}.
\end{cases} \tag{3.1}$$
Moreover:
- For **$k = 1$**, $P_1(u) \equiv 12$, so $S_1(U(\theta)) \equiv 3 = s_1$ is identically constant (since $D_{\mathrm{CZ}} = I$ and $R_y(\theta)$ is local).
- For **every $k \ge 2$**, $P_k'(u) < 0$ on $(-1, 1]$, with $P_2'(-1) = 0$ at the $u = -1$ endpoint ($\theta = \pi/2$) and $P_k'(u) < 0$ on all of $[-1, 1]$ for all $k \ge 3$. Consequently, for every $k \ge 2$, $S_k(U(\theta))$ is strictly increasing on $[0, \pi/2]$ and strictly decreasing on $[\pi/2, \pi]$, attaining its **unique global maximum $s_k$ at $\theta = \pi/2$** ($u = -1$) and minimum $3^k$ at $\theta \in \{0, \pi\}$ ($u = 1$).

*Proof*.
**Derivation of (3.1)**: For $P \in \mathcal{F}_k$, let $a \subseteq [k]$ be the set of $\{X, Y\}$-sites ($Z$ on $\bar{a}$). Inner $D_{\mathrm{CZ}}$ sends $P$ to a single Pauli $\tilde{P}$ with:
- $|a|$ odd: $\{X, Y\}$ unchanged on $a$ ($r$ $Y$'s, $x = |a|-r$ $X$'s) and $I$ on $\bar{a}$ ($k - |a|$ $I$'s).
- $|a|$ even: $X \leftrightarrow Y$ on $a$ ($r$ $Y$'s, $x = |a|-r$ $X$'s) and $Z$ on $\bar{a}$ ($z = k - |a|$ $Z$'s).

Applying $R_y(\theta)^{\otimes k}$ fixes $I, Y$ and sends $X \mapsto \cos\theta\, X - \sin\theta\, Z$, $Z \mapsto \cos\theta\, Z + \sin\theta\, X$, producing mutually orthogonal Paulis with squared-amplitude weights $c = \cos^2\theta$ and $s = \sin^2\theta$. Outer Clifford $D_{\mathrm{CZ}}$ preserves orthogonality (zero interference!), flipping $Z \leftrightarrow I$ on all $\{I, Z\}$-sites iff the branch's $\{X, Y\}$-count $m$ is odd:
- $|a|$ odd: with $u_x$ of the $x$ $X$-sites staying $X$ ($m = r + u_x$), the final $3^{k - \mathrm{wt}(Q)}$ weight is $3^{k-|a|}$ ($m$ even) or $3^{x - u_x}$ ($m$ odd).
- $|a|$ even: with $u_x$ of the $x$ $X$-sites staying $X$ and $v_z$ of the $z$ $Z$-sites turning to $X$ ($m = r + u_x + v_z$), the final weight is $1$ ($m$ even) or $3^{k-m}$ ($m$ odd).

Replacing $\mathbf{1}_{m\text{ even/odd}} = \frac{1 \pm (-1)^m}{2}$, applying the binomial theorem to each nested sum, and substituting $c = \frac{1+u}{2}$, $s = \frac{1-u}{2}$ directly yields (3.1).

**Monotonicity proof ($k \ge 2$)**: Put $m := k - 1 \ge 1$ and $Q_m(u) := \frac{1}{k} P_k'(u)$.
- **Even $k \ge 2$ ($m \ge 1$ odd)**:
  $$Q_m(u) = -(4-u)^m - (4+u)^m + 4(1+2u)^m - 4(1+4u)^m.$$
  - If $u \in [0, 1]$: $1 + 4u \ge 1 + 2u > 0 \implies 4(1+2u)^m - 4(1+4u)^m \le 0$, so $Q_m(u) \le -(4-u)^m - (4+u)^m < 0$.
  - If $u = -v$ with $v \in (0, 1]$: since $m$ is odd, $Q_m(-v) = -(4+v)^m - (4-v)^m + 4(1-2v)^m + 4(4v-1)^m$.
    - For $v \in (0, 1/4]$: $4v-1 \le 0$ and $1-2v < 1$, so $4(1-2v)^m + 4(4v-1)^m < 4 < 2\cdot 4^m \le (4+v)^m + (4-v)^m$.
    - For $v \in (1/4, 1/2]$: $0 \le 1-2v < 1/2$ and $0 < 4v-1 \le 1$, so $4(1-2v)^m + 4(4v-1)^m < 6 < 8 \le 2\cdot 4^m \le (4+v)^m + (4-v)^m$.
    - For $v \in (1/2, 1]$: $1-2v < 0 \implies 4(1-2v)^m < 0$. At $m = 1$ ($k = 2$), direct evaluation gives $Q_1(-v) = -8(1-v) < 0$ for all $v < 1$ (and $Q_1(-1) = 0$). For all odd $m \ge 3$, since $\frac{4v-1}{4+v}$ increases on $[1/2, 1]$ to $\frac{3}{5}$, we have $4(4v-1)^m \le 4(\frac{3}{5})^m (4+v)^m \le \frac{108}{125}(4+v)^m < (4+v)^m$, whence $Q_m(-v) < -(4-v)^m < 0$.
- **Odd $k \ge 3$ ($m \ge 2$ even)**:
  $$Q_m(u) = -2(2-u)^m - (4-u)^m - (4+u)^m + 4(1+2u)^m + 4(1-2u)^m - 4(1+4u)^m.$$
  - At $m = 2$ ($k = 3$): expanding gives $Q_2(u) = -12(3u^2 + 2u + 3) < 0$ for all $u \in \mathbb{R}$.
  - For all even $m \ge 4$: $(1+2u)^m + (1-2u)^m$ is convex and even on $[-1, 1]$, hence bounded above by its endpoint value $3^m + 1$. Meanwhile $(4-u)^m + (4+u)^m \ge 2\cdot 4^m$ by convexity. Since $4(3^m + 1) \le 4(\frac{3}{4})^4 4^m + 4 = \frac{81}{64} 4^m + 4 < 2\cdot 4^m$ (as $\frac{47}{64}\cdot 4^m \ge 188 > 4$), and $-2(2-u)^m - 4(1+4u)^m \le 0$, we obtain $Q_m(u) < 0$ for all $u \in [-1, 1]$. $\square$

---

## 4. Remark 4: Two-Sided Bilinear Reduction $D_{f_2} H^{\otimes k} D_{f_1}$, Empirical Evidence, and Proof Obstruction (Analytically Open)

> **Status**: The joint two-sided bound $S_k(D_{f_2} H^{\otimes k} D_{f_1}) \le s_k$ remains **open analytically**; the results below establish the exact $O(k\cdot 4^k)$ reduction, empirical verification up to $k = 8$, and the obstruction to naive decoupling.

1. **Exact $O(k\cdot 4^k)$ evaluation & analytic gradient**: By Lemma 1.1 (Eq. (1.2)), $S_k(D_{f_2} H^{\otimes k} D_{f_1})$ and its exact gradient $\nabla_{\phi_1, \phi_2} S_k$ evaluate via $2^k$-batched Walsh-Hadamard butterflies in $O(k\cdot 4^k)$ time (`0.058s` value, `0.115s` value+grad at $k = 8$ single-threaded, matching general `eval_shadow` to $6.6 \times 10^{-15}$ relative error).
2. **Converged multi-start L-BFGS-B screening (`results/uczh_neon_analysis.json`)**: Across `cz_perturb`, asymmetric degree-3/4 phase polynomials (`CCZ`/`C3Z` + noise), and uniform random starts over all $2\cdot 2^k$ phases:
   - $k = 4$ (16 starts): `best = 449.000000`, `13/16` hit $s_4 = 449$, **0 violations**.
   - $k = 5$ (16 starts): `best = 2403.000000`, `11/16` hit $s_5 = 2403$, **0 violations** (sub-optimal basin: `2291`).
   - $k = 6$ (16 starts): `best = 11537.000000`, `13/16` hit $s_6 = 11537$, **0 violations** (sub-optimal basins: `11113, 11009, 10481`).
   - $k = 8$ (18 starts, `55.65s`): `best = 291329.000000`, `16/18` hit $s_8 = 291329$, **0 violations** (sub-optimal basins: `279793, 279065`).
3. **Why the joint two-sided bound resists naive decoupling / AM-GM**:
   - **Indefinite bilinear kernel**: Writing $S(f_1, f_2) := S_k(D_{f_2} H^{\otimes k} D_{f_1})$, the symmetric AM-GM inequality $S(f_1, f_2) \le \frac{1}{2}(S(f_1, f_1) + S(f_2, f_2))$ is **false** on $\sim 50\%$ of random phase pairs (`111/200` violations at $k=4$, `109/200` at $k=5$, `93/200` at $k=6$), and even $S(f_1, f_2) \le \max(S(f_1, f_1), S(f_2, f_2))$ fails on $\sim 15\%$ of random pairs (`26–34/200`).
   - **Loose row-wise decoupling**: Replacing $p_{f_1}(a, \cdot)$ in (1.2) by an unconstrained probability distribution over $y = x|_{\bar{a}}$ gives $\sum_a \max_y \sum_{x|_{\bar{a}}=y} B_{f_{\mathrm{CZ}}}(x, a) = 5^k$ (for all $k \ge 4$), which exceeds $s_k \approx \frac{3}{4}\cdot 5^k$ by a factor of $\frac{4}{3}$ because it ignores the symmetry $H_{f_1}(a, u) = H_{f_1}(u, a)$.
   - Consequently, while Theorem 1 resolves the one-sided slices cleanly as a direct generalization of `#2067` (and termwise for all odd $k$), proving the joint two-sided conjecture $\max_{f_1, f_2} S_k(D_{f_2} H^{\otimes k} D_{f_1}) = s_k$ will require a genuine bilinear charging bound or SDP relaxation coupling the two $H_f$-polytopes.
