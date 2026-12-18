# PC-090162 (PC-90162): Non-Clifford Middle Unitary for Two-Sided Classical Shadows

> **Note on Problem ID**: The task refers to `PC-090162`; in `OpenRSI-Foundation/physics-commons` issues #1833, #2067, and #2157, the assigned problem number is written `PC-90162` (and `PC-090162` in the #2157 review archive path). Neither `PC-090162` nor `PC-90162` appears in `problems/index.json` or `problems/index.csv` on `main` as of fetch time; the problem specification lives in issue #1833 and its pinned materials repository.

## 1. Exact Problem Statement (Verbatim from Issue #1833 / `statement.md`)

**Title**: `[New problem] Can a non-Clifford middle unitary improve two-sided classical shadows of full-support Pauli strings?`  
**Field**: Quantum information — randomized measurements, classical shadows and many-body correlations

### Statement

Consider the conjecture of Nie, Zhang, Wu and Chen [1, §V]. In each shot on $k$ qubits the measurement circuit consists, in time order, of independent uniform single-qubit Clifford gates at every site, a fixed $k$-qubit unitary $U$, another independent layer of uniform single-qubit Cliffords, then computational-basis readout. The targets are Pauli strings nonidentity at **every** site of this block.

Let $\mathcal P_k=\{I,X,Y,Z\}^{\otimes k}$ be the Hermitian Pauli basis without extra phases, $\mathcal F_k=\{X,Y,Z\}^{\otimes k}$ and $\mathrm{wt}(Q)$ the number of nonidentity factors. Put

$$
 R_U(Q,P)=2^{-k}\operatorname{Tr}(QUPU^\dagger),\qquad
 S_k(U)=\sum_{P\in\mathcal F_k}\sum_{Q\in\mathcal P_k}3^{k-\mathrm{wt}(Q)}R_U(Q,P)^2.
$$

The entries are real. The canonical squared shadow norm for each target is $9^k/S_k(U)$ [1, Appendix E]. Prove or disprove that for every integer $k\ge8$ and every $U\in U(2^k)$,

$$
 S_k(U)\le s_k=
 \begin{cases}
 (3\cdot 5^k+3^k-6)/4,& k\text{ odd},\\
 (3\cdot 5^k-3^k+2)/4,& k\text{ even}.
 \end{cases}
$$

The benchmark is attained by the Clifford circuit $U_*=e^{i\pi X^{\otimes k}/4}e^{i\pi Z^{\otimes k}/4}$. Neither an ancillary system nor a change of the random layers is allowed.

### Best known result (per #1833)

Wu et al. [2] introduced a contractive circuit. Nie et al. [1, v2, October 2026, Theorems 2 and 4, Proposition 7] prove the optimum over Clifford middle gates for all $k$ and report certificates for the entire unitary group through seven qubits ($k \le 7$). Their two-copy relaxation already has slack at seven; they use three copies there. No general resolution as of 16 December 2026.

For review, the proposers' notes give strict local optimality modulo local unitaries for $k\ge7$, with the sharp transverse quadratic loss. They also give global bounds for classes of circuits including arbitrary Cliffords interleaved with at most three extra Pauli rotations at any angles. These results leave the unrestricted optimum open.

### Sources Cited in #1833

1. X. Nie, T. Zhang, Y. Wu and L. Chen, *Exact Clifford Optimality for Two-Sided Locally Randomized Classical Shadows*, [arXiv:2610.04621v2](https://arxiv.org/pdf/2610.04621v2), §§II–V, Eqs. (8), (27), (E1)–(E4) and Appendix E.4.
2. Y. Wu, C. Wang, J. Yao, H. Zhai, Y.-Z. You and P. Zhang, *Contractive Unitary and Classical Shadow Tomography*, [arXiv:2412.01850v1](https://arxiv.org/pdf/2412.01850v1).

---

## 2. Checker / Verifier & Acceptance Criteria

### Acceptance Criteria (#1833, #2067)
- **Disproof**: Requires one qubit count $k \ge 8$ and a certified **strict** excess $S_k(U) > s_k$.
  - Note: Issue #2067 notes label `no-checker` ("This problem has no checking program, so the submission is judged by review: reviewers read and reproduce the written argument, proof or computation").
  - However, #1833 supplies a reference exact rational counterexample checker (`candidate.py`) and equality control (`dual8.json`).
- **Proof**: Must cover all sizes $k \ge 8$ and arbitrary unitaries $U \in U(2^k)$; neither finite-size optima nor local Hessian tests suffice.

### Reference Counterexample Checker (`shadow/candidate.py`)
Pinned at `DelicateNorman/pc-open-questions-20261216@35d54b8c672430cfa514f366c099f01966461c9c`:
- **Input format** (`circuit.json`): `[k, gates]`, where `k >= 1` is an integer and `gates` is a list of `[pauli_word, a, b]` entries:
  - `pauli_word`: string of length `k` over `{'I','X','Y','Z'}`.
  - `a, b`: integers, not both zero, representing the normalized Pauli rotation gate $(aI + i b P)/\sqrt{a^2 + b^2}$.
  - By density and continuity, such rational-amplitude Pauli-rotation circuits suffice in principle to witness any strict excess $S_k(U) > s_k$.
- **Exact evaluation**:
  - Represents each Pauli string $(x, z)$ by two $k$-bit integers.
  - Propagates each full-support input Pauli $P \in \{X, Y, Z\}^{\otimes k}$ ($3^k$ inputs) through the gate list using exact integer arithmetic, tracking unnormalized signed integer amplitudes and dividing by `denom = prod((a*a + b*b) for gate in gates)**2` at the end via `fractions.Fraction`.
  - Verifies unitarity sanity checks: `sum(a*a for a in final.values()) == denom` and `(0,0) not in final`.
  - Computes `S_k(U) = Fraction(total, denom)` and checks `s > optimum(k)` (exit 0 `STRICT COUNTEREXAMPLE` if strictly greater, exit 1 `NO VIOLATION` if $\le s_k$, exit 2 `INVALID` on malformed input).
- **Equality control (`shadow/dual8.json`)**:
  - `[8, [["ZZZZZZZZ",1,1],["XXXXXXXX",1,1]]]`
  - Attains exact equality $S_8(U_*) = s_8 = 291329$ (exit 1, `NO VIOLATION: score 291329; Clifford optimum 291329`).

### Other Pinned Verification Files (`shadow/`)
- `shadow/verify.py`: Exact all-$k$ integer check of the single-axis loss spectrum in `local.md` for $k \ge 7$.

---

## 3. Provenance: URLs, Commit Hashes, and Fetch Timestamps

Fetched read-only on **2026-12-17T21:23:00Z** (UTC):

| Artifact | URL | Commit / ID | Timestamp (UTC) |
|---|---|---|---|
| Issue #1833 (`notes/issue_1833.json`) | https://github.com/OpenRSI-Foundation/physics-commons/issues/1833 | Issue #1833 (2 comments) | Created `2026-12-16T20:11:02Z`, Updated `2026-12-17T01:11:28Z` |
| Issue #2067 (`notes/issue_2067.json`) | https://github.com/OpenRSI-Foundation/physics-commons/issues/2067 | Issue #2067 (3 comments) | Created `2026-12-17T04:03:42Z`, Updated `2026-12-17T15:00:06Z` |
| Issue #2157 (`notes/issue_2157.json`) | https://github.com/OpenRSI-Foundation/physics-commons/issues/2157 | Issue #2157 (2 comments) | Created `2026-12-17T06:27:33Z`, Updated `2026-12-17T15:00:07Z` |
| Repo problem index (`notes/problems_index.json`) | https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/problems/index.json | `main` branch | Fetched `2026-12-17T21:23:00Z` |
| Code search (`notes/search_pc090162.json`) | https://api.github.com/search/code?q=PC-090162+repo:OpenRSI-Foundation/physics-commons | N/A (`[]`) | Fetched `2026-12-17T21:23:00Z` |
| Pinned #1833 materials (`logs/shadow_ref/`) | https://github.com/DelicateNorman/pc-open-questions-20261216/tree/35d54b8c672430cfa514f366c099f01966461c9c/shadow | `35d54b8c672430cfa514f366c099f01966461c9c` | Fetched `2026-12-17T21:24:00Z` |
| Pinned #2067 materials (referenced) | https://github.com/DelicateNorman/pc-90162/tree/c7210b59039a241593bf4609a659d869c5adf838 | `c7210b59039a241593bf4609a659d869c5adf838` | Referenced in #2067 & #2157 |
| Pinned #2157 review archive (referenced) | https://github.com/QingyunQian/OpenProblemHunter/tree/1739c1740c86766a53bb3490bdf2fc370d569889/problems/PC-090162-review-2067 | `1739c1740c86766a53bb3490bdf2fc370d569889` | Referenced in #2157 |
