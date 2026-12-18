"""Bounded initial numerical probes for PC-090162 (k = 8).

Probes:
  1. Ansatz 1 (Asymmetric Brick-Wall): L = 2 and L = 3 layers of per-qubit
     R_y R_z + pairwise ZZ(theta_{j,l}) rotations.
  2. Ansatz 2 (Diagonal + Non-Collective Local Layer): D_{f2} (⊗_j U_j) D_{f1}
     with 256-parameter diagonals D_{f1}, D_{f2} and 3-angle local unitaries
     U_j = R_z R_y R_z.

Uses analytic gradients via backpropagation from eval_shadow(U, k, compute_grad=True)
and scipy.optimize.minimize(method="L-BFGS-B"), with a hard wall-clock cap (< 10 min).
"""

from __future__ import annotations

import json
import os
import time
from typing import Dict, List, Tuple

import numpy as np

from src.eval_shadow import eval_shadow, finite_diff_grad, optimize_lbfgsb

S8_EXACT = 291329


def _ry(theta: float) -> Tuple[np.ndarray, np.ndarray]:
    c = np.cos(0.5 * theta)
    s = np.sin(0.5 * theta)
    G = np.array([[c, -s], [s, c]], dtype=np.complex128)
    dG = 0.5 * np.array([[-s, -c], [c, -s]], dtype=np.complex128)
    return G, dG


def _rz(theta: float) -> Tuple[np.ndarray, np.ndarray]:
    em = np.exp(-0.5j * theta)
    ep = np.exp(0.5j * theta)
    G = np.array([[em, 0.0], [0.0, ep]], dtype=np.complex128)
    dG = np.array([[-0.5j * em, 0.0], [0.0, 0.5j * ep]], dtype=np.complex128)
    return G, dG


def _apply_1q_left(M: np.ndarray, G2: np.ndarray, j: int, k: int) -> np.ndarray:
    """Return (I ⊗ ... ⊗ G2_j ⊗ ... ⊗ I) @ M."""
    N = 1 << k
    L = 1 << j
    R = 1 << (k - 1 - j)
    v = M.reshape(L, 2, R, N)
    out = np.einsum("ab,lbrn->larn", G2, v)
    return out.reshape(N, N)


def _apply_1q_right(M: np.ndarray, G2: np.ndarray, j: int, k: int) -> np.ndarray:
    """Return M @ (I ⊗ ... ⊗ G2_j ⊗ ... ⊗ I)."""
    N = 1 << k
    L = 1 << j
    R = 1 << (k - 1 - j)
    v = M.reshape(N, L, 2, R)
    out = np.einsum("nlbr,ba->nlar", v, G2)
    return out.reshape(N, N)


def _zz_diag(k: int, j1: int, j2: int, theta: float) -> Tuple[np.ndarray, np.ndarray]:
    """Return diagonal of exp(-i theta Z_{j1} Z_{j2} / 2) and its derivative."""
    N = 1 << k
    idx = np.arange(N, dtype=np.int64)
    b1 = (idx >> (k - 1 - j1)) & 1
    b2 = (idx >> (k - 1 - j2)) & 1
    sgn = np.where(b1 == b2, 1.0, -1.0)
    phase = -0.5j * theta * sgn
    diag = np.exp(phase)
    ddiag = (-0.5j * sgn) * diag
    return diag, ddiag


# ---------------------------------------------------------------------------
# Ansatz 1: Asymmetric Brick-Wall (L layers of Ry Rz + pairwise ZZ)
# ---------------------------------------------------------------------------

def brickwall_pairs(k: int, layer: int) -> List[Tuple[int, int]]:
    if layer % 2 == 0:
        return [(j, j + 1) for j in range(0, k - 1, 2)]
    return [(j, (j + 1) % k) for j in range(1, k, 2)]


def brickwall_param_count(k: int, L: int) -> int:
    count = 0
    for l in range(L):
        count += 2 * k + len(brickwall_pairs(k, l))
    return count


def brickwall_unitary_and_grad(theta: np.ndarray, k: int, L: int) -> Tuple[float, np.ndarray]:
    """Evaluate S_k(U(theta)) and exact analytic gradient for Ansatz 1."""
    N = 1 << k
    # Forward pass storing layer unitaries
    # Each layer has: 1q Rz(beta_j), 1q Ry(alpha_j), then ZZ pairs
    stages = []  # list of (kind, info, U_before, U_after)
    U = np.eye(N, dtype=np.complex128)
    p = 0
    for l in range(L):
        # Per-qubit R_y(alpha) R_z(beta): apply R_z then R_y
        for j in range(k):
            alpha = theta[p]
            beta = theta[p + 1]
            p += 2
            Gz, dGz = _rz(beta)
            Gy, dGy = _ry(alpha)
            U_prev = U
            U = _apply_1q_left(U, Gz, j, k)
            stages.append(("1q", (j, Gz, dGz, p - 1), U_prev))
            U_prev2 = U
            U = _apply_1q_left(U, Gy, j, k)
            stages.append(("1q", (j, Gy, dGy, p - 2), U_prev2))
        # Pairwise ZZ
        for j1, j2 in brickwall_pairs(k, l):
            gamma = theta[p]
            p += 1
            diag, ddiag = _zz_diag(k, j1, j2, gamma)
            U_prev = U
            U = diag[:, None] * U
            stages.append(("zz", (diag, ddiag, p - 1), U_prev))

    val, grad_U = eval_shadow(U, k=k, compute_grad=True)

    # Backprop through stages in reverse
    grad_theta = np.zeros_like(theta, dtype=np.float64)
    G_back = grad_U
    for kind, info, U_prev in reversed(stages):
        if kind == "zz":
            diag, ddiag, idx = info
            # U_after = diag[:, None] * U_prev
            dU_dtheta = ddiag[:, None] * U_prev
            grad_theta[idx] += float(np.sum(G_back.conj() * dU_dtheta).real)
            G_back = diag.conj()[:, None] * G_back
        else:
            j, G2, dG2, idx = info
            # U_after = G2_j @ U_prev
            dU_dtheta = _apply_1q_left(U_prev, dG2, j, k)
            grad_theta[idx] += float(np.sum(G_back.conj() * dU_dtheta).real)
            G_back = _apply_1q_left(G_back, G2.conj().T, j, k)

    return val, grad_theta


# ---------------------------------------------------------------------------
# Ansatz 2: D_{f2} (⊗_j U_j) D_{f1}
# ---------------------------------------------------------------------------

def ansatz2_param_count(k: int) -> int:
    N = 1 << k
    return 2 * N + 3 * k


def ansatz2_unitary_and_grad(theta: np.ndarray, k: int) -> Tuple[float, np.ndarray]:
    """Evaluate S_k(U(theta)) and exact analytic gradient for Ansatz 2."""
    N = 1 << k
    phi1 = theta[:N]
    local_angles = theta[N : N + 3 * k].reshape(k, 3)
    phi2 = theta[N + 3 * k :]

    f1 = np.exp(1j * phi1)
    f2 = np.exp(1j * phi2)

    # Build V = ⊗_j (Rz(a_j) Ry(b_j) Rz(c_j))
    V = np.eye(N, dtype=np.complex128)
    gates = []
    for j in range(k):
        a, b, c = local_angles[j]
        G1, dG1 = _rz(c)
        G2, dG2 = _ry(b)
        G3, dG3 = _rz(a)
        Uj = G3 @ G2 @ G1
        dUj_da = dG3 @ G2 @ G1
        dUj_db = G3 @ dG2 @ G1
        dUj_dc = G3 @ G2 @ dG1
        V = _apply_1q_left(V, Uj, j, k)
        gates.append((Uj, dUj_da, dUj_db, dUj_dc))

    # U = diag(f2) @ V @ diag(f1)
    U = (f2[:, None] * V) * f1[None, :]
    val, grad_U = eval_shadow(U, k=k, compute_grad=True)

    grad_theta = np.zeros_like(theta, dtype=np.float64)
    # grad_phi2: dU/dphi2[r] = i * U[r, :] -> Re(sum_c grad_U[r,c]^* * i * U[r,c])
    grad_theta[N + 3 * k :] = -np.sum((grad_U.conj() * U).imag, axis=1)
    # grad_phi1: dU/dphi1[c] = i * U[:, c]
    grad_theta[:N] = -np.sum((grad_U.conj() * U).imag, axis=0)

    # Backprop to V: grad_V = diag(f2)^dag grad_U diag(f1)^dag
    grad_V = (f2.conj()[:, None] * grad_U) * f1.conj()[None, :]

    # For each qubit j, remove Uj from V to get V_without_j, then contract
    for j in range(k):
        Uj, dUj_da, dUj_db, dUj_dc = gates[j]
        V_wo = _apply_1q_left(V, Uj.conj().T, j, k)
        base = N + 3 * j
        for offset, dUj in enumerate([dUj_da, dUj_db, dUj_dc]):
            dV = _apply_1q_left(V_wo, dUj, j, k)
            grad_theta[base + offset] = float(np.sum(grad_V.conj() * dV).real)

    return val, grad_theta


# ---------------------------------------------------------------------------
# Probing driver
# ---------------------------------------------------------------------------

def run_probes(k: int = 8, time_budget_sec: float = 480.0) -> Dict:
    t_start = time.perf_counter()
    rng = np.random.default_rng(20261217)
    N = 1 << k
    pop = np.array([int(i).bit_count() for i in range(N)], dtype=np.int64)
    phi_ustar_z = (np.pi / 4.0) * np.where(pop % 2 == 0, 1.0, -1.0)
    phi_cz = np.pi * (((pop * (pop - 1)) // 2) % 2)

    results: Dict = {
        "k": k,
        "s_k_exact": S8_EXACT,
        "time_budget_sec": time_budget_sec,
        "ansatz1_brickwall": [],
        "ansatz2_diag_local_diag": [],
    }

    def remaining() -> float:
        return time_budget_sec - (time.perf_counter() - t_start)

    # 1. Ansatz 1 (L=2 and L=3)
    for L, maxfun in [(2, 5), (3, 5)]:
        n_params = brickwall_param_count(k, L)
        seeds = []
        # (a) Clifford-like perturbation
        t_cliff = np.full(n_params, np.pi / 2.0) + rng.normal(0.0, 0.1, size=n_params)
        seeds.append(("clifford_perturb", t_cliff))
        # (b) CZ + 1q Hadamard-like perturbation
        t_cz = np.zeros(n_params)
        p = 0
        for l in range(L):
            for _ in range(k):
                t_cz[p] = np.pi / 2.0 + rng.normal(0.0, 0.1)
                t_cz[p + 1] = rng.normal(0.0, 0.1)
                p += 2
            for _ in brickwall_pairs(k, l):
                t_cz[p] = np.pi / 2.0 + rng.normal(0.0, 0.1)
                p += 1
        seeds.append(("cz_1q_perturb", t_cz))
        if L == 2:
            # (c) Random
            seeds.append(("random", rng.uniform(-np.pi, np.pi, size=n_params)))

        for seed_name, theta0 in seeds:
            if remaining() < 25.0:
                break
            t0 = time.perf_counter()
            res = optimize_lbfgsb(
                lambda th: brickwall_unitary_and_grad(th, k=k, L=L),
                theta0,
                maxiter=maxfun,
                maxfun=maxfun,
            )
            dt = time.perf_counter() - t0
            best_val = float(-res.fun)
            entry = {
                "L": L,
                "n_params": n_params,
                "seed": seed_name,
                "best_S8": best_val,
                "margin_vs_291329": best_val - S8_EXACT,
                "nfev": int(res.nfev),
                "runtime_sec": round(dt, 3),
                "best_theta": [float(x) for x in res.x],
            }
            results["ansatz1_brickwall"].append(entry)
            print(
                f"[Ansatz1 L={L} {seed_name}] S8={best_val:.4f}, "
                f"margin={best_val - S8_EXACT:+.4f}, nfev={res.nfev}, dt={dt:.2f}s",
                flush=True,
            )

    # 2. Ansatz 2 (536 params)
    n_a2 = ansatz2_param_count(k)
    a2_seeds = []
    # (a) U_* Z-diag + H^{\otimes k} + small f2
    th_a = np.zeros(n_a2)
    th_a[:N] = phi_ustar_z + rng.normal(0.0, 0.1, size=N)
    for j in range(k):
        th_a[N + 3 * j + 1] = np.pi / 2.0 + rng.normal(0.0, 0.05)  # Ry(pi/2)
    th_a[N + 3 * k :] = rng.normal(0.0, 0.1, size=N)
    a2_seeds.append(("ustar_diag_perturb", th_a))

    # (b) All-to-all CZ diag + H^{\otimes k} + small f2
    th_b = np.zeros(n_a2)
    th_b[:N] = phi_cz + rng.normal(0.0, 0.1, size=N)
    for j in range(k):
        th_b[N + 3 * j + 1] = np.pi / 2.0 + rng.normal(0.0, 0.05)
    th_b[N + 3 * k :] = rng.normal(0.0, 0.1, size=N)
    a2_seeds.append(("cz_diag_perturb", th_b))

    # (c) Random
    a2_seeds.append(("random", rng.uniform(-np.pi, np.pi, size=n_a2)))

    for seed_name, theta0 in a2_seeds:
        if remaining() < 25.0:
            break
        t0 = time.perf_counter()
        res = optimize_lbfgsb(
            lambda th: ansatz2_unitary_and_grad(th, k=k),
            theta0,
            maxiter=4,
            maxfun=4,
        )
        dt = time.perf_counter() - t0
        best_val = float(-res.fun)
        entry = {
            "n_params": n_a2,
            "seed": seed_name,
            "best_S8": best_val,
            "margin_vs_291329": best_val - S8_EXACT,
            "nfev": int(res.nfev),
            "runtime_sec": round(dt, 3),
            "best_theta": [float(x) for x in res.x],
        }
        results["ansatz2_diag_local_diag"].append(entry)
        print(
            f"[Ansatz2 {seed_name}] S8={best_val:.4f}, "
            f"margin={best_val - S8_EXACT:+.4f}, nfev={res.nfev}, dt={dt:.2f}s",
            flush=True,
        )

    results["total_runtime_sec"] = round(time.perf_counter() - t_start, 3)
    return results


if __name__ == "__main__":
    out = run_probes(k=8, time_budget_sec=480.0)
    os.makedirs("results", exist_ok=True)
    out_path = os.path.join("results", "initial_probe_k8.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['total_runtime_sec']}s")
