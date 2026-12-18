"""Converged landscape screening for PC-090162 at k = 6 and k = 8.

Screens:
  - k = 6 (full L-BFGS-B convergence, maxiter=150):
      * Ansatz 2: D_{f2} (⊗_j U_j) D_{f1} (15 restarts)
      * Ansatz 3: V_out * exp(i theta X^{⊗k}/2) * D_f (12 restarts)
      * Ansatz 4: exp(i alpha P_1 / 2) exp(i beta P_2 / 2) D_f (12 restarts)
  - k = 8:
      * Ansatz 2: 1 converged run (maxiter=60, maxfun=65) seeded from best k=6 motif / CZ+1q.

Logs all results to results/screen_converged.json.
"""

from __future__ import annotations

import json
import os
import time
from typing import Dict, List, Tuple

import numpy as np

from src.eval_shadow import eval_shadow, finite_diff_grad, optimize_lbfgsb
from src.probe_ansatze import (
    _apply_1q_left,
    _ry,
    _rz,
    _zz_diag,
    ansatz2_param_count,
    ansatz2_unitary_and_grad,
)

EXACT_SK = {6: 11537, 8: 291329}
EXACT_DK = {6: 8177, 8: 198593}


def _pauli_matrix(label: str) -> Tuple[np.ndarray, np.ndarray]:
    """Return (perm, phase) for a k-qubit Pauli string P over {I, X, Y, Z}.

    P |c> = phase[c] |c ^ perm>.
    """
    k = len(label)
    N = 1 << k
    perm = 0
    phase = np.ones(N, dtype=np.complex128)
    idx = np.arange(N, dtype=np.int64)
    for j, ch in enumerate(label):
        bit = k - 1 - j
        b = (idx >> bit) & 1
        if ch == "I":
            pass
        elif ch == "Z":
            phase *= np.where(b == 0, 1.0, -1.0)
        elif ch == "X":
            perm |= 1 << bit
        elif ch == "Y":
            perm |= 1 << bit
            # Y|0> = i|1>, Y|1> = -i|0>
            phase *= np.where(b == 0, 1j, -1j)
        else:
            raise ValueError(f"Invalid Pauli char: {ch}")
    return perm, phase


def _apply_pauli_rot_left(
    M: np.ndarray, perm: int, phase: np.ndarray, theta: float
) -> Tuple[np.ndarray, np.ndarray]:
    """Apply exp(i * theta * P / 2) = cos(theta/2) I + i sin(theta/2) P on the left.

    Returns (G @ M, (dG/dtheta) @ M).
    """
    c = np.cos(0.5 * theta)
    s = np.sin(0.5 * theta)
    N = M.shape[0]
    idx = np.arange(N, dtype=np.int64)
    # (P M)[r, :] = phase[r ^ perm] * M[r ^ perm, :]
    # Wait: P |col> = phase[col] |col ^ perm>, so <row | P | col> = phase[col] delta_{row, col ^ perm}.
    # Thus (P M)[row, :] = phase[row ^ perm] * M[row ^ perm, :].
    PM = phase[idx ^ perm, None] * M[idx ^ perm, :]
    out = c * M + 1j * s * PM
    dout = -0.5 * s * M + 0.5j * c * PM
    return out, dout


# ---------------------------------------------------------------------------
# Ansatz 3: V_out * exp(i * theta * X^{otimes k} / 2) * D_f
# ---------------------------------------------------------------------------

def ansatz3_param_count(k: int) -> int:
    # D_f (N) + theta (1) + V_out:
    # V_out = [even ZZ pairs (k//2)] + [1q Ry,Rz (2k)] + [odd ZZ pairs (k//2)]
    N = 1 << k
    n_zz = 2 * (k // 2)
    return N + 1 + n_zz + 2 * k


def ansatz3_unitary_and_grad(theta: np.ndarray, k: int) -> Tuple[float, np.ndarray]:
    """Evaluate S_k(U(theta)) and exact analytic gradient for Ansatz 3."""
    N = 1 << k
    phi = theta[:N]
    th_x = float(theta[N])
    v_params = theta[N + 1 :]

    even_pairs = [(j, j + 1) for j in range(0, k - 1, 2)]
    odd_pairs = [(j, (j + 1) % k) for j in range(1, k, 2)]
    n_even = len(even_pairs)
    n_odd = len(odd_pairs)

    # 1. D_f
    f = np.exp(1j * phi)
    U = np.diag(f)

    # 2. C_{th_x} = exp(i * th_x * X^{otimes k} / 2)
    perm_x = N - 1
    phase_x = np.ones(N, dtype=np.complex128)
    U_before_cx = U
    U, dU_dthx = _apply_pauli_rot_left(U, perm_x, phase_x, th_x)

    # 3. V_out: even ZZ -> 1q Ry Rz -> odd ZZ (equals I when all v_params == 0)
    stages = []
    p = 0
    for j1, j2 in even_pairs:
        diag, ddiag = _zz_diag(k, j1, j2, float(v_params[p]))
        stages.append(("zz", (diag, ddiag, N + 1 + p), U))
        U = diag[:, None] * U
        p += 1

    for j in range(k):
        a = float(v_params[p])
        b = float(v_params[p + 1])
        Gz, dGz = _rz(b)
        Gy, dGy = _ry(a)
        stages.append(("1q", (j, Gz, dGz, N + 1 + p + 1), U))
        U = _apply_1q_left(U, Gz, j, k)
        stages.append(("1q", (j, Gy, dGy, N + 1 + p), U))
        U = _apply_1q_left(U, Gy, j, k)
        p += 2

    for j1, j2 in odd_pairs:
        diag, ddiag = _zz_diag(k, j1, j2, float(v_params[p]))
        stages.append(("zz", (diag, ddiag, N + 1 + p), U))
        U = diag[:, None] * U
        p += 1

    val, grad_U = eval_shadow(U, k=k, compute_grad=True)

    grad_theta = np.zeros_like(theta, dtype=np.float64)
    G_back = grad_U

    # Backprop V_out
    for kind, info, U_prev in reversed(stages):
        if kind == "zz":
            diag, ddiag, idx = info
            dU = ddiag[:, None] * U_prev
            grad_theta[idx] += float(np.sum(G_back.conj() * dU).real)
            G_back = diag.conj()[:, None] * G_back
        else:
            j, G2, dG2, idx = info
            dU = _apply_1q_left(U_prev, dG2, j, k)
            grad_theta[idx] += float(np.sum(G_back.conj() * dU).real)
            G_back = _apply_1q_left(G_back, G2.conj().T, j, k)

    # Backprop C_{th_x}
    grad_theta[N] = float(np.sum(G_back.conj() * dU_dthx).real)
    # Apply C_{th_x}^dag = C_{-th_x} to G_back
    G_back, _ = _apply_pauli_rot_left(G_back, perm_x, phase_x, -th_x)

    # Backprop D_f: U_before_cx = diag(f), so dU/dphi[c] = i * f[c] * e_c e_c^T
    grad_theta[:N] = -(G_back.conj().diagonal() * f).imag

    return val, grad_theta


# ---------------------------------------------------------------------------
# Ansatz 4: exp(i * alpha * P1 / 2) * exp(i * beta * P2 / 2) * D_f
# ---------------------------------------------------------------------------

def ansatz4_unitary_and_grad(
    theta: np.ndarray, k: int, p1_str: str, p2_str: str
) -> Tuple[float, np.ndarray]:
    """Evaluate S_k(U(theta)) and exact analytic gradient for Ansatz 4."""
    N = 1 << k
    phi = theta[:N]
    alpha = float(theta[N])
    beta = float(theta[N + 1])

    f = np.exp(1j * phi)
    U = np.diag(f)

    perm2, phase2 = _pauli_matrix(p2_str)
    perm1, phase1 = _pauli_matrix(p1_str)

    U1, dU_dbeta = _apply_pauli_rot_left(U, perm2, phase2, beta)
    U2, dU_dalpha = _apply_pauli_rot_left(U1, perm1, phase1, alpha)

    val, grad_U = eval_shadow(U2, k=k, compute_grad=True)

    grad_theta = np.zeros_like(theta, dtype=np.float64)
    grad_theta[N] = float(np.sum(grad_U.conj() * dU_dalpha).real)
    G_back, _ = _apply_pauli_rot_left(grad_U, perm1, phase1, -alpha)

    grad_theta[N + 1] = float(np.sum(G_back.conj() * dU_dbeta).real)
    G_back, _ = _apply_pauli_rot_left(G_back, perm2, phase2, -beta)

    grad_theta[:N] = -(G_back.conj().diagonal() * f).imag
    return val, grad_theta


# ---------------------------------------------------------------------------
# Screening Driver
# ---------------------------------------------------------------------------

def _record_run(
    name: str,
    seed_name: str,
    k: int,
    start_val: float,
    res,
    dt: float,
    extra: Dict | None = None,
) -> Dict:
    final_val = float(-res.fun)
    dk = EXACT_DK[k]
    sk = EXACT_SK[k]
    entry = {
        "ansatz": name,
        "seed": seed_name,
        "k": k,
        "start_Sk": round(start_val, 6),
        "final_Sk": round(final_val, 6),
        "delta_vs_dk": round(final_val - dk, 6),
        "delta_vs_sk": round(final_val - sk, 6),
        "nfev": int(res.nfev),
        "nit": int(res.nit),
        "converged": bool(res.success),
        "status": int(res.status),
        "message": str(res.message),
        "runtime_sec": round(dt, 3),
    }
    if extra:
        entry.update(extra)
    print(
        f"[{name} k={k} {seed_name}] start={start_val:.2f} -> final={final_val:.4f} "
        f"(vs d_k: {final_val - dk:+.2f}, vs s_k: {final_val - sk:+.2f}), "
        f"nfev={res.nfev}, nit={res.nit}, conv={res.success}, dt={dt:.2f}s",
        flush=True,
    )
    return entry


def main() -> None:
    t_total_start = time.perf_counter()
    rng = np.random.default_rng(2026121702)

    out: Dict = {
        "k6": {"d_6": EXACT_DK[6], "s_6": EXACT_SK[6], "ansatz2": [], "ansatz3": [], "ansatz4": []},
        "k8": {"d_8": EXACT_DK[8], "s_8": EXACT_SK[8], "ansatz2": []},
    }

    # --- k = 6 Screening ---
    k = 6
    N6 = 1 << k
    pop6 = np.array([int(i).bit_count() for i in range(N6)], dtype=np.int64)
    phi6_ustar = (np.pi / 4.0) * np.where(pop6 % 2 == 0, 1.0, -1.0)
    phi6_cz = np.pi * (((pop6 * (pop6 - 1)) // 2) % 2)

    # 1) Ansatz 2 at k=6: 15 restarts
    n_a2_6 = ansatz2_param_count(k)
    best_a2_k6_val = -1.0
    best_a2_k6_theta = None

    for i in range(15):
        th = np.zeros(n_a2_6)
        if i < 5:
            seed_name = f"cz_rand1q_{i}"
            th[:N6] = phi6_cz + rng.normal(0.0, 0.05, size=N6)
            th[N6 : N6 + 3 * k] = rng.uniform(-np.pi, np.pi, size=3 * k)
            th[N6 + 3 * k :] = rng.normal(0.0, 0.05, size=N6)
        elif i < 10:
            seed_name = f"ustar_inspired_{i-5}"
            th[:N6] = phi6_ustar + rng.normal(0.0, 0.1, size=N6)
            for j in range(k):
                th[N6 + 3 * j + 1] = np.pi / 2.0 + rng.normal(0.0, 0.15)
            th[N6 + 3 * k :] = phi6_cz + rng.normal(0.0, 0.1, size=N6) if i % 2 == 1 else rng.normal(0.0, 0.1, size=N6)
        else:
            seed_name = f"random_{i-10}"
            th = rng.uniform(-np.pi, np.pi, size=n_a2_6)

        start_val, _ = ansatz2_unitary_and_grad(th, k=k)
        t0 = time.perf_counter()
        res = optimize_lbfgsb(lambda x: ansatz2_unitary_and_grad(x, k=k), th, maxiter=150)
        dt = time.perf_counter() - t0
        entry = _record_run("Ansatz2", seed_name, k, start_val, res, dt)
        out["k6"]["ansatz2"].append(entry)
        if -res.fun > best_a2_k6_val:
            best_a2_k6_val = float(-res.fun)
            best_a2_k6_theta = res.x.copy()

    # 2) Ansatz 3 at k=6: 12 restarts
    n_a3_6 = ansatz3_param_count(k)
    for i in range(12):
        th = np.zeros(n_a3_6)
        if i < 4:
            seed_name = f"ustar_perturb_{i}"
            th[:N6] = phi6_ustar + rng.normal(0.0, 0.05, size=N6)
            th[N6] = np.pi / 2.0 + rng.normal(0.0, 0.05)
            th[N6 + 1 :] = rng.normal(0.0, 0.05, size=n_a3_6 - N6 - 1)
        elif i < 8:
            seed_name = f"cz_theta_perturb_{i-4}"
            th[:N6] = phi6_cz + rng.normal(0.0, 0.1, size=N6)
            th[N6] = rng.uniform(0.2, np.pi - 0.2)
            th[N6 + 1 :] = rng.normal(0.0, 0.2, size=n_a3_6 - N6 - 1)
        else:
            seed_name = f"random_{i-8}"
            th = rng.uniform(-np.pi, np.pi, size=n_a3_6)

        start_val, _ = ansatz3_unitary_and_grad(th, k=k)
        t0 = time.perf_counter()
        res = optimize_lbfgsb(lambda x: ansatz3_unitary_and_grad(x, k=k), th, maxiter=150)
        dt = time.perf_counter() - t0
        entry = _record_run("Ansatz3", seed_name, k, start_val, res, dt)
        out["k6"]["ansatz3"].append(entry)

    # 3) Ansatz 4 at k=6: 12 restarts across 3 non-commuting (P1, P2) pairs
    pauli_pairs = [
        ("XXXXXX", "YXXXXX"),  # anti-commuting full-weight
        ("XXXXXX", "YZZXXX"),  # anti-commuting full-weight (3 sites)
        ("XXXXXX", "YXXXXI"),  # anti-commuting full + weight-5
    ]
    n_a4_6 = N6 + 2
    for p_idx, (p1, p2) in enumerate(pauli_pairs):
        for r_idx in range(4):
            th = np.zeros(n_a4_6)
            if r_idx == 0:
                seed_name = f"{p1}_{p2}_ustar"
                th[:N6] = phi6_ustar + rng.normal(0.0, 0.05, size=N6)
                th[N6] = np.pi / 2.0 + rng.normal(0.0, 0.05)
                th[N6 + 1] = rng.normal(0.0, 0.1)
            elif r_idx == 1:
                seed_name = f"{p1}_{p2}_cz_mid"
                th[:N6] = phi6_cz + rng.normal(0.0, 0.05, size=N6)
                th[N6] = np.pi / 3.0
                th[N6 + 1] = np.pi / 4.0
            else:
                seed_name = f"{p1}_{p2}_rand_{r_idx-2}"
                th = rng.uniform(-np.pi, np.pi, size=n_a4_6)

            start_val, _ = ansatz4_unitary_and_grad(th, k=k, p1_str=p1, p2_str=p2)
            t0 = time.perf_counter()
            res = optimize_lbfgsb(
                lambda x, a=p1, b=p2: ansatz4_unitary_and_grad(x, k=k, p1_str=a, p2_str=b),
                th,
                maxiter=150,
            )
            dt = time.perf_counter() - t0
            entry = _record_run(
                "Ansatz4", seed_name, k, start_val, res, dt, extra={"P1": p1, "P2": p2}
            )
            out["k6"]["ansatz4"].append(entry)

    # --- k = 8 Converged Ansatz 2 Run ---
    k8 = 8
    N8 = 1 << k8
    pop8 = np.array([int(i).bit_count() for i in range(N8)], dtype=np.int64)
    phi8_cz = np.pi * (((pop8 * (pop8 - 1)) // 2) % 2)
    n_a2_8 = ansatz2_param_count(k8)

    # Seed from best k=6 local U_j motif (replicated) + all-to-all CZ diagonal + small f2
    th8 = np.zeros(n_a2_8)
    th8[:N8] = phi8_cz + rng.normal(0.0, 0.03, size=N8)
    if best_a2_k6_theta is not None:
        local6 = best_a2_k6_theta[N6 : N6 + 3 * 6].reshape(6, 3)
        for j in range(k8):
            th8[N8 + 3 * j : N8 + 3 * (j + 1)] = local6[j % 6] + rng.normal(0.0, 0.02, size=3)
    else:
        for j in range(k8):
            th8[N8 + 3 * j + 1] = np.pi / 2.0 + rng.normal(0.0, 0.05)
    th8[N8 + 3 * k8 :] = rng.normal(0.0, 0.03, size=N8)

    start_val8, _ = ansatz2_unitary_and_grad(th8, k=k8)
    t0 = time.perf_counter()
    res8 = optimize_lbfgsb(
        lambda x: ansatz2_unitary_and_grad(x, k=k8),
        th8,
        maxiter=60,
        maxfun=65,
    )
    dt8 = time.perf_counter() - t0
    entry8 = _record_run("Ansatz2", "cz_plus_best_k6_local_motif", k8, start_val8, res8, dt8)
    out["k8"]["ansatz2"].append(entry8)

    out["total_runtime_sec"] = round(time.perf_counter() - t_total_start, 3)
    os.makedirs("results", exist_ok=True)
    out_path = os.path.join("results", "screen_converged.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['total_runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
