"""Numerical stress checks in electron product coordinates, independent of certificates."""

import numpy as np
from itertools import product

eye = np.eye(2)
ops = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def embed(v, i, n):
    return np.kron(np.kron(np.eye(2**i), v), np.eye(2 ** (n - 1 - i)))


def run(rows, n, k):
    # Construct field matrices before even choosing the two-electron basis.
    N = len(rows)
    M = 2**N
    fields = [
        sum(
            embed(np.einsum("a,abc->bc", row[j], ops), i, N)
            for i, row in enumerate(rows)
        )
        for j in range(3)
    ]
    sig = [np.kron(m, eye) for m in ops]
    H = (
        sum(
            np.kron(sig[i], fields[i])
            + n[i] * np.kron(sig[i] + np.kron(eye, ops[i]), np.eye(M))
            for i in range(3)
        )
        / 2
    )
    sing = np.array([0, 1, -1, 0]) / np.sqrt(2)
    ps = np.outer(sing, sing)
    P = np.kron(ps, np.eye(M))
    G = sum(b @ b.T for b in rows)
    h = np.trace(G)
    E, U = np.linalg.eigh(G)
    e = U[:, -1]
    g = E[-1] / h
    X = sum(x * y for x, y in zip(fields, e))
    a, Q = np.linalg.eigh(X)
    F = (Q * np.where(a < 0, -1, 1)) @ Q.conj().T
    axis_op = sum(x * y for x, y in zip(sig, e))
    Y = np.kron(axis_op @ ps - ps @ axis_op, F)
    comm = H @ Y - Y @ H
    cost = np.linalg.norm(comm) ** 2 / M
    expected = h * (1 + g) + 2 * (1 - (n @ e) ** 2)
    av = np.mean(
        np.abs(
            np.array(list(product([-1, 1], repeat=N)))
            @ np.linalg.norm(rows.transpose(0, 2, 1) @ e, axis=1)
        )
    )
    assert np.isclose(abs(np.vdot(Y, H @ P - P @ H)) / M, av, atol=1e-10, rtol=1e-10)
    assert abs(expected - cost) < 2e-10 * (1 + h)
    energies, L = np.linalg.eigh(H)
    v = (
        np.sum(
            abs(L.conj().T @ P @ L) ** 2
            * (k * k / (k * k + (energies[:, None] - energies) ** 2))
        )
        / M
    )
    assert v >= 0.25 + 0.25 / (1 + h) + 0.5 * k * k / (k * k + h) - 2e-9
    assert 1 - v >= av**2 / (cost + 2 * k * k) - 2e-9
    return abs(expected - cost) / (1 + h)


rng = np.random.default_rng(314)
err = []
for N in range(1, 6):
    for t in range(24):
        rows = rng.normal(size=(N, 3, 3)) * 10.0 ** rng.uniform(-2, 1)
        if t == 0:
            rows[:] = np.diag([0.0, 0.0, 1.0])
        if t == 1:
            rows[:] = np.eye(3)
        if t == 2:
            rows[:] = np.diag([0.0, 0.5, 1.0])
        v = rng.normal(size=3)
        err.append(run(rows, v / np.linalg.norm(v), 10.0 ** rng.uniform(-4, 2)))
print(len(err), "sign and yield tests; max scaled sign-cost discrepancy", max(err))
