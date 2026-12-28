"""Generate numerical candidates. Only the residual checker certifies them."""

import numpy as np
from verify import arrays, model, json, Path


def build(data):
    d, k, tensors, dirs = model(data)
    entries = []
    for n in dirs:
        R, S, P = arrays(tensors, n)
        e, U = np.linalg.eigh(R.astype(float) + 1j * S.astype(float))
        Z = U.conj().T @ P.astype(float) @ U / 2
        Y = U @ (Z * (2 * k) / (2 * k + 1j * (e[:, None] - e[None, :]))) @ U.conj().T
        sol = []
        for i, row in enumerate(Y):
            for j, z in enumerate(row):
                x, y = (
                    round(float(z.real) * 2 ** data["bits"]),
                    round(float(z.imag) * 2 ** data["bits"]),
                )
                if x or y:
                    sol.append([i, j, x, y])
        entries.append(sol)
    return dict(data, solutions=entries)


if __name__ == "__main__":
    base = dict(
        denominator=10**6,
        rate=1,
        B=[[[0, 0, 0], [0, 0, 0], [0, 0, 100]]],
        directions=[[0, 0, 10**6], [10**6, 0, 0]],
        bits=55,
        digits=8,
        strict_lower=[49993, 100000],
    )
    case = dict(
        denominator=10,
        rate=2,
        B=[[[t, 0, 0], [0, t, 0], [0, 0, 8]] for t in [1, 2, 0, 0]],
        directions=[[0, 0, 10], [10, 0, 0]],
        bits=48,
        digits=10,
        strict_lower=[1, 100],
    )
    Path("examples.json").write_text(
        json.dumps([build(base), build(case)], separators=(",", ":")) + "\n"
    )
