"""Exact dyadic-residual bounds for two chosen directions, not a global maximum."""

import json
import sys
from pathlib import Path
import numpy as np


def integer(x):
    if type(x) is not int:
        raise ValueError("integer required")
    return x


def positive(x):
    if integer(x) <= 0:
        raise ValueError("positive integer required")
    return x


def vec(v, n):
    if not isinstance(v, list) or len(v) != n:
        raise ValueError("wrong length")
    return [integer(x) for x in v]


def model(data):
    # B are half of the conventional hyperfine matrices A.
    d = positive(data["denominator"])
    k = positive(data["rate"])
    if not 1 <= len(data["B"]) <= 8:
        raise ValueError("use 1 to 8 nuclear spins here")
    tensors = []
    for b in data["B"]:
        if len(b) != 3:
            raise ValueError("3 rows required")
        tensors.append([vec(row, 3) for row in b])
    if len(data["directions"]) != 2:
        raise ValueError("two directions required")
    dirs = [vec(n, 3) for n in data["directions"]]
    if any(sum(x * x for x in n) != d * d for n in dirs):
        raise ValueError("direction not unit")
    return d, k, tensors, dirs


def arrays(tensors, n):
    # Pauli strings on active, reference, then nuclear spins.
    # |0> has Z eigenvalue +1. H here is scaled by 2*denominator.
    dim = 4 << len(tensors)

    def zero():
        return np.zeros((dim, dim), dtype=object)

    R, S, P = zero(), zero(), zero()

    def pauli(j, site, col):
        mask = 1 << site
        neg = bool(col & mask)
        return (
            col if j == 2 else col ^ mask,
            0 if j == 0 else (1 + 2 * neg if j == 1 else 2 * neg),
        )

    def add(col, amount, ops):
        row = col
        phase = 0
        for j, site in ops:
            row, p = pauli(j, site, row)
            phase += p
        (R if phase % 2 == 0 else S)[row, col] += amount * (1 if phase % 4 < 2 else -1)

    for col in range(dim):
        for j in range(3):
            for site in range(2):
                add(col, n[j], [(j, site)])
            for r, b in enumerate(tensors):
                for axis in range(3):
                    if b[j][axis]:
                        add(col, b[j][axis], [(j, 0), (axis, r + 2)])
        if col % 4 in (1, 2):
            P[col, col] = 1
            P[col ^ 3, col] = -1
    if not np.array_equal(R.T, R) or not np.array_equal(S.T, -S):
        raise ValueError("Hamiltonian")
    return R, S, P  # P = twice the singlet projection


def unpack(entries, m):
    A = np.zeros((m, m), dtype=object)
    B = np.zeros((m, m), dtype=object)
    seen = set()
    for row in entries:
        i, j, a, b = vec(row, 4)
        if not (0 <= i < m and 0 <= j < m) or (i, j) in seen:
            raise ValueError("entry")
        A[i, j], B[i, j] = a, b
        seen.add((i, j))
    return A, B


def evaluate(d, k, tensors, n, entry, bits, digits):
    R, S, P = arrays(tensors, n)
    A, B = unpack(entry, len(R))
    M = len(R) // 4
    scale = 1 << bits
    # Y=(A+iB)/scale; multiply the residual by 2*d*scale.
    real = 2 * k * A - R @ B + B @ R - S @ A + A @ S - k * scale * P
    imag = 2 * k * B + R @ A - A @ R - S @ B + B @ S
    # Absolute yield error <= norm of residual / (2*k*scale*sqrt(M)).
    ss = int(np.sum(real * real + imag * imag))
    if ss * 10 ** (2 * digits) > (2 * k * scale) ** 2 * M:
        raise ValueError("residual too large")
    return int(np.sum(P * A))


def verify(data):
    d, k, tensors, dirs = model(data)
    bits = positive(data["bits"])
    digits = positive(data["digits"])
    if bits > 512 or digits > 100:
        raise ValueError("precision")
    if len(data["solutions"]) != 2:
        raise ValueError("need two solutions")
    vals = [
        evaluate(d, k, tensors, n, entry, bits, digits)
        for n, entry in zip(dirs, data["solutions"])
    ]
    num, den = vec(data["strict_lower"], 2)
    positive(den)
    if num < 0:
        raise ValueError("lower")
    scale = 2 * (1 << bits) * (1 << len(tensors))
    if (
        abs(vals[0] - vals[1]) * 10**digits - 2 * scale
    ) * den <= num * scale * 10**digits:
        raise ValueError("unproved strict lower")
    h = sum(x * x for b in tensors for r in b for x in r) / d**2
    print(
        "N",
        len(tensors),
        "h",
        h,
        "values",
        *(v / scale for v in vals),
        "contrast >",
        num,
        "/",
        den,
    )
    if 2 * num >= den:
        print("strict half-contrast violation certified")


if __name__ == "__main__":
    for d in json.loads(
        Path(sys.argv[1] if len(sys.argv) > 1 else "examples.json").read_text()
    ):
        verify(d)
