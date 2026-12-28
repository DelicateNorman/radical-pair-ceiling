"""Second route: tensor products and direct energy-gap summation."""

import mpmath as mp
import json
from pathlib import Path
import numpy as np

mp.mp.dps = 70
X = [[0, 1], [1, 0]]
Y = [[0, -1j], [1j, 0]]
Z = [[1, 0], [0, -1]]
unit2 = np.eye(2)
ops = [X, Y, Z]


def solve(model, n):
    tensors = model["B"]
    x = len(tensors)
    d = model["denominator"]

    def product(sites):
        mat = np.eye(1)
        for j in range(x + 2):
            mat = np.kron(mat, sites.get(j, unit2))
        return mat

    # Integer-valued tensor products for the supplied small examples.
    H = sum(n[j] * (product({0: p}) + product({1: p})) for j, p in enumerate(ops))
    for i, A in enumerate(tensors):
        H += sum(
            A[j][axis] * product({0: p, i + 2: q})
            for j, p in enumerate(ops)
            for axis, q in enumerate(ops)
        )
    H = mp.matrix(H.tolist()) / (2 * d)
    E, U = mp.eighe(H)
    P = mp.matrix((sum(-product({0: p, 1: p}) for p in ops) + product({})).tolist()) / 4
    Q = U.H * P * U
    k = mp.mpf(model["rate"]) / d
    return mp.fsum(
        abs(Q[i, j]) ** 2 / (1 + ((E[i] - E[j]) / k) ** 2)
        for i in range(len(E))
        for j in range(len(E))
    ) / (2**x)


for model in json.loads(Path("examples.json").read_text()):
    for n, entries in zip(model["directions"], model["solutions"]):
        M = 2 ** len(model["B"])
        a = mp.mpf(
            sum(
                x * (1 if i == j else -1)
                for i, j, x, y in entries
                if i % 4 in (1, 2) and j in (i, i ^ 3)
            )
        ) / (2 * M * (1 << model["bits"]))
        v = solve(model, n)
        assert abs(a - v) < mp.mpf(10) ** (-model["digits"])
        print(
            "direct",
            M,
            "nuclear states",
            n,
            mp.nstr(v, 36),
            "discrepancy",
            mp.nstr(abs(v - a), 5),
        )
