"""Direct singlet commutators and moment invariants, exact rational matrices."""

from sympy import Matrix, Rational as R, I, eye, zeros, kronecker_product as kron, trace
from random import Random

X, Y, Z = Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), Matrix.diag(1, -1)
pauli = [X, Y, Z]


def invariants(rows, n):
    gs = [b * b.T for b in rows]
    G = sum(gs, zeros(3))
    h = trace(G)
    comm = sum((trace(g) ** 2 - trace(g * g)) / 2 for g in gs)
    cross = 4 * sum(trace(g * gg) for i, g in enumerate(gs) for gg in gs[:i])
    gn = (n.T * G * n)[0]
    return h / 2, (h * h + comm + cross + h - gn) / 2


def physical(rows, n):
    m = len(rows)
    N = 2 ** (m + 2)

    def op(i, j):
        return kron(eye(2**i), pauli[j], eye(2 ** (m + 1 - i)))

    P = (eye(N) - sum((op(0, j) * op(1, j) for j in range(3)), zeros(N))) / 4
    H = sum((n[j] * (op(0, j) + op(1, j)) / 2 for j in range(3)), zeros(N))
    for i, row in enumerate(rows):
        for j in range(3):
            for k in range(3):
                if row[j, k]:
                    H += row[j, k] / 2 * (op(0, j) * op(i + 2, k))
    J = H * P - P * H
    L = H * J - J * H
    return tuple(
        sum((v.conjugate() * v).expand() for v in matrix) / 2**m for matrix in (J, L)
    )


def test():
    rng = Random(31)
    n = Matrix([R(1, 3), R(-2, 3), R(2, 3)])
    for m in range(1, 5):
        for j in range(2):
            rows = [
                Matrix(3, 3, [R(rng.randrange(-2, 3), 3) for _ in range(9)])
                for _ in range(m)
            ]
            a = invariants(rows, n)
            b = physical(rows, n)
            print(m, j, a, b)
            assert a == b


if __name__ == "__main__":
    test()
