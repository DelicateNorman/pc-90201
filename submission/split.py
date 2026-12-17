"""Section 3: local state-preserving splitting with noncommuting singular terms."""

import sympy as s

F = s.Rational
kron = s.kronecker_product
a = s.diag(1, 0)
b = s.diag(0, 1)
c = s.Matrix([[1, 1], [1, 1]]) / 2
d = s.Matrix([[1, -s.I], [s.I, 1]]) / 2
X = [a, a, b, b, c]
Y = [a, b, a, b, d]
p = [F(k, 15) for k in range(1, 6)]
r = sum((t * x for t, x in zip(p, X)), s.zeros(2))
q = sum((t * y for t, y in zip(p, Y)), s.zeros(2))
assert a * c != c * a and a * d != d * a


def mixture(U, V):
    return sum((t * kron(x, y) for t, x, y in zip(p, U, V)), s.zeros(4))


def marg(R):
    return [
        s.Matrix(2, 2, lambda i, j: sum(R[2 * i + k, 2 * j + k] for k in range(2))),
        s.Matrix(2, 2, lambda i, j: sum(R[i + 2 * k, j + 2 * k] for k in range(2))),
    ]


rho = mixture(X, Y)
assert rho.det() > 0 and marg(rho) == [r, q]
assert marg((rho + s.eye(4) / 4) / 2) != [r, q]
for eps in (F(1, 2), F(1, 11), F(1, 100)):
    U = [(1 - eps) * x + eps * r for x in X]
    V = [(1 - eps) * y + eps * q for y in Y]
    R = mixture(U, V)
    assert marg(R) == [r, q] and R != rho
    P = (1 - eps**2 / 100) * s.eye(5) + eps**2 * s.ones(5) / 500
    J = P.inv()

    def convert(group):
        return [
            sum((J[i, j] * h for j, h in enumerate(group)), s.zeros(2))
            for i in range(5)
        ]

    B, D = convert(U), convert(V)
    assert all(z == z.H and z.trace() == 1 and z.det() > 0 for z in B + D)
    W = P.T * s.diag(*p) * P
    assert min(W) > 0
    assert (
        sum(
            (W[i, j] * kron(B[i], D[j]) for i in range(5) for j in range(5)), s.zeros(4)
        )
        == R
    )
    print(
        "t",
        eps,
        "min table entry",
        min(W),
        "positive factors, reconstruction and marginals pass",
    )
print("isotropic fill changes marginals (negative control)")
