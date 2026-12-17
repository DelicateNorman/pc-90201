"""Exact full-matrix checks for Section 5, including the coherent variant."""

from itertools import product
import sympy as s

F = s.Rational
words = list(product(range(2), repeat=5))
m = s.diag(1, 2) / 3
z = s.trace(m**2)
S = s.diag(s.sqrt(3), s.sqrt(F(3, 2)))
L = s.kronecker_product(S, S)


def build(coherent):
    G = s.zeros(32)
    for j, x in enumerate(product(range(2), repeat=3)):
        g = F(11, 2) if j in (0, 7) else 1
        h = 20 + sum(x)
        T = (
            s.Matrix(
                [[36, 1, 1, s.I * h], [1, 4, 0, -1], [1, 0, 4, -1], [-s.I * h, -1, -1, 156]]
            )
            / 200
        )
        H = g * L * T * L
        # partial transpose on one quantum bit
        assert H[1, 1] * H[2, 2] - abs(H[0, 3]) ** 2 < 0
        G[4 * j : 4 * j + 4, 4 * j : 4 * j + 4] = H
    if coherent:
        G[:4, 28:] = s.I * L**2 / 1000
        G[28:, :4] = -s.I * L**2 / 1000
    assert G == G.H
    # Sylvester on independent components, not diagonal dominance
    for inds in [list(range(4)) + list(range(28, 32))] + [
        list(range(i, i + 4)) for i in range(4, 28, 4)
    ]:
        assert all(
            G.extract(inds[:k], inds[:k]).det() > 0 for k in range(1, len(inds) + 1)
        )
    return G


def verify(G, p, coherent):
    M = [s.diag(1 - p, p)] * 3 + [m, m]
    prob = [s.prod(A[a, a] for A, a in zip(M, x)) for x in words]
    zv = sum(G[i, i] * t for i, t in enumerate(prob))
    for j, A in enumerate(M):
        C = s.zeros(2)
        for i, x in enumerate(words):
            for b in range(2):
                k = i + (b - x[j]) * (1 << (4 - j))
                C[x[j], b] += G[i, k] * prob[i] / A[x[j], x[j]]
        assert C.T / s.trace(C) == A
    b = zv**2 / s.prod(s.trace(A * A) for A in M)
    assert b == (F(23409, 200) if p == F(1, 2) else F(59049, 500))
    if p != F(1, 2):
        D = s.diag(*map(s.sqrt, prob))
        rho = D * G * D / zv
        Q = sum((rho[j : j + 4, j : j + 4] for j in range(0, 32, 4)), s.zeros(4))
        assert abs(Q[0, 3]) >= F(1, 10) and 40 * abs(Q[0, 3]) > 1
        assert bool(s.trace(rho[:4, 28:])) == coherent
        assert rho[0, 1] != 0
        w = [s.trace(rho[j : j + 4, j : j + 4]) for j in range(0, 32, 4)]
        if p < F(1, 2):
            w.reverse()
        assert (w[0] + w[1]) / (w[2] + w[3]) == F(5, 4)
        assert w[0] / w[3] == F(11, 8)
    print("coherent", coherent, "p", p, "b", b)


if __name__ == "__main__":
    t = s.Symbol("t")
    poly = (1 + F(9, 2) * t**2) - t * (2 + F(9, 2) * (t**2 + (1 - t) ** 2))
    roots = s.solve(poly, t)
    assert roots == [F(1, 3), F(1, 2), F(2, 3)]
    for flag in [False, True]:
        g = build(flag)
        for r in roots:
            verify(g, r, flag)
    print(
        "strict positivity, partial transpose, all five updates and separation checks pass"
    )
