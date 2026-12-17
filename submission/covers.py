"""Small covers: direct paired strings vs fields, count matching and cycle traces."""

from fractions import Fraction as F
from itertools import product, permutations
from math import prod, factorial, comb

# Gaussian integers. Binary64 arithmetic is exact here: see bound in main.
bits = range(2)
pairs = list(product(bits, repeat=2))
states = list(product(bits, repeat=3))


def build(b):
    mat = [[0j] * 8 for _ in range(8)]
    for i in range(8):
        mat[i][i] = 5 + (i + int(b)) % 3
    for i, j, z in [
        (0, 1, 1j),
        (2, 3, 1 - 1j),
        (0, 3, 1 + 1j),
        (4, 7, -1j),
        (5, 6, 1j),
        (4, 6, 1),
    ]:
        mat[i][j] = z if not b else 1j * z.conjugate()
        mat[j][i] = mat[i][j].conjugate()
    if b:
        mat[1][6] = 1 + 1j
        mat[6][1] = 1 - 1j
    for i in range(8):
        assert mat[i][i].real > sum(abs(mat[i][j]) for j in range(8) if j != i)
    return mat


A, B = build(False), build(True)


def direct(n):
    # First quantum matching fixed. The cut symbols agree between ket and bra
    # since A is diagonal there. Neither matrix is dephased in this calculation.
    perms = list(permutations(range(n)))
    total = 0j
    local = [
        (x, y, A[i][j])
        for i, x in enumerate(states)
        for j, y in enumerate(states)
        if A[i][j]
    ]
    for rows in product(local, repeat=n):
        x, y, z = zip(*rows)
        weight = prod(z)
        for p, t in product(perms, repeat=2):

            def index(s, j):
                return 4 * s[p[j]][0] + 2 * s[j][1] + s[t[j]][2]

            total += weight * prod(B[index(x, j)][index(y, j)] for j in range(n))
    assert total.imag == 0
    return F(int(total.real), factorial(n) ** 2)


def array(h, a, back=False):
    def idx(i, k):
        return 4 * a + (2 * k + i if back else 2 * i + k)

    return [[h[idx(j, ell)][idx(i, k)] for i, j in pairs] for k, ell in pairs]


def mul(X, Y):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*Y)] for row in X]


def tr(X):
    return sum(X[i][i] for i in range(len(X)))


def local_test():
    R = [[2, 1 + 1j], [1 - 1j, 3]]
    X = [[3, 1 - 2j], [1 + 2j, 2]]
    for h, back in [(A, False), (B, True)]:
        for a in bits:
            T = array(h, a, back)
            Y = mul(T, [[R[i][j]] for i, j in pairs])
            block = [row[4 * a : 4 * a + 4] for row in h[4 * a : 4 * a + 4]]

            def kron(U, V):
                return [[U[i][j] * V[k][ell] for j, ell in pairs] for i, k in pairs]

            expected = tr(mul(block, kron(X, R) if back else kron(R, X)))
            assert sum(Y[2 * k + ell][0] * X[k][ell] for k, ell in pairs) == expected
    assert array(A, 0) != [[z.conjugate() for z in row] for row in array(A, 0)]


def cyc(p):
    unseen = set(range(len(p)))
    while unseen:
        j = min(unseen)
        group = []
        while j in unseen:
            group.append(j)
            unseen.remove(j)
            j = p[j]
        yield group


def open_sum(n):
    # p takes A on the second quantum leg to B, which returns on the first.
    fields = ((F(1, 3), F(2, 3)), (F(3, 4), F(1, 4)))
    Z = sum(u * v for u, v in zip(*fields))
    q = [u * v / Z for u, v in zip(*fields)]
    mats = [array(x, a, b) for b, x in enumerate((A, B)) for a in bits]
    w = {}
    for a, b in product(product(bits, repeat=n), repeat=2):
        z = 0j
        for p in permutations(range(n)):
            term = 1
            for inds in cyc(p):
                T = [[int(i == j) for i in range(4)] for j in range(4)]
                for i in inds:
                    T = mul(mats[2 + b[p[i]]], mul(mats[a[i]], T))
                term *= tr(T)
            z += term
        assert z.imag == 0 and z.real > 0
        key = sum(a), sum(b)
        h = prod(fields[0][x] * fields[1][y] for x, y in zip(a, b))
        w[key] = w.get(key, 0) + F(int(z.real), factorial(n)) * h

    def expected(bad):
        return (
            sum(
                w[k, k] / ((1 if bad else comb(n, k)) * q[1] ** k * q[0] ** (n - k))
                for k in range(n + 1)
            )
            / Z**n
        )

    return expected(False), expected(True), sum(w.values())


def main():
    assert 36 * 2**15 * 7**6 < 2**53
    local_test()
    print("bilinear local trace: both orientations and both symbols pass")
    for n in range(1, 4):
        z = direct(n)
        rejoined, bad, w = open_sum(n)
        assert z == rejoined and (bad != z or n == 1)
        print("n", n, "direct = rejoined", z, "open", w, "no binomial", bad)


if __name__ == "__main__":
    main()
