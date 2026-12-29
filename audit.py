"""Independent finite moment computations, using no special-function asymptotics."""

from functools import lru_cache
from math import comb

import mpmath as mp

mp.mp.dps = 65
tol = mp.mpf("1e-42")


def check(x):
    if abs(x) > tol:
        raise ArithmeticError(x)


@lru_cache(None)
def uni(k, a, b):
    h = mp.matrix(
        [[mp.beta(a + i + j + 1, b + 1) for j in range(k + 1)] for i in range(k + 1)]
    )
    return list((mp.cholesky(h) ** (-1))[k, :])


def basis(m, a, b, c, h):
    pairs = [(i, j) for j in range(m + 1) for i in range(m - j + 1)]
    mat = mp.zeros(len(pairs))
    for row, (k, j) in enumerate(pairs):
        for u, x in enumerate(uni(k, a, 2 * j + 1 + b + c + h)):
            for v, t in enumerate(uni(j, b, h)):
                for w in range(j - v + 1):
                    mat[row, pairs.index((u + w, v))] += (
                        x * t * (-1) ** w * comb(j - v, w)
                    )
    return mat


def shift(k, a, b):
    h = 2 * k + a + b
    u = mp.sqrt((k + b + 1) * (k + a + b + 1) / ((h + 1) * (h + 2)))
    v = mp.sqrt(k * (k + a) / (h * (h + 1))) if k else 0
    return u, -v


def compare(m, a, b, c):
    a, b, c = map(mp.mpf, (a, b, c))
    pairs = [(i, j) for j in range(m + 1) for i in range(m - j + 1)]
    P = basis(m, a, b, c, 0)
    for x, z in [(1, 0), (0, 1)]:
        actual = P * basis(m, a + x, b, c, z) ** (-1)
        rec = mp.zeros(len(pairs))
        for r, (k, j) in enumerate(pairs):
            B = 2 * j + 1 + b + c
            if x:
                u, v = shift(k, B, a)
                rec[r, r] = u
                if k:
                    rec[r, r - 1] = -v
            else:
                u, v = shift(j, b, mp.mpf(0))
                h, l = shift(k, a, B)
                rec[r, r] = u * h
                if k:
                    rec[r, r - 1] = u * l
                if j:
                    rec[r, pairs.index((k, j - 1))] = v * shift(k, a, B - 1)[0]
                    rec[r, pairs.index((k + 1, j - 1))] = v * shift(k + 1, a, B - 1)[1]
        check(mp.norm(actual - rec))

    @lru_cache(None)
    def moment(i, j, prime):
        q = a + i + 1
        r = b + j + c + 2
        value = mp.beta(q, r) / (b + j + 1)
        return value * (mp.digamma(r) - mp.digamma(q + r)) if prime else value

    def gram(l, prime):
        return mp.matrix(
            [[moment(i + k, j + t + l, prime) for i, j in pairs] for k, t in pairs]
        )

    def trace(H):
        return sum(H[i, i] for i in range(H.rows))

    inv = gram(0, False) ** (-1)
    for l in (1, 4, 9):
        # Mixed derivative of the log Gram determinant for log(1-x) and y^l.
        direct = trace(inv * gram(l, True) - inv * gram(0, True) * inv * gram(l, False))
        angular = 0
        for j in range(m + 1):
            t = uni(j, b, 0)
            y = sum(
                p * q / (i + k + l + b + 1)
                for i, p in enumerate(t)
                for k, q in enumerate(t)
            )

            def radial(B, j=j, l=l):
                def mat(l):
                    return mp.matrix(
                        [
                            [
                                mp.beta(a + i + k + 1, B + 1 + l)
                                for k in range(m - j + 1)
                            ]
                            for i in range(m - j + 1)
                        ]
                    )

                return trace(mat(0) ** (-1) * mat(l))

            angular += y * mp.diff(radial, 2 * j + 1 + b + c)
        check(direct - angular)
        if direct <= 0:
            raise ArithmeticError("covariance sign")


for a in (-0.5, 0.5):
    for b in (-0.5, 0.5):
        for c in (-0.5, 0, 0.5):
            compare(4, a, b, c)
print("24 basis changes and 36 covariances passed")
for k in range(25):
    t = mp.mpf(k) / 2
    G = lambda x: mp.log(mp.barnesg(x + 1))
    check(
        G(2 * t)
        - G(t - 0.5)
        - 2 * G(t)
        - G(t + 0.5)
        - 2 * t * t * mp.log(2)
        + t * mp.log(2 * mp.pi)
        + 2 * G(-0.5)
        + mp.log(mp.pi) / 2
    )
print("25 Barnes duplication checks passed")
