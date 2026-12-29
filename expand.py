from functools import lru_cache

import sympy as s

n, L, H, Z, U, V = s.symbols("n L H Z U V")


# L=log n H=log(2pi) Z=zeta'(-1), U=log G(1/2), V=log 2
@lru_cache(None)
def S(a, b, c, r):
    a, b, c, r = map(s.sympify, [a, b, c, r])
    M = n - r

    def vals(A):
        if not A:
            return (0, 0, 0)
        y = A * M + c
        q = c / A - r
        log = (
            L
            + s.log(A).subs(s.log(2), V)
            + q / n
            - q**2 / (2 * n**2)
            + q**3 / (3 * n**3)
        )
        G = y**2 / 2 * log - s.Rational(3, 4) * y**2 + H * y / 2 - log / 12 + Z
        I = (
            y**3 / 6 * log
            - s.Rational(11, 36) * y**3
            + H * y**2 / 4
            - y * (log - 1) / 12
            + Z * y
        )
        D = y * log - y + H / 2 - 1 / (12 * A * n)
        return G, I, D

    g, i, d = vals(a)
    f, j, e = vals(a + b)
    if b:
        return s.expand((j - i) / b + (g + f) / 2 + b * (e - d) / 12)
    return s.expand((M + 1) * g)


def C(a):
    return {s.Rational(-1, 2): U, s.Rational(1, 2): U + (H - V) / 2, 0: 0}[a]


def D(a, b, c, d, e, r):
    # sum D_(a*m + b*j)(c,d*j+e)
    ret = (
        S(a, b, 1, r)
        + S(a, b, 1 + c, r)
        + S(a, d + b, 1 + e, r)
        + S(a, d + b, 1 + c + e, r)
        - S(2 * a, 2 * b + d, c + e + 2, r)
        - (n - r + 1) * C(c)
    )
    if d:
        ret -= S(0, d, e, r)
    else:
        ret -= (n - r + 1) * C(e)
    return s.expand(ret)


def block(i, j):
    a, b = (s.Rational(2 * z - 1, 2) for z in [i, j])
    r = i + j

    def W(a, b):
        return D(0, 1, a, 0, b, r)

    def T(a, b):
        return D(1, -1, a, 2, 1 + b, r)

    return s.expand(W(a, 0) - W(a, a) - W(b, b) + T(a, b + a) + T(b, a + b) - T(a, b))


T = s.Symbol("T")
half = s.Rational(1, 2)
G0 = -T / 2 - H / 24
Gh = s.Symbol("Gh")
W = U + (H - V) / 2
sub = {U: V / 24 - (H - V) / 4 + 3 * Z / 2}


def P(j):
    return 2 * j**2 * V - j * H - 2 * U - (H - V) / 2


def c(A, d):
    return S(0, A, d, 0).coeff(n, 0).expand()


def test(x):
    if s.expand(x) != 0:
        raise ArithmeticError(x)


def fixed(a, b, d, r):
    if not a and b > 0:
        return s.Symbol("C_" + str(b) + "_" + str(2 * d))
    if b < 0 and a + b == 0:
        return s.Symbol("C_" + str(-b) + "_" + str(2 * d))
    return 0


def sumblocks():
    return sum(block(i, j) for i in range(2) for j in range(2))


if __name__ == "__main__":
    f = sumblocks()
    test(f.coeff(n, 0) + 19 * H / 12 + L / 3 - V + 2 * Z + s.Rational(1, 6))
    # The two sums of the duplication formula, through degree zero
    a = (
        2 * Gh + 2 * G0 + U + P(0) + c(1, -half) + 2 * c(1, 0) + c(1, half) - c(2, 0)
    ).expand()
    b = (
        2 * G0 + 2 * Gh + P(half) + c(1, 0) + 2 * c(1, half) + c(1, 1) - c(2, 1)
    ).expand()
    h = s.solve(a + b - G0, Gh)[0].subs(sub).expand()
    u = a.subs(Gh, h).subs(sub).expand()
    test(h - H / 48 - 3 * T / 8 + V / 16)
    test(u + H / 12 + T / 4 - V / 8)
    print("C_1(1/2)", h, "C_2(0)", u)
    original = S
    S = fixed
    g = (
        sumblocks()
        - sumblocks().subs(
            {x: 0 for x in sumblocks().free_symbols if str(x).startswith("C_")}
        )
    ).expand()
    S = original
    table = [[-4, -2, 4, -2, -4, 0, 0], [-2, 2, 0, 0, -2, -2, 4]]
    test(
        g
        - sum(
            t * s.Symbol(f"C_{i}_{j}")
            for i, row in enumerate(table, 1)
            for j, t in enumerate(row)
        )
    )
    unknown, unused1, unused2, unused3 = s.symbols("C_2_half u1 u2 u3")
    fixed_values = [
        [G0, h, G0, h - W, G0, unused1, unused2],
        [u, unknown, G0 - u, unused3, u, unknown - W, G0 - u],
    ]
    correction = sum(
        t * x for row, row2 in zip(table, fixed_values) for t, x in zip(row, row2)
    )
    test(correction + 8 * u + 4 * h - 4 * W)
    print("fixed endpoint table passed")
    N = 2 * n + 1
    gross = (
        (V - 1) * N**3 / 3 - N * (L + V + 1 / (2 * n)) / 3 + N * (half + V / 6 + 4 * Z)
    ).expand()
    residual = (f + correction - gross).subs(sub).expand()
    for i in (1, 2, 3):
        test(residual.coeff(n, i))
    test(residual.coeff(n, 0) - T / 2 + 3 * V / 4)
    print("constant", residual.coeff(n, 0))
