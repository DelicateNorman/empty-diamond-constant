"""Strict intervals in units of one trillionth."""

import json
from functools import lru_cache
from pathlib import Path

from flint import arb, arb_mat, arb_series, ctx

ctx.prec = 768
SCALE = 10**12
v = arb(2).log()
Z = arb(1) / 12 - arb.const_glaisher().log()
H = (2 * arb.pi()).log()
z2 = arb_series([-2, 1], prec=2).zeta()[1]
target = z2 / 2 - 3 * v / 4
independent = -arb(3).zeta() / (8 * arb.pi() ** 2) - 3 * v / 4
if not target.overlaps(independent):
    raise ArithmeticError


@lru_cache(None)
def G(s):
    if s == 0:
        return arb(0)
    if s == -0.5:
        return v / 24 - (H - v) / 4 + 3 * Z / 2
    if s < -0.5:
        raise ValueError
    return G(s - 1) + arb(s).lgamma()


@lru_cache(None)
def D(k, a, b):
    return (
        G(k + 1)
        + G(k + a + 1)
        + G(k + b + 1)
        + G(k + a + b + 1)
        - G(a)
        - G(b)
        - G(2 * k + a + b + 2)
    )


def explicit(n):
    def term(i, j):
        a = i - 0.5
        b = j - 0.5
        m = n - i - j
        return sum(
            D(t, a, 0)
            - D(t, a, a)
            - D(t, b, b)
            + D(m - t, a, 2 * t + 1 + a + b)
            + D(m - t, b, 2 * t + 1 + a + b)
            - D(m - t, a, 2 * t + 1 + b)
            for t in range(m + 1)
        )

    return sum(term(i, j) for i in range(2) for j in range(2))


def probability(n):
    C = arb_mat(
        [[2 / (arb.pi() * (2 * j - 2 * k - 1)) for k in range(n)] for j in range(n + 1)]
    )
    vals = (C.transpose() * C).eig(multiple=True)
    if len(vals) != n or any(not (x.imag.contains(0) and 0 < x.real < 1) for x in vals):
        raise ArithmeticError
    return -((n + 1) ** 2 + n * n) * v + sum(
        (1 - x.real * y.real).log() for x in vals for y in vals
    )


def table():
    out = {"constant": target, "reflection": independent}
    for n in (4, 16, 32, 64):
        N = arb(2 * n + 1)
        bulk = (v - 1) * N**3 / 3 - N * N.log() / 3 + N * (arb(1) / 2 + v / 6 + 4 * Z)
        A = explicit(n)
        out[f"products {n}"] = A - bulk
        out[f"interaction {n}"] = probability(n) - A
    return out


def ok(cert, data):
    if type(cert) is not dict or cert.keys() != data.keys():
        return False
    for k, r in data.items():
        p = cert[k]
        if type(p) is not list or len(p) != 2 or any(type(x) is not int for x in p):
            return False
        if not (p[0] + 1 == p[1] and p[0] < r * SCALE < p[1]):
            return False
    return True


if __name__ == "__main__":
    vals = table()
    data = json.loads(Path(__file__).with_name("bounds.json").read_text())
    if not ok(data, vals):
        raise ArithmeticError
    for k, bounds in data.items():
        print(k, bounds, "in 10^-12")
        for step in (-1, 1):
            if ok({**data, k: [x + step for x in bounds]}, vals):
                raise ArithmeticError
    print("twenty shifted intervals rejected")
