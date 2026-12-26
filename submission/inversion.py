"""Independent point checks; run from the repository with Python -I."""

from decimal import Decimal as D, getcontext
from itertools import product

getcontext().prec = 80


def field(p, s, d):
    r = [p[0], p[1], p[2] - s]
    n = sum(x * x for x in r).sqrt()
    # Dipole field proportional to grad((r dot d)/|r|^3)
    v = sum(a * b for a, b in zip(d, r))
    return [a / n**3 - 3 * v * b / n**5 for a, b in zip(d, r)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


Y = (0, 1, 0)
axes = [(1, 0, 0), Y, (0, 0, 1)]


def sample():
    count = 0
    for denom, sign, side in product((96, 22), (1, -1), (1, -1)):
        radius = 1 / D(320 if side == 1 else 640)
        for i, j, k in product(range(-4, 5), repeat=3):
            if i * i + j * j + k * k > 16:
                continue
            X = D(side * sign) / denom + i * radius / 4
            y = j * radius / 4
            z = k * radius / 4
            point = [X, y, z + 1 - sign]
            mirror = [-X, -y, 2 - point[2]]
            assert mirror[2] == 1 + sign - z
            # The matching image for the lower site differs by one period.
            for s in (-1, 1):
                reflected = [mirror[0], mirror[1], mirror[2] - (4 if s == -1 else 0)]
                for d in axes + [(1, 1, -1)]:
                    assert all(
                        abs(v - w) < D("1e-74")
                        for v, w in zip(field(point, s, d), field(reflected, s, d))
                    )

            def trace(P):
                return sum(dot(field(P, 1, d), field(P, 1, d)) for d in axes)

            h = (trace(point) + trace([X, y, 1 - sign - z])) / 2
            if denom == 96:
                assert h > D("5.996")
            else:
                assert h < D("5.970")

            def cross(P):
                return dot(field(P, 1, Y), field(P, -1, Y))

            if sign == 1:
                assert cross(point) > D(".974")
            else:
                assert abs(cross(point) + cross([X, y, point[2] - 4])) < D(".301")
            count += 1
    print("new direct dipole samples", count)


def former():
    count = 0
    for denom, sign in product((60, 32), (1, -1)):
        vals = []
        a = 1 / D(denom)
        for i, j, k in product(range(-6, 7), repeat=3):
            if i * i + j * j + k * k > 36:
                continue
            v = (a + D(i) / 1920, sign * a + D(j) / 1920, D(k) / 1920)
            p = field(v, 1, (1, 1, 0))
            m = field(v, 1, (1, -1, 0))
            c = (dot(p, p) - dot(m, m)) / 4
            assert abs(
                c - 3 * v[0] * v[1] / (v[0] ** 2 + v[1] ** 2 + (v[2] - 1) ** 2) ** 4
            ) < D("1e-74")
            vals.append(c * sign)
            count += 1
        assert sum(vals) / len(vals) > D(".00081")
    print("former rotated samples", count)


def tail():
    R = D(1) / 320
    axial = (
        sum((D(j) - R) ** (-6) for j in range(3, 10004, 2))
        + (D(10003) - R) ** (-5) / 10
    )
    assert axial < D(".001795")
    # Direct majorant sum for each transverse shell, extend positive tails by integrals.
    partial = D(0)
    for j in range(1, 101):
        d = 16 * j - D(1) / 22 - R
        col = 3 / d**6
        col += 2 * sum(1 / (d * d + (4 * k - 3 - R) ** 2) ** 3 for k in range(2, 401))
        col += (4 * 400 - 3 - R) ** (-5) / 10
        partial += 8 * j * col
    partial += 8 * (D(3) / 15**6 + D(1) / 15**5) / (3 * 100**3)
    print("separate remote estimates", float(axial), float(partial))
    assert partial < D("0.000017")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    sample()
    former()
    tail()
