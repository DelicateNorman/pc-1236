"""Off-midpoint trace certificate. Run with assertions enabled."""

from fractions import Fraction as F


def enclose(z, noise=F(1, 2000)):
    radius = F(1, 320)
    shift = abs(z - 1)
    assert 12 * F(2, 25) + radius < 1 - shift
    assert shift <= F(1, 50)
    # Shell sum outside the measured column. At |k|>=2,
    # 4|k| - 1.02 - R exceeds 2|k|.
    P = F(32, 3) * (F(3, 15**6) + F(1, 15**5))
    # Use the seven periods k=-3,...,3 in the measured column.
    D = 16 - 1 - shift - radius
    tail = 2 * (D ** (-6) + D ** (-5) / 20)
    rows = []
    for height in (0, 2):
        for a in (F(1, 22), F(1, 96)):
            T = 0
            for k in range(-3, 4):
                d2 = (4 * k + height - z) ** 2 + a * a
                T += F(6, 9) * (
                    8 / (d2 - radius**2) ** 3 + 1 / (d2 - (radius / 2) ** 2) ** 3
                )
            extra = 6 * (P + tail)
            err = (T + extra) / 5000 + 6 * F("0.000016") + noise
            rows.append((T - err, T + extra + err, height, str(a), T))
    return sorted(rows)


def check(z, noise=F(1, 2000)):
    rows = enclose(z, noise)
    for low, high in zip(rows, rows[1:]):
        assert low[1] < high[0], "overlapping enclosures"
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for lo, hi, h, a, T in check(F("1.01")):
        print(
            "off-site",
            h,
            a,
            "seven periods",
            float(T),
            "enclosure",
            float(lo),
            float(hi),
        )
    for z, err in [(1, F(1, 2000)), (F("1.01"), F(1, 40)), (F("1.04"), 0)]:
        try:
            check(z, err)
        except AssertionError as exc:
            print("rejected", z, err, str(exc) or "vacuum support")
        else:
            raise AssertionError("invalid test accepted")
