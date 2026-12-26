"""Rational certificates for the registered inversion experiment and old control."""

from fractions import Fraction as F
from math import comb


def certify(
    K=63,
    chi=F(1, 5000),
    noise=F(1, 2000),
    power=24,
    period=4,
    length=F("5.988"),
    orientation=F("0.5"),
    tail=F("0.000016"),
    origin=1,
    rad=F(1, 320),
):
    R = rad
    D = 1 - 2 * R
    ell = F(2, 25)
    assert R == F(1, 320) and period == 4 and origin == 1
    assert power == 24 and F(power, 2) * ell < 1 - R
    assert F(2, 96) > R * 3 / 2 and F(2, 22) + R * 3 / 2 < 2 * F("3.14") / K
    # B=chi*(9/8)*R^3/(12*pi); bound the unscaled error.
    assert F("9.10e-17") < chi * F(9, 8) * R**3 / (12 * F("3.142") * 2000)
    assert chi * F(9, 8) * R**3 / (12 * F("3.141") * 2000) < F("9.12e-17")
    u = ell * K
    assert 9 * (1 + u * u) <= F("3.06") ** 2 * u * u
    single = F(8) * (F("3.06") / u**2) ** (power - 2) / (ell**3 * chi * R**3)
    assert single < tail
    H = (3 - R) ** (-6) + (3 - R) ** (-5) / 10
    P = F(32, 3) * (F(3, 15**6) + F(1, 15**5))
    assert 16 - F(1, 22) - R > 15 and 8 - 3 - R > 4
    S = D ** (-3) + H + P
    ec = 4 * (H + P) + 4 * chi * S + 2 * tail + noise
    el = 6 * chi * S + 6 * tail + noise
    assert H + P < F(".00182") and 6 * (H + P) < F(".011")
    assert ec < F(".0087") and el < F(".00183")
    for a in (F(1, 96), F(1, 22)):
        u0 = (a - R) ** 2
        u1 = (a + R) ** 2 + 2 * R**2
        low = 6 / (1 + u1) ** 3
        high = 3 * ((1 + u0 - 2 * R) ** (-3) + (1 + u0 + 2 * R) ** (-3))
        if a == F(1, 96):
            assert low > F("5.996") and low - el > length
        else:
            assert high < F("5.970") and high + 6 * (H + P) + el < length
        mid = (1 - 6 * R**2 / D - 9 * R**2 / D**2) / (1 + u1 + 2 * R) ** 3
        split = 8 / ((1 - R) * (3 - R)) ** 3
        assert mid > F(".974") and split < F(".301")
        assert mid - ec > F(".9") > orientation > F(".4") > split + ec
    return [float(v) for v in (single, H, P, ec, el)]


def earlier():
    R = F(1, 320)
    D = 1 - 2 * R
    remote = F(4 * 26, 14**6) * F(4, 3)
    for a in (F(1, 60), F(1, 32)):
        low = 3 * a * a / (1 + 2 * (a + R) ** 2 + R**2 + 2 * R) ** 4
        e = (
            remote
            + F(1, 5000) * ((1 + 3 * (a + R) ** 2 / D) / D**3 + remote)
            + F(".000018")
            + F(1, 2000)
        )
        assert low > F(".000810") > F(".000742") > e
        print("old rotated local control", a, float(low), float(e))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(
        "tail, axial remainder, transverse remainder, cross error, trace error",
        certify(),
    )
    earlier()
    error = sum(F(comb(33, i) * 3**i, 4**33) for i in range(17))
    assert error == F(35084231326971293, 36893488147419103232)
    assert error**2 < F(1, 4) * F(3, 4) ** 33 < F("0.005") ** 2
    print("majority error", float(error))
    bad = [
        dict(K=55),
        dict(K=70),
        dict(length=F("5.97")),
        dict(length=6),
        dict(noise=F(1, 100)),
        dict(orientation=0),
        dict(orientation=1),
        dict(tail=F("0.000009")),
        dict(power=22),
        dict(chi=F(1, 500)),
    ]
    for change in bad:
        try:
            certify(**change)
        except AssertionError:
            continue
        raise ValueError(str(change))
    print("rejected margin changes", len(bad))
