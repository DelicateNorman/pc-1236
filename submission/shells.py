"""Independent direct integration: spherical shells around the probe."""

from mpmath import mp


def average(d, r):
    # At radius u the cap area is pi*u*(r^2-(u-d)^2)/d.
    return (
        3
        * mp.quad(lambda u: (r * r - (u - d) ** 2) / u**5, [d - r, d + r])
        / (4 * d * r**3)
    )


def direct():
    for digits in [45, 75]:
        mp.dps = digits
        radius = mp.mpf(1) / 320
        for height in [0, 2]:
            for m in [22, 96]:
                T = mp.mpf(0)
                for k in range(-3, 4):
                    d = mp.hypot(mp.mpf(1) / m, height + 4 * k - mp.mpf("1.01"))
                    for r, w in [(radius, 8), (radius / 2, 1)]:
                        value = average(d, r)
                        assert abs(value - (d * d - r * r) ** (-3)) < mp.eps * 10000
                        T += 6 * w * value / 9
                print("shell", digits, height, m, mp.nstr(T, 22))


if __name__ == "__main__":
    direct()
