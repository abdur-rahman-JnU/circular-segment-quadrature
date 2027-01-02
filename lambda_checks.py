import mpmath as mp

mp.mp.dps = 40


def constants_lambda(f, x0, lam):
    p = mp.diff(f, x0, 1)
    q = mp.diff(f, x0, 2)
    s = mp.diff(f, x0, 4)
    lam = mp.mpf(lam)
    denom = (lam**2 + p**2) ** 2
    c_r = s / 90 - (q**3 * (lam**2 + 5 * p**2)) / (30 * denom)
    c_s = s / 90 + (q**3 * (lam**2 - p**2)) / (6 * denom)
    return c_r, c_s


def main():
    f = mp.exp
    x0 = mp.mpf("0")
    for lam in ["0.5", "1", "2", "3"]:
        c_r, c_s = constants_lambda(f, x0, lam)
        print(
            f"lambda={float(lam):3.1f} | "
            f"C_R={mp.nstr(c_r, 9)} | C_S={mp.nstr(c_s, 9)}"
        )

    c_r2, c_s2 = constants_lambda(f, x0, "2")
    print("Check at x=0, lambda=2 (paper notes): C_R ~", mp.nstr(c_r2, 6), "C_S ~", mp.nstr(c_s2, 6))


if __name__ == "__main__":
    main()
