import mpmath as mp


def qr_composite_mp(f, a, b, N, dps=35):
    mp.mp.dps = dps
    a, b = mp.mpf(a), mp.mpf(b)
    H = (b - a) / N
    h = H / 2

    phi = []
    for k in range(1, 15):
        binom_2k_k = mp.factorial(2 * k) / (mp.factorial(k) ** 2)
        coef = (k * binom_2k_k) / (mp.power(4, k - 1) * (4 * k * k - 1))
        phi.append(coef)

    total = mp.mpf("0")
    for i in range(N):
        x0 = a + i * H
        x1 = x0 + h
        x2 = x0 + H
        y0, y1, y2 = f(x0), f(x1), f(x2)

        D = y0 - 2 * y1 + y2
        T = h * (y0 + y2)
        if D == 0:
            total += T
            continue

        l1 = mp.sqrt(h * h + (y1 - y0) ** 2)
        l2 = mp.sqrt(h * h + (y2 - y1) ** 2)
        c2 = 4 * h * h + (y2 - y0) ** 2
        t = min(mp.mpf("1"), h * abs(D) / (l1 * l2))

        if t < mp.mpf("0.25"):
            t2 = t * t
            acc = phi[-1]
            for coef in reversed(phi[:-1]):
                acc = acc * t2 + coef
            S = (c2 / 4) * t * acc
        else:
            theta = 2 * mp.asin(t)
            R = mp.sqrt(c2) / (2 * t)
            S = mp.mpf("0.5") * R * R * (theta - mp.sin(theta))

        sigma = -mp.sign(D)
        total += T + sigma * S

    return total


def observed_order_mp(f, a, b, exact, N1=32, N2=64, dps=35):
    mp.mp.dps = dps
    e1 = abs(qr_composite_mp(f, a, b, N1, dps=dps) - mp.mpf(exact))
    e2 = abs(qr_composite_mp(f, a, b, N2, dps=dps) - mp.mpf(exact))
    if e1 == 0 or e2 == 0:
        return None
    return mp.log(e1 / e2) / mp.log(2)


def main():
    mp.mp.dps = 35
    tests = [
        ("exp(x)", mp.exp, 0, 1, mp.e - 1),
        ("sin(x)", mp.sin, 0, mp.pi, 2),
        ("cos(x)", mp.cos, 0, 1, mp.sin(1)),
        ("1/(1+x^2)", lambda x: 1 / (1 + x * x), 0, 1, mp.pi / 4),
        ("exp(-x^2)", lambda x: mp.exp(-x * x), 0, 1, mp.quad(lambda t: mp.exp(-t * t), [0, 1])),
        ("x^4", lambda x: x**4, 0, 1, mp.mpf("0.2")),
    ]
    orders = []
    for name, f, a, b, ex in tests:
        p = observed_order_mp(f, a, b, ex, 32, 64, dps=35)
        if p is not None:
            orders.append(p)
            print(f"{name:<12}: p = {mp.nstr(p, 6)}")
    orders_sorted = sorted(orders)
    mid = len(orders_sorted) // 2
    med = orders_sorted[mid] if len(orders_sorted) % 2 else (orders_sorted[mid - 1] + orders_sorted[mid]) / 2
    print(f"Smoke median (N=32->64, 6 functions): {mp.nstr(med, 5)}")


if __name__ == "__main__":
    main()
    print(f"Median observed order (N=32->64): {np.median(orders):.3f}")
