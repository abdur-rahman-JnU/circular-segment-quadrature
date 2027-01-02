import math
import numpy as np


def qr_composite(y, h, N):
    phi = []
    for n in range(1, 15):
        c = math.factorial(2 * n) / ((4**n) * (math.factorial(n) ** 2))
        phi.append(c * (4 * n) / (4 * n * n - 1))
    total = 0.0
    for i in range(N):
        y0, y1, y2 = y[2 * i], y[2 * i + 1], y[2 * i + 2]
        D = y0 - 2.0 * y1 + y2
        T = h * (y0 + y2)
        if D == 0.0:
            total += T
            continue
        dy1, dy2, dy = y1 - y0, y2 - y1, y2 - y0
        h2 = h * h
        l1l2 = math.sqrt((h2 + dy1 * dy1) * (h2 + dy2 * dy2))
        c2 = 4.0 * h2 + dy * dy
        # Guard against tiny rounding overshoot past 1.0 in float64
        t = min(1.0, h * abs(D) / l1l2)
        if t < 0.25:
            t2 = t * t
            p = phi[-1]
            for coef in reversed(phi[:-1]):
                p = p * t2 + coef
            S = 0.25 * c2 * t * p
        else:
            theta = 2.0 * math.asin(t)
            R = math.sqrt(c2) / (2.0 * t)
            S = 0.5 * R * R * (theta - math.sin(theta))
        total += T - (S if D > 0 else -S)
    return total


def qs_composite(y, h, N):
    total = 0.0
    for i in range(N):
        y0, y1, y2 = y[2 * i], y[2 * i + 1], y[2 * i + 2]
        D = y0 - 2.0 * y1 + y2
        T = h * (y0 + y2)
        if D == 0.0:
            total += T
            continue
        dy1, dy2, dy = y1 - y0, y2 - y1, y2 - y0
        h2 = h * h
        l1l2 = math.sqrt((h2 + dy1 * dy1) * (h2 + dy2 * dy2))
        c2 = 4.0 * h2 + dy * dy
        mu = c2 / l1l2
        total += T - (h * mu * D) / 6.0
    return total


def simpson_composite(y, h, N):
    return (h / 3.0) * sum(y[2 * i] + 4.0 * y[2 * i + 1] + y[2 * i + 2] for i in range(N))


def arch(x):
    R = 6.5
    return 4.0 + math.sqrt(R * R - x * x) - math.sqrt(R * R - 25.0)


def exact_arch_area():
    R = 6.5
    theta = 2.0 * math.asin(5.0 / R)
    seg = 0.5 * R * R * (theta - math.sin(theta))
    return 40.0 + seg


def main():
    N = 8
    a, b = -5.0, 5.0
    h = (b - a) / (2 * N)
    xs = np.linspace(a, b, 2 * N + 1)
    y_true = np.array([arch(x) for x in xs])
    I_exact = exact_arch_area()

    rng = np.random.default_rng(12345)
    trials = 300
    for sigma in [0.0005, 0.005, 0.020]:
        err_qr, err_qs, err_simp = [], [], []
        for _ in range(trials):
            y_noisy = y_true + rng.normal(0.0, sigma, size=y_true.shape)
            err_qr.append(abs(qr_composite(y_noisy, h, N) - I_exact))
            err_qs.append(abs(qs_composite(y_noisy, h, N) - I_exact))
            err_simp.append(abs(simpson_composite(y_noisy, h, N) - I_exact))
        print(
            f"sigma = {sigma * 1000:4.1f} mm | "
            f"QR: {np.mean(err_qr):.3e} | "
            f"QS: {np.mean(err_qs):.3e} | "
            f"Simpson: {np.mean(err_simp):.3e}"
        )


if __name__ == "__main__":
    main()