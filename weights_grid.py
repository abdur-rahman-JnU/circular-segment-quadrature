import math
import numpy as np


def qr_panel(y0, y1, y2, h=1.0):
    D = y0 - 2.0 * y1 + y2
    T = h * (y0 + y2)
    if D == 0.0:
        return T
    l1 = math.hypot(h, y1 - y0)
    l2 = math.hypot(h, y2 - y1)
    c2 = 4.0 * h * h + (y2 - y0) ** 2
    t = min(1.0, h * abs(D) / (l1 * l2))
    if t < 0.25:
        phi = [
            (k * math.comb(2 * k, k)) / ((4 ** (k - 1)) * (4 * k * k - 1))
            for k in range(1, 15)
        ]
        t2 = t * t
        acc = phi[-1]
        for coef in reversed(phi[:-1]):
            acc = acc * t2 + coef
        S = 0.25 * c2 * t * acc
    else:
        theta = 2.0 * math.asin(t)
        R = math.sqrt(c2) / (2.0 * t)
        S = 0.5 * R * R * (theta - math.sin(theta))
    return T - (S if D > 0.0 else -S)


def partial_weights(y0, y1, y2, h=1.0, eps=1e-6):
    base = qr_panel(y0, y1, y2, h)
    d0 = (qr_panel(y0 + eps, y1, y2, h) - base) / eps
    d1 = (qr_panel(y0, y1 + eps, y2, h) - base) / eps
    d2 = (qr_panel(y0, y1, y2 + eps, h) - base) / eps
    return d0, d1, d2


def main(M_max=10.0, h=1.0, grid_n=285):
    alphas = np.linspace(-M_max, M_max, grid_n)
    betas = np.linspace(-M_max, M_max, grid_n)

    delta_grid = np.linspace(0.05, 1.2, 24)
    best_delta = 0.0

    for d_lim in delta_grid:
        min_w = float("inf")
        for a in alphas[::15]:
            for b in betas[::15]:
                D = a - b  # y0 - 2*y1 + y2 = (y1-y0) - (y2-y1) when h=1
                if abs(D) <= d_lim * h:
                    y0, y1, y2 = -a * h, 0.0, b * h
                    w0, w1, w2 = partial_weights(y0, y1, y2, h=h)
                    min_w = min(min_w, w0, w1, w2)
        if min_w >= h / 6.0:
            best_delta = d_lim

    print(f"Sampled grid count: {grid_n}x{grid_n} = {grid_n**2}")
    print(f"Largest tested delta_0 keeping min(dQ/dy_j) >= h/6: {best_delta:.2f}")


if __name__ == "__main__":
    main()