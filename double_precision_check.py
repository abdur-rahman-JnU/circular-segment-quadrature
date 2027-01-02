import math


def phi_coeffs(K=14):
    phi = []
    for n in range(1, K + 1):
        c = math.factorial(2 * n) / ((4**n) * (math.factorial(n) ** 2))
        phi.append(c * (4 * n) / (4 * n * n - 1))
    return phi


def f_direct(t):
    return math.asin(t) - t * math.sqrt(1.0 - t * t)


def f_series(t, phi):
    t2 = t * t
    p = phi[-1]
    for coef in reversed(phi[:-1]):
        p = p * t2 + coef
    return (t * t2) * p


def main():
    phi = phi_coeffs(14)
    print(f"{'t':>10} | {'direct':>22} | {'series':>22} | {'rel diff':>12} | {'<0.25':>5}")
    print("-" * 84)
    for exp in [-1, -2, -3, -4, -5, -6, -7]:
        t = 10.0**exp
        d = f_direct(t)
        s = f_series(t, phi)
        rel = abs(d - s) / abs(s) if s != 0 else 0.0
        flag = "yes" if t < 0.25 else "no"
        print(f"{t:10.1e} | {d:22.15e} | {s:22.15e} | {rel:12.3e} | {flag:>5}")


if __name__ == "__main__":
    main()
