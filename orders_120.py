import math
import numpy as np

def qr_composite(f, a, b, N):
    h = (b - a) / (2 * N)
    y = [f(a + k*h) for k in range(2*N + 1)]
    phi = []
    for n in range(1, 15):
        c = math.factorial(2*n) / ((4**n) * (math.factorial(n)**2))
        phi.append(c * (4*n) / (4*n*n - 1))
    total = 0.0
    for i in range(N):
        y0, y1, y2 = y[2*i], y[2*i+1], y[2*i+2]
        D = y0 - 2.0*y1 + y2
        T = h * (y0 + y2)
        if D == 0.0:
            total += T
            continue
        dy1, dy2, dy = y1 - y0, y2 - y1, y2 - y0
        h2 = h * h
        l1l2 = math.sqrt((h2 + dy1*dy1) * (h2 + dy2*dy2))
        c2 = 4.0*h2 + dy*dy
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

def observed_order(f, a, b, exact, N1=32, N2=64):
    e1 = abs(qr_composite(f, a, b, N1) - exact)
    e2 = abs(qr_composite(f, a, b, N2) - exact)
    if e2 == 0 or e1 == 0:
        return None
    return math.log2(e1 / e2)

if __name__ == "__main__":
    tests = [
        ("exp(x)", math.exp, 0.0, 1.0, math.e - 1.0),
        ("sin(x)", math.sin, 0.0, math.pi, 2.0),
        ("cos(x)", math.cos, 0.0, 1.0, math.sin(1.0)),
        ("1/(1+x^2)", lambda x: 1.0/(1.0 + x*x), 0.0, 1.0, math.pi/4.0),
        ("exp(-x^2)", lambda x: math.exp(-x*x), 0.0, 1.0, 0.746824132812427),
        ("x^4", lambda x: x**4, 0.0, 1.0, 0.2),
    ]
    orders = []
    for name, f, a, b, ex in tests:
        p = observed_order(f, a, b, ex, 32, 64)
        if p is not None:
            orders.append(p)
            print(f"{name:<12}: p = {p:.4f}")
    print(f"Median observed order (N=32->64): {np.median(orders):.3f}")