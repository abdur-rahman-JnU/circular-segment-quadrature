import math


def lemma1_check(x0, y0, x1, y1, x2, y2):
    h = 0.5 * (x2 - x0)
    D = y0 - 2.0 * y1 + y2
    if D == 0.0:
        return True, 0.0, 0.0
    sigma_D = 1.0 if D > 0.0 else -1.0
    d_min = min(sigma_D * (y0 - y1), sigma_D * (y2 - y1))
    lhs = D * D
    rhs = 2.0 * (h * h + d_min * d_min)
    return lhs <= rhs, lhs, rhs


def main():
    # Unit circle arc with endpoints at -80 deg and +10 deg, evaluated at x-midpoint
    a_deg, b_deg = math.radians(-80.0), math.radians(10.0)
    x0, y0 = math.cos(a_deg), math.sin(a_deg)
    x2, y2 = math.cos(b_deg), math.sin(b_deg)
    x1 = 0.5 * (x0 + x2)
    # Upper minor-arc y at x1 on unit circle (if inside domain)
    span = max(0.0, 1.0 - x1 * x1)
    y1 = math.sqrt(span)

    ok, lhs, rhs = lemma1_check(x0, y0, x1, y1, x2, y2)
    print(f"x-midpoint check: (x0,y0)=({x0:.4f},{y0:.4f}), (x1,y1)=({x1:.4f},{y1:.4f}), (x2,y2)=({x2:.4f},{y2:.4f})")
    print(f"Lemma 1 satisfied: {ok} | D^2={lhs:.6f} vs 2*(h^2+d_min^2)={rhs:.6f}")


if __name__ == "__main__":
    main()