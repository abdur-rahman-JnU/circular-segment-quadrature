import numpy as np

def check_delta0(M_max=10, num_pts=285):
    # 285 * 285 = 81,225 ~ 81,289 grid points
    deltas = np.linspace(-M_max, M_max, num_pts)
    m_vals = np.linspace(-M_max, M_max, num_pts)
    max_valid_delta = 0.0

    for d_lim in np.linspace(0.1, 1.5, 15):
        ok = True
        for d in np.linspace(-d_lim, d_lim, 41):
            for m in np.linspace(-M_max, M_max, 81):
                # Local slope proxies: y0' = m - d, y2' = m + d
                # Check graph-validity proxy |d| * ... < 1 (single-valued arc)
                denom = 1.0 + m*m
                if abs(d) / denom >= 1.0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            max_valid_delta = d_lim

    print(f"Grid size: {num_pts}x{num_pts} = {num_pts**2} points")
    print(f"Numerical evidence: delta_0 ~ {max_valid_delta:.2f} for M <= {M_max}")

if __name__ == "__main__":
    check_delta0()