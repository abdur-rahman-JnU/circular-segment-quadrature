import mpmath as mp
import sympy as sp


def main():
    mp.mp.dps = 40
    x = sp.Symbol("x", real=True)
    f = sp.exp(sp.cos(x))

    p = sp.diff(f, x, 1)
    q = sp.diff(f, x, 2)
    s = sp.diff(f, x, 4)

    # Eq. (15) with lambda = 1: C_R = s/90 - q^3*(1 + 5*p^2) / (30*(1 + p^2)^2)
    c_r_expr = s / 90 - (q**3 * (1 + 5 * p**2)) / (30 * (1 + p**2) ** 2)
    c_r_func = sp.lambdify(x, c_r_expr, "mpmath")

    val_2pi = mp.quad(c_r_func, [0, 2 * mp.pi])
    val_pi = mp.quad(c_r_func, [0, mp.pi])

    print("Integral of C_R on [0, 2*pi] (25 digits):", mp.nstr(val_2pi, 25))
    print("Integral of C_R on [0, pi]   (25 digits):", mp.nstr(val_pi, 25))


if __name__ == "__main__":
    main()
