import sympy as sp
import mpmath as mp

def main():
    mp.mp.dps = 30
    x = sp.Symbol('x', real=True)
    f = sp.exp(sp.cos(x))
    f1 = sp.diff(f, x)
    f2 = sp.diff(f, x, 2)
    f4 = sp.diff(f, x, 4)

    C_R_expr = -(1 + f1**2)**(-1) * f2**3 / 45 + (f4 - 3*f2**2*f1) / 90
    C_R_func = sp.lambdify(x, C_R_expr, 'mpmath')

    val = mp.quad(C_R_func, [0, mp.pi])
    print("Integral of C_R on [0, pi] (25 digits):")
    print(mp.nstr(val, 25))

if __name__ == "__main__":
    main()