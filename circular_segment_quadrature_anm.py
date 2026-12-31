#!/usr/bin/env python3
"""Reference implementation and numerical experiments for
"Circular-segment quadrature rules based on the three-point circumcircle".
"""

import csv
import mpmath as mp

mp.mp.dps = 35
TIE_TOL = mp.mpf("1e-25")

PHI_COEFFS = [
    mp.binomial(2 * (k - 1), k - 1) / (mp.mpf(2) ** (2 * k - 3) * (2 * k + 1))
    for k in range(1, 15)
]


def qr_panel(y0, y1, y2, h, lam=mp.mpf(1), safeguard=False):
    z0, z1, z2 = mp.re(y0 / lam), mp.re(y1 / lam), mp.re(y2 / lam)
    D = z0 - 2 * z1 + z2
    T = h * (z0 + z2)
    if D == 0:
        return lam * T

    l1_sq = h ** 2 + (z1 - z0) ** 2
    l2_sq = h ** 2 + (z2 - z1) ** 2
    c_sq = 4 * h ** 2 + (z2 - z0) ** 2

    if safeguard:
        sgnD = 1 if D > 0 else -1
        d_min = min(sgnD * (z0 - z1), sgnD * (z2 - z1))
        if D ** 2 > 2 * (h ** 2 + d_min ** 2) * (1 + TIE_TOL):
            return lam * (h / 3) * (z0 + 4 * z1 + z2)

    val = mp.re(h * abs(D) / mp.sqrt(l1_sq * l2_sq))
    t = mp.mpf(1) if (mp.isnan(val) or val > 1) else val

    if t < mp.mpf("0.25"):
        S = (c_sq / 4) * sum(PHI_COEFFS[k] * (t ** (2 * k + 1)) for k in range(14))
    else:
        theta = 2 * mp.asin(t)
        R = mp.sqrt(c_sq) / (2 * t)
        S = mp.mpf("0.5") * (R ** 2) * (theta - mp.sin(theta))

    sigma = -1 if D > 0 else 1
    return lam * (T + sigma * S)


def qs_panel(y0, y1, y2, h, lam=mp.mpf(1)):
    z0, z1, z2 = mp.re(y0 / lam), mp.re(y1 / lam), mp.re(y2 / lam)
    D = z0 - 2 * z1 + z2
    T = h * (z0 + z2)
    if D == 0:
        return lam * T
    l1_sq = h ** 2 + (z1 - z0) ** 2
    l2_sq = h ** 2 + (z2 - z1) ** 2
    c_sq = 4 * h ** 2 + (z2 - z0) ** 2
    mu = c_sq / mp.sqrt(l1_sq * l2_sq)
    return lam * (T - (h * mu * D) / 6)


def sample_lam_auto(ys, a, b):
    rng = max(ys) - min(ys)
    return mp.mpf(1) if rng == 0 else rng / (mp.mpf(b) - mp.mpf(a))


def qr_composite(f, a, b, n_panels, lam=mp.mpf(1), safeguard=False, auto_lam=False):
    a, b = mp.mpf(a), mp.mpf(b)
    h = (b - a) / (2 * n_panels)
    ys = [mp.re(f(a + i * h)) for i in range(2 * n_panels + 1)]
    use_lam = sample_lam_auto(ys, a, b) if auto_lam else mp.mpf(lam)
    return sum(
        qr_panel(ys[2 * k], ys[2 * k + 1], ys[2 * k + 2], h, use_lam, safeguard)
        for k in range(n_panels)
    )


def qs_composite(f, a, b, n_panels, lam=mp.mpf(1), auto_lam=False):
    a, b = mp.mpf(a), mp.mpf(b)
    h = (b - a) / (2 * n_panels)
    ys = [mp.re(f(a + i * h)) for i in range(2 * n_panels + 1)]
    use_lam = sample_lam_auto(ys, a, b) if auto_lam else mp.mpf(lam)
    return sum(
        qs_panel(ys[2 * k], ys[2 * k + 1], ys[2 * k + 2], h, use_lam)
        for k in range(n_panels)
    )


def qr_extrap(f, a, b, n_panels_fine, lam=mp.mpf(1)):
    return (16 * qr_composite(f, a, b, n_panels_fine, lam)
            - qr_composite(f, a, b, n_panels_fine // 2, lam)) / 15


def trap_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    return h * (ys[0] / 2 + sum(ys[1:-1]) + ys[-1] / 2)


def simpson13_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    odd_sum = sum(ys[1:m:2])
    even_sum = sum(ys[2:m - 1:2]) if m > 2 else mp.mpf(0)
    return (h / 3) * (ys[0] + ys[-1] + 4 * odd_sum + 2 * even_sum)


def simpson38_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    s_mod0 = sum(ys[i] for i in range(1, m) if i % 3 == 0)
    s_other = sum(ys[i] for i in range(1, m) if i % 3 != 0)
    return (3 * h / 8) * (ys[0] + ys[-1] + 3 * s_other + 2 * s_mod0)


def boole_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    return sum(
        (2 * h / 45) * (7 * ys[4 * k] + 32 * ys[4 * k + 1]
                        + 12 * ys[4 * k + 2] + 32 * ys[4 * k + 3] + 7 * ys[4 * k + 4])
        for k in range(m // 4)
    )


def weddle_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    return sum(
        (3 * h / 10) * (ys[6 * k] + 5 * ys[6 * k + 1] + ys[6 * k + 2]
                        + 6 * ys[6 * k + 3] + ys[6 * k + 4] + 5 * ys[6 * k + 5] + ys[6 * k + 6])
        for k in range(m // 6)
    )


def _forward_diff(vals, order):
    d = list(vals)
    for _ in range(order):
        d = [d[i + 1] - d[i] for i in range(len(d) - 1)]
    return d[0]


def gregory_rule(f, a, b, m, r):
    a, b = mp.mpf(a), mp.mpf(b)
    h = (b - a) / m
    ys = [mp.re(f(a + i * h)) for i in range(m + 1)]
    base = h * (ys[0] / 2 + sum(ys[1:-1]) + ys[-1] / 2)
    coeffs = [
        mp.mpf(1) / 12,
        mp.mpf(1) / 24,
        mp.mpf(19) / 720,
        mp.mpf(3) / 160,
        mp.mpf(863) / 60480,
    ]
    corr = mp.mpf(0)
    for k in range(1, r + 1):
        df_L = _forward_diff(ys[:k + 1], k)
        df_R = _forward_diff(ys[-(k + 1):], k)
        corr += coeffs[k - 1] * (df_R + ((-1) ** k) * df_L)
    return base - h * corr


def cubic_spline_not_a_knot_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    h = (b - a) / m
    xs = [a + i * h for i in range(m + 1)]
    ys = [mp.re(f(x)) for x in xs]

    mat = mp.zeros(m + 1, m + 1)
    rhs = mp.zeros(m + 1, 1)
    mat[0, 0], mat[0, 1], mat[0, 2] = 1, -2, 1
    mat[m, m - 2], mat[m, m - 1], mat[m, m] = 1, -2, 1
    for i in range(1, m):
        mat[i, i - 1], mat[i, i], mat[i, i + 1] = h, 4 * h, h
        rhs[i, 0] = (3 / h) * (ys[i + 1] - 2 * ys[i] + ys[i - 1])

    c = mp.lu_solve(mat, rhs)
    total = mp.mpf(0)
    for i in range(m):
        ci, cip1 = c[i, 0], c[i + 1, 0]
        di = (cip1 - ci) / (3 * h)
        bi = (ys[i + 1] - ys[i]) / h - h * (2 * ci + cip1) / 3
        total += ys[i] * h + bi * (h ** 2) / 2 + ci * (h ** 3) / 3 + di * (h ** 4) / 4
    return total


def gl2_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    H = (b - a) / n_panels
    pt = 1 / mp.sqrt(3)
    total = mp.mpf(0)
    for k in range(n_panels):
        mid = a + (k + mp.mpf("0.5")) * H
        half = H / 2
        total += half * (mp.re(f(mid - half * pt)) + mp.re(f(mid + half * pt)))
    return total


def romberg_composite(f, a, b, n_panels):
    a, b = mp.mpf(a), mp.mpf(b)
    m = 2 * n_panels
    k_max = int(round(mp.log(m, 2))) + 1
    R = [[mp.mpf(0)] * k_max for _ in range(k_max)]
    R[0][0] = ((b - a) / 2) * (mp.re(f(a)) + mp.re(f(b)))
    for j in range(1, k_max):
        n_sub = 2 ** j
        h = (b - a) / n_sub
        R[j][0] = h * (
            mp.re(f(a)) / 2
            + sum(mp.re(f(a + i * h)) for i in range(1, n_sub))
            + mp.re(f(b)) / 2
        )
    for k in range(1, k_max):
        for j in range(k, k_max):
            R[j][k] = (4 ** k * R[j][k - 1] - R[j - 1][k - 1]) / (4 ** k - 1)
    return R[k_max - 1][k_max - 1]


FUNCTIONS_LIST = [
    ("1. Pure Circular Arc", lambda x: mp.sqrt(1 - x ** 2), 0, 1),
    ("2. Inverted Sagitta Arc", lambda x: 5 - mp.sqrt(25 - x ** 2), 0, 4),
    ("3. Scaled Elliptic Arc", lambda x: mp.sqrt(4 - 2 * x ** 2), 0, 1),
    ("4. Tilted Circular Arc", lambda x: mp.sqrt(4 - x ** 2) + x, 0, mp.mpf(3) / 2),
    ("5. Hyperbolic Conic Arc", lambda x: mp.sqrt(1 + mp.mpf("0.5") * x ** 2), 0, 2),
    ("6. Off-Center Circular Arc", lambda x: mp.sqrt(9 - (x - 1) ** 2), -1, 3),
    ("7. Surveying Pipe Section", lambda x: 10 - mp.sqrt(100 - x ** 2), -6, 6),
    ("8. Power Radical", lambda x: (1 - x ** 2) ** (mp.mpf(3) / 5), 0, mp.mpf(95) / 100),
    ("9. Asymmetric Radical", lambda x: mp.sqrt(x * (1 - x)), mp.mpf(1) / 10, mp.mpf(9) / 10),
    ("10. Square Root Slope", lambda x: mp.sqrt(x), mp.mpf(1) / 100, 1),
    ("11. Square Root Slope (x >= 1)", lambda x: mp.sqrt(x), 1, 5),
    ("12. Cube Root x^(1/3)", lambda x: x ** (mp.mpf(1) / 3), 0, 1),
    ("13. Cusp Power x^(2/3)", lambda x: x ** (mp.mpf(2) / 3), 0, 1),
    ("14. Fractional Power x^(2/5)", lambda x: x ** (mp.mpf(2) / 5), 0, 1),
    ("15. Relativistic Lorentz", lambda x: 1 / mp.sqrt(1 - x ** 2), 0, mp.mpf(95) / 100),
    ("16. Elliptic Bar Torsion", lambda x: x / mp.sqrt(1 - mp.mpf("0.5") * x ** 4), 0, mp.mpf(95) / 100),
    ("17. Chandrasekhar Mass", lambda x: x ** 2 / mp.sqrt(1 + x ** 2), 0, 3),
    ("18. Cissoid of Diocles Kernel", lambda x: mp.sqrt(x ** 3 / (2 - x)), 0, mp.mpf(9) / 5),
    ("19. Astroid Pedal Curve", lambda x: (1 - x ** (mp.mpf(2) / 3)) ** (mp.mpf(3) / 2), 0, 1),
    ("20. Tractrix Generating Kernel", lambda x: mp.sqrt(1 - x ** 2) / x, mp.mpf(1) / 5, 1),
    ("21. Cycloid Arch Height", lambda x: mp.sqrt(2 * x - x ** 2), 0, 2),
    ("22. Lemniscate Arc Kernel", lambda x: 1 / mp.sqrt(1 - x ** 4), 0, mp.mpf(9) / 10),
    ("23. Polynomial Degree 2", lambda x: x ** 2, 0, 2),
    ("24. Reciprocal 1/x^2 (Unit Scale)", lambda x: 1 / x ** 2, 1, 5),
    ("25. Reciprocal 100/x^2 (Scaled)", lambda x: 100 / x ** 2, 1, 5),
    ("26. Poly x^2 + 1", lambda x: x ** 2 + 1, 0, 2),
    ("27. Reciprocal 1/(x^2+1)", lambda x: 1 / (x ** 2 + 1), 0, 2),
    ("28. Polynomial Degree 3", lambda x: x ** 3, 0, 2),
    ("29. Reciprocal 1/x^3", lambda x: 1 / x ** 3, 1, 3),
    ("30. Poly x^3 + 1", lambda x: x ** 3 + 1, 0, 2),
    ("31. Reciprocal 1/(x^3 + 1)", lambda x: 1 / (x ** 3 + 1), 0, 2),
    ("32. Polynomial Degree 4", lambda x: x ** 4, 0, 2),
    ("33. Inflection Polynomial", lambda x: x ** 3 - 3 * x, 0, 2),
    ("34. Legendre Polynomial P4(x)", lambda x: (35 * x ** 4 - 30 * x ** 2 + 3) / 8, 0, mp.mpf(1) / 2),
    ("35. Chebyshev Polynomial T4(x)", lambda x: 8 * x ** 4 - 8 * x ** 2 + 1, 0, mp.mpf(1) / 2),
    ("36. Arctan Kernel [0, 2]", lambda x: 1 / (1 + x ** 2), 0, 2),
    ("37. Simple Reciprocal 1/x", lambda x: 1 / x, 1, 5),
    ("38. Shifted Reciprocal 1/(1 + x)", lambda x: 1 / (1 + x), 0, 4),
    ("39. Runge Phenomenon", lambda x: 1 / (1 + 25 * x ** 2), -1, 1),
    ("40. Biot-Savart Kernel", lambda x: 1 / (1 + x ** 2) ** (mp.mpf(3) / 2), 0, 4),
    ("41. Cauchy Density", lambda x: 1 / (mp.pi * (1 + x ** 2)), -3, 3),
    ("42. Student-t Density (v=3)", lambda x: (1 + x ** 2 / 3) ** (-2), -2, 2),
    ("43. Witch of Agnesi", lambda x: 8 / (x ** 2 + 4), -2, 2),
    ("44. Serpentine Curve", lambda x: 4 * x / (x ** 2 + 4), 0, 3),
    ("45. Lennard-Jones Repulsion", lambda x: 1 / x ** 6 - 2 / x ** 3, 1, mp.mpf(5) / 2),
    ("46. Gaussian Integral", lambda x: mp.exp(-x ** 2), 0, 1),
    ("47. Standard Exponential [0, 1]", lambda x: mp.exp(x), 0, 1),
    ("48. Exp(x) [-5, 0] (Decaying)", lambda x: mp.exp(x), -5, 0),
    ("49. Exp(x) [-1, 1] (Cross-Zero)", lambda x: mp.exp(x), -1, 1),
    ("50. Exp(-x) [0, 5] (Decaying)", lambda x: mp.exp(-x), 0, 5),
    ("51. Exp(-x) [-5, 0] (Growing)", lambda x: mp.exp(-x), -5, 0),
    ("52. Exp(-x) [-1, 1] (Cross-Zero)", lambda x: mp.exp(-x), -1, 1),
    ("53. Exp(1/x) [1, 2] (Well-Scaled)", lambda x: mp.exp(1 / x), 1, 2),
    ("54. Exp(1/x) [0.5, 2] (Steep)", lambda x: mp.exp(1 / x), mp.mpf(1) / 2, 2),
    ("55. Rapid Exponential", lambda x: mp.exp(3 * x), 0, 1),
    ("56. Quantum Oscillator", lambda x: (4 * x ** 2 - 2) * mp.exp(-x ** 2 / 2), -2, 2),
    ("57. Radial Gamma Density", lambda x: x ** 4 * mp.exp(-x), 0, 8),
    ("58. Log-Normal Density", lambda x: (1 / x) * mp.exp(-mp.log(x) ** 2 / 2), mp.mpf(1) / 10, 3),
    ("59. Dawson Integral Kernel", lambda x: mp.exp(x ** 2 - 4), 0, 2),
    ("60. Exponential Integral Kernel", lambda x: mp.exp(-x) / x, mp.mpf(1) / 2, 3),
    ("61. Beta Distribution Kernel", lambda x: x ** (mp.mpf(3) / 2) * (1 - x) ** (mp.mpf(5) / 2), 0, 1),
    ("62. Weibull Reliability Kernel", lambda x: 3 * x ** 2 * mp.exp(-x ** 3), 0, 2),
    ("63. Maxwell-Boltzmann Speed", lambda x: x ** 2 * mp.exp(-x ** 2), 0, mp.mpf(5) / 2),
    ("64. Rayleigh Distribution", lambda x: x * mp.exp(-x ** 2 / 2), 0, 3),
    ("65. Hermite-Gauss Wavefunction", lambda x: (2 * x ** 2 - 1) * mp.exp(-x ** 2 / 2), 0, 2),
    ("66. Log-Integral li(x)", lambda x: 1 / mp.log(x), 2, 10),
    ("67. Natural Logarithm [1, 3]", lambda x: mp.log(x), 1, 3),
    ("68. Natural Log [0.1, 2] (Near 0)", lambda x: mp.log(x), mp.mpf(1) / 10, 2),
    ("69. Dilogarithm Kernel", lambda x: mp.log(x) / (1 - x), mp.mpf(1) / 100, mp.mpf(99) / 100),
    ("70. Shifted Logarithm [0, 1]", lambda x: mp.log(1 + x), 0, 1),
    ("71. Quadratic Log Kernel", lambda x: mp.log(1 + x ** 2), 0, 2),
    ("72. Shannon Entropy Kernel", lambda x: -x * mp.log(x), mp.mpf(1) / 100, 1),
    ("73. Sinc Function", lambda x: mp.sin(x) / x, mp.mpf(1) / 1000, mp.pi),
    ("74. Fresnel Cosine", lambda x: mp.cos(x ** 2), 0, mp.sqrt(2 * mp.pi)),
    ("75. Arctan Substitution", lambda x: mp.sin(x) / (1 + mp.cos(x) ** 2), 0, mp.pi / 2),
    ("76. Chirp Wavelet", lambda x: mp.exp(-x ** 2) * mp.cos(5 * x ** 2), 0, 2),
    ("77. Fresnel Sine", lambda x: mp.sin(x ** 2), 0, 2),
    ("78. Cosine Integral Kernel", lambda x: (1 - mp.cos(x)) / x, mp.mpf(1) / 100, mp.pi),
    ("79. Damped Harmonic Wave", lambda x: mp.exp(-mp.mpf("0.5") * x) * mp.cos(x), 0, mp.mpf(3) / 2),
    ("80. Hyperbolic Sine", lambda x: mp.sinh(x), 0, 2),
    ("81. Gudermannian", lambda x: 2 * mp.atan(mp.exp(x)) - mp.pi / 2, 0, 3),
    ("82. Catenary Arch", lambda x: mp.cosh(x), -1, 1),
    ("83. Hyperbolic Tangent", lambda x: mp.tanh(x), 0, 2),
    ("84. Hyperbolic Secant", lambda x: mp.sech(x), -2, 2),
    ("85. Soliton KdV Wave", lambda x: mp.sech(x) ** 2, -2, 2),
    ("86. Inverse Sine", lambda x: mp.asin(x), 0, mp.mpf(95) / 100),
    ("87. Inverse Tangent", lambda x: mp.atan(x), 0, 2),
    ("88. Inverse Cosine", lambda x: mp.acos(x), 0, mp.mpf(95) / 100),
    ("89. Inverse Hyperbolic Sine", lambda x: mp.asinh(x), 0, 3),
    ("90. Inverse Hyperbolic Cosine", lambda x: mp.acosh(x), mp.mpf(105) / 100, 4),
    ("91. Inverse Hyperbolic Tangent", lambda x: mp.atanh(x), 0, mp.mpf(9) / 10),
    ("92. Planck Radiation", lambda x: x ** 3 / (mp.exp(x) - 1), mp.mpf(1) / 1000, 5),
    ("93. Debye Heat Kernel", lambda x: x ** 4 / (mp.exp(x) - 1), mp.mpf(1) / 100, 6),
    ("94. Fermi-Dirac Step", lambda x: 1 / (mp.exp(10 * (x - 2)) + 1), 0, 4),
    ("95. Fermi-Dirac 1/2", lambda x: mp.sqrt(x) / (mp.exp(x - 1) + 1), mp.mpf(1) / 100, 4),
    ("96. Fermi-Dirac 3/2", lambda x: x ** (mp.mpf(3) / 2) / (mp.exp(x - 2) + 1), mp.mpf(1) / 100, 6),
    ("97. Bose-Einstein Condensate", lambda x: mp.sqrt(x) / (mp.exp(x) - 1), mp.mpf(1) / 20, 4),
    ("98. GELU Activation", lambda x: (x / 2) * (1 + mp.erf(x / mp.sqrt(2))), -3, 3),
    ("99. Logistic Sigmoid", lambda x: 1 / (1 + mp.exp(-x)), -3, 3),
    ("100. Swish Activation", lambda x: x / (1 + mp.exp(-x)), -2, 2),
    ("101. Softplus Activation", lambda x: mp.log(1 + mp.exp(x)), -2, 2),
    ("102. Mish Activation", lambda x: x * mp.tanh(mp.log(1 + mp.exp(x))), -2, 2),
    ("103. Elliptic K(k)", lambda x: 1 / mp.sqrt(1 - (mp.mpf(4) / 5) * mp.sin(x) ** 2), 0, mp.pi / 2),
    ("104. Elliptic E(k)", lambda x: mp.sqrt(1 - (mp.mpf(9) / 10) * mp.sin(x) ** 2), 0, mp.pi / 2),
    ("105. Elliptic Integral Pi(n,k)", lambda x: 1 / ((1 - mp.mpf("0.5") * mp.sin(x) ** 2) * mp.sqrt(1 - (mp.mpf(4) / 5) * mp.sin(x) ** 2)), 0, mp.pi / 2),
    ("106. Bessel J0(x)", lambda x: mp.besselj(0, x), 0, 5),
    ("107. Bessel J1(x)", lambda x: mp.besselj(1, x), 0, 4),
    ("108. Airy Disc Optics", lambda x: (2 * mp.besselj(1, x) / x) ** 2, mp.mpf(1) / 1000, 8),
    ("109. Bessel J2(x)", lambda x: mp.besselj(2, x), 0, 5),
    ("110. Modified Bessel I0(x)", lambda x: mp.besseli(0, x), 0, 2),
    ("111. Modified Bessel K0(x)", lambda x: mp.besselk(0, x), mp.mpf(1) / 2, 3),
    ("112. Spherical Bessel j1(x)", lambda x: mp.sin(x) / x ** 2 - mp.cos(x) / x, mp.mpf(1) / 100, 4),
    ("113. Airy Function", lambda x: mp.airyai(x), 0, 5),
    ("114. Airy Bi Function", lambda x: mp.airybi(x), 0, 2),
    ("115. Log-Gamma", lambda x: mp.loggamma(x), 1, 5),
    ("116. Euler Gamma Function", lambda x: mp.gamma(x), 1, 4),
    ("117. Digamma Function", lambda x: mp.digamma(x), 1, 4),
    ("118. Trigamma Function", lambda x: mp.psi(1, x), 1, 4),
    ("119. Complementary Error", lambda x: mp.erfc(x), 0, 2),
    ("120. Error Function", lambda x: mp.erf(x), 0, 2),
]

CLASS_ARCS = set(range(1, 8)) | {9, 21}
CLASS_RADICAL = (set(range(8, 23)) - {9, 21}) | {24, 25, 27, 29, 31} | set(range(86, 92))
CLASS_STEEP = {8, 10, 12, 13, 14, 15, 16, 18, 19, 20, 86, 95, 96}
CLASS_POLY = {23, 26, 28, 30, 32, 33, 34, 35}
CLASS_LOG = {37, 38, 57, 58, 60, 66, 67, 68, 69, 70, 71, 72, 115, 116, 117, 118}
CLASS_OSC = {39, 73, 74, 75, 76, 77, 78, 79, 106, 107, 108, 109, 112, 113}
ALL_IDX = set(range(1, 121))
CLASS_SMOOTH = ALL_IDX - (CLASS_ARCS | CLASS_RADICAL | CLASS_POLY | CLASS_LOG | CLASS_OSC)

CLASS_ORDER = [
    ("Circular and conic arcs", CLASS_ARCS),
    ("Radical / inverse / algebraic", CLASS_RADICAL),
    ("steep-endpoint subset*", CLASS_STEEP),
    ("Logarithmic and gamma-type", CLASS_LOG),
    ("Smooth analytic", CLASS_SMOOTH),
    ("Polynomials", CLASS_POLY),
    ("Oscillatory or sharply peaked", CLASS_OSC),
    ("All", ALL_IDX),
]


def count_wins(data, a, b, idxs=None, tol=TIE_TOL):
    return sum(
        1 for r in data
        if (idxs is None or r["idx"] in idxs)
        and r.get(a) is not None and r.get(b) is not None
        and r[b] > tol and r[a] < r[b]
    )


def median_ratio(data, num_key, den_key, idxs=None, tol=TIE_TOL):
    vals = sorted(
        float(r[num_key] / r[den_key])
        for r in data
        if (idxs is None or r["idx"] in idxs)
        and r[den_key] > tol
    )
    if not vals:
        return float("inf")
    n = len(vals)
    return vals[n // 2] if n % 2 == 1 else 0.5 * (vals[n // 2 - 1] + vals[n // 2])


def _observed_order(ns, errs):
    xs = [mp.log(n) for n in ns]
    ys = [mp.log(e) for e in errs]
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    return -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def print_table_1():
    print("\n" + "=" * 84)
    print("TABLE 1: Local error constants for f(x)=e^x at m=0 (CR=-7/180, CS=1/90)")
    print("=" * 84)
    f = mp.exp
    CR, CS = mp.mpf(-7) / 180, mp.mpf(1) / 90
    print(f"{'h':>8} | {'(QR-I)/h^5':>14} | {'dev/h^2 (QR)':>14} | {'(QS-I)/h^5':>14} | {'dev/h^2 (QS)':>14}")
    print("-" * 84)
    for h_str in ["0.1", "0.05", "0.025", "0.0125"]:
        h = mp.mpf(h_str)
        exact = mp.exp(h) - mp.exp(-h)
        e_qr = (qr_panel(f(-h), f(0), f(h), h) - exact) / (h ** 5)
        e_qs = (qs_panel(f(-h), f(0), f(h), h) - exact) / (h ** 5)
        print(f"{h_str:>8} | {mp.nstr(e_qr, 9):>14} | {mp.nstr((e_qr - CR) / h ** 2, 6):>14} | "
              f"{mp.nstr(e_qs, 9):>14} | {mp.nstr((e_qs - CS) / h ** 2, 6):>14}")
    print(f"{'Theory':>8} | {mp.nstr(CR, 9):>14} | {'-':>14} | {mp.nstr(CS, 9):>14} | {'-':>14}")


def print_table_2():
    print("\n" + "=" * 84)
    print("TABLE 2: Composite errors at N=6 and log-log orders p over N=6,12,24,48,96")
    print("=" * 84)
    cases = [
        ("e^x on [0,1]", mp.exp, 0, 1),
        ("sin(x) on [0,pi]", mp.sin, 0, mp.pi),
        ("1/(1+x) on [0,1]", lambda x: 1 / (1 + x), 0, 1),
        ("ln(1+x) on [0,1]", lambda x: mp.log(1 + x), 0, 1),
        ("x^4 on [0,1]", lambda x: x ** 4, 0, 1),
    ]
    ns = [6, 12, 24, 48, 96]
    print(f"{'Integrand':<18} | {'QR(6)':>11} | {'QS(6)':>11} | {'Simp(6)':>11} | {'pQR':>5} | {'pQS':>5} | {'pSimp':>5}")
    print("-" * 84)
    for name, f, a, b in cases:
        exact = mp.quad(f, [mp.mpf(a), mp.mpf(b)])
        e_qr = [abs(exact - qr_composite(f, a, b, n)) for n in ns]
        e_qs = [abs(exact - qs_composite(f, a, b, n)) for n in ns]
        e_sp = [abs(exact - simpson13_composite(f, a, b, n)) for n in ns]
        print(f"{name:<18} | {mp.nstr(e_qr[0], 3):>11} | {mp.nstr(e_qs[0], 3):>11} | {mp.nstr(e_sp[0], 3):>11} | "
              f"{mp.nstr(_observed_order(ns, e_qr), 3):>5} | {mp.nstr(_observed_order(ns, e_qs), 3):>5} | "
              f"{mp.nstr(_observed_order(ns, e_sp), 3):>5}")


def print_table_3():
    print("\n" + "=" * 84)
    print("TABLE 3: Relative errors (%) for singular and infinite-domain integrals")
    print("=" * 84)
    cases = [
        ("Vertical tangent", "none, N=1", lambda x: mp.sqrt(1 - x ** 2), 0, 1, 1, mp.pi / 4),
        ("Removable", "f(0)=1, N=4", lambda x: mp.mpf(1) if x == 0 else mp.sin(x) / x, 0, mp.pi, 4, None),
        ("x^(-1/2) blow-up", "x=u^2, N=4", lambda u: 2 * mp.cos(u ** 2), 0, 1, 4, None),
        ("Logarithmic", "x=u^3, N=8", lambda u: 0 if u == 0 else -9 * (u ** 2) * mp.log(u), 0, 1, 8, mp.mpf(1)),
        ("Semi-inf exp(-x^2)", "t/(1-t), N=16", lambda t: 0 if t == 1 else mp.exp(-(t / (1 - t)) ** 2) / ((1 - t) ** 2), 0, 1, 16, mp.sqrt(mp.pi) / 2),
        ("Semi-inf 1/(1+x^4)", "t/(1-t), N=16", lambda t: 0 if t == 1 else 1 / ((1 + (t / (1 - t)) ** 4) * ((1 - t) ** 2)), 0, 1, 16, mp.pi / (2 * mp.sqrt(2))),
        ("Doubly inf", "t/(1-t^2), N=16", lambda t: 0 if abs(t) == 1 else mp.exp(-(t / (1 - t ** 2)) ** 2) * mp.cos(t / (1 - t ** 2)) * (1 + t ** 2) / ((1 - t ** 2) ** 2), -1, 1, 16, None),
    ]
    print(f"{'Regime':<20} | {'Treatment, N':<15} | {'QR (%)':>11} | {'QS (%)':>11} | {'Simp (%)':>11}")
    print("-" * 84)
    for regime, treat, f, a, b, n, exact in cases:
        if exact is None:
            exact = mp.quad(f, [mp.mpf(a), mp.mpf(b)])
        r_qr = 100 * abs(exact - qr_composite(f, a, b, n)) / abs(exact)
        r_qs = 100 * abs(exact - qs_composite(f, a, b, n)) / abs(exact)
        r_sp = 100 * abs(exact - simpson13_composite(f, a, b, n)) / abs(exact)
        print(f"{regime:<20} | {treat:<15} | {mp.nstr(r_qr, 3):>11} | {mp.nstr(r_qs, 3):>11} | {mp.nstr(r_sp, 3):>11}")


def print_table_4(master_err):
    print("\n" + "=" * 105)
    print("TABLE 4: Equal-cost comparison on 120 integrands by class (N=12 panels, 25 nodes, lam=1)")
    print("=" * 105)
    print(f"{'Class':<30} | {'No.':>3} | {'QR<S':>4} | {'QRsf<S':>6} | {'QS<S':>4} | {'QR<GL2':>6} | {'Best':>4} | {'Med QR/S':>9} | {'Med QS/S':>9}")
    print("-" * 105)
    for cname, idxs in CLASS_ORDER:
        qr_s = count_wins(master_err, "QR", "Simp13", idxs)
        qrsf_s = count_wins(master_err, "QR_safe", "Simp13", idxs)
        qs_s = count_wins(master_err, "QS", "Simp13", idxs)
        qr_g = count_wins(master_err, "QR", "GL2", idxs)
        best = sum(
            1 for r in master_err
            if r["idx"] in idxs
            and min(r["QR"], r["QS"]) < min(r["Trap"], r["Simp13"], r["Simp38"], r["Greg3"], r["Spline"])
            and min(r["Trap"], r["Simp13"], r["Simp38"], r["Greg3"], r["Spline"]) > TIE_TOL
        )
        m_qr = median_ratio(master_err, "QR", "Simp13", idxs)
        m_qs = median_ratio(master_err, "QS", "Simp13", idxs)
        m_qr_s = "0 (rnd)" if m_qr < 1e-15 else f"{m_qr:.3g}"
        m_qs_s = "0 (rnd)" if m_qs < 1e-15 else f"{m_qs:.3g}"
        print(f"{cname:<30} | {len(idxs):>3} | {qr_s:>4} | {qrsf_s:>6} | {qs_s:>4} | {qr_g:>6} | {best:>4} | {m_qr_s:>9} | {m_qs_s:>9}")


def print_table_5(master_err):
    print("\n" + "=" * 84)
    print("TABLE 5: Absolute errors for 15 selected integrands (N=12 panels, 25 nodes)")
    print("=" * 84)
    sel = [1, 7, 5, 83, 10, 19, 23, 36, 47, 67, 73, 75, 88, 103, 106]
    by_idx = {r["idx"]: r for r in master_err}
    print(f"{'#':>3} | {'Integrand':<28} | {'QR Exact':>10} | {'QS Simp':>10} | {'Simp 1/3':>10} | {'Greg (3)':>10}")
    print("-" * 84)
    for i in sel:
        r = by_idx[i]
        print(f"{i:>3} | {r['name'][:28]:<28} | {mp.nstr(r['QR'], 3):>10} | {mp.nstr(r['QS'], 3):>10} | "
              f"{mp.nstr(r['Simp13'], 3):>10} | {mp.nstr(r['Greg3'], 3):>10}")


def print_table_6():
    print("\n" + "=" * 78)
    print("TABLE 6: Engineering cross-section area errors (m^2), lam=1")
    print("=" * 78)
    f_circ = lambda x: 4 + mp.sqrt(mp.mpf("6.5") ** 2 - x ** 2) - mp.sqrt(mp.mpf("6.5") ** 2 - 25)
    f_elli = lambda x: 4 * mp.sqrt(1 - (x ** 2) / 25)
    ex_circ = mp.quad(f_circ, [-5, 5])
    ex_elli = 10 * mp.pi
    print(f"{'Profile':<16} | {'N':>3} | {'QR':>12} | {'QS':>12} | {'Simpson':>12}")
    print("-" * 78)
    for pname, f, ex in [("Circular arch", f_circ, ex_circ), ("Elliptic arch", f_elli, ex_elli)]:
        for n in [4, 8, 12]:
            e_qr = abs(ex - qr_composite(f, -5, 5, n))
            e_qs = abs(ex - qs_composite(f, -5, 5, n))
            e_sp = abs(ex - simpson13_composite(f, -5, 5, n))
            qr_s = "0" if e_qr < mp.mpf("1e-13") else mp.nstr(e_qr, 3)
            print(f"{pname:<16} | {n:>3} | {qr_s:>12} | {mp.nstr(e_qs, 3):>12} | {mp.nstr(e_sp, 3):>12}")


def print_table_7():
    print("\n" + "=" * 88)
    print("TABLE 7(a): Relative error of QR for alpha*e^x on [0,1] (N=12 panels)")
    print("=" * 88)
    alphas = [mp.mpf("0.01"), mp.mpf("0.1"), mp.mpf("1"), mp.mpf("10"), mp.mpf("100")]
    ex_e = mp.e - 1
    e_simp_rel = abs(ex_e - simpson13_composite(mp.exp, 0, 1, 12)) / ex_e
    e_auto_rel = abs(ex_e - qr_composite(mp.exp, 0, 1, 12, auto_lam=True)) / ex_e
    print(f"{'alpha':>8} | {'QR, lam=1':>14} | {'QR, lam_auto':>14} | {'Simpson':>14}")
    print("-" * 60)
    for al in alphas:
        f_al = lambda x, _a=al: _a * mp.exp(x)
        r_qr = abs(al * ex_e - qr_composite(f_al, 0, 1, 12, lam=1)) / (al * ex_e)
        print(f"{mp.nstr(al, 3):>8} | {mp.nstr(r_qr, 3):>14} | {mp.nstr(e_auto_rel, 3):>14} | {mp.nstr(e_simp_rel, 3):>14}")

    print("\n" + "=" * 88)
    print("TABLE 7(b): Wins QR < Simpson by class for alpha in {0.01, 0.1, 1, 10, 100} and lam_auto")
    print("=" * 88)
    alpha_wins = {al: {} for al in alphas}
    auto_wins = {}
    for idx, (_, f_orig, a, b) in enumerate(FUNCTIONS_LIST, start=1):
        f = lambda x, _f=f_orig: mp.re(_f(x))
        a_mp, b_mp = mp.mpf(a), mp.mpf(b)
        exact = mp.re(mp.quad(f, [a_mp, b_mp]))
        e_simp = abs(exact - simpson13_composite(f, a_mp, b_mp, 12))
        e_auto = abs(exact - qr_composite(f, a_mp, b_mp, 12, auto_lam=True))
        auto_wins[idx] = (e_simp > TIE_TOL and e_auto < e_simp)
        for al in alphas:
            f_al = lambda x, _f=f, _a=al: _a * _f(x)
            e_qr = abs(al * exact - qr_composite(f_al, a_mp, b_mp, 12, lam=1))
            alpha_wins[al][idx] = (al * e_simp > TIE_TOL and e_qr < al * e_simp)

    print(f"{'Class':<30} | {'No.':>3} | {'0.01':>4} | {'0.1':>4} | {'1':>4} | {'10':>4} | {'100':>4} | {'auto':>4}")
    print("-" * 88)
    for cname, idxs in CLASS_ORDER:
        cnts = [sum(1 for i in idxs if alpha_wins[al][i]) for al in alphas]
        c_auto = sum(1 for i in idxs if auto_wins[i])
        print(f"{cname:<30} | {len(idxs):>3} | {cnts[0]:>4} | {cnts[1]:>4} | {cnts[2]:>4} | {cnts[3]:>4} | {cnts[4]:>4} | {c_auto:>4}")


def print_table_8():
    print("\n" + "=" * 84)
    print("TABLE 8: Absolute errors (observed order) for sqrt(x) on [0,1] (exact=2/3)")
    print("=" * 84)
    f = mp.sqrt
    exact = mp.mpf(2) / 3
    prev = None
    print(f"{'N':>4} | {'QR (order)':>22} | {'QS (order)':>22} | {'Simpson (order)':>22}")
    print("-" * 84)
    for n in [4, 8, 16, 32, 64, 128, 256, 512]:
        e_qr = abs(exact - qr_composite(f, 0, 1, n))
        e_qs = abs(exact - qs_composite(f, 0, 1, n))
        e_sp = abs(exact - simpson13_composite(f, 0, 1, n))
        if prev is None:
            print(f"{n:>4} | {mp.nstr(e_qr, 3):>22} | {mp.nstr(e_qs, 3):>22} | {mp.nstr(e_sp, 3):>22}")
        else:
            p_qr = mp.log(prev[0] / e_qr, 2)
            p_qs = mp.log(prev[1] / e_qs, 2)
            p_sp = mp.log(prev[2] / e_sp, 2)
            print(f"{n:>4} | {f'{mp.nstr(e_qr, 3)} ({mp.nstr(p_qr, 3)})':>22} | "
                  f"{f'{mp.nstr(e_qs, 3)} ({mp.nstr(p_qs, 3)})':>22} | "
                  f"{f'{mp.nstr(e_sp, 3)} ({mp.nstr(p_sp, 3)})':>22}")
        prev = (e_qr, e_qs, e_sp)


def print_table_b1(master_err):
    print("\n" + "=" * 78)
    print("TABLE B1: Extrapolated QR* (6 & 12 panels, 25 nodes) vs classical rules")
    print("=" * 78)
    print(f"{'Class':<30} | {'No.':>3} | {'vs Simp':>7} | {'vs Boole':>8} | {'vs Weddle':>9}")
    print("-" * 78)
    for cname, idxs in CLASS_ORDER:
        print(f"{cname:<30} | {len(idxs):>3} | {count_wins(master_err, 'QR*', 'Simp13', idxs):>7} | "
              f"{count_wins(master_err, 'QR*', 'Boole', idxs):>8} | {count_wins(master_err, 'QR*', 'Weddle', idxs):>9}")


def _eval_all_for_n(n_panels):
    m = 2 * n_panels
    is_pow2 = (m & (m - 1)) == 0
    rows = []
    for idx, (name, f_orig, a, b) in enumerate(FUNCTIONS_LIST, start=1):
        f = lambda x, _f=f_orig: mp.re(_f(x))
        a_mp, b_mp = mp.mpf(a), mp.mpf(b)
        exact = mp.re(mp.quad(f, [a_mp, b_mp]))
        rows.append({
            "idx": idx,
            "name": name,
            "exact": exact,
            "Trap": abs(exact - trap_composite(f, a_mp, b_mp, n_panels)),
            "Simp13": abs(exact - simpson13_composite(f, a_mp, b_mp, n_panels)),
            "Simp38": abs(exact - simpson38_composite(f, a_mp, b_mp, n_panels)),
            "QR": abs(exact - qr_composite(f, a_mp, b_mp, n_panels, 1, False)),
            "QR_safe": abs(exact - qr_composite(f, a_mp, b_mp, n_panels, 1, True)),
            "QS": abs(exact - qs_composite(f, a_mp, b_mp, n_panels)),
            "QR*": abs(exact - qr_extrap(f, a_mp, b_mp, n_panels)) if n_panels % 2 == 0 else None,
            "Boole": abs(exact - boole_composite(f, a_mp, b_mp, n_panels)) if m % 4 == 0 else None,
            "Weddle": abs(exact - weddle_composite(f, a_mp, b_mp, n_panels)) if m % 6 == 0 else None,
            "Greg3": abs(exact - gregory_rule(f, a_mp, b_mp, m, 2)),
            "Greg5": abs(exact - gregory_rule(f, a_mp, b_mp, m, 5)),
            "Spline": abs(exact - cubic_spline_not_a_knot_composite(f, a_mp, b_mp, n_panels)),
            "GL2": abs(exact - gl2_composite(f, a_mp, b_mp, n_panels)),
            "Romberg": abs(exact - romberg_composite(f, a_mp, b_mp, n_panels)) if is_pow2 else None,
        })
    return rows


def print_table_c1(data_by_n):
    print("\n" + "=" * 96)
    print("TABLE C1: Equal-node comparison (17, 25, 33 nodes) vs classical, Gregory, Spline, Romberg")
    print("=" * 96)
    print(f"{'Rule':<5} | {'Nodes':>5} | {'Simp':>5} | {'Boole':>5} | {'Weddl':>5} | {'Greg3':>5} | {'Greg5':>5} | {'Splin':>5} | {'Romb':>5}")
    print("-" * 96)
    for rule in ["QR", "QR*"]:
        for n in [8, 12, 16]:
            d = data_by_n[n]
            nodes = 2 * n + 1
            def fmt(col):
                return "-" if all(r[col] is None for r in d) else str(count_wins(d, rule, col))
            print(f"{rule:<5} | {nodes:>5} | {fmt('Simp13'):>5} | {fmt('Boole'):>5} | {fmt('Weddle'):>5} | "
                  f"{fmt('Greg3'):>5} | {fmt('Greg5'):>5} | {fmt('Spline'):>5} | {fmt('Romberg'):>5}")


def save_aligned_benchmark_csv(master_err, output_csv="full_120_benchmark.csv"):
    cols = [
        "name", "exact", "Trap", "Simp13", "Simp38", "QR", "QR_safe",
        "QS", "QR*", "Boole", "Weddle", "Greg3", "Greg5", "Spline", "GL2",
    ]
    rows = []
    for r in master_err:
        rows.append([
            r["name"],
            mp.nstr(r["exact"], 10),
            *["" if r[c] is None else mp.nstr(r[c], 4) for c in cols[2:]],
        ])

    widths = [max(len(cols[j]), max(len(row[j]) for row in rows)) + 2 for j in range(len(cols))]

    def fmt_row(row):
        formatted = [row[0].ljust(widths[0])]
        formatted.extend(row[j].rjust(widths[j]) for j in range(1, len(cols)))
        return formatted

    with open(output_csv, "w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(fmt_row(cols))
        for row in rows:
            writer.writerow(fmt_row(row))


def run_all(output_csv="full_120_benchmark.csv"):
    print_table_1()
    print_table_2()
    print_table_3()

    print("\nEvaluating all 120 functions at N=8 (17 nodes), N=12 (25 nodes), N=16 (33 nodes)...")
    data_by_n = {n: _eval_all_for_n(n) for n in (8, 12, 16)}
    master_err = data_by_n[12]

    print_table_4(master_err)
    print_table_5(master_err)
    print_table_6()
    print_table_7()
    print_table_8()
    print_table_b1(master_err)
    print_table_c1(data_by_n)

    save_aligned_benchmark_csv(master_err, output_csv)
    print(f"\nSaved full 120-function benchmark table (N=12) to {output_csv}")


if __name__ == "__main__":
    run_all()