import math

def error_constant(f1, f2, f4, lam):
    # Leading error coefficient scaling with coordinate ratio lambda
    s = lam * f1
    return -(1.0 / 90.0) * f4 + (lam**2 / 45.0) * (f2**3) / ((1.0 + s*s)**2)

if __name__ == "__main__":
    # Test point f'(x)=1, f''(x)=1, f''''(x)=1
    for lam in [0.5, 1.0, 2.0, 3.0]:
        c = error_constant(1.0, 1.0, 1.0, lam)
        print(f"lambda = {lam:3.1f} | leading constant = {c:+.6e}")