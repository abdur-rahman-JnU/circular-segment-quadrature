import math

def main():
    angles_deg = [-80.0, -35.0, 10.0]
    pts = [(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in angles_deg]
    for a, (x, y) in zip(angles_deg, pts):
        print(f"theta = {a:+5.1f} deg -> (x, y) = ({x:.6f}, {y:.6f})")

    # Since theta spans from -80 to +10 crossing 0 deg (vertical tangent at x=1),
    # the arc is NOT a single-valued graph y = g(x) over the panel.
    print("Note: The circular arc crosses theta = 0 deg (x = 1, vertical tangent), "
          "so it is multi-valued as a function of x.")

if __name__ == "__main__":
    main()