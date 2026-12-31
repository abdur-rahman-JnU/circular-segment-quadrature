# Circular-Segment Quadrature Rules ($Q_R$, $Q_S$, and $Q_R^*$)

Reference implementations and benchmark datasets accompanying the manuscript:
**"Circular-segment quadrature rules based on the three-point circumcircle"**  
*Authors: Md. Abdur Rahman, Md. Sindid Safwanur Kouly, Dr. Mostak Ahmed*

## Repository Contents

* **`circular_segment_quadrature_anm.py`**: Arbitrary-precision (`mpmath`, 35 decimal digits) Python implementation of single-panel and composite $Q_R$, simplified algebraic $Q_S$, Richardson-extrapolated $Q_R^*$, and comparison rules (Trapezoidal, Simpson's 1/3 & 3/8, Boole, Weddle, Gregory, Not-a-knot Cubic Spline, GL2, and Romberg). Reproduces Tables 1–8, B1, and C1.
* **`circular_segment_quadrature_anm.wl`**: 30-digit arbitrary-precision Wolfram Mathematica script (tested on Mathematica 11.3+) implementing the same rules, Lemma 1 graph-validity safeguards, small-curvature Maclaurin series ($t < 1/4$), and all numerical tables.
* **`full_120_benchmark.csv`**: Complete benchmark dataset containing exact values and absolute errors across all 120 test integrands ($N = 12$ panels, 25 nodes).

## Usage

* **Python:**
  ```bash
  pip install mpmath
  python circular_segment_quadrature_anm.py
  ```
* **Mathematica:**
  Open `circular_segment_quadrature_anm.wl` in Wolfram Mathematica and press **Shift + Enter** (or run from a notebook):
  ```mathematica
  Get["circular_segment_quadrature_anm.wl"]
  ```
