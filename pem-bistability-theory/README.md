# Conceptual Mathematical Appendix (No Human Data Fitted): Period-Forced Bistability & Timing-Sensitivity Theory

> **Appendix classification:** This module is a **purely conceptual mathematical appendix with zero human data fitted**. It contains a standalone `numpy` + `scipy` ODE and boundary-value reproduction (**zero downloads, zero external files, zero participant data**) kept separate from the empirical cross-cohort modules above.

> **Critical unit caveat:** All demand/load values are **abstract model units**, where `1.0` unit equals one maximal exercise test in the toy feedback model. There is **no empirical conversion** from daily steps, walking, posture, or cognitive tasks to these model units. Likewise, the upper stable cycle is a mathematical state of the differential equation and has no established biological counterpart.

## Model Equations

Time is in days; `X` and `Y` are dimensionless state variables (`Y` represents modeled symptom burden):

```text
a * X' = k * U(t) + S(Y) - X
d * Y' = X + S(Y) - Y
S(Y)   = (b / 2) * Y^3 / (w^3 + Y^3)
```

Structural parameters of the fitted two-state feedback model: `a = 0.150000`, `d = 0.324060`, `k = 1.407765`, `b = 3.249933`, `w = 1.751247`. The zero-input fold ratio is `b / (3 * 2^(-2/3) * w) = 0.981957 < 1`, so there is a **unique** stable equilibrium at `U = 0` (full recovery after an isolated demand).

## Key Reproduced Results

All outputs are freshly integrated from the ODE/BVP inside `reproduce.py`:

- **Period-forced daily-demand bistability window (`T = 1.0 d`, narrow daily pulse `frac = 1.0`):** **`0.028247` to `0.339760` model units/day** (width `0.311513`). Two independent solvers—variational RK4 shooting and collocation BVP (`scipy.integrate.solve_bvp`)—agree to **`3.335e-10`** across `T = 0.25, 0.50, 1.00, 2.00` days. The BVP fold branches merge at a cusp endpoint **`T_cusp = 8.78886 d`**, **`q_cusp = 0.093200`** (`max RMS res = 4.99e-07`).
- **Two coexisting stable periodic cycles at `q = 0.10` (`frac = 1.0`):**
  - Lower stable cycle: **`0.0506–0.2370`** (mean `0.1436`, Floquet multipliers `0.00113, 0.05520`).
  - Middle saddle cycle: `1.6103–1.7918` (mean `1.7186`, unstable multiplier `2.70688`).
  - Upper stable cycle: **`2.5780–2.7677`** (mean `2.6813`, Floquet multipliers `0.00041, 0.36744`).
- **Trapping boxes & `0.47` vs `0.51` single-pulse bifurcation flip (verified with adaptive `DOP853`, `rtol = 3e-12, atol = 1e-14`):** Both trapping boxes at `q = 0.10` are strictly forward-invariant (`max |RK4 - DOP853| = 5.496e-10`). Starting on the lower cycle, a single additional pulse of **`0.47`** returns to the lower box (`[X, Y] = [0.002602, 0.051252]` at day 14), whereas **`0.51`** transitions into the upper box (`[1.254408, 2.580265]` at day 14).
- **Weak-modulation quadratic shift check (`T = 1.0 d, frac = 0.025`):** Finite shift divided by `eps^2` matches the analytic perturbative coefficient (`lower: +0.0000963 vs +0.0000963`; `upper: -0.0323584 vs -0.0323186`).
- **Calibration-free middle-pair convexity test (pure model, no human data):** Any positive mixture of independently decaying exponentials enforces `C >= 1.0` (outer pair ≥ inner pair at fixed mean date and assessment). Along the resolving slow passage of this model, `C = cos(pi * h / R) < 1.0` (`0.8660, 0.7071, 0.5000` for `h / R = 1/6, 1/4, 1/3`). In the full 2-state ODE at `q = 0.03` (`R = 12–28 d`, wait `+3 d`), the equal-mass inner pair exceeds the outer pair by `+1.47` to `+1.74` modeled burden units (`+84.12` to `+90.86 pp` at ideal zero uncertainty; real-world reporting noise, duration uncertainty, and background drift substantially attenuate this contrast).
- **Four-equivalence exactness check (`500` randomized ideal cases):** Recovers `[margin, t_exit, V, alpha]` with max errors `[2.46e-11, 1.76e-09, 2.31e-14, 6.42e-10]`.

## Limitations & Omitted Data-Bound Checks

- **Abstract units only:** No mapping exists from real-world physical, orthostatic, or cognitive activities to model units `U(t)`.
- **Observational non-uniqueness:** A finite middle-pair timing reversal challenges independent positive exponential decays, but does *not* uniquely prove permanent bistability—a delayed impulse response or transient slowly fading hidden memory can also produce finite-horizon reversals.
- **Data-bound checks omitted:** Empirical recovery-duration calibration and real-world daily step-count timing analyses require separate clinical diary/actigraphy cohorts and are intentionally omitted from this 100%-self-contained mathematical module.

## Usage

```bash
python reproduce.py
```

Dependencies: `numpy>=1.24`, `scipy>=1.11` (runtime ~25–30 s on a single CPU core).
