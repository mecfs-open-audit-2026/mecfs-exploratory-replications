# Conceptual Mathematical Appendix: Period-Forced Bistability and Timing Sensitivity

> **Research use only — not clinical advice:** Purely conceptual mathematical appendix with zero human data fitted; offers no clinical guidance or pacing rule.

**Verdict / Evidence Strength:** *Conceptual mathematical appendix — exact numerical ODE/BVP properties verified across independent solvers; zero human data fitted and no empirical conversion to real-world activity.*  
**Access:** 100% Public (standalone script; zero downloads, external files, or participant data)  
**Critical unit caveat:** All demand values are abstract model units (1.0 unit equals one maximal exercise test in the toy model). No empirical conversion exists from steps, walking, posture, or cognitive tasks to these units, and the upper cycle has no established biological counterpart.

## Summary

A central theoretical question in post-exertional malaise is whether a system that recovers fully at rest can still become trapped in a high-symptom state under repeated daily demands. This appendix solves a two-state nonlinear feedback equation showing that periodic daily forcing can create two coexisting stable cycles—low-burden and high-burden—even when zero load has one healthy steady state. A single extra pulse can cross the threshold between cycles, and closely spaced stressors yield higher modeled burden than widely spaced equal stressors. Because every unit is conceptual, the model frames a falsifiable timing hypothesis rather than empirical evidence for bistability.

## Main findings

Time is in days, with dimensionless variables `X` (internal load) and `Y` (modeled symptom burden) driven by `U(t)`:

```text
a * X' = k * U(t) + S(Y) - X
d * Y' = X + S(Y) - Y
S(Y)   = (b / 2) * Y^3 / (w^3 + Y^3)
```

With fixed parameters (`a = 0.150000`, `d = 0.324060`, `k = 1.407765`, `b = 3.249933`, `w = 1.751247`), the zero-input fold ratio is 0.981957 (< 1), guaranteeing one healthy equilibrium at `U = 0`. Under daily forcing (`T = 1.0 d`, `frac = 1.0`), RK4 shooting and collocation (`solve_bvp`) agree to 3.335e-10 across `T = 0.25–2.00 d` and trace a bistability window from 0.028247 to 0.339760 model units per day. At `q = 0.10`, forward-invariant trapping boxes separate a lower cycle (mean 0.1436) from an upper cycle (mean 2.6813): a pulse of 0.47 returns to the lower box by day 14, whereas 0.51 flips into the upper box. Along the resolving slow passage (`q = 0.03`), the model breaks the convexity bound (`C >= 1.0`) of any positive mixture of independent exponential decays, giving `C = cos(pi * h / R) < 1.0`.

| Check in `reproduce.py` | Reproduced Output | Verification |
|---|---|---|
| Daily bistability (`T = 1.0 d`) | 0.028247 to 0.339760 units/day (width 0.311513) | RK4 vs `solve_bvp` diff 3.335e-10 |
| Cusp endpoint | `T_cusp = 8.78886 d`, `q_cusp = 0.093200` | Max RMS residual 4.99e-07 |
| Cycles at `q = 0.10` | Lower 0.051–0.237; saddle 1.610–1.792; upper 2.578–2.768 | Floquet: 0.0552, 2.7069, 0.3674 |
| Single-pulse flip (`q = 0.10`) | 0.47 → `[0.0026, 0.0513]`; 0.51 → `[1.2544, 2.5803]` | `DOP853` max diff 5.496e-10 |
| Weak modulation (`frac = 0.025`) | Lower +0.0000963 vs +0.0000963; upper -0.03236 vs -0.03232 | Matches analytic `eps^2` term |
| Middle-pair convexity (`q = 0.03`) | `C = 0.866, 0.707, 0.500`; inner excess +1.47 to +1.74 | Zero-noise ideal (+84 to +91 pp) |
| Four-equivalence (500 cases) | Recovers `[margin, t_exit, V, alpha]` | Max error <= 1.76e-09 |

## What holds up and limits

The bifurcation curves, trapping boxes, and convexity inequalities are exact mathematical properties of these equations. Three limits apply: abstract model units cannot convert to real-world activity, finite-horizon timing reversals do not uniquely establish permanent bistability (delayed impulse responses or slowly fading hidden memory can mimic them), and reporting noise plus drift attenuate ideal contrasts. Empirical diary checks are omitted.

## Open questions / next checks

1. In prospective symptom diaries paired with actigraphy, do closely spaced equal-load pairs produce higher post-exertion burden than widely spaced pairs (`C < 1`)?
2. Can longitudinal wearable and symptom records distinguish permanent bistable shifts from transient slowly decaying impulse responses?

## Reproduce

```bash
python reproduce.py
```

Dependencies: `numpy>=1.24`, `scipy>=1.11` (~25–30 s on one CPU core).
