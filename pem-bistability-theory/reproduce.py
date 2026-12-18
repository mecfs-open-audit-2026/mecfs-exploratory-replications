#!/usr/bin/env python3
"""
100% self-contained mathematical ODE and boundary-value reproduction for
period-forced bistability, single-pulse bifurcation flip, trapping boxes,
calibration-free middle-pair timing sensitivity, and four-equivalence
recovery in a two-state nonlinear feedback model.

ZERO downloads, ZERO external files, pure numpy + scipy.

Model equations (time in days; dimensionless symptom/load units):
    a * X' = k * U(t) + S(Y) - X
    d * Y' = X + S(Y) - Y
    S(Y)   = (b / 2) * Y^3 / (w^3 + Y^3)

CRITICAL CAVEAT: Model load units are abstract (1 unit = 1 maximal exercise
test in the fitted toy model). There is NO empirical conversion from daily
steps, posture, walking, or cognitive tasks to these units.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq, root
from scipy.special import ndtr

# Structural ODE parameters of the fitted two-state feedback model
# (a = tau_E, d = tau_F, k = input gain, b = feedback strength, w = half-saturation)
A = 0.15000024783669602
D = 0.32405971392005906
K = 1.4077646384607583
B = 3.249933024929872
W = 1.7512469068347811
C_ZERO_BIF = 3.0 * (2.0 ** (-2.0 / 3.0))  # threshold for autonomous bistability at U=0


def hill(y: float | np.ndarray, w: float = W) -> float | np.ndarray:
    y3 = y**3
    return y3 / (w**3 + y3)


def d_hill(y: float | np.ndarray, w: float = W) -> float | np.ndarray:
    return 3.0 * (w**3) * (y**2) / ((w**3 + y**3) ** 2)


def g_func(y: float | np.ndarray, beta: float = B, w: float = W) -> float | np.ndarray:
    return y - beta * hill(y, w)


def dg_func(y: float | np.ndarray, beta: float = B, w: float = W) -> float | np.ndarray:
    return 1.0 - beta * d_hill(y, w)


def G_func(y: float | np.ndarray, beta: float = B, k: float = K, w: float = W) -> float | np.ndarray:
    return g_func(y, beta, w) / k


def d2G_func(y: float | np.ndarray, beta: float = B, k: float = K, w: float = W) -> float | np.ndarray:
    return -(beta / k) * 6.0 * (w**3) * y * (w**3 - 2.0 * (y**3)) / ((w**3 + y**3) ** 3)


def fixed_point(y: float, q: float, beta: float = B, k: float = K, w: float = W) -> np.ndarray:
    return np.array([k * q + 0.5 * beta * hill(y, w), y], dtype=float)


def autonomous_folds(beta: float = B, k: float = K, w: float = W) -> list[np.ndarray]:
    y0 = w * (2.0 ** (-1.0 / 3.0))
    if dg_func(y0, beta, w) >= 0.0:
        return []
    yy = [brentq(dg_func, lo, hi, args=(beta, w)) for lo, hi in ((y0, 10.0 * w), (0.0, y0))]
    return [fixed_point(y, float(G_func(y, beta, k, w)), beta, k, w) for y in yy]


def autonomous_roots(q: float, beta: float = B, k: float = K, w: float = W) -> list[np.ndarray]:
    def fn(y: float) -> float:
        return float(g_func(y, beta, w) - q * k)

    fs = autonomous_folds(beta, k, w)
    breaks = [0.0] + [u[1] for u in fs[::-1]] + [max(w, q * k + beta) + 1.0]
    return [
        fixed_point(brentq(fn, lo, hi), q, beta, k, w)
        for lo, hi in zip(breaks[:-1], breaks[1:])
        if fn(lo) * fn(hi) <= 0.0
    ]


def forcing_kernel(x: np.ndarray | float) -> np.ndarray | float:
    return np.exp(-0.5 * ((x - 0.05) / 0.08) ** 2) / (0.08 * np.sqrt(2.0 * np.pi) * ndtr(0.05 / 0.08))


def build_wave(period: float = 1.0, frac: float = 1.0, n: int = 200) -> np.ndarray:
    t = np.arange(2 * n + 1)[None, :] * period / (2.0 * n) + np.arange(0.0, 1.15, period)[:, None]
    return (1.0 - frac) + frac * forcing_kernel(t).sum(axis=0) * period


def rhs_variational(state: np.ndarray, u: float, beta: float = B, k: float = K) -> np.ndarray:
    x, y, a1, a2, b1, b2 = state
    y3 = y * y * y
    denom = W**3 + y3
    s_val = 0.5 * beta * y3 / denom
    r_val = 1.5 * beta * (W**3) * (y * y) / (denom * denom)
    return np.array([
        (k * u + s_val - x) / A,
        (x + s_val - y) / D,
        (r_val * b1 - a1) / A,
        (r_val * b2 - a2) / A,
        (a1 + (r_val - 1.0) * b1) / D,
        (a2 + (r_val - 1.0) * b2) / D,
    ])


def shoot_variational(
    q: float,
    wave: np.ndarray,
    init_xy: np.ndarray,
    h: float,
    beta: float = B,
    k: float = K,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    v = np.array([init_xy[0], init_xy[1], 1.0, 0.0, 0.0, 1.0], dtype=float)
    n_steps = len(wave) // 2
    y_trace = np.empty(n_steps + 1, dtype=float)
    y_trace[0] = init_xy[1]
    for j in range(n_steps):
        u0 = q * wave[2 * j]
        u1 = q * wave[2 * j + 1]
        u2 = q * wave[2 * j + 2]
        k1 = h * rhs_variational(v, u0, beta, k)
        k2 = h * rhs_variational(v + 0.5 * k1, u1, beta, k)
        k3 = h * rhs_variational(v + 0.5 * k2, u1, beta, k)
        k4 = h * rhs_variational(v + k3, u2, beta, k)
        v = v + (k1 + 2.0 * (k2 + k3) + k4) / 6.0
        y_trace[j + 1] = v[1]
    return v[:2], v[2:].reshape((2, 2)), y_trace


def step_day_rk4(x: float, y: float, u: float, wave: np.ndarray, beta: float = B, k: float = K) -> tuple[float, float]:
    h = 2.0 / (len(wave) - 1)
    w3 = W * W * W
    half_b = 0.5 * beta
    for i in range(len(wave) // 2):
        u0 = u * wave[2 * i]
        u1 = u * wave[2 * i + 1]
        u2 = u * wave[2 * i + 2]
        y3 = y * y * y
        s = half_b * y3 / (w3 + y3)
        r1 = h * (k * u0 + s - x) / A
        r2 = h * (x + s - y) / D
        yt = y + 0.5 * r2
        y3 = yt * yt * yt
        s = half_b * y3 / (w3 + y3)
        s1 = h * (k * u1 + s - x - 0.5 * r1) / A
        s2 = h * (x + 0.5 * r1 + s - yt) / D
        yt = y + 0.5 * s2
        y3 = yt * yt * yt
        s = half_b * y3 / (w3 + y3)
        t1 = h * (k * u1 + s - x - 0.5 * s1) / A
        t2 = h * (x + 0.5 * s1 + s - yt) / D
        yt = y + t2
        y3 = yt * yt * yt
        s = half_b * y3 / (w3 + y3)
        v1 = h * (k * u2 + s - x - t1) / A
        v2 = h * (x + t1 + s - yt) / D
        x += (r1 + 2.0 * s1 + 2.0 * t1 + v1) / 6.0
        y += (r2 + 2.0 * s2 + 2.0 * t2 + v2) / 6.0
    return x, y


def run_series(u_seq: np.ndarray, wave: np.ndarray, x0: float, y0: float, beta: float = B, k: float = K) -> np.ndarray:
    out = np.empty((len(u_seq) + 1, 2), dtype=float)
    x, y = float(x0), float(y0)
    out[0, 0], out[0, 1] = x, y
    for i, u in enumerate(u_seq):
        x, y = step_day_rk4(x, y, float(u), wave, beta, k)
        out[i + 1, 0], out[i + 1, 1] = x, y
    return out


def solve_orbit(q: float, wave: np.ndarray, h: float, guess: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    def res_and_jac(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        end_xy, jac, _ = shoot_variational(q, wave, v, h)
        return end_xy - v, jac - np.eye(2)

    sol = root(res_and_jac, guess, jac=True, tol=5e-12)
    err = float(np.max(np.abs(res_and_jac(sol.x)[0])))
    if err > 1e-8:
        raise RuntimeError(f"Orbit solver failed at q={q}: err={err}")
    _, jac, y_trace = shoot_variational(q, wave, sol.x, h)
    mults = np.sort(np.real(np.linalg.eigvals(jac)))
    return sol.x, mults, y_trace, err


def solve_fold_shoot(wave: np.ndarray, h: float, guess: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    def res(v: np.ndarray) -> np.ndarray:
        end_xy, jac, _ = shoot_variational(v[2], wave, v[:2], h)
        return np.r_[end_xy - v[:2], np.linalg.det(np.eye(2) - jac)]

    sol = root(res, guess, tol=5e-12)
    err = float(np.max(np.abs(res(sol.x))))
    if err > 1e-8:
        raise RuntimeError(f"Fold shooting solver failed: err={err}")
    _, jac, _ = shoot_variational(sol.x[2], wave, sol.x[:2], h)
    return sol.x, np.sort(np.real(np.linalg.eigvals(jac))), err


def weak_mod_coeff(period: float, y_fold: float, n: int = 16000) -> float:
    ww = np.fft.rfft(build_wave(period, 1.0, n)[:-1]) / (2.0 * n)
    z = 2j * np.pi * np.arange(1, len(ww)) / period
    v = G_func(y_fold) * K * ww[1:] / (z * (D + 0.5 * A + z * A * D))
    return float(d2G_func(y_fold) * np.vdot(v, v).real)


def fold_bvp_single(period: float, frac: float, start_sol, start_q: np.ndarray):
    def inp(t: np.ndarray) -> np.ndarray:
        tp = t[None, :] + np.arange(0.0, 1.3, period)[:, None]
        return (1.0 - frac) + frac * period * forcing_kernel(tp).sum(axis=0)

    def ode(t: np.ndarray, Y: np.ndarray, p: np.ndarray) -> np.ndarray:
        x, y, v, e = Y
        y3 = y**3
        denom = W**3 + y3
        h_val = 0.5 * B * y3 / denom
        r_val = 1.5 * B * (W**3) * (y**2) / (denom**2)
        return np.array([
            (K * p[0] * inp(t) + h_val - x) / A,
            (x + h_val - y) / D,
            (r_val * e - v) / A,
            (v + (r_val - 1.0) * e) / D,
        ])

    def bc(s0: np.ndarray, sL: np.ndarray, p: np.ndarray) -> np.ndarray:
        return np.r_[s0 - sL, s0[3] - 1.0]

    grid = np.linspace(0.0, period, max(90, int(80 * period) + 1))
    res = solve_bvp(ode, bc, grid, start_sol(grid), start_q, tol=2e-8, max_nodes=5000)
    if not res.success:
        raise RuntimeError(f"BVP failed at T={period}, frac={frac}: {res.message}")
    return res.sol, res.p


def continue_fold_bvp(period: float, branch: int, fracs: np.ndarray | None = None) -> dict[float, float]:
    s = autonomous_folds()[branch]
    q0 = float(G_func(s[1]))
    sol = lambda x: np.tile([s[0], s[1], 0.5, 1.0], (len(x), 1)).T
    p = np.array([q0])
    if fracs is None:
        fracs = np.unique(np.r_[0.0, 0.025, np.arange(1, 21) / 20.0])

    def step_to(cur_sol, cur_p, old_f: float, new_f: float):
        if new_f - old_f < 1e-4:
            raise RuntimeError(f"Continuation spacing exhausted at T={period}, {old_f}->{new_f}")
        try:
            cand_sol, cand_p = fold_bvp_single(period, new_f, cur_sol, cur_p)
            probe = np.linspace(0.0, period, 101)
            if np.max(np.abs(cur_sol(probe)[:2] - cand_sol(probe)[:2])) > 0.15:
                raise RuntimeError("branch jump")
            return cand_sol, cand_p
        except RuntimeError:
            mid = 0.5 * (old_f + new_f)
            mid_sol, mid_p = step_to(cur_sol, cur_p, old_f, mid)
            return step_to(mid_sol, mid_p, mid, new_f)

    old_f = -0.01
    out: dict[float, float] = {}
    for f in fracs:
        sol, p = step_to(sol, p, old_f, float(f))
        out[float(f)] = float(p[0])
        old_f = float(f)
    return out


def next_state_dop853(q: float, z0: np.ndarray) -> np.ndarray:
    def ode(t: float, z: np.ndarray) -> list[float]:
        x, y = z
        h_val = 0.5 * B * (y**3) / (W**3 + y**3)
        return [(K * q * float(forcing_kernel(t)) + h_val - x) / A, (x + h_val - y) / D]

    sol = solve_ivp(ode, [0.0, 1.0], z0, method="DOP853", rtol=3e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(f"DOP853 failed: {sol.message}")
    return sol.y[:, -1]


def solve_cusp_bvp(seed_T: float = 7.0, tol: float = 5e-7) -> tuple[float, float, float]:
    t_grid = np.linspace(0.0, 1.0, 1001)
    rows = []
    for branch in (0, 1):
        s = autonomous_folds()[branch]
        sol = lambda x, s=s: np.tile([s[0], s[1], 0.5, 1.0], (len(x), 1)).T
        p = np.array([float(G_func(s[1]))])
        for f in np.linspace(0.0, 1.0, 41):
            sol, p = fold_bvp_single(seed_T, float(f), sol, p)
        rows.append((sol(t_grid * seed_T), float(p[0])))

    y_mid = 0.5 * (rows[0][0] + rows[1][0])
    guess = np.r_[y_mid, np.zeros_like(y_mid[:2])]
    pars = np.array([0.5 * (rows[0][1] + rows[1][1]), seed_T])

    def ode(t: np.ndarray, Y: np.ndarray, p: np.ndarray) -> np.ndarray:
        q, T = p
        x, y, v, e, V, E = Y
        denom = W**3 + y**3
        s_val = 0.5 * B * (y**3) / denom
        g1 = 1.5 * B * (W**3) * (y**2) / (denom**2)
        g2 = 3.0 * B * (W**3) * y * (W**3 - 2.0 * (y**3)) / (denom**3)
        return T * np.array([
            (K * q * T * forcing_kernel(T * t) + s_val - x) / A,
            (x + s_val - y) / D,
            (g1 * e - v) / A,
            (v + (g1 - 1.0) * e) / D,
            (g1 * E + g2 * (e**2) - V) / A,
            (V + (g1 - 1.0) * E + g2 * (e**2)) / D,
        ])

    def bc(s0: np.ndarray, s1: np.ndarray, p: np.ndarray) -> np.ndarray:
        return np.r_[s0 - s1, s0[3] - 1.0, s0[5]]

    res = solve_bvp(ode, bc, t_grid, guess, pars, tol=tol, max_nodes=10000)
    if not res.success:
        raise RuntimeError(f"Cusp BVP failed: {res.message}")
    return float(res.p[0]), float(res.p[1]), float(np.max(res.rms_residuals))


def find_lower_start(q: float, wave: np.ndarray, beta: float, k: float) -> tuple[float, float]:
    x, y = 0.0, 0.0
    for _ in range(1500):
        xp, yp = x, y
        x, y = step_day_rk4(x, y, q, wave, beta, k)
        if max(abs(x - xp), abs(y - yp)) < 1e-13:
            break
    return x, y


def calibrate_beta_to_duration(R: int, q: float, wave: np.ndarray, k: float = K, cut: float = 0.5) -> float:
    def residual(beta: float) -> float:
        x, y = find_lower_start(q, wave, beta, k)
        target = y + cut
        for i in range(R + 1):
            x, y = step_day_rk4(x, y, q + (1.0 if i < 2 else 0.0), wave, beta, k)
        return y - target

    lo, hi = 0.0, C_ZERO_BIF * W
    if residual(lo) >= 0.0:
        return 0.0
    return float(brentq(residual, lo, hi, xtol=1e-10))


def simulate_equal_pair(beta: float, q: float, wave: np.ndarray, T: int, a1: int, a2: int, extra: float) -> np.ndarray:
    x0, y0 = find_lower_start(q, wave, beta, K)
    u = np.full(T + 1, q, dtype=float)
    u[:2] += 1.0
    u[a1 + 1] += extra
    u[a2 + 1] += extra
    return run_series(u, wave, x0, y0, beta, K)[1:, 1] - y0


def estimate_four_equiv(obs: np.ndarray, u_small: float, h: float, t_ref: float = 9.0) -> tuple[float, float, bool, float, float]:
    u1, u2 = u_small, 4.0 * u_small
    y1, y2, z1, z2 = obs
    p1 = np.array([[1.0, -y1], [1.0, -y2]])
    p2 = np.array([[1.0, -z1], [1.0, -z2]])
    mh, nh = np.linalg.solve(p1, np.array([y1 / u1, y2 / u2]))
    m2h, n2h = np.linalg.solve(p2, np.array([z1 / u1, z2 / u2]))
    p_sqrt = float(np.sqrt(mh))
    r_sqrt = float(np.sqrt(m2h))
    c_val = (1.0 + r_sqrt) / (2.0 * p_sqrt)
    if c_val < 1.0:
        omega = float(np.arccos(c_val) / h)
        V = -(omega**2)
        S_h = float(np.sin(omega * h) / omega)
    elif c_val > 1.0:
        omega = float(np.arccosh(c_val) / h)
        V = omega**2
        S_h = float(np.sinh(omega * h) / omega)
    else:
        omega = 0.0
        V = 0.0
        S_h = h
    mat = np.array([[p_sqrt, 1.0 - mh], [2.0 * c_val * r_sqrt, 1.0 - m2h]])
    gk_sh, alpha = np.linalg.solve(mat, np.array([nh, n2h]))
    margin = float(-V * S_h / gk_sh)
    r0 = (c_val - p_sqrt) / S_h
    if V < 0.0:
        extend = float(np.arctan2(omega, -r0) / omega)
    elif r0 < -omega and V > 0.0:
        extend = float(np.arctanh(-omega / r0) / omega)
    elif V == 0.0 and r0 < 0.0:
        extend = float(-1.0 / r0)
    else:
        extend = float("inf")
    return margin, t_ref + extend, True, V, float(alpha)


def main() -> int:
    print("=" * 78)
    print("1. AUTONOMOUS MODEL CHECK (ZERO INPUT) & COEXISTING CYCLES AT q = 0.10")
    print("=" * 78)
    ratio = B / (C_ZERO_BIF * W)
    fs = autonomous_folds()
    print(f"Parameters (a, d, k, b, w) = [{A:.6f}, {D:.6f}, {K:.6f}, {B:.6f}, {W:.6f}]")
    print(f"Zero-input fold ratio b / (3*2^(-2/3)*w) = {ratio:.6f} (< 1 => unique eq. at U=0)")
    print(f"Autonomous lower fold : Y={fs[0][1]:.6f}, q={float(G_func(fs[0][1])):.6f}")
    print(f"Autonomous upper fold : Y={fs[1][1]:.6f}, q={float(G_func(fs[1][1])):.6f}")

    # Trace stable & unstable periodic orbits at q = 0.10 for frac = 0 -> 1
    wave_1 = build_wave(1.0, 1.0, 200)
    print("\n--- Coexisting periodic orbits at q = 0.10 (daily narrow pulse, frac=1.0) ---")
    guesses = autonomous_roots(0.10)
    cycle_rows = {}
    for f in np.linspace(0.0, 1.0, 6):
        w_cur = build_wave(1.0, float(f), 200)
        for i in range(3):
            v, mults, y_tr, err = solve_orbit(0.10, w_cur, 1.0 / 200.0, guesses[i])
            guesses[i] = v
            if f in (0.0, 1.0):
                cycle_rows[(float(f), i)] = (v, float(y_tr.min()), float(y_tr.max()), float(np.trapezoid(y_tr, dx=1.0 / 200.0)), mults, err)

    labels = {0: "lower (stable)", 1: "middle (saddle)", 2: "upper (stable)"}
    print(f"{'Branch':<16} {'frac':>5} {'Y_min':>9} {'Y_max':>9} {'Y_mean':>9} {'m1':>9} {'m2':>9} {'err':>10}")
    for f in (0.0, 1.0):
        for i in (0, 1, 2):
            v, lo, hi, mn, mults, err = cycle_rows[(f, i)]
            print(f"{labels[i]:<16} {f:5.1f} {lo:9.4f} {hi:9.4f} {mn:9.4f} {mults[0]:9.5f} {mults[1]:9.5f} {err:10.2e}")

    print("\n" + "=" * 78)
    print("2. PERIOD-FORCED BISTABILITY WINDOW: SHOOTING vs INDEPENDENT BVP")
    print("=" * 78)
    fracs = np.unique(np.r_[0.0, 0.025, np.arange(1, 21) / 20.0])
    shoot_q: dict[tuple[float, int], float] = {}
    shoot_shift025: dict[tuple[float, int], tuple[float, float]] = {}
    for T in (0.25, 0.5, 1.0, 2.0):
        n = round(T * 320)
        h = T / n
        for branch in (0, 1):
            s = fs[branch]
            q0 = float(G_func(s[1]))
            coef = weak_mod_coeff(T, float(s[1]))
            guess = np.r_[s, q0]
            for f in fracs:
                w_cur = build_wave(T, float(f), n)
                guess, _, _ = solve_fold_shoot(w_cur, h, guess)
                if np.isclose(f, 0.025):
                    shoot_shift025[(T, branch)] = (float((guess[2] - q0) / (0.025**2)), coef)
                if np.isclose(f, 1.0):
                    shoot_q[(T, branch)] = float(guess[2])

    bvp_q: dict[tuple[float, int], float] = {}
    max_disc = 0.0
    print(f"{'T (d)':>6} {'Lower (BVP)':>13} {'Upper (BVP)':>13} {'Width':>10} {'|Shoot-BVP|':>12}")
    for T in (0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0):
        q_lo = continue_fold_bvp(T, 0, fracs)[1.0]
        q_hi = continue_fold_bvp(T, 1, fracs)[1.0]
        bvp_q[(T, 0)] = q_lo
        bvp_q[(T, 1)] = q_hi
        if (T, 0) in shoot_q:
            disc = max(abs(shoot_q[(T, 0)] - q_lo), abs(shoot_q[(T, 1)] - q_hi))
            max_disc = max(max_disc, disc)
            disc_str = f"{disc:12.3e}"
        else:
            disc_str = f"{'—':>12}"
        print(f"{T:6.2f} {q_lo:13.6f} {q_hi:13.6f} {q_hi - q_lo:10.6f} {disc_str}")

    print(f"Max shooting vs collocation-BVP discrepancy (T<=2d): {max_disc:.3e}")
    print("\n--- Weak-modulation quadratic shift check (frac = 0.025, T = 1.0 d) ---")
    for branch, name in ((0, "lower"), (1, "upper")):
        est, coef = shoot_shift025[(1.0, branch)]
        print(f"  {name:<6}: finite shift/eps^2 = {est:+.7f} | analytic = {coef:+.7f}")

    q_cusp, T_cusp, rms_cusp = solve_cusp_bvp(7.0, 5e-7)
    print(f"\nCusp endpoint (BVP): T_cusp = {T_cusp:.5f} d, q_cusp = {q_cusp:.6f} (max RMS res = {rms_cusp:.2e})")

    print("\n" + "=" * 78)
    print("3. TRAPPING BOXES & 0.47 vs 0.51 SINGLE-PULSE BIFURCATION FLIP (DOP853)")
    print("=" * 78)
    q = 0.10
    boxes = [
        (np.array([0.001, 0.041]), np.array([0.007, 0.065])),
        (np.array([1.23, 2.54]), np.array([1.28, 2.62])),
    ]
    for j, (lo, hi) in enumerate(boxes):
        l_next = next_state_dop853(q, lo)
        h_next = next_state_dop853(q, hi)
        l_rk4 = np.array(step_day_rk4(lo[0], lo[1], q, wave_1))
        h_rk4 = np.array(step_day_rk4(hi[0], hi[1], q, wave_1))
        err = float(max(np.max(np.abs(l_rk4 - l_next)), np.max(np.abs(h_rk4 - h_next))))
        invariant = bool((l_next > lo).all() and (h_next < hi).all())
        print(f"  Box {j} ({'lower' if j == 0 else 'upper'}): forward-invariant={invariant} | max |RK4 - DOP853| = {err:.3e}")

    # Start on lower cycle at q=0.10, apply single pulse e = 0.47 vs 0.51, integrate 14 days
    z_base = np.array(find_lower_start(q, wave_1, B, K))
    for j, pulse in enumerate((0.47, 0.51)):
        z_dop = next_state_dop853(q + pulse, z_base)
        for _ in range(13):
            z_dop = next_state_dop853(q, z_dop)
        z_rk4 = run_series(np.r_[q + pulse, np.full(13, q)], wave_1, z_base[0], z_base[1])[-1]
        lo, hi = boxes[j]
        in_box = bool((z_dop > lo).all() and (z_dop < hi).all())
        print(
            f"  Pulse {pulse:.2f} -> day-14 [X, Y] = [{z_dop[0]:.6f}, {z_dop[1]:.6f}] "
            f"| in {'lower' if j == 0 else 'upper'} box = {in_box} | |RK4 - DOP853| = {np.max(np.abs(z_rk4 - z_dop)):.3e}"
        )

    print("\n" + "=" * 78)
    print("4. CALIBRATION-FREE MIDDLE-PAIR CONVEXITY TEST (PURE MODEL, NO HUMAN DATA)")
    print("=" * 78)
    # 4A. Exact reduced slow-mode ratio vs independent exponential-decay lower bound (>= 1.0)
    print("Reduced slow-mode ratio C = cos(pi*h/R) for resolving passage (exponential decay requires C >= 1.0):")
    for frac_h in (1.0 / 6.0, 0.25, 1.0 / 3.0):
        print(f"  h / R = {frac_h:.4f} -> C = {np.cos(np.pi * frac_h):.6f}  (< 1.0 => middle pair exceeds outer pair)")

    # 4B. Full 2-state ODE middle-pair vs outer-pair test (equal mass, equal mean time)
    wave_120 = build_wave(1.0, 1.0, 120)
    print("\nFull 2-state ODE equal-mass, equal-mean-time comparison at q = 0.03 (wait = +3 d):")
    print(f"{'R (d)':>6} {'beta_cal':>10} {'extra':>7} {'Outer Y':>9} {'Inner Y':>9} {'Inner-Outer':>12} {'P(I>=1)-P(O>=1)':>16}")
    for R in (12, 16, 20, 24, 28):
        beta_cal = calibrate_beta_to_duration(R, 0.03, wave_120)
        j = max(1, round(R / 6))
        f = round(R / 3)
        extra = 8.0 / (R**2)
        y_outer = float(simulate_equal_pair(beta_cal, 0.03, wave_120, R + 3, j, R - j, extra)[R + 3])
        y_inner = float(simulate_equal_pair(beta_cal, 0.03, wave_120, R + 3, f, R - f, extra)[R + 3])
        p_diff = float(ndtr((y_inner - 1.0) / 0.5) - ndtr((y_outer - 1.0) / 0.5))
        print(f"{R:6d} {beta_cal:10.5f} {extra:7.4f} {y_outer:9.4f} {y_inner:9.4f} {y_inner - y_outer:+12.4f} {p_diff * 100:+15.2f} pp")

    # 4C. Idealized four-equivalence parameter-free recovery (500 random cases)
    rng = np.random.default_rng(11623)
    max_err = np.zeros(4)
    for _ in range(500):
        V = float(rng.uniform(-0.06, 0.08))
        k_r = float(rng.uniform(1.0, 6.0))
        h = float(rng.uniform(1.0, 3.0))
        alpha = float(rng.uniform(-0.5, 3.0))
        r = float(np.sqrt(abs(V)))
        s_fn = (lambda t: np.sin(r * t) / r) if V < 0 else (lambda t: np.sinh(r * t) / r)
        c_fn = (lambda t: np.cos(r * t)) if V < 0 else (lambda t: np.cosh(r * t))
        u_s = 0.005
        obs_list = []
        for lag in (h, 2.0 * h):
            x0 = c_fn(9.0 - lag) / (k_r * s_fn(9.0 - lag))
            for e in (u_s, 4.0 * u_s):
                x_in = x0 + e / (1.0 + alpha * e)
                x_out = (c_fn(lag) * x_in + V * s_fn(lag) / k_r) / (k_r * s_fn(lag) * x_in + c_fn(lag))
                x_ref = (c_fn(lag) * x0 + V * s_fn(lag) / k_r) / (k_r * s_fn(lag) * x0 + c_fn(lag))
                ell = x_out - x_ref
                obs_list.append(float(ell / (1.0 - alpha * ell)))
        m_hat, t_hat, _, v_hat, a_hat = estimate_four_equiv(np.array(obs_list), u_s, h)
        errs = np.array([
            abs(m_hat + V / k_r),
            abs(t_hat - np.pi / r) if V < 0 else 0.0,
            abs(v_hat - V),
            abs(a_hat - alpha),
        ])
        max_err = np.maximum(max_err, errs)
    print(f"\nFour-equivalence exactness over 500 random ideal cases [margin, t_exit, V, alpha] max error:")
    print(f"  [{max_err[0]:.2e}, {max_err[1]:.2e}, {max_err[2]:.2e}, {max_err[3]:.2e}]")
    assert max_disc < 1e-8 and max_err[0] < 1e-7 and max_err[1] < 1e-6 and max_err[2] < 1e-7 and max_err[3] < 1e-5
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
