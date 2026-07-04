import numpy as np
import pandas as pd
from scipy.optimize import differential_evolution, minimize

DATA_PATH = "xy_data.csv"
T_MIN, T_MAX = 6.0, 60.0
N_GRID = 200_000


def v_func(t, M):
    return np.exp(M * np.abs(t)) * np.sin(0.3 * t)


def match_t(r_data, M, t_grid):
    v_grid = v_func(t_grid, M)
    r_grid = np.hypot(t_grid, v_grid)
    order = np.argsort(r_grid)
    r_sorted, t_sorted, v_sorted = r_grid[order], t_grid[order], v_grid[order]

    idx = np.clip(np.searchsorted(r_sorted, r_data), 1, len(r_sorted) - 1)
    left = idx - 1
    choose = np.where(np.abs(r_sorted[idx] - r_data) < np.abs(r_sorted[left] - r_data), idx, left)
    return t_sorted[choose], v_sorted[choose]


def circ_stats(diff):
    c, s = np.mean(np.cos(diff)), np.mean(np.sin(diff))
    return 1 - np.hypot(c, s), np.arctan2(s, c)  # (variance, mean angle)


def main():
    df = pd.read_csv(DATA_PATH)
    x, y = df["x"].values, df["y"].values
    t_grid = np.linspace(T_MIN, T_MAX, N_GRID)

    def objective(params):
        X, M = params
        r_data = np.hypot(x - X, y - 42.0)
        t_est, v_est = match_t(r_data, M, t_grid)
        diff = np.arctan2(y - 42.0, x - X) - np.arctan2(v_est, t_est)
        diff = (diff + np.pi) % (2 * np.pi) - np.pi
        var, _ = circ_stats(diff)
        return var

    bounds = [(0, 100), (-0.05, 0.05)]
    res = differential_evolution(objective, bounds, seed=42, tol=1e-14,
                                  maxiter=300, popsize=30, polish=True)
    res = minimize(objective, res.x, method="Nelder-Mead",
                    options={"xatol": 1e-10, "fatol": 1e-14, "maxiter": 5000})
    X_opt, M_opt = res.x

    r_data = np.hypot(x - X_opt, y - 42.0)
    t_est, v_est = match_t(r_data, M_opt, t_grid)
    diff = np.arctan2(y - 42.0, x - X_opt) - np.arctan2(v_est, t_est)
    diff = (diff + np.pi) % (2 * np.pi) - np.pi
    var, theta_opt = circ_stats(diff)

    print(f"theta = {theta_opt:.10f} rad  ({np.degrees(theta_opt):.6f} deg)")
    print(f"M     = {M_opt:.10f}")
    print(f"X     = {X_opt:.10f}")
    print(f"fit quality: angle std = {np.std(diff):.2e} rad (circular variance = {var:.2e})")

    
    x_pred = t_est*np.cos(theta_opt) - v_func(t_est, M_opt)*np.sin(theta_opt) + X_opt
    y_pred = 42 + t_est*np.sin(theta_opt) + v_func(t_est, M_opt)*np.cos(theta_opt)
    l1 = np.mean(np.abs(x_pred - x) + np.abs(y_pred - y))
    print(f"mean L1 residual per point: {l1:.2e}")


if __name__ == "__main__":
    main()
