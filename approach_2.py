import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import differential_evolution
import time

df = pd.read_csv("xy_data.csv")
x, y = df["x"].values, df["y"].values
data_pts = np.column_stack([x, y])

T_MIN, T_MAX = 6.0, 60.0
N_CURVE = 6000
t_grid = np.linspace(T_MIN, T_MAX, N_CURVE)
THETA_MAX = np.radians(50)


def curve_points(theta, M, X, t=t_grid):
    v = np.exp(M * np.abs(t)) * np.sin(0.3 * t)
    xc = t * np.cos(theta) - v * np.sin(theta) + X
    yc = 42 + t * np.sin(theta) + v * np.cos(theta)
    return np.column_stack([xc, yc])


def objective(params):
    theta, M, X = params
    pts = curve_points(theta, M, X)
    tree = cKDTree(pts)
    dist, _ = tree.query(data_pts, k=1)
    return np.mean(dist)


bounds = [(0, THETA_MAX), (-0.05, 0.05), (0, 100)]

t0 = time.time()
res = differential_evolution(objective, bounds, seed=42, maxiter=200,
                              popsize=25, tol=1e-12, polish=True)
print("time:", time.time() - t0, "s")
theta_opt, M_opt, X_opt = res.x
print(f"theta = {theta_opt:.10f} rad ({np.degrees(theta_opt):.6f} deg)")
print(f"M     = {M_opt:.10f}")
print(f"X     = {X_opt:.10f}")
print(f"mean nearest-neighbor distance: {res.fun:.6e}")

t_fine = np.linspace(T_MIN, T_MAX, 300_000)
pts_fine = curve_points(theta_opt, M_opt, X_opt, t=t_fine)
tree_fine = cKDTree(pts_fine)
dist_fine, _ = tree_fine.query(data_pts, k=1)
print(f"refined mean L2 nearest-distance: {np.mean(dist_fine):.6e}")
print(f"refined mean L1-equivalent: {np.mean(dist_fine)*np.sqrt(2):.6e} (rough)")
