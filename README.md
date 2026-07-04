# Curve Fitting Problem

This README explains the problem and two independent solution approaches, starting from the basics.

## 1. About the problem

We are given a parametric curve with three unknown values theta, M, X:

```
x(t) = t*cos(theta) - e^(M|t|) * sin(0.3t) * sin(theta) + X
y(t) = 42 + t*sin(theta) + e^(M|t|) * sin(0.3t) * cos(theta)
```

t is a hidden parameter that ranges from 6 to 60 that is for every t that lies in tha range we get a point(x_t,y_t) which lies on the curev

We are given a file, xy_data.csv, containing 1500 (x, y) points that lie exactly on this curve for some t in (6, 60). The goal is to recover the values theta, M, and X.

The difficulty is that we are not told which t each point corresponds to, and the points are not listed in order of t. point 1 in the file may correspond to t = 41.2, and row 2 may correspond to t = 7.9

## 2. Approach 1 (main): Radius-Invariant Decoupling

### 2.1 Rearranging equations

Rearranging the equations gives:
```
x - X  = t*cos(theta) - v(t)*sin(theta)
y - 42 = t*sin(theta) + v(t)*cos(theta)
```

where v(t) = e^(M|t|) * sin(0.3t).

The right-hand side is exactly the formula for rotating the point (t, v(t)) by angle theta, using the standard 2D rotation matrix. So:

```
(x - X, y - 42) = Rotate( (t, v(t)), by angle theta )
```

In simpler terms the entire curve is represented by u(t) where each point (t, v(t)) on the curve is first  rotated by theta and then translated by (X, 42).

### 2.2 Core-logic or idea

Rotating a point around the origin never changes its distance from the origin. So:

```
distance from (0,0) to (x-X, y-42)  =  distance from (0, 0) to (t, v(t))

sqrt( (x-X)^2 + (y-42)^2 )  =  sqrt( t^2 + v(t)^2 )
```

theta is completely absent from this equation. This means X and M can be searched before knowing the value of theta, using only distances, and distances do not depend on point order or which t goes with which point, only on matching each point's distance to some valid t's distance.

### 2.3 Finding values of X and M
Step 1: fix the grid of t values once. Lay out a dense set of t values evenly spaced across (6, 60), for example 200,000 values. This grid is reused on every attempt.

Step 2: guess a value for X and M.

Step 3: build a lookup table for this specific guess. Using the guessed M, compute v(t) and r(t) = sqrt(t^2 + v(t)^2) for every t in the grid from step 1. This gives a table of t, v(t), r(t) triples. This table depends on M, so it must be recomputed for every new M guess. Only the values of t from the grid are reused.

Step 4: compute each real data point's distance, using the guessed X. For every data point, compute r_data_i = sqrt((x_i - X)^2 + (y_i - 42)^2).Here x_i and y_i values are taken from the csv file

Step 5: match each real point to a row in the table. For each r_data_i, find the row in the table from step 3 whose r(t) is closest to it. The t and v(t) values from that row become t_i and v(t_i) for that data point.

Step 6: compute the angle for each point. For every point, compute the angle of the vector (x_i - X, y_i - 42) and the angle of the vector (t_i, v(t_i)), then subtract them. This produces 1500 numbers, each a candidate value for theta, computed independently, one per point.

Step 7: check whether all 1500 numbers (theta values) are the same or different . If they are all nearly the same number,then the guessed values of X and M are correct, and the common number is the value of theta. If they are scattered, the guess is wrong. Discard it, choose a new candidate X, M, and return to step 3.

Step 8: repeat automatically. Steps 2 through 7 are repeated many times with different guesses, guided by the optimizer, which makes the next guess toward whatever direction improved the agreement last time, so it converges quickly rather than guessing blindly.


example using 5 real points from xy_data.csv.

Wrong guess, X=20, M=-0.02:

| point | matched t | implied theta |
|---|---|---|
| 0 | 60.000 | 13.22° |
| 1 | 55.683 | 13.16° |
| 2 | 40.486 | 6.37° |
| 3 | 60.000 | 14.41° |
| 4 | 60.000 | 17.91° |

The implied theta is different for every point, ranging from about 6° to 18°. This is total disagreement, so this guess is discarded.

Correct guess, X=55, M=0.03:

| point | matched t | implied theta |
|---|---|---|
| 0 | 36.787 | 30.00° |
| 1 | 22.904 | 30.00° |
| 2 | 6.708 | 30.00° |
| 3 | 31.358 | 30.00° |
| 4 | 52.793 | 30.00° |

Every point agrees on exactly 30°. This is the answer.

### 2.4 The loss function

To let an optimizer search automatically, the below loss function is created
For a candidate guess (X, M), and for each point i = 1...N, where N = 1500:

```
r_i = sqrt( (x_i - X)^2 + (y_i - 42)^2 )

t_i = the value of t in (6, 60) that minimizes | sqrt(t^2 + v(t)^2) - r_i |,
      where v(t) = e^(M|t|) * sin(0.3t)

theta_i = atan2(y_i - 42, x_i - X) - atan2(v(t_i), t_i)
```

The loss function is the circular variance of the theta_i values:

```
Loss(X, M) = 1 - sqrt( ( (1/N) * sum(cos(theta_i)) )^2 + ( (1/N) * sum(sin(theta_i)) )^2 )
```

This equals 0 when every theta_i is identical, meaning perfect agreement and a correct X and M, and approaches 1 when the theta_i are scattered in all directions, meaning a wrong X and M. This is the standard way to measure spread for angular data, since it correctly treats angles like 359° and 1° as nearly identical, unlike ordinary variance.

Once Loss(X, M) is minimized, theta is recovered as:

```
theta = atan2( (1/N) * sum(sin(theta_i)), (1/N) * sum(cos(theta_i)) )
```

### 2.5 Full algorithm, step by step

1. Set up a dense grid of t values across (6, 60).
2. Define the loss function above as a function of X and M.
3. Run a global optimizer over the allowed ranges X in (0,100), M in (-0.05, 0.05) to find the minimum of the loss.
4. Polish the result with a local optimizer for extra precision.
5. At the optimal X, M, compute theta using the formula above.


### 2.6 Result

```
theta = 0.5235983870 rad  (29.999978°)   approximately pi/6
M     = 0.0299999761                     approximately 0.03
X     = 55.0000042931                    approximately 55
```

Mean L1 residual per point is about 1e-4, which is grid-resolution noise from the t-grid rather than model error.

## 3. Approach 2:Nearest-Point Matching

This is a more brute-force approach.

### 3.1 The idea

For a guessed theta, M, X, the curve can be drawn directly by plugging in many t values from 6 to 60 to generate many (x, y) points that lie exactly on the guessed curve. This produces two sets of points: the 1500 real data points from the csv file, and the generated guessed-curve points.

If the guess is correct, every real data point should land almost exactly on top of some generated point, since the real data truly lies on the curve for the true parameters. If the guess is wrong, real data points will sit off to the side of the generated curve, at some nonzero distance from the nearest point on it.

For every real data point, the distance to the single closest generated point is measured. This avoids needing any ordering or index correspondence, since each real point is matched to whichever generated point happens to be nearest, regardless of which t it came from.

### 3.2 The loss function

For a candidate guess (theta, M, X), generate curve points at K sample values t_j, j = 1...K, spanning (6, 60):

```
x_c(t_j) = t_j*cos(theta) - v(t_j)*sin(theta) + X
y_c(t_j) = 42 + t_j*sin(theta) + v(t_j)*cos(theta)
```

Then for each real data point i = 1...N, N = 1500:

```
Loss(theta, M, X) = (1/N) * sum over i of [ min over j of sqrt( (x_i - x_c(t_j))^2 + (y_i - y_c(t_j))^2 ) ]
```

### 3.3 Algorithm, step by step

1. Generate a dense grid of t values, for example 6000, across (6, 60).
2. Define the loss function above as a function of theta, M, X.
3. Run a global optimizer over the allowed ranges theta in (0, 50°), M in (-0.05, 0.05), X in (0, 100).
4. Optionally refine by regenerating the curve with a much finer grid, for example 300,000 points, at the found optimum, to measure a more precise final residual.

This approach searches all three unknowns theta, M, X directly, since it does not use the algebraic decoupling trick from Approach 1 to remove theta first.

### 3.4 Trade-offs vs. Approach 1

|                          | Approach 1 (radius-invariant) | Approach 2 (Chamfer) |
|--------------------------|-------------------------------|-----------------------|
| Parameters searched      | 2, X and M, theta solved afterward | 3, theta, M, X, all at once |
| Needs the rotation trick? | Yes | No, works for any curve shape |
| Speed | About 1-2 seconds | About 15 seconds |
| Precision | Limited by 1D grid resolution | Limited by 2D curve-sampling density |

### 3.5 Result

```
theta = 0.5235995544 rad (30.000045°)   approximately pi/6
M     = 0.0299999960                    approximately 0.03
X     = 55.0000616494                   approximately 55
```

## 4. Final Answer

```
theta = pi/6  approximately 0.5235987756 rad  =  30°
M     = 0.03
X     = 55
```

All three values comfortably satisfy the given ranges: 0° < theta < 50°, -0.05 < M < 0.05, 0 < X < 100.

Desmos / submission string:

```
\left(t*\cos(0.5235987756)-e^{0.03\left|t\right|}\cdot\sin(0.3t)\sin(0.5235987756)+55,42+t*\sin(0.5235987756)+e^{0.03\left|t\right|}\cdot\sin(0.3t)\cos(0.5235987756)\right)
```

with domain 6 <= t <= 60.
