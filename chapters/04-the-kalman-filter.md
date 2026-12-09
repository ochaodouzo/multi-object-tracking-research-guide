# Chapter 4. The Kalman Filter

We derive the Kalman gain from the uncertainty in a prediction and a measurement. We then use it to update position, velocity and their error covariance. MATLAB experiments show how the filter handles missing reports and how to check its uncertainty estimates against actual errors.

[![The Kalman filter computes its gain from uncertainty. If no report arrives, the predicted state and covariance pass through unchanged.](../assets/diagrams/ch04-kalman-filter.png)](../assets/diagrams/ch04-kalman-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch04-kalman-filter.pdf) · [One MATLAB step](../examples/ch04_kf_step.m) · [Run the experiments](#46-what-happens-when-reports-stop) · [Three figures in one vector PDF](../assets/ch04-kalman-filter.pdf)

## 4.1 From fixed gains to a calculated gain

In [Chapter 3](03-the-alpha-beta-filter.md), we chose $\alpha$ and $\beta$ before the ride. We used the same two gains at every scan. Now suppose the sensor becomes less precise halfway through the ride. How much weight should the next report receive?

R. E. Kalman's 1960 paper [*A New Approach to Linear Filtering and Prediction Problems*](https://doi.org/10.1115/1.3662552) showed how to compute the filter coefficients from a recursion for the estimation error covariance. We use modern notation for the discrete-time filter.

The filter carries two quantities from one scan to the next.

- **The state estimate** $\hat{\mathbf x}$ gives our current estimates of position and velocity.
- **The error covariance** $\mathbf P$ describes the uncertainty in those estimates and how their errors vary together.

We still follow one cyclist. We know which position reports belong to this track. We will return to the problem of assigning reports to tracks later.

## 4.2 How much weight should a measurement get?

First estimate position alone. Let $\hat p^-$ be the predicted position and $z$ the new report. Try the same correction as in Chapter 2.

$$
\hat p^+ = \hat p^- + g(z-\hat p^-).
$$

Write $e^-=p-\hat p^-$ for the prediction error and $\epsilon=z-p$ for the measurement error. Assume both have zero mean and are uncorrelated. Their variances are $A$ and $R$ in square meters.

Subtract the corrected estimate from the true position. This tells us which errors survive the update.

$$
e^+ = (1-g)e^- - g\epsilon.
$$

Square both sides and take the expectation. The cross term vanishes because the errors are uncorrelated and have zero mean. The **mean squared error** is

$$
J(g)=\mathbb E[(e^+)^2]=(1-g)^2 A+g^2 R.
$$

The first term shrinks as $g$ rises from zero to one. The second grows. To find the minimum, set the derivative to zero.

$$
\frac{dJ}{dg}=-2(1-g)A+2gR=0
\quad\Longrightarrow\quad
g=\frac{A}{A+R}.
$$

The second derivative is $2(A+R)>0$ for $R>0$. The result gives a useful check. Equal variances give equal weights. A larger prediction variance gives the report more weight.

Keep $A=1$ m² and double the sensor standard deviation from 1 to 2 m. Its variance rises from 1 to 4 m². The gain falls from **0.5 to 0.2**. We can calculate the gain before seeing the measured value.

## 4.3 How can position correct velocity?

Return to the state $\mathbf x_k=[p_k,v_k]^\top$. We model one interval and one position report as

$$
\mathbf x_k=\mathbf F\mathbf x_{k-1}+\mathbf w_{k-1},
\qquad
z_k=\mathbf H\mathbf x_k+\epsilon_k,
$$

$$
\mathbf F=\begin{bmatrix}1&\Delta t\\0&1\end{bmatrix},
\qquad
\mathbf H=\begin{bmatrix}1&0\end{bmatrix}.
$$

We assume independent, zero-mean disturbances across intervals and independent, zero-mean measurement errors across scans. The two noise sequences and the initial state are mutually independent. We use $\mathbf Q$ for the covariance of $\mathbf w_{k-1}$ and $R$ for the variance of $\epsilon_k$.

### Predict the state and its uncertainty

Define the estimation error as $\mathbf e=\mathbf x-\hat{\mathbf x}$. For an unbiased estimate, its covariance is $\mathbf P=\mathbb E[\mathbf e\mathbf e^\top]$. Each diagonal entry is a mean squared error.

Prediction gives $\mathbf e_k^-=\mathbf F\mathbf e_{k-1}^++\mathbf w_{k-1}$. The new disturbance is independent of the previous error, so its covariance adds to the propagated covariance.

$$
\begin{aligned}
\hat{\mathbf x}_k^- &= \mathbf F\hat{\mathbf x}_{k-1}^+,\\
\mathbf P_k^- &= \mathbf F\mathbf P_{k-1}^+\mathbf F^\top+\mathbf Q.
\end{aligned}
$$

To see why velocity matters, take $\mathbf Q=\mathbf 0$ for one interval. Suppose the previous position and velocity errors are uncorrelated. Their variances are $a$ and $b$. Multiplying out gives

$$
\mathbf P_k^-=
\begin{bmatrix}1&\Delta t\\0&1\end{bmatrix}
\begin{bmatrix}a&0\\0&b\end{bmatrix}
\begin{bmatrix}1&0\\\Delta t&1\end{bmatrix}
=
\begin{bmatrix}
a+\Delta t^2 b & \Delta t\, b\\
\Delta t\, b & b
\end{bmatrix}.
$$

**Prediction creates a link between the errors.** If we underestimate velocity, we also tend to predict too short a displacement. The off-diagonal entry $\Delta t\,b$ records that link.

### Calculate the gain and correct the state

The **innovation** is the difference between the report and its prediction. Its variance $S_k$ includes both sources of uncertainty.

$$
\begin{aligned}
\nu_k &= z_k-\mathbf H\hat{\mathbf x}_k^-,\\
S_k &= \mathbf H\mathbf P_k^-\mathbf H^\top+R.
\end{aligned}
$$

Write $P_{pp}^-$ for the predicted position variance and $P_{vp}^-$ for the covariance between velocity and position errors. The Kalman gain has one row per state entry.

$$
\mathbf K_k=\frac{\mathbf P_k^-\mathbf H^\top}{S_k}
=\frac{1}{P_{pp}^-+R}
\begin{bmatrix}P_{pp}^-\\P_{vp}^-\end{bmatrix}
=\begin{bmatrix}K_p\\K_v\end{bmatrix}.
$$

The first row is the scalar result from Section 4.2. The second uses the cross-covariance. If $P_{vp}^-=0$, this report leaves the velocity estimate unchanged.

$$
\hat{\mathbf x}_k^+=\hat{\mathbf x}_k^-+\mathbf K_k\nu_k.
$$

Compare this with the alpha-beta filter. The equivalent gains at this scan are $\alpha_k=K_p$ and $\beta_k=\Delta t\,K_v$. The factor $\Delta t$ matters because $K_v$ has units of inverse seconds.

<details>
<summary>Why is this the right gain for both state entries?</summary>

Let $\mathbf e^-=\mathbf x-\hat{\mathbf x}^-$ and let $e_i^-$ be one entry of that error. After applying a candidate gain $c$ to the innovation, the error in that entry is $e_i^- - c\nu$. Its mean square is

$$
\mathbb E[(e_i^- - c\nu)^2]
=P_{ii}^- - 2c\,\operatorname{Cov}(e_i^-,\nu)+c^2 S.
$$

Differentiate with respect to $c$. The minimum occurs at $c=\operatorname{Cov}(e_i^-,\nu)/S$. Since $\nu=\mathbf H\mathbf e^-+\epsilon$, the two covariances stack into $\mathbf P^-\mathbf H^\top$.

For several measurements at once, $S$ becomes a matrix. The gain solves $\mathbf K\mathbf S=\mathbf P^-\mathbf H^\top$. In MATLAB, use `K = (Ppred * H.') / S` to solve this system.

</details>

### Carry the corrected uncertainty forward

Define $\mathbf B_k=\mathbf I-\mathbf K_k\mathbf H$. The corrected error is $\mathbf B_k\mathbf e_k^- - \mathbf K_k\epsilon_k$. Taking its covariance gives the **Joseph form**.

$$
\mathbf P_k^+ =
\mathbf B_k\mathbf P_k^-\mathbf B_k^\top+
\mathbf K_k R\mathbf K_k^\top.
$$

The first term carries forward the remaining prediction uncertainty. The second accounts for sensor noise entering the estimate. Our [MATLAB implementation](../examples/ch04_kf_step.m) keeps both terms. See [Zanetti and D'Souza, Eqs. (4)–(5)](https://ntrs.nasa.gov/api/citations/20120010515/downloads/20120010515.pdf#page=2).

With the Kalman gain, the same update simplifies in exact arithmetic to $\mathbf P_k^+=\mathbf P_k^- - \mathbf K_k S_k\mathbf K_k^\top$. We will use this shorter expression by hand.

**What does optimal mean here?** Under this linear model, suppose we know the correct initial mean and all the covariances. The Kalman filter minimizes mean squared error among estimates formed from a constant plus weighted sums of the reports so far. If the initial state and noises are also Gaussian, the estimate is the conditional mean. It then minimizes mean squared error among all estimators based on those reports. See [Särkkä and Svensson, *Bayesian Filtering and Smoothing*, 2nd ed., Theorem 6.6](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf#page=127).

## 4.4 Two scans by hand

Use the [same reports as Chapter 3](03-the-alpha-beta-filter.md#33-work-through-two-scans-by-hand). At 1 s our estimate is $[-1,2]^\top$. This time we also specify its uncertainty.

$$
\mathbf P_1^+=\begin{bmatrix}0.6&0\\0&0.4\end{bmatrix},
\qquad \Delta t=1\ \mathrm{s},\qquad \mathbf Q=\mathbf 0,\qquad R=1\ \mathrm{m}^2.
$$

The diagonal entries are variances in m² and (m/s)². We chose them so the first update would match Chapter 3. Zero process noise means we assume constant velocity over these two intervals. We are still uncertain about the starting velocity.

### At 2 s, the gains agree

Predict one second ahead. Then use the report $z_2=1.6$ m.

$$
\hat{\mathbf x}_2^-=\begin{bmatrix}1\\2\end{bmatrix},
\qquad
\mathbf P_2^-=\begin{bmatrix}1&0.4\\0.4&0.4\end{bmatrix}.
$$

The innovation is $1.6-1=0.6$ m. Its variance is $1+1=2$ m². Divide the first column of $\mathbf P_2^-$ by 2.

$$
\mathbf K_2=\begin{bmatrix}0.5\\0.2\end{bmatrix},
\qquad
\hat{\mathbf x}_2^+=\begin{bmatrix}1\\2\end{bmatrix}
+\begin{bmatrix}0.5\\0.2\end{bmatrix}0.6
=\begin{bmatrix}1.30\\2.12\end{bmatrix}.
$$

The position and velocity agree with Chapter 3. Now carry the new information into the next scan.

$$
\mathbf P_2^+=
\begin{bmatrix}1&0.4\\0.4&0.4\end{bmatrix}
-2\begin{bmatrix}0.5\\0.2\end{bmatrix}
\begin{bmatrix}0.5&0.2\end{bmatrix}
=\begin{bmatrix}0.5&0.2\\0.2&0.32\end{bmatrix}.
$$

![The minimum of the position error curve shifts to a smaller gain for a noisier sensor. The position report shifts the state estimate and shrinks its joint uncertainty ellipse.](../assets/ch04-gain.png)

**Fig. 4.1.** Circles in panel (a) mark the gains that minimize mean squared position error. Panel (b) uses $R=1$ m². The square and dot mark the predicted and corrected means. Under the Gaussian model, each ellipse encloses 95% of its distribution. The vertical axis is velocity, so these ellipses describe uncertainty in the state.

### At 3 s, the gains differ

Predict again using the corrected covariance. Both filters predict 3.42 m. The new report is 3.20 m, so both see an innovation of $-0.22$ m.

$$
\mathbf P_3^-=\begin{bmatrix}1.22&0.52\\0.52&0.32\end{bmatrix},
\qquad
\mathbf K_3=\frac{1}{2.22}\begin{bmatrix}1.22\\0.52\end{bmatrix}
\approx\begin{bmatrix}0.54955\\0.23423\end{bmatrix}.
$$

| Filter at 3 s | $K_p$ | $K_v$ (1/s) | Corrected position (m) | Corrected velocity (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Alpha-beta | 0.50000 | 0.20000 | 3.3100 | 2.0760 |
| Kalman | 0.54955 | 0.23423 | 3.2991 | 2.0685 |

Why did the position gain rise after a successful correction? The last update reduced the position variance to 0.5 m². During prediction, uncertainty in velocity and the cross-covariance raised it to $0.5+2(0.2)+0.32=1.22$ m². The next prediction is less precise than the first one.

## 4.5 Check the calculation in MATLAB

Run the following from the repository root in base MATLAB R2023b. The first two outputs are the corrected state and covariance. The third records the prediction, innovation, innovation variance and gain.

~~~matlab
addpath('examples')
x1 = [-1; 2];
P1 = diag([0.6, 0.4]);
Q = zeros(2);
[x2, P2, step2] = ch04_kf_step(x1, P1, 1.6, 1, Q, 1);
[x3, P3, step3] = ch04_kf_step(x2, P2, 3.2, 1, Q, 1);
disp([step2.K, step3.K])
disp([x2, x3])
~~~

**Try one change.** Go back to 2 s. Keep the same prediction and the same report. Increase $R$ from 1 to 4 m². Compute both entries of the gain before running the next two lines.

~~~matlab
[xNoisy, PNoisy, noisy] = ch04_kf_step(x1, P1, 1.6, 1, Q, 4);
disp([noisy.K, xNoisy])
~~~

<details>
<summary>Check your answer</summary>

The innovation stays at 0.6 m. Its variance rises to 5 m². The gain becomes $[0.20,0.08]^\top$. The new position is 1.12 m and the velocity is 2.048 m/s. The corrected position variance is 0.8 m². Less precise data reduce uncertainty by a smaller amount.

</details>

## 4.6 What happens when reports stop?

Start a separate experiment at 0 s with the same initial covariance as in Section 4.4. Use a one-second interval. Allow a random acceleration with standard deviation $\sigma_a=0.2$ m/s². As in [Section 2.5](02-fundamentals-of-tracking-and-filtering.md#25-uncertainty-and-noise), we draw one independent acceleration per interval and hold it constant within that interval.

$$
\mathbf G=\begin{bmatrix}\Delta t^2/2\\\Delta t\end{bmatrix},
\qquad \mathbf Q=\sigma_a^2\mathbf G\mathbf G^\top.
$$

At 9 s, the sensor tells us that $R$ has increased from 1 to 4 m². At 12, 13 and 14 s, no report arrives. Treat this gap as a scheduled outage. The absence of a report gives us no information about the cyclist's position.

The [experiment](../examples/ch04_kalman_filter.m) uses the reported noise level and the arrival schedule. In this linear model, we can calculate the gain and covariance without knowing the measured position. Only the state correction needs that value.

~~~matlab
addpath('examples')
[lab, figures] = ch04_kalman_filter();
disp(lab.hand.summary)
disp(lab.gap.gain(:, 8:15))
~~~

![The gains fall when the measurement variance increases. Three missing reports let position uncertainty grow. The first report after the gap reduces it sharply.](../assets/ch04-missing-reports.png)

**Fig. 4.2.** The dashed line marks the change in sensor variance. The shaded band covers the three missing reports. Panel (a) leaves the gains blank during the gap. In panel (b), the two curves coincide there because each prediction passes through unchanged.

- **At 9 s**, the position gain drops from 0.471 to 0.180. The sensor has become less precise.
- **During the gap**, we keep predicting. At 14 s the position standard deviation reaches 2.190 m.
- **At 15 s**, the sensor is still noisy. The prediction is now uncertain enough to give the reading a gain of 0.635. The update reduces the position standard deviation from 2.640 to 1.594 m.

**A missing report and a zero innovation have different effects.** Compare these two calls. Both predict 1 m. Only the second receives a reading.

~~~matlab
[xMiss, PMiss] = ch04_kf_step([-1; 2], diag([0.6, 0.4]), [], 1, zeros(2), 1);
[xHit, PHit] = ch04_kf_step([-1; 2], diag([0.6, 0.4]), 1, 1, zeros(2), 1);
disp([xMiss, xHit])
disp([PMiss(1, 1), PHit(1, 1)])
~~~

Both state estimates are $[1,2]^\top$. The position variances are 1 and 0.5 m². Substituting the predicted position for a missing report would make the filter too confident.

## 4.7 Does the reported uncertainty match the error?

The filter computes $\mathbf P$ from the model we give it. In simulation, we also know the true path. This lets us compare two quantities at each scan.

- The **filter standard deviation** for velocity is $\sqrt{P_{vv}^+}$. We can calculate it without knowing the true velocity.
- The **velocity RMSE** comes from the actual estimation errors across repeated rides. We need ground truth to calculate it.

### Replay the same 500 rides

Reuse the exact reports from [Chapter 2](02-fundamentals-of-tracking-and-filtering.md#29-a-first-matlab-experiment). The cyclist starts at $-3$ m and rides at 2 m/s. Just after 8 s, the speed changes to 2.5 m/s. Every scan has a report with independent Gaussian noise of standard deviation 1 m.

All filters start at the exact state. We set $\mathbf P_0^+=\mathbf 0$ for the Kalman filters and give them the correct $R=1$ m². We vary the **assumed acceleration standard deviation** in $\mathbf Q$. None of the filters receives advance notice of the speed change.

~~~matlab
disp(lab.replay.summary)
~~~

| Method | Position RMSE, 1–8 s (m) | Position RMSE, 9–16 s (m) | Velocity RMSE, 1–8 s (m/s) | Velocity RMSE, 9–16 s (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Alpha-beta, $\alpha=0.5$, $\beta=0.2$ | 0.625 | 0.679 | 0.222 | 0.298 |
| Kalman, $\sigma_a=0$ | 0.000 | 2.525 | 0.000 | 0.500 |
| Kalman, $\sigma_a=0.1$ | 0.313 | 0.719 | 0.074 | 0.295 |
| Kalman, $\sigma_a=0.5$ | 0.630 | 0.732 | 0.308 | 0.371 |

All $\sigma_a$ values are in m/s². We score after correction and pool squared errors over all trials and scans in each window before taking the square root. The reference velocity is the speed over the interval that just ended.

**Why does the filter ignore every report when $\sigma_a=0$?** With an exact initial state and $\mathbf Q=\mathbf 0$, every predicted covariance stays zero. So does the gain, even after the cyclist speeds up.

**Which method worked best after the speed change?** The fixed gains give the lowest position RMSE among these four settings. The Kalman filter with $\sigma_a=0.1$ has a slightly smaller velocity RMSE than the fixed gains. A difference of 0.003 m/s on this run gives little reason to prefer one method in general.

### Check the model with a second experiment

For the Kalman filter with $\sigma_a=0.1$ m/s², keep the initial state, measurement noise and scan times unchanged. Generate 5,000 new rides with independent Gaussian accelerations. Each acceleration has zero mean and a standard deviation of 0.1 m/s². Hold each draw constant for one second. The filter sees a different report sequence on every ride.

![Velocity errors change abruptly after a speed change. When the simulated motion follows the assumed model, the empirical velocity RMSE closely follows the standard deviation from the filter.](../assets/ch04-model-check.png)

**Fig. 4.3.** Panel (a) compares four settings on the original rides. Panel (b) compares two motion scenarios using the same filter. The dashed line marks the speed change in the original rides. The diamonds show RMSE for the 5,000 rides with random acceleration.

~~~matlab
disp([lab.matched.sd(:, end), lab.matched.rmse(:, end)])
~~~

At 16 s the model predicts a velocity standard deviation of 0.200 m/s. The measured RMSE on the matched rides is 0.199 m/s. On the original rides it is 0.114 m/s. At 9 s the comparison goes the other way. The predicted standard deviation is 0.192 m/s and the original rides give 0.469 m/s.

**The same covariance can accompany very different errors.** Both experiments use the same initial covariance, noise settings and report schedule. Only the matched experiment generates motion according to the assumed model. When a filter reports high confidence, check the motion and sensor assumptions behind that number.

## 4.8 Checks before using the filter

1. If the position and velocity errors have zero cross-covariance at prediction time, can this position report change the velocity?
2. If a position report exactly matches the prediction, what can still change?
3. If the sensor variance doubles while the predicted covariance stays fixed, which part of the gain formula changes?

<details>
<summary>Check your answers</summary>

1. No. The velocity gain is zero at that scan. The next prediction can create cross-covariance again.
2. The state estimate stays the same. The covariance can shrink because a report arrived.
3. The denominator $P_{pp}^-+R$ increases. The numerator stays fixed, so both gain magnitudes decrease unless they were already zero.

</details>

<details>
<summary>Reproduce the figures and verify the code</summary>

The [lab](../examples/ch04_kalman_filter.m) uses local random streams with seed 42. Calling it with one output returns all data without opening figures. Run the [tests](../tests/test_ch04_kalman_filter.m) from the repository root.

~~~matlab
addpath('examples')
lab = ch04_kalman_filter();
ch04_kalman_filter('figures')
checks = runtests('tests/test_ch04_kalman_filter.m');
assertSuccess(checks)
~~~

The examples and tests use base MATLAB. If [MathWorks `trackingKF`](https://www.mathworks.com/help/fusion/ref/trackingkf.html) is available, compare its state and covariance with the first hand calculation. The custom model accepts $\mathbf Q$ directly in state coordinates.

~~~matlab
F = [1, 1; 0, 1];
H = [1, 0];
ref = trackingKF(F, H, 'State', [-1; 2], 'StateCovariance', diag([0.6, 0.4]), ...
    'ProcessNoise', zeros(2), 'MeasurementNoise', 1);
predict(ref);
xRef = correct(ref, 1.6);
assert(norm(xRef - lab.hand.state(:, 1), inf) < 1e-12)
assert(norm(ref.StateCovariance - lab.hand.P(:, :, 1), inf) < 1e-12)
~~~

</details>

**Next question.** A sensor may report the distance and direction to a cyclist. How do we predict that reading when the state contains Cartesian coordinates and the measurement function is nonlinear?

[Previous · The Alpha-Beta Filter](03-the-alpha-beta-filter.md) · [Next · The Extended Kalman Filter](05-the-extended-kalman-filter.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
