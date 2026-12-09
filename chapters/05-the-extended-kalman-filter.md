# Chapter 5. The Extended Kalman Filter

We derive the first-order extended Kalman filter (EKF) for nonlinear motion and measurement models. We use a range and bearing sensor to show where the Jacobians enter the calculation. MATLAB experiments test how angle wrapping and linearization affect the state estimate and its uncertainty.

[![The EKF predicts with nonlinear functions, propagates uncertainty with Jacobians and wraps the bearing error before correction.](../assets/diagrams/ch05-extended-kalman-filter.png)](../assets/diagrams/ch05-extended-kalman-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch05-extended-kalman-filter.pdf) · [One EKF step](../examples/ch05_ekf_step.m) · [Run the experiments](#55-when-a-bearing-crosses-180-degrees) · [Three figures in one vector PDF](../assets/ch05-extended-kalman-filter.pdf)

## 5.1 What changes when a sensor reports angles?

In [Chapter 4](04-the-kalman-filter.md), the sensor measured one coordinate of the state. A matrix could pick out that entry. Now we track a cyclist in a plane. A fixed sensor at the origin reports the distance to the cyclist and the direction from the sensor.

We keep both positions first, followed by both velocities. This order matters when we build the matrices.

$$
\mathbf x=
\begin{bmatrix}p_x&p_y&v_x&v_y\end{bmatrix}^{\top},
\qquad
\mathbf h(\mathbf x)=
\begin{bmatrix}
\sqrt{p_x^2+p_y^2}\\
\operatorname{atan2}(p_y,p_x)
\end{bmatrix}
=\begin{bmatrix}r\\\theta\end{bmatrix}.
$$

Range $r$ is in meters. Bearing $\theta$ is in radians, measured counterclockwise from the positive $x$-axis. The two arguments of `atan2` preserve the quadrant. A point at $(3,4)$ m gives a range of 5 m and a bearing of about 0.9273 rad, or 53.13°.

Double both coordinates. The range doubles, but the bearing stays the same. A fixed matrix would double both outputs. We need a nonlinear function to predict this report.

**Historical context.** Early space navigation work faced a similar problem. Smith, Schmidt and McGee used angular observations to estimate position and velocity in [NASA TR R-135 (1962)](https://ntrs.nasa.gov/citations/19620006857). McGee and Schmidt later described [how the EKF developed at NASA Ames](https://ntrs.nasa.gov/api/citations/19860003843/downloads/19860003843.pdf#page=3). We use modern notation and a simpler planar model.

## 5.2 Where the Jacobians enter the filter

Consider a discrete-time model with additive noise.

$$
\mathbf x_k=\mathbf f(\mathbf x_{k-1})+\mathbf w_{k-1},
\qquad
\mathbf z_k=\mathbf h(\mathbf x_k)+\boldsymbol\epsilon_k.
$$

Assume independent, zero-mean Gaussian disturbances with covariances $\mathbf Q$ and $\mathbf R$. The noises are independent across scans and independent of the initial state. For a bearing, we add noise before wrapping the angle. We start with a Gaussian prior and assume each report belongs to this track.

The EKF separates two tasks. The **functions** predict the state and the measurement. Their **Jacobians** describe how small errors change those predictions. Each row of a Jacobian contains the partial derivatives of one output with respect to all state entries.

### Predict the state

Let the previous state equal its estimate plus an error $\mathbf e$. Keep the constant and first-order terms in a Taylor expansion.

$$
\mathbf f(\hat{\mathbf x}_{k-1}^++\mathbf e)
\approx \mathbf f(\hat{\mathbf x}_{k-1}^+)+\mathbf F_k\mathbf e,
\qquad
\mathbf F_k=\left.\frac{\partial\mathbf f}{\partial\mathbf x}\right|_{\hat{\mathbf x}_{k-1}^+}.
$$

This gives the prediction and an approximate error covariance.

$$
\begin{aligned}
\hat{\mathbf x}_k^- &= \mathbf f(\hat{\mathbf x}_{k-1}^+),\\
\mathbf P_k^- &= \mathbf F_k\mathbf P_{k-1}^+\mathbf F_k^\top+\mathbf Q.
\end{aligned}
$$

For our cyclist, we keep constant velocity between reports. The motion model is linear, so this part is exact under the model.

$$
\mathbf f(\mathbf x)=\mathbf F\mathbf x,
\qquad
\mathbf F=
\begin{bmatrix}
\mathbf I_2 & \Delta t\,\mathbf I_2\\
\mathbf 0 & \mathbf I_2
\end{bmatrix}.
$$

### Predict the report

At the new predicted state, expand the measurement function in the same way.

$$
\mathbf h(\hat{\mathbf x}_k^-+\mathbf e_k^-)
\approx \mathbf h(\hat{\mathbf x}_k^-)+\mathbf H_k\mathbf e_k^-,
\qquad
\mathbf H_k=\left.\frac{\partial\mathbf h}{\partial\mathbf x}\right|_{\hat{\mathbf x}_k^-}.
$$

The predicted report is $\hat{\mathbf z}_k=\mathbf h(\hat{\mathbf x}_k^-)$. Write its two entries as $\hat r_k$ and $\hat\theta_k$. Subtract them from the corresponding measurements to form the innovation.

$$
\boldsymbol\nu_k=
\begin{bmatrix}
z_{r,k}-\hat r_k\\
\operatorname{wrap}(z_{\theta,k}-\hat\theta_k)
\end{bmatrix}.
$$

The wrap function gives the shortest signed angular difference, as shown in [Section 5.5](#55-when-a-bearing-crosses-180-degrees).

Locally, $\boldsymbol\nu_k\approx\mathbf H_k\mathbf e_k^-+\boldsymbol\epsilon_k$. This is the linear error model we used in Chapter 4. It gives the same gain calculation with a new measurement Jacobian at each scan.

$$
\begin{aligned}
\mathbf S_k &= \mathbf H_k\mathbf P_k^-\mathbf H_k^\top+\mathbf R,\\
\mathbf K_k &= \mathbf P_k^-\mathbf H_k^\top\mathbf S_k^{-1},\\
\hat{\mathbf x}_k^+ &= \hat{\mathbf x}_k^-+\mathbf K_k\boldsymbol\nu_k.
\end{aligned}
$$

For the covariance, set $\mathbf A_k=\mathbf I-\mathbf K_k\mathbf H_k$ and use the Joseph form.

$$
\mathbf P_k^+=\mathbf A_k\mathbf P_k^-\mathbf A_k^\top+
\mathbf K_k\mathbf R\mathbf K_k^\top.
$$

In MATLAB, `K = (Ppred * H.') / S` solves the linear system. Here $\mathbf S$ is $2\times2$ and $\mathbf K$ is $4\times2$. Each column of the gain tells us how one component of the innovation changes all four state entries.

**What did we approximate?** A nonlinear function can bend a Gaussian distribution. In general, the mean of the transformed points differs from the function evaluated at their mean. The EKF uses the latter and propagates covariance through the local slopes. See [Särkkä and Svensson, *Bayesian Filtering and Smoothing*, 2nd ed., Algorithm 7.4](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf#page=143).

## 5.3 Derive the range and bearing Jacobian

Write $x$ and $y$ for the predicted position coordinates. For $r=\sqrt{x^2+y^2}>0$, differentiating $r^2=x^2+y^2$ gives

$$
dr=\frac{x}{r}\,dx+\frac{y}{r}\,dy.
$$

For the angle, write $x=r\cos\theta$ and $y=r\sin\theta$. Differentiate both expressions. In $x\,dy-y\,dx$, the terms containing $dr$ cancel. This leaves $r^2\,d\theta$, so

$$
d\theta=-\frac{y}{r^2}\,dx+\frac{x}{r^2}\,dy.
$$

This derivative describes a local angle that varies continuously around the predicted direction. Neither measurement depends directly on velocity.

$$
\mathbf H=
\begin{bmatrix}
x/r & y/r & 0 & 0\\
-y/r^2 & x/r^2 & 0 & 0
\end{bmatrix}.
$$

The first row measures motion along the line of sight. The second measures sideways motion divided by range. A one-meter sideways error has a much larger angular effect at 3 m than at 30 m.

### How far can we trust the tangent?

Start at $(3,4)$ m. Move a signed distance $d$ along the perpendicular unit vector $[-0.8,0.6]^\top$. The exact geometry and the first-order model give different answers.

| Quantity | Exact geometry | First-order approximation |
| --- | --- | --- |
| Range (m) | $\sqrt{25+d^2}$ | $5$ |
| Bearing change (rad) | $\arctan(d/5)$ | $d/5$ |

![The exact range curves upward while its tangent stays at five meters. The exact and linearized bearing changes agree near the expansion point and separate farther away.](../assets/ch05-linearization.png)

**Fig. 5.1.** The two models agree in value and slope at $d=0$. At $d=5$ m, the exact range is about 7.07 m. The tangent still predicts 5 m. The first-order bearing change is 1 rad, about 57.3°, while the actual change is 45°.

**At the sensor origin**, bearing is undefined. The [measurement function](../examples/ch05_range_bearing.m) raises an error there. Replacing zero range with a tiny number would invent a direction and produce a misleading derivative.

## 5.4 Work through one scan by hand

Start at $(2,4)$ m with velocity $(1,0)$ m/s. Let $\Delta t=1$ s, $\mathbf P_0^+=0.5\mathbf I_4$ and $\mathbf Q=\mathbf 0$. The first two diagonal entries of $\mathbf P_0^+$ are in m². The last two are in (m/s)².

### Step 1. Predict

$$
\hat{\mathbf x}_1^-=
\begin{bmatrix}3\\4\\1\\0\end{bmatrix},
\qquad
\mathbf P_1^-=
\begin{bmatrix}
\mathbf I_2 & 0.5\mathbf I_2\\
0.5\mathbf I_2 & 0.5\mathbf I_2
\end{bmatrix}.
$$

The off-diagonal blocks link position errors to velocity errors. They let the position sensor correct velocity.

### Step 2. Evaluate the sensor and its Jacobian

$$
\hat{\mathbf z}_1=
\begin{bmatrix}5\\\operatorname{atan2}(4,3)\end{bmatrix},
\qquad
\mathbf H_1=
\begin{bmatrix}
0.6&0.8&0&0\\
-0.16&0.12&0&0
\end{bmatrix}.
$$

**A useful debugging check.** Try multiplying $\mathbf H_1\hat{\mathbf x}_1^-$. The result is $[5,0]^\top$. The range looks right, but the bearing has vanished. The Jacobian maps a small change in state to a change in the report. Use $\mathbf h(\hat{\mathbf x}_1^-)$ for the predicted reading.

### Step 3. Compute the innovation and gain

The measured range is 5.4 m. The measured bearing exceeds the prediction by 0.05 rad. Assume independent sensor errors with standard deviations of 1 m and 0.1 rad.

$$
\boldsymbol\nu_1=\begin{bmatrix}0.4\\0.05\end{bmatrix},
\qquad
\mathbf R=\begin{bmatrix}1&0\\0&0.01\end{bmatrix},
\qquad
\mathbf S_1=\begin{bmatrix}2&0\\0&0.05\end{bmatrix}.
$$

For example, the bearing variance in $\mathbf S_1$ is $(-0.16)^2+0.12^2+0.01=0.05$ rad². The two rows of the position part of $\mathbf H_1$ are perpendicular. With equal, uncorrelated position errors, the off-diagonal entry of $\mathbf S_1$ is zero.

Divide the first column of $\mathbf P_1^-\mathbf H_1^\top$ by 2 and the second by 0.05.

$$
\mathbf K_1=
\begin{bmatrix}
0.30&-3.20\\
0.40& 2.40\\
0.15&-1.60\\
0.20& 1.20
\end{bmatrix}.
$$

### Step 4. Correct the estimate

$$
\hat{\mathbf x}_1^+=
\begin{bmatrix}3\\4\\1\\0\end{bmatrix}
+\begin{bmatrix}-0.04\\0.28\\-0.02\\0.14\end{bmatrix}
=\begin{bmatrix}2.96\\4.28\\0.98\\0.14\end{bmatrix}.
$$

Why did the $x$ estimate move left when the reported range increased? The range contribution moved it right by $0.30(0.4)=0.12$ m. The bearing contribution moved it left by $3.20(0.05)=0.16$ m. The net change was $-0.04$ m.

The updated position block of $\mathbf P_1^+$ is

$$
\mathbf P_{pp}^+=
\begin{bmatrix}0.308&0.144\\0.144&0.392\end{bmatrix}\ \mathrm{m}^2.
$$

Run these lines from the repository root in base MATLAB R2023b.

~~~matlab
addpath('examples')
x0 = [2; 4; 1; 0];
P0 = 0.5 * eye(4);
z = [5.4; atan2(4, 3) + 0.05];
R = diag([1, 0.1^2]);
[x1, P1, step] = ch05_ekf_step(x0, P0, z, 1, zeros(4), R);
disp([step.predictedReport, step.H * step.predictedState])
disp(step.K)
disp(x1)
disp(P1(1:2, 1:2))
~~~

**Try one change.** Keep the range at 5.4 m and set the measured bearing to `atan2(4, 3)`. Predict the sign of the $x$ correction before you run the code again.

<details>
<summary>Check your answer</summary>

The bearing innovation is zero. The position moves to $(3.12,4.16)$ m along the predicted line of sight. The gain and covariance stay the same because this one update uses the same prior and noise model.

</details>

## 5.5 When a bearing crosses 180 degrees

A prediction of +179° and a reading of −179° are two degrees apart. Direct subtraction gives −358°. The shortest signed change from the prediction to the reading is +2°.

Keep the range difference in meters. Wrap only the angular difference into $[-\pi,\pi)$ before multiplying by the gain.

~~~matlab
delta = deg2rad(-179) - deg2rad(179);
wrapped = mod(delta + pi, 2 * pi) - pi;
disp(rad2deg([delta, wrapped]))
~~~

This convention assigns an exact half-turn to $-\pi$. Throughout this chapter the EKF uses radians. If a sensor specifies an angular standard deviation in degrees, convert it first and then square it to obtain a variance in rad².

### Follow one cyclist for 20 scans

The cyclist starts at $(-30,10.5)$ m and moves at $(1,-1)$ m/s. The sensor reports every second. Range and bearing errors have standard deviations of 0.35 m and 1.5°. We deliberately set the bearing at scan 10 to −179° so that the prediction and reading fall on opposite sides of the angle boundary.

~~~matlab
addpath('examples')
[lab, figures] = ch05_extended_kalman_filter();
ride = lab.ride;
k = ride.demoScan;
disp(rad2deg([ride.predicted(2, k), ride.reports(2, k), ...
    ride.rawAngle_rad(k), ride.innovation(2, k)]))
~~~

![The cyclist moves smoothly across the negative x-axis. After angle wrapping, the bearing innovation at scan ten is about two degrees.](../assets/ch05-bearing-wrap.png)

**Fig. 5.2.** Panel (a) converts reports to Cartesian points for display only. The filter updates directly from range and bearing. Panel (b) marks the corrected angular difference at scan 10.

| Predicted bearing | Measured bearing | Raw difference | Wrapped innovation |
| ---: | ---: | ---: | ---: |
| +178.883° | −179.000° | −357.883° | +2.117° |

Keep the same prior, gain and measurement at scan 10. Change only the angle subtraction. Direct subtraction gives a position error of **51.52 m**. Wrapping gives **0.41 m**. The lab saves the incorrect update for comparison and continues the ride with the wrapped result.

<details>
<summary>Reproduce the two errors and inspect the motion model</summary>

~~~matlab
truth = ride.truth_m(:, k);
rawError = norm(ride.unwrappedState(1:2) - truth);
wrappedError = norm(ride.state(1:2, k) - truth);
disp([rawError, wrappedError])
~~~

The initial estimate is $[-29.5,10,0.9,-0.9]^\top$. Its covariance is diagonal with entries $1,1,0.04,0.04$. The filter allows an independent acceleration on each axis with a standard deviation of 0.05 m/s² per one-second interval. The simulated cyclist maintains constant velocity.

$$
\mathbf G=\begin{bmatrix}\tfrac12\Delta t^2\mathbf I_2\\\Delta t\,\mathbf I_2\end{bmatrix},
\qquad
\mathbf Q=0.05^2\mathbf G\mathbf G^\top.
$$

See the [MathWorks example on wrapping angular measurements](https://www.mathworks.com/help/fusion/ug/track-objects-with-wrapping-azimuth-angles-and-ambiguous-range-and-range-rate-measurements.html). Always check the measurement order and units before copying wrapping limits.

</details>

## 5.6 Does a 95% ellipse still cover 95%?

Angle wrapping fixes the jump between two ways of writing the same direction. It leaves another problem untouched. One tangent may describe only a small part of the region where the cyclist could be.

To test this, compare two sets of **10,000 independent one-scan updates**. The prior mean position is $(d,0)$ m. Set $d$ to 30 m in the first case and 3 m in the second. Only the prior mean changes.

- Draw the true position from a Gaussian distribution with standard deviation 1 m on each axis and zero correlation.
- Use known zero velocity and zero process noise. This isolates the measurement update.
- Generate the exact range and bearing at each true position. Add independent Gaussian errors with standard deviations of 0.2 m and 2°. Wrap the reported bearing.
- Reuse the same position offsets and sensor noise draws in both cases. Each update starts from its own case's original prior.

The EKF returns a position estimate and a $2\times2$ position covariance $\mathbf C$. Let $\mathbf e$ be the position estimate minus the true position. We count how often the truth lies inside the nominal 95% ellipse from [Section 2.6](02-fundamentals-of-tracking-and-filtering.md#26-covariance-and-error-ellipses).

$$
\mathbf e^\top\mathbf C^{-1}\mathbf e\leq\chi^2_{2,0.95}\approx5.991.
$$

~~~matlab
disp(lab.coverage.summary)
~~~

![The far case has 94.84 percent of the position errors inside the nominal ellipse. In the near case, many errors fall outside a much smaller ellipse and coverage drops to 59.01 percent.](../assets/ch05-coverage.png)

**Fig. 5.3.** Each panel shows the first 400 errors on the same scale. The percentages use all 10,000 trials per case. The ellipse is centered at zero because the axes show estimation errors.

| Prior mean range | Predicted RMS position error | Observed RMS position error | Coverage |
| ---: | ---: | ---: | ---: |
| 30 m | 0.749 m | 0.746 m | 94.84% |
| 3 m | 0.222 m | 0.554 m | 59.01% |

The predicted root mean square (RMS) error is $\sqrt{\operatorname{tr}(\mathbf C)}$ under the filter's zero-mean error model. The observed value is the square root of the average squared Euclidean position error.

**Why is the near ellipse so small?** At $(d,0)$, a sideways error of 1 m produces a first-order bearing change of $1/d$ radians. The filter therefore treats a precise bearing at short range as strong information about the $y$ position.

The same 1 m uncertainty also covers a larger fraction of the distance to the sensor. Consider a sideways offset of exactly 1 m. The linearized range change is zero at either distance. The actual increase is $\sqrt{d^2+1}-d$. It is about 0.017 m at 30 m and 0.162 m at 3 m. The second discrepancy is already close to the range noise standard deviation.

At 3 m, the observed RMS error is **smaller** than at 30 m, yet the filter is **more overconfident**. Accuracy and uncertainty calibration answer different questions. The percentages describe this experiment. They do not define a universal distance limit for the EKF.

<details>
<summary>Check the effect of the noise model</summary>

Gaussian noise is unbounded. Two of the 10,000 simulated readings at 3 m have a negative range. We kept them in the main calculation to preserve the stated additive noise model. Excluding them changes coverage from 59.01% to 59.02%. A sensor that clips or rejects measurements needs a model for that behavior.

~~~matlab
disp([lab.coverage.negativeRanges, lab.coverage.coverageGivenNonnegative])
~~~

</details>

## 5.7 How to check an EKF implementation

Before tuning the noise levels, check the sensor model and its derivatives.

1. **Verify the state order.** The first two entries here are $p_x,p_y$. Swapping $p_y$ and $v_x$ changes both the prediction and the measurement Jacobian.
2. **Verify the evaluation points.** Evaluate the motion Jacobian at the previous corrected state and the measurement Jacobian at the new predicted state.
3. **Check each derivative numerically.** Perturb one state entry at a time. Compare the centered difference with the corresponding column of $\mathbf H$. Wrap the angle difference even in this test.
4. **Separate a missing report from a singular prediction.** Pass `[]` for a missing report to keep the prediction. A predicted position at the origin requires a decision about which measurements are usable.

For example, check the column for $p_y$ at $(3,4)$ m. The expected result is $[0.8,0.12]^\top$.

~~~matlab
x = [3; 4; 1; 0];
[reading, H] = ch05_range_bearing(x);
delta = 1e-5;
dy = [0; delta; 0; 0];
dz = ch05_range_bearing(x + dy) - ch05_range_bearing(x - dy);
dz(2) = atan2(sin(dz(2)), cos(dz(2)));
disp([H(:, 2), dz / (2 * delta)])
~~~

<details>
<summary>Run the tests, export figures and compare with MathWorks</summary>

The [lab](../examples/ch05_extended_kalman_filter.m) uses local random streams with seed 17 for the ride and 42 for the coverage experiment. The examples and [unit tests](../tests/test_ch05_extended_kalman_filter.m) run in base MATLAB R2023b.

~~~matlab
addpath('examples')
lab = ch05_extended_kalman_filter();
ch05_extended_kalman_filter('figures')
checks = runtests('tests/test_ch05_extended_kalman_filter.m');
assertSuccess(checks)
~~~

The [optional comparison](../tests/check_ch05_tracking_ekf.m) requires [MathWorks `trackingEKF`](https://www.mathworks.com/help/fusion/ref/trackingekf.html). It uses numerical measurement derivatives and built-in residual wrapping. It checks the hand calculation and all 20 updates on the ride.

~~~matlab
addpath('examples', 'tests')
disp(check_ch05_tracking_ekf())
~~~

</details>

**Next question.** A large correction can move the estimate far from the point where we computed the Jacobian. Can we improve the local approximation without counting the same report twice?

[Previous · The Kalman Filter](04-the-kalman-filter.md) · [Next · The Iterated Extended Kalman Filter](06-the-iterated-extended-kalman-filter.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
