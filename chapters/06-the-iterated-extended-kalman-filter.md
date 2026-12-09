# Chapter 6. The Iterated Extended Kalman Filter

We derive the iterated extended Kalman filter (IEKF) and show why it uses the same prior at every iteration. We connect the update to Gauss–Newton optimization and work through two iterations by hand. In MATLAB, we compare accuracy, uncertainty and runtime against the EKF on the same measurements.

[![The IEKF relinearizes at each iterate using the same prior and measurement. It updates the covariance once at the end of the inner loop.](../assets/diagrams/ch06-iterated-extended-kalman-filter.png)](../assets/diagrams/ch06-iterated-extended-kalman-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch06-iterated-extended-kalman-filter.pdf) · [One IEKF step](../examples/ch06_iekf_step.m) · [Run the experiments](#67-paired-experiments-in-matlab) · [Three figures in one vector PDF](../assets/ch06-iterated-ekf.pdf)

## 6.1 Why revisit the EKF update?

In [Chapter 5](05-the-extended-kalman-filter.md), we predicted a cyclist's position and received a range and bearing report. At a predicted distance of 30 m, the EKF's 95% position ellipse covered the true position in 94.84% of trials. At 3 m, coverage fell to 59.01%. We used the same position uncertainty and sensor noise at both distances.

Consider a prediction at $(d,0)$ and a sideways displacement of 1 m. The exact range increases by $\sqrt{d^2+1}-d$. The first-order model predicts **zero** increase because the range derivative in the sideways direction is zero there.

| Predicted distance | Exact range increase | Increase in units of the 0.2 m noise standard deviation |
| --- | ---: | ---: |
| 30 m | 0.0167 m | 0.08 |
| 3 m | 0.1623 m | 0.81 |

At 3 m, the approximation error is almost as large as the range noise standard deviation. A bearing report can move the estimate sideways. At the new point, the range derivative can guide a correction in both coordinates.

[Denham and Pines (1966)](https://doi.org/10.2514/3.3606) studied sequential estimation when measurement nonlinearity becomes comparable to measurement error. The local iteration we study here revises the measurement approximation within one scan. Throughout this chapter, the “I” in IEKF means *iterated*.

## 6.2 What changes at each iteration?

We predict once. Write $\mathbf m$ and $\mathbf P$ for the predicted mean and covariance. We keep both fixed until we finish processing the report $\mathbf z$. The index $i$ counts linearizations within this scan. Start with $\mathbf x_0=\mathbf m$.

At iteration $i$, let $\mathbf u=\mathbf x_{i-1}$. Evaluate the measurement function and its Jacobian at $\mathbf u$.

$$
\mathbf h(\mathbf x)\approx
\mathbf h(\mathbf u)+\mathbf H_i(\mathbf x-\mathbf u),
\qquad
\mathbf H_i=\left.\frac{\partial\mathbf h}{\partial\mathbf x}\right|_{\mathbf u}.
$$

The measurement residual is $\mathbf r_i=\mathbf z-\mathbf h(\mathbf u)$. For a bearing, wrap its component into $[-\pi,\pi)$ radians. At the **prior mean**, the local model predicts $\mathbf h(\mathbf u)+\mathbf H_i(\mathbf m-\mathbf u)$. Subtracting this prediction from the report gives the adjusted innovation.

$$
\mathbf b_i=\mathbf r_i+\mathbf H_i(\mathbf u-\mathbf m).
$$

Wrap only the physical angle difference in $\mathbf r_i$. The extra term shifts the linear approximation back to the fixed prior mean. It is part of the local linear model.

$$
\begin{aligned}
\mathbf S_i &= \mathbf H_i\mathbf P\mathbf H_i^\top+\mathbf R,\\
\mathbf K_i &= \mathbf P\mathbf H_i^\top\mathbf S_i^{-1},\\
\mathbf x_i &= \mathbf m+\mathbf K_i\mathbf b_i.
\end{aligned}
$$

On the first iteration, $\mathbf u=\mathbf m$ and the extra term vanishes. **One iteration recovers the EKF.** Later iterations update the Jacobian, gain and adjusted innovation. All of them use the original $\mathbf m$, $\mathbf P$, $\mathbf z$ and measurement noise covariance $\mathbf R$.

After the last iteration $L$, return $\mathbf x_L$. Compute the covariance once, using the same $\mathbf H_L$ and $\mathbf K_L$ that produced $\mathbf x_L$.

$$
\begin{aligned}
\mathbf A &= \mathbf I-\mathbf K_L\mathbf H_L,\\
\mathbf P^+ &= \mathbf A\mathbf P\mathbf A^\top+\mathbf K_L\mathbf R\mathbf K_L^\top.
\end{aligned}
$$

This Joseph form is algebraically equivalent to $\mathbf P-\mathbf K_L\mathbf S_L\mathbf K_L^\top$. It describes the final linear approximation. See [Särkkä and Svensson, *Bayesian Filtering and Smoothing*, 2nd ed., Algorithm 7.9](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf#page=154), equations (7.69)–(7.71).

**A check for double counting.** Suppose we know the cyclist lies on the positive $x$-axis. The prior mean is 3 m and its variance is 1 m². A single range report gives 4 m with noise variance 0.04 m². The range model is linear here. Every iteration must give the same answer.

$$
x^+=3+\frac{1}{1.04}=3.9615\ \mathrm m,
\qquad
P^+=\frac{1}{1+25}=0.03846\ \mathrm m^2.
$$

Feeding the corrected state and covariance into a second ordinary update would count the report twice. The variance would shrink to $1/(1+25+25)=0.01961$ m². The sensor supplied only one observation.

## 6.3 Which estimate are we looking for?

The **maximum a posteriori** (MAP) estimate is the state with the highest posterior density. Bayes' rule gives us two factors for this scan.

$$
p(\mathbf x\mid\mathbf z)\propto
p(\mathbf z\mid\mathbf x)\,p(\mathbf x).
$$

Take a Gaussian prior and independent additive Gaussian measurement noise. Assume positive definite covariances for now. Define $\|\mathbf a\|_{\mathbf W}^2=\mathbf a^\top\mathbf W\mathbf a$. Taking the negative logarithm and dropping constants gives the objective

$$
J(\mathbf x)=
\frac12\|\mathbf x-\mathbf m\|_{\mathbf P^{-1}}^2+
\frac12\|\mathbf z-\mathbf h(\mathbf x)\|_{\mathbf R^{-1}}^2.
$$

The first term penalizes departure from the motion prediction. The second penalizes disagreement with the sensor. A small variance gives a discrepancy more weight. There is one term for the prior and one for the report, regardless of how many times we evaluate $J$.

For a wrapped bearing, the exact likelihood sums contributions from angles separated by $2\pi$. We keep the nearest angular residual. This gives a local approximation when the angular noise is small and one branch dominates. The derivative below assumes that branch stays fixed during the local expansion.

The MAP estimate minimizes $J$ under this local model. For a nonlinear sensor, the posterior mode and the posterior mean can differ. An iteration can also stop short of the minimum.

## 6.4 How Gauss–Newton gives the IEKF update

Write the trial state as $\mathbf x=\mathbf u+\boldsymbol\delta$. Linearize the sensor at $\mathbf u$ and keep the prior term exact. The resulting quadratic is

$$
J_i(\boldsymbol\delta)=
\frac12\|\mathbf u+\boldsymbol\delta-\mathbf m\|_{\mathbf P^{-1}}^2+
\frac12\|\mathbf r_i-\mathbf H_i\boldsymbol\delta\|_{\mathbf R^{-1}}^2.
$$

Differentiate with respect to $\boldsymbol\delta$ and set the gradient to zero. These are the Gauss–Newton normal equations.

$$
\left(\mathbf P^{-1}+\mathbf H_i^\top\mathbf R^{-1}\mathbf H_i\right)\boldsymbol\delta
=\mathbf P^{-1}(\mathbf m-\mathbf u)+\mathbf H_i^\top\mathbf R^{-1}\mathbf r_i.
$$

To recover the gain form, set $\mathbf B_i=\mathbf P^{-1}+\mathbf H_i^\top\mathbf R^{-1}\mathbf H_i$. Substitute $\boldsymbol\delta=\mathbf x_i-\mathbf u$ and collect terms around $\mathbf m$.

$$
\mathbf B_i(\mathbf x_i-\mathbf m)
=\mathbf H_i^\top\mathbf R^{-1}
\underbrace{\left[\mathbf r_i+\mathbf H_i(\mathbf u-\mathbf m)\right]}_{\mathbf b_i}.
$$

Multiply the gain from Section 6.2 by $\mathbf B_i$. The factors cancel because
$\mathbf B_i\mathbf P\mathbf H_i^\top=\mathbf H_i^\top\mathbf R^{-1}\mathbf S_i$.
Hence $\mathbf B_i\mathbf K_i=\mathbf H_i^\top\mathbf R^{-1}$. This gives exactly $\mathbf x_i=\mathbf m+\mathbf K_i\mathbf b_i$.

[Bell and Cathey (1993)](https://doi.org/10.1109/9.250476) established this Gauss–Newton interpretation of the iterated Kalman update. The [MATLAB implementation](../examples/ch06_iekf_step.m) solves a system with $\mathbf S_i$ using matrix right division. It never forms an explicit inverse.

## 6.5 Two iterations by hand

Return to the range and bearing sensor at the origin. In this example the velocity is known to be zero. The full state covariance is $\operatorname{diag}(1,1,0,0)$. It is singular, so we apply the MAP derivation only to the two uncertain position coordinates. The gain form in the code can still use the full state.

Our predicted position is $(3,0)$ m. The sensor reports a range of 3 m and a bearing of 45°. We use radians in the calculations.

$$
\mathbf m=\begin{bmatrix}3\\0\end{bmatrix},\quad
\mathbf P=\mathbf I_2,\quad
\mathbf z=\begin{bmatrix}3\\\pi/4\end{bmatrix},\quad
\mathbf R=\operatorname{diag}\left(0.2^2,(\pi/90)^2\right).
$$

For position $(p_x,p_y)$, let $r=\sqrt{p_x^2+p_y^2}$. The sensor and its position Jacobian are

$$
\mathbf h=\begin{bmatrix}r\\\operatorname{atan2}(p_y,p_x)\end{bmatrix},
\qquad
\mathbf H=\begin{bmatrix}
p_x/r & p_y/r\\
-p_y/r^2 & p_x/r^2
\end{bmatrix}.
$$

### First iteration

At $(3,0)$, the range agrees with the report. Only the bearing contributes to the first correction.

$$
\mathbf H_1=\begin{bmatrix}1&0\\0&1/3\end{bmatrix},\quad
\mathbf b_1=\begin{bmatrix}0\\\pi/4\end{bmatrix},\quad
\mathbf K_1\approx\begin{bmatrix}0.961538&0\\0&2.967458\end{bmatrix}.
$$

The EKF stops at $\mathbf x_1=\mathbf m+\mathbf K_1\mathbf b_1\approx(3,2.330636)^\top$ m. Check this answer against the **nonlinear** sensor. The new position implies a range of 3.799 m. The report still says 3 m. The first approximation missed almost four range noise standard deviations.

### Second iteration

Now evaluate the sensor at $\mathbf u=\mathbf x_1$. The bearing is 0.660483 rad. Both coordinates now affect the range.

$$
\mathbf H_2\approx
\begin{bmatrix}0.789696&0.613498\\-0.161492&0.207873\end{bmatrix},
\qquad
\mathbf r_2\approx\begin{bmatrix}-0.798929\\0.124915\end{bmatrix}.
$$

Use the displacement from the original prediction to adjust the innovation.

$$
\begin{aligned}
\mathbf b_2 &\approx
\begin{bmatrix}-0.798929\\0.124915\end{bmatrix}
+\mathbf H_2\begin{bmatrix}0\\2.330636\end{bmatrix}
\approx\begin{bmatrix}0.630912\\0.609393\end{bmatrix},\\
\mathbf K_2 &\approx
\begin{bmatrix}0.759323&-2.290361\\0.589902&2.948157\end{bmatrix},\\
\mathbf x_2 &= \mathbf m+\mathbf K_2\mathbf b_2
\approx\begin{bmatrix}2.083337\\2.168761\end{bmatrix}\ \mathrm m.
\end{aligned}
$$

The estimated $x$ coordinate finally moves. The new position implies a range of about 3.007 m. The table uses full precision between iterations. We evaluate the original nonlinear cost at each point.

| Iteration | $p_x$ (m) | $p_y$ (m) | Cost $J$ | Step length (m) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 3.000000 | 0.000000 | 253.125000 | — |
| 1 | 3.000000 | 2.330636 | 17.097593 | 2.330636 |
| 2 | 2.083337 | 2.168761 | 2.938137 | 0.930846 |
| 3 | 2.113820 | 2.080207 | 2.597334 | 0.093654 |
| 4 | 2.113785 | 2.081862 | 2.597249 | 0.001655 |
| 5 | 2.113765 | 2.081835 | 2.597249 | $3.34\times10^{-5}$ |
| 6 | 2.113765 | 2.081836 | 2.597249 | $2.66\times10^{-7}$ |

![The first update moves vertically. Later updates move left toward the center of the cost contours. The sixth step falls below the tolerance.](../assets/ch06-iterations.png)

*Figure 6.1. The square marks the prediction, the circle marks the EKF estimate and the diamond marks the final IEKF estimate. The path shows six computations for one scan. The cyclist has not moved between these points.*

The final position covariance in m² is approximately

$$
\mathbf P^+\approx
\begin{bmatrix}0.024748&0.013924\\0.013924&0.024324\end{bmatrix}.
$$

To reproduce this update from the repository root, use the same position prior and set both velocities to zero. Column 1 of `info.states` holds the prediction. Columns 2 and 3 hold the two answers we just computed.

~~~matlab
addpath('examples')
x0 = [3; 0; 0; 0];
P0 = diag([1, 1, 0, 0]);
R = diag([0.2^2, deg2rad(2)^2]);
[x, P, info] = ch06_iekf_step(x0, P0, [3; pi/4], 1, zeros(4), R);
disp(info.states(1:2, 1:3))
disp(P(1:2, 1:2))
~~~

An [independent test](../tests/test_ch06_iterated_ekf.m) solves this example in polar coordinates. It minimizes the cost over range at each bearing, then finds the stationary bearing with `fzero`. The two position estimates agree within $10^{-7}$ m.

## 6.6 When should we stop?

We compare successive estimates. The state contains both meters and meters per second. Multiplying the velocity change by the scan interval $\Delta t$ puts both changes in meters.

$$
s_i=\max\left(\|\mathbf p_i-\mathbf p_{i-1}\|_2,\,
\Delta t\,\|\mathbf v_i-\mathbf v_{i-1}\|_2\right).
$$

The lab stops when $s_i\leq10^{-6}$ m or after 12 linearizations. These settings make the numerical experiment reproducible. The tolerance describes a change in the estimate. It says nothing about the sensor's physical accuracy.

| Status in `info.status` | Meaning | Returned state |
| --- | --- | --- |
| `"tolerance"` | The last step satisfied the tolerance, possibly on step 12. | Last iterate |
| `"limit"` | All 12 steps ran and the last step was still too large. | Last iterate, flagged for review |
| `"missing"` | The caller supplied `[]`. | Prediction with no correction |

**Why convergence can fail.** Gauss–Newton uses the curvature of the linearized least-squares problem. The exact Hessian also contains second derivatives weighted by residuals. Near a good solution, smooth residuals, a full-rank residual Jacobian and a small omitted term favor local convergence. A large residual or a sharply curved model can invalidate the approximation. See [Bindel's notes on nonlinear least squares](https://www.cs.cornell.edu/courses/cs4220/2026sp/lec/2026-04-10.html).

Keep the same prior and noise model. Change the report to 0.1 m and 162°. This deliberate stress case starts far from a plausible fit. The cost rises from 155.82 at step 4 to 766.44 at step 5. It falls and rises again. The last step is still about 0.144 m long.

![The hand example settles in six steps. The stress case shows large increases in cost. Most simulated reports require four to six linearizations.](../assets/ch06-convergence.png)

*Figure 6.2. The left panel compares two individual reports on a logarithmic cost scale. The right panel counts the steps used in the two experiments in Section 6.7. Reaching step 12 alone does not tell us which stopping condition applied.*

**Computational cost.** We predict once and compute the final covariance once. Each extra iteration evaluates the sensor, forms a Jacobian and solves a new innovation system. For a dense $n$-state model with $q$ measurements, the gain calculation costs $O(qn^2+q^2n+q^3)$ per iteration. The cost of evaluating the model and its derivatives depends on the sensor.

## 6.7 Paired experiments in MATLAB

Run these commands from the repository root in base MATLAB R2023b. The [lab](../examples/ch06_iterated_ekf.m) returns each iterate, the scores and three figures.

~~~matlab
addpath('examples')
[lab, figures] = ch06_iterated_ekf();
disp(lab.hand.trace)
disp(lab.stress.trace)
disp(lab.summary)
~~~

### Keep the inputs identical

We reuse the exact truth positions and reports from [Chapter 5](../examples/ch05_extended_kalman_filter.m). At each distance, we run 10,000 independent **one-scan trials**. Each trial starts from the same prior. We reset the filter before the next trial.

- The predicted position is $(d,0)$ m. Each true position coordinate has an independent Gaussian offset with standard deviation 1 m.
- Velocity is known to be zero. We use a 1 s interval and zero process noise.
- Independent Gaussian noise has standard deviation 0.2 m in range and 2° in bearing. We wrap the noisy bearing. A local random stream uses seed 42.
- Both filters receive the same report in each trial. The two distances share the same random offsets and noise draws. Only the scoring code sees the true position.

### Compare errors and uncertainty

Let $\mathbf e_j$ be the position error in trial $j$ and $\mathbf C_j$ the reported position covariance. We measure the root mean square Euclidean error. To check the 95% ellipse, we count how often the true position lies inside it.

$$
\begin{aligned}
\mathrm{RMSE} &= \sqrt{\frac1N\sum_{j=1}^N \|\mathbf e_j\|_2^2},\\
\text{Inside ellipse} &\iff
\mathbf e_j^\top\mathbf C_j^{-1}\mathbf e_j
\leq -2\log(0.05)\approx5.991.
\end{aligned}
$$

The threshold is the 95th percentile of a chi-square distribution with two degrees of freedom. We use it to construct a nominal Gaussian ellipse and measure its actual coverage. We keep every trial, including those that missed the stopping tolerance.

| Prior distance | Filter | Position RMSE (m) | 95% coverage | Mean linearizations | Missed tolerance |
| ---: | --- | ---: | ---: | ---: | ---: |
| 30 m | EKF | 0.7463 | 94.84% | 1 | — |
| 30 m | IEKF | 0.7461 | 94.95% | 4.5365 | 0 |
| 3 m | EKF | 0.5541 | 59.01% | 1 | — |
| 3 m | IEKF | 0.2264 | 94.74% | 5.1650 | 4 |

At 30 m, the two RMSE values differ by less than 0.001 m. At 3 m, relinearization reduces the RMSE by about 59% and brings the coverage close to 95%. The IEKF has the smaller position error in 74.59% of the near trials. It can still give a worse estimate on an individual report.

![At 3 m, the IEKF puts more position errors below each plotted threshold. Its observed ellipse coverage follows the nominal levels closely.](../assets/ch06-calibration.png)

*Figure 6.3. Read the left panel at a fixed error threshold. A higher curve means more trials meet that threshold. On the right, the diagonal marks perfect agreement between observed and nominal coverage.*

### Inspect the difficult reports

Six of the near trials used all 12 steps. Two met the tolerance on step 12. Four missed it. The following commands distinguish these outcomes. Rows 1 and 2 of `squaredError` correspond to the EKF and IEKF.

~~~matlab
near = lab.cases(2);
atCap = near.iterations == lab.maxIterations;
disp([nnz(atCap), nnz(atCap & near.converged), nnz(~near.converged)])
disp(mean(near.squaredError(2, :) < near.squaredError(1, :)))
~~~

Additive Gaussian range noise produced two negative readings at 3 m. Both belong to the four trials that missed the tolerance. We keep them to preserve the comparison with Chapter 5. As a sensitivity check, exclude just those two reports. The RMSEs are then 0.5536 m and 0.2264 m. The main conclusion survives this check.

~~~matlab
base = ch05_extended_kalman_filter();
keep = base.coverage.cases(2).reports(1, :) >= 0;
disp(nnz(~keep & ~near.converged))
disp(sqrt(mean(near.squaredError(:, keep), 2)))
~~~

### Measure the cost per report

The [benchmark](../examples/ch06_benchmark.m) calls both filters one report at a time. It includes prediction, input checks, correction and covariance output. It excludes sample generation, iteration logs, scoring and plots. We warm up each method with 1,000 calls at each distance. We then vary the execution order and report the median of eight passes of 10,000 reports each.

~~~matlab
[timing, samples_us] = ch06_benchmark();
disp(timing)
~~~

| Prior distance | EKF (µs/report) | IEKF (µs/report) | IEKF time / EKF time |
| ---: | ---: | ---: | ---: |
| 30 m | 25.6 | 42.6 | 1.67 |
| 3 m | 25.6 | 45.1 | 1.76 |

The table shows one run of MATLAB R2023b on an AMD Ryzen 5 5600H. A second run gave time ratios of 1.75 at 30 m and 1.93 at 3 m. The IEKF shares one prediction across all its iterations. Five linearizations took less time here than five full filter calls. Rerun the benchmark on your machine before choosing an iteration budget.

<details>
<summary>Export the figures and run the tests</summary>

~~~matlab
addpath('examples')
ch06_iterated_ekf('figures')
checks = runtests('tests/test_ch06_iterated_ekf.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch06_iterated_ekf.m) compare one iteration with every EKF update on the Chapter 5 ride. They also solve the normal equations independently, check the final covariance and exercise missing reports, angle wrapping and the iteration limit.

</details>

## 6.8 What can the IEKF still miss?

- **A poor starting point.** A full Gauss–Newton step can increase the cost. Check the step length, cost history and exit status together. If the cost repeatedly increases, try a shorter step and evaluate the original objective again. The lab uses full steps so that the failure remains visible.
- **A singular measurement model.** Bearing is undefined at the sensor origin. The [sensor function](../examples/ch05_range_bearing.m) raises an error there. More iterations cannot supply a missing derivative.
- **A posterior with several plausible solutions.** The filter returns one estimate and one local covariance. A small final step cannot establish that we found the best mode or that one ellipse describes all the uncertainty.
- **An incorrect association.** We assumed that the report came from this cyclist. Iteration can refine the estimate for a chosen report. It cannot decide which cyclist generated it.

In these experiments, the near case benefits from a new linearization. The far case gains little at a measurable cost. When testing another sensor, compare the first-order approximation error with its noise level, then check both position error and ellipse coverage on paired trials.

**Next question.** How much information do we lose when we summarize several plausible positions with one mean and one covariance?

[Previous · The Extended Kalman Filter](05-the-extended-kalman-filter.md) · [Next · The Gaussian Sum Filter](07-the-gaussian-sum-filter.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
