# Chapter 8. The Probabilistic Data Association Filter

We derive the probabilistic data association filter (PDAF) for one established track in clutter. We calculate the probability that each report came from the tracked object. We then show how uncertainty about the source affects both the state and its covariance. Four MATLAB experiments compare association decisions, tracking errors and track loss.

[![The PDAF weighs each gated report and the possibility of no match, then combines the alternatives into a single track with an updated covariance.](../assets/diagrams/ch08-probabilistic-data-association-filter.png)](../assets/diagrams/ch08-probabilistic-data-association-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch08-probabilistic-data-association-filter.pdf) · [One PDAF step](../examples/ch08_pdaf_step.m) · [Run the experiments](#88-matlab-experiments) · [Four figures in one vector PDF](../assets/ch08-pdaf.pdf)

## 8.1 Measurement origin uncertainty

In [Chapter 7](07-the-gaussian-sum-filter.md), one range report supported two possible positions. We knew which cyclist produced the report. Here the sensor measures Cartesian position directly. Several reports arrive at once, and none carries a source label.

Suppose three reports lie near the predicted position. We can correct the track with the closest one. That choice is easy to explain when the other two are far away. If all three are plausible, a small change in a report can switch the entire correction to another point.

**Probabilistic data association (PDA)** assigns probabilities to the possible sources of the reports. The **PDAF** uses those probabilities to update the track. [Bar-Shalom and Tse (1975)](https://doi.org/10.1016/0005-1098%2875%2990021-7) developed this approach for a single tracked object among unwanted returns.

The connection to Chapter 7 is direct. Each possible association gives us a conditional state estimate. Together they form a mixture. The classical PDAF keeps the mixture mean and covariance for the next scan.

## 8.2 Detection and clutter models

We follow one cyclist with a four-dimensional state. The first two entries are positions in meters. The last two are velocities in meters per second. A target report contains two position coordinates.

$$
\mathbf x_k=[p_x,p_y,v_x,v_y]^\top,\qquad
\mathbf z_k=\mathbf H\mathbf x_k+\mathbf v_k,\qquad
\mathbf H=[\mathbf I_2\ \mathbf 0],\qquad
\mathbf v_k\sim\mathcal N(\mathbf 0,\mathbf R).
$$

Three assumptions make the association problem precise.

1. **One established track.** The cyclist remains present. At each scan the sensor produces one report from the cyclist with probability $P_D$, and none with probability $1-P_D$.
2. **Independent clutter.** Unrelated reports form a homogeneous Poisson point process. The intensity $\lambda$ is the expected number of clutter reports per square meter per scan.
3. **Independent scans.** Detection decisions, measurement noise, process noise and clutter are mutually independent and independent across scans. We take $P_D$ and $\lambda$ as known constants within each run.

In a region of area $V$, the probability of $n$ clutter reports is

$$
p_C(n)=e^{-\lambda V}\frac{(\lambda V)^n}{n!}.
$$

Given the count, the clutter locations are independent and uniform in the region. For example, $\lambda=0.02$ reports per m² and $V=100$ m² give an expected count of two. An individual scan can contain zero, one or many clutter reports.

## 8.3 Measurement validation

Predict once with the motion model from [Chapter 4](04-the-kalman-filter.md). Denote the predicted mean and covariance by $\mathbf m^-$ and $\mathbf P^-$. For each report, compute its innovation and squared Mahalanobis distance.

$$
\begin{aligned}
\hat{\mathbf z} &= \mathbf H\mathbf m^-,\\
\mathbf S &= \mathbf H\mathbf P^-\mathbf H^\top+\mathbf R,\\
\boldsymbol\nu_i &= \mathbf z_i-\hat{\mathbf z},\\
d_i^2 &= \boldsymbol\nu_i^\top\mathbf S^{-1}\boldsymbol\nu_i.
\end{aligned}
$$

The same displacement matters less along a direction with high predicted uncertainty. The **validation gate** keeps reports with $d_i^2\leq\gamma$. In MATLAB we factor $\mathbf S=\mathbf L\mathbf L^\top$ and compute $d_i^2$ as the squared norm of `L \ nu(:, i)`.

Under the Gaussian prediction model, a detected target report has $d_i^2\sim\chi^2_2$. The two degrees of freedom come from the **measurement** dimension. Let $P_G$ be the probability that a target report falls inside the gate, conditional on detection. For two coordinates,

$$
P_G=1-e^{-\gamma/2},\qquad
\gamma=-2\log(1-P_G),\qquad
V=\pi\gamma\sqrt{\det\mathbf S}.
$$

The area formula follows by mapping a circle of radius $\sqrt{\gamma}$ through $\mathbf L$. Increasing $P_G$ admits more target reports and increases the expected clutter count $\lambda V$. The same threshold also admits more clutter when the predicted covariance grows.

## 8.4 Association hypotheses

Let $\mathbf Z_k=\{\mathbf z_1,\ldots,\mathbf z_m\}$ contain the $m$ validated reports. We have $m+1$ mutually exclusive events.

| Event | Meaning | Clutter reports in the gate |
| --- | --- | ---: |
| $\theta_0$ | No validated report came from the cyclist. | $m$ |
| $\theta_i$, $1\leq i\leq m$ | Report $i$ came from the cyclist. | $m-1$ |

There are two ways to get $\theta_0$. The sensor may miss the cyclist. It may also detect the cyclist and place the report outside the gate. Before we inspect the validated set, the combined probability is

$$
(1-P_D)+P_D(1-P_G)=1-P_DP_G.
$$

After seeing the reports, we need the conditional probabilities $\beta_i=\Pr(\theta_i\mid\mathbf Z_{1:k})$. In particular, $\beta_0$ depends on the observed set. If the gate is empty, $\beta_0=1$ and the classical PDAF keeps the prediction.

## 8.5 Association probabilities

Write $f_i=\mathcal N(\mathbf z_i;\hat{\mathbf z},\mathbf S)$ for the full predictive density at report $i$. Assume $\lambda>0$. We derive the probabilities by counting the clutter reports required by each event.

For this calculation, put the $m$ validated reports in a random order. Under $\theta_0$, every point comes from clutter. The joint score for the event and the ordered reports is

$$
a_0=(1-P_DP_G)\,p_C(m)\,V^{-m}.
$$

For $\theta_i$ with $m\geq1$, the target must be detected and pass the gate. Its column has probability $1/m$ under random ordering. Its conditional density inside the gate is $f_i/P_G$. The remaining $m-1$ points come from clutter.

$$
a_i=P_DP_G\,\frac1m\,\frac{f_i}{P_G}\,
p_C(m-1)\,V^{-(m-1)}.
$$

Two cancellations matter. The gate probability cancels in the target term. The Poisson count ratio is $p_C(m-1)/p_C(m)=m/(\lambda V)$. Divide all scores by the common factor $p_C(m)V^{-m}$.

$$
L_0=1-P_DP_G,\qquad
L_i=\frac{P_D f_i}{\lambda},\qquad
\beta_i=\frac{L_i}{L_0+\sum_{j=1}^{m}L_j}
\quad (i=0,\ldots,m).
$$

Both $f_i$ and $\lambda$ have units of inverse area. The resulting scores are dimensionless. The code evaluates the scores in log space before normalizing them.

**Two checks.** A single validated report can still be clutter, so its weight can be less than one. Increasing $\lambda$ for a fixed set of reports shifts probability toward $\theta_0$. The relative odds between two validated candidates stay the same.

These are the parametric PDA probabilities in [Bar-Shalom, Daum and Huang (2009), equations (34)–(38)](https://doi.org/10.1109/MCS.2009.934469). Their derivation uses a spatial Poisson model. A different clutter count model can change the weights.

## 8.6 The PDAF update

### Average the conditional means

Each validated report defines one ordinary Kalman update. All reports share the same measurement model and noise covariance, so they share the same gain and conditional covariance.

$$
\begin{aligned}
\mathbf K &= \mathbf P^-\mathbf H^\top\mathbf S^{-1},\\
\mathbf m_i &= \mathbf m^-+\mathbf K\boldsymbol\nu_i,\qquad i=1,\ldots,m,\\
\mathbf P^c &= \mathbf P^- -\mathbf K\mathbf S\mathbf K^\top.
\end{aligned}
$$

The implementation uses the equivalent Joseph form for $\mathbf P^c$. Under $\theta_0$, the classical PDAF uses $\mathbf m_0=\mathbf m^-$ and $\mathbf P_0=\mathbf P^-$. This is an approximation for a finite gate. A report falling outside the gate can itself carry information about the state.

Set $\boldsymbol\nu_0=\mathbf 0$. Average the conditional means using the probabilities from Section 8.5.

$$
\begin{aligned}
\bar{\boldsymbol\nu} &= \sum_{i=1}^{m}\beta_i\boldsymbol\nu_i,\\
\mathbf m^+ &= \sum_{i=0}^{m}\beta_i\mathbf m_i
=\mathbf m^-+\mathbf K\bar{\boldsymbol\nu}.
\end{aligned}
$$

The candidate weights sum to $1-\beta_0$. Renormalizing them to one would force the filter to accept a target report even when all candidates look like clutter.

### Keep the spread between the alternatives

The covariance of a mixture has two parts. The first averages uncertainty within each branch. The second measures the separation between branch means.

$$
\mathbf P^+=\sum_{i=0}^m\beta_i\mathbf P_i+
\sum_{i=0}^m\beta_i(\mathbf m_i-\mathbf m^+)(\mathbf m_i-\mathbf m^+)^\top.
$$

For a validated report, $\mathbf P_i=\mathbf P^c$. Each branch mean differs from the mixture mean by $\mathbf K(\boldsymbol\nu_i-\bar{\boldsymbol\nu})$. Substitute these expressions and expand the second sum.

$$
\begin{aligned}
\mathbf P^+ &= \beta_0\mathbf P^-+(1-\beta_0)\mathbf P^c+\widetilde{\mathbf P},\\
\widetilde{\mathbf P}
&=\mathbf K\left[
\sum_{i=1}^{m}\beta_i\boldsymbol\nu_i\boldsymbol\nu_i^\top
-\bar{\boldsymbol\nu}\bar{\boldsymbol\nu}^\top
\right]\mathbf K^\top.
\end{aligned}
$$

The last term is the **spread of innovations**. It is positive semidefinite. The [code](../examples/ch08_pdaf_step.m) uses the centered sum, including the zero innovation for $\theta_0$. This avoids subtracting two nearly equal matrices. See [Bar-Shalom, Daum and Huang (2009), equations (39)–(44)](https://doi.org/10.1109/MCS.2009.934469).

**A useful check.** Put equally likely reports on opposite sides of the prediction. Their weighted innovations cancel. The mean stays fixed, but the two possible corrections point in different directions. The variance along that axis can increase. A filter that drops the spread term misses this ambiguity.

## 8.7 A worked example

For one scan, take the predicted position to be $(0,0)$ m. We know the velocity is zero, so we can do the arithmetic in the position plane. Let $P_D=0.9$, $P_G=0.99$ and $\lambda=0.02$ per m² per scan.

$$
\mathbf P^-_{\mathrm{pos}}=
\begin{bmatrix}3&0\\0&1\end{bmatrix},\qquad
\mathbf R=\mathbf I_2,\qquad
\mathbf S=\begin{bmatrix}4&0\\0&2\end{bmatrix}.
$$

### Validate four reports

The gate threshold is $-2\log(0.01)=9.2103$. The area is $\pi\gamma\sqrt{8}=81.84$ m². We expect about 1.64 clutter reports inside this gate.

For report B at $(2,1)$ m, the squared distance is $2^2/4+1^2/2=1.5$. Its score is

$$
L_B=\frac{0.9}{0.02}\frac{\exp(-1.5/2)}{2\pi\sqrt{8}}
\approx1.19610.
$$

The null score is $L_0=1-0.9(0.99)=0.109$. Divide each retained score by their sum, about 3.77244.

| Event | Report (m) | Squared distance | Score | Probability |
| --- | --- | ---: | ---: | ---: |
| No target report in the gate | — | — | 0.10900 | 0.02889 |
| A | (−2, 0) | 1.0 | 1.53582 | 0.40712 |
| B | (2, 1) | 1.5 | 1.19610 | 0.31706 |
| C | (0, −2) | 2.0 | 0.93152 | 0.24693 |
| D | (6, 2) | 11.0 | Outside gate | 0 |

D is excluded before normalization. Its zero is a bookkeeping entry in the output array. The association model has four events here, including the null event.

### Correct the position and covariance

The position gain is $\operatorname{diag}(0.75,0.5)$. Nearest neighbor chooses A and moves the estimate to $(-1.5,0)$ m. For PDA, combine all three innovations using the unrounded probabilities.

$$
\bar{\boldsymbol\nu}=
\begin{bmatrix}
-2\beta_A+2\beta_B\\
\beta_B-2\beta_C
\end{bmatrix}
\approx\begin{bmatrix}-0.18011\\-0.17679\end{bmatrix},
\qquad
\mathbf m^+_{\mathrm{pos}}\approx
\begin{bmatrix}-0.13508\\-0.08840\end{bmatrix}\ \mathrm m.
$$

For an identified report, $\mathbf P^c_{\mathrm{pos}}=\operatorname{diag}(0.75,0.5)$. Averaging the branch covariances gives the first matrix below. Adding the spread gives the final position covariance in m².

$$
\mathbf P^+_{\mathrm{pos}}\approx
\begin{bmatrix}0.81501&0\\0&0.51445\end{bmatrix}
+
\begin{bmatrix}1.61115&0.22586\\0.22586&0.31838\end{bmatrix}
=
\begin{bmatrix}2.42616&0.22586\\0.22586&0.83283\end{bmatrix}.
$$

A and B pull in opposite horizontal directions. They produce a small net correction and a large horizontal spread. Both effects are visible in the calculation.

Run this example from the repository root in base MATLAB R2023b. Each report occupies one column. The last two state entries are velocities.

~~~matlab
addpath('examples')
c = ch08_pdaf_config();
c.Q = zeros(4);
x0 = zeros(4, 1);
P0 = diag([3, 1, 0, 0]);
Z = [-2, 2, 0, 6; 0, 1, -2, 2];
[x, P, info] = ch08_pdaf_step(x0, P0, Z, c);
disp([info.beta0, info.beta])
disp(x(1:2))
disp(P(1:2, 1:2))
~~~

## 8.8 MATLAB experiments

The [lab](../examples/ch08_pdaf.m) runs all four experiments. Each call uses a local random stream. Asking for a second output opens the four figures. The single-output form returns the numerical results only.

~~~matlab
addpath('examples')
[lab, figures] = ch08_pdaf();
disp(lab.summary)
base = lab.results(lab.config.baseline);
disp(base.summary)
~~~

### Experiment 1. Compare one association decision

![Three position reports fall inside the ellipse and a fourth lies outside. Nearest neighbor picks A. PDA distributes weight among A, B, C and the null event.](../assets/ch08-association.png)

*Figure 8.1. The plus sign marks the prediction. The open circles are validated reports. The cross marks the rejected report. The nearest-neighbor bar shows a hard choice. Its height does not imply a calibrated probability of 100%.*

The nearest-neighbor Kalman filter (NNKF) uses the smallest squared Mahalanobis distance inside the gate. If the gate is empty, it keeps the prediction. PDA assigns only 40.71% to A. The two filters use the same motion model, gate and sensor noise.

### Set up the paired rides

For the remaining experiments, we restore velocity uncertainty and process noise. The [configuration](../examples/ch08_pdaf_config.m) uses a one-second interval. With independent acceleration draws $\mathbf a_k\sim\mathcal N(\mathbf0,0.1^2\mathbf I_2)$ in m/s², both the simulator and filter use

$$
\mathbf F=\begin{bmatrix}\mathbf I_2&\Delta t\,\mathbf I_2\\\mathbf 0&\mathbf I_2\end{bmatrix},
\quad
\mathbf G=\begin{bmatrix}\tfrac12\Delta t^2\mathbf I_2\\\Delta t\,\mathbf I_2\end{bmatrix},
\quad
\mathbf x_k=\mathbf F\mathbf x_{k-1}+\mathbf G\mathbf a_k,
\quad
\mathbf Q=0.1^2\mathbf G\mathbf G^\top.
$$

- We draw the initial state from a Gaussian with mean $[0,0,3,0.5]^\top$ and covariance $\operatorname{diag}(1,1,0.25^2,0.25^2)$. Each filter starts with those same moments.
- Each setting uses 300 rides of 25 scans. Position noise has standard deviation 1 m per axis. We use $P_G=0.99$ and seed 81.
- The [generator](../examples/ch08_pdaf_trial.m) reuses each ride and its measurement noise across settings. A shared uniform draw controls detection. Lower clutter intensities use subsets of the same Poisson process.
- A 256 m square follows the nominal constant-velocity path. Its center is independent of the true position. The simulation checks every gate against the square. The farthest gate edge reached 102.7 m from the center along one axis. The available half-width was 128 m.
- The **known-source KF** receives only the labelled target report on a detection. It skips the correction on a miss and uses no gate. The other filters receive identical unlabelled scans. Only the reference KF gets the source label.

### Score every scan

Let $\mathbf e$ be the full state error and $\mathbf e_p$ its position part. We report the square root of the mean of $\|\mathbf e_p\|^2$ over all scans and rides. The normalized estimation error squared (NEES) is

$$
\epsilon=\mathbf e^\top(\mathbf P^+)^{-1}\mathbf e.
$$

For zero-mean errors with the reported conditional covariance, the expected NEES equals the state dimension, four. This follows by taking the trace of the identity covariance after whitening. The code scores all four state entries. [MathWorks describes the same quadratic error measure for state subsets](https://www.mathworks.com/help/fusion/ref/trackerrormetrics-system-object.html).

We flag a ride as **lost** if the position error exceeds 6 m for at least three consecutive scans. We chose this rule for the experiment. A ride counts at most once. We keep running and scoring the filter after a loss. Consecutive scans on a ride are correlated, so the 7,500 scan errors at each setting are not independent trials.

### Experiment 2. Increase the clutter intensity

Fix $P_D=0.90$. The first column below gives the expected number of clutter reports in 100 m². Divide by 100 to obtain the intensity used in the code. Each loss count is out of 300 rides.

| Clutter per 100 m² | Known-source RMSE (m) | NNKF RMSE (m) | PDAF RMSE (m) | NNKF losses | PDAF losses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.2 | 0.930 | 1.416 | 1.744 | 4 | 4 |
| 1 | 0.930 | 3.728 | 2.400 | 34 | 8 |
| 2 | 0.930 | 5.187 | 3.304 | 77 | 20 |
| 4 | 0.930 | 6.959 | 4.284 | 144 | 45 |

![At 90% detection, the nearest-neighbor filter has lower RMSE at the lowest clutter level. At higher levels, the PDAF has lower RMSE and fewer losses.](../assets/ch08-clutter.png)

*Figure 8.2. The known-source KF sees the same labelled reports at every clutter level. Neither its RMSE nor its loss rate changes. It loses no rides in this sweep.*

At the lowest intensity, NNKF has the lower pooled RMSE. Both filters lose four rides. The median per-ride RMSE is 0.975 m for NNKF and 0.961 m for PDAF. One ride accounts for 38.7% of the PDAF's total squared position error. The pooled score gives large errors substantial weight. These results do not establish a general ranking at low clutter.

At two clutter reports per 100 m², 59 rides are lost by NNKF alone and two by PDAF alone. We can count these disagreements because both filters saw the same rides.

~~~matlab
low = lab.results(1);
disp(median(sqrt(low.mse), 1))
disp(max(low.mse(:, 3)) / sum(low.mse(:, 3)))
disp(base.methods)
nnLost = base.lost(:, 2);
pdaLost = base.lost(:, 3);
disp([nnz(nnLost & ~pdaLost), nnz(pdaLost & ~nnLost)])
~~~

### Experiment 3. Change the detection probability

Fix $\lambda=0.02$ per m² per scan. The simulator and the PDAF use the same $P_D$ in each row. This experiment measures the effect of missed detections under a correctly specified detection model.

| Detection probability | Known-source RMSE (m) | NNKF RMSE (m) | PDAF RMSE (m) | NNKF losses | PDAF losses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 60% | 1.161 | 8.634 | 5.124 | 166 | 85 |
| 75% | 1.016 | 6.539 | 3.910 | 127 | 46 |
| 90% | 0.930 | 5.187 | 3.304 | 77 | 20 |
| 100% | 0.865 | 4.114 | 2.968 | 50 | 14 |

![Position error and the percentage of lost rides fall as detection probability rises. Both unlabelled methods still lose some rides at full detection.](../assets/ch08-detection.png)

*Figure 8.3. Both sweeps include the setting with 90% detection and two expected clutter reports per 100 m². Lines connect the tested settings.*

At $P_D=1$, the sensor always generates a target report. The gate can still reject that report. A clutter report may also lie closer to the prediction. If an earlier association moved the track away from the cyclist, the next gate may be centered in the wrong place.

### Experiment 4. Remove the spread of innovations

Return to $P_D=0.90$ and $\lambda=0.02$. The `NoSpread` variant omits only $\widetilde{\mathbf P}$ in Section 8.6. It feeds this smaller covariance into the next prediction. We run it on the same reports as the full PDAF.

| Method | Position RMSE (m) | Mean NEES | Lost rides | Loss rate |
| --- | ---: | ---: | ---: | ---: |
| Known-source KF | 0.930 | 4.01 | 0 | 0.00% |
| NNKF | 5.187 | 77.63 | 77 | 25.67% |
| PDAF | 3.304 | 12.00 | 20 | 6.67% |
| PDAF without spread | 4.260 | 40.99 | 64 | 21.33% |

![With identical first-scan position estimates, the two PDAF variants start at the same RMSE. The variant without the spread term develops much larger normalized errors.](../assets/ch08-spread.png)

*Figure 8.4. The right panel uses a logarithmic scale. The dotted horizontal line marks the reference value of four for the full state.*

On the first scan, both PDAF variants use the same gain and probabilities. Their state estimates agree. Their mean NEES values already differ, at 4.26 with the spread and 5.06 without it. On later scans, the changed covariance also changes the gate, gain and association probabilities.

Keeping the spread term helps in this run. The full PDAF still has a mean NEES of 12.00, well above four. Its reported uncertainty understates the observed errors across these rides. A lower RMSE alone would not reveal this problem.

### Measure runtime

~~~matlab
[timing, samples_us] = ch08_benchmark();
disp(timing)
~~~

The [benchmark](../examples/ch08_benchmark.m) uses the first 12 paired rides at the shared setting. It warms up each method, then rotates the order over eight passes. Each pass measures 300 scans. We time the [tracking loop](../examples/ch08_pdaf_track.m), including prediction, input checks and covariance updates. Data generation, scoring, gate diagnostics and plotting happen outside the timer.

| Method | Mean input reports per scan | Median time per scan (µs) |
| --- | ---: | ---: |
| Known-source KF | 0.90 | 51.9 |
| NNKF | 1,311 | 124.1 |
| PDAF | 1,311 | 124.6 |
| PDAF without spread | 1,311 | 128.6 |

These times come from one MATLAB R2023b run on an AMD Ryzen 5 5600H. The large input count covers the entire square before gating. The known-source KF receives at most one report. The three unlabelled methods all compute distances for every input point. The ablation still computes the spread and leaves it out of the covariance. Small timing differences can vary across runs.

<details>
<summary>Export the figures and run the tests</summary>

~~~matlab
addpath('examples')
ch08_pdaf_figures(lab, 'figures');
checks = runtests('tests/test_ch08_pdaf.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch08_pdaf.m) reconstruct the probabilities from Poisson counts and uniform locations. They also build every conditional posterior in information form and check the mixture moments. Other checks cover empty gates, permutations, missed detections, unequal directional uncertainty and score calculations.

</details>

## 8.9 Limitations of the PDAF

- **A single Gaussian can hide competing explanations.** The conditional means may lie far apart. Moment matching keeps their first two moments and discards the separate histories. A future report might have helped distinguish them.
- **The probabilities depend on the model.** Underestimating clutter intensity gives candidates too much weight relative to the null event. An inaccurate motion model can move the validation gate away from the cyclist.
- **The track is assumed to exist.** The null event says that this scan has no usable target report. It does not tell us whether the cyclist left the scene. The loss criterion is an evaluation rule, separate from track initiation or deletion.
- **Another cyclist can generate competing reports.** If we run two independent PDAFs, both can give high weight to the same report. Under our point-target model, that report can belong to at most one cyclist. We need to consider which assignments can hold together.

**Next question.** When two cyclists cross, how can we keep several mutually consistent association histories until later reports help distinguish them?

[Previous · The Gaussian Sum Filter](07-the-gaussian-sum-filter.md) · [Next · Multiple Hypothesis Tracking](09-multiple-hypothesis-tracking.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
