# Chapter 3. The Alpha-Beta Filter

At 2 s, the sensor reports **1.6 m**. In [Chapter 2](02-fundamentals-of-tracking-and-filtering.md), we moved our position estimate from 1.0 to 1.3 m. We kept the cyclist's velocity at 2 m/s. That puts our next prediction at **3.30 m**.

**Should we change the velocity too?** The sensor only measures position. The reported position is 0.6 m ahead of our prediction. If some of that gap came from riding faster, we will fall behind again.

We will use the same gap to correct both estimates. Then we will see what happens when the sensor makes a mistake.

[![The alpha-beta filter uses one position innovation to correct both position and velocity with fixed gains.](../assets/diagrams/ch03-alpha-beta-filter.png)](../assets/diagrams/ch03-alpha-beta-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch03-alpha-beta-filter.pdf) · [Run the experiment](#35-what-does-a-larger-beta-cost) · [One MATLAB step](../examples/ch03_ab_step.m) · [Three figures in one vector PDF](../assets/ch03-alpha-beta.pdf)

## 3.1 What does one report tell us?

At 1 s our estimated position is $-1$ m and our estimated velocity is $2$ m/s. Consider two rides over the next second.

| What happened? | True position at 2 s | Sensor error | Report |
| --- | ---: | ---: | ---: |
| The cyclist kept riding at 2 m/s. | 1.0 m | +0.6 m | 1.6 m |
| The cyclist sped up to 2.6 m/s just after 1 s. | 1.6 m | 0 m | 1.6 m |

The two reports are identical. From this scan alone, we cannot tell how much of the gap came from motion. We can decide how strongly to react and check what the next report tells us.

The **alpha-beta filter** makes that choice with two fixed gains. In 1957, Jack Sklansky studied how these gains affect noise and the response to changes in motion. He describes both corrections on pp. 163–165 of [*Optimizing the Dynamic Parameters of a Track-While-Scan System*](https://www.worldradiohistory.com/ARCHIVE-RCA/RCA-Review/RCA-Review-1957-Jun.pdf#page=23) (*RCA Review*, vol. 18, no. 2).

We follow one cyclist along one axis. A position report arrives every $\Delta t>0$ seconds. We know which cyclist produced it. We assume constant velocity between scans when we predict.

## 3.2 One innovation, two corrections

### Predict the next state

Start with the last corrected position and velocity. The superscripts $-$ and $+$ still mean before and after using the current report.

$$
\begin{aligned}
\hat p_k^- &= \hat p_{k-1}^+ + \Delta t\,\hat v_{k-1}^+,\\
\hat v_k^- &= \hat v_{k-1}^+.
\end{aligned}
$$

The predicted reading is $\hat p_k^-$. Subtract it from the report to get the **innovation** in meters.

$$
\nu_k=z_k-\hat p_k^-.
$$

### Where does the velocity information come from?

Imagine we knew the previous position exactly. Suppose the new report is exact too. The cyclist traveled $z_k-\hat p_{k-1}^+$ meters along the axis. Compare the average velocity over that interval with our prediction.

$$
\frac{z_k-\hat p_{k-1}^+}{\Delta t}-\hat v_k^-
=\frac{z_k-(\hat p_{k-1}^++\Delta t\,\hat v_k^-)}{\Delta t}
=\frac{\nu_k}{\Delta t}.
$$

In this ideal case, the quotient gives the full velocity correction for constant motion. In real data, the previous position can be wrong and the new report can be noisy. Both errors enter the same quotient.

### Choose how much to correct

We keep the position rule from Chapter 2 and call its gain $\alpha$. We introduce a second gain $\beta$ for velocity.

$$
\begin{aligned}
\hat p_k^+ &= \hat p_k^- + \alpha\,\nu_k,\\
\hat v_k^+ &= \hat v_k^- + \beta\,\frac{\nu_k}{\Delta t}.
\end{aligned}
$$

Both gains are dimensionless. The velocity correction has units of m/s because we divide by the scan interval. At $\beta=0$, velocity stays at its initial value. This recovers the Chapter 2 predictor.

**Compute the innovation once.** If we update position first and then subtract it from the report, we get the post-fit residual $r_k=(1-\alpha)\nu_k$. Using $r_k$ in the velocity update would silently shrink the correction. At $\alpha=1$ it would erase it.

<details>
<summary>How does this look in matrix notation?</summary>

With the state and measurement matrix from Chapter 2, the correction is

$$
\hat{\mathbf x}_k^+=\hat{\mathbf x}_k^-+
\underbrace{\begin{bmatrix}\alpha\\ \beta/\Delta t\end{bmatrix}}_{\mathbf K}
\bigl(z_k-\mathbf H\hat{\mathbf x}_k^-\bigr),
\qquad \mathbf H=\begin{bmatrix}1&0\end{bmatrix}.
$$

The gain $\mathbf K$ has two rows because we correct two state entries. It has one column because the sensor reports one number. Its second entry has units of inverse seconds.

</details>

## 3.3 Work through two scans by hand

Choose $\alpha=0.5$, $\beta=0.2$ and $\Delta t=1$ s. We picked these values to make the arithmetic easy. Start from $[-1,2]^\top$ at 1 s.

At 2 s the predicted position is $-1+2=1$ m. The innovation is $1.6-1=0.6$ m. Apply both corrections.

$$
\begin{aligned}
\hat p_2^+ &= 1 + 0.5(0.6) = 1.30\ \mathrm{m},\\
\hat v_2^+ &= 2 + 0.2(0.6)/1 = 2.12\ \mathrm{m/s}.
\end{aligned}
$$

We still put the cyclist at 1.30 m. **Our prediction at 3 s is now 3.42 m.** The extra 0.12 m comes entirely from the velocity correction.

To see why, substitute both corrections into the next prediction. Keep the same scan interval.

$$
\hat p_{k+1}^-=\hat p_k^+ + \Delta t\,\hat v_k^+
=\hat p_k^-+\Delta t\,\hat v_k^-+(\alpha+\beta)\nu_k.
$$

Only $\alpha$ moves the position estimate at the current scan. Both gains move the next prediction. Here the contribution from $\beta$ is $0.2\times0.6=0.12$ m.

Try a second report of **3.20 m**. Will the velocity estimate rise or fall? Cover the second row and calculate it first.

| Time (s) | Predicted position (m) | Report (m) | Innovation (m) | Corrected position (m) | Corrected velocity (m/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1.00 | 1.60 | +0.60 | 1.30 | 2.120 |
| 3 | 3.42 | 3.20 | −0.22 | 3.31 | 2.076 |

The report moved forward from 1.60 to 3.20 m. Yet it fell short of the prediction. The negative innovation lowers our velocity estimate. The next predicted position is $3.31+2.076=5.386$ m.

Run these lines from the repository root in base MATLAB R2023b.

~~~matlab
addpath('examples')
[x2, nu2] = ch03_ab_step([-1; 2], 1.6, 1, 0.5, 0.2)
[x3, nu3, prediction3] = ch03_ab_step(x2, 3.2, 1, 0.5, 0.2)
~~~

The first entry of `prediction3` should be 3.42. The second entry of `x3` should be 2.076.

## 3.4 Was it a bad reading or a faster ride?

Return to the two rides in Section 3.1. This time, let each ride produce its own reports after 2 s. All subsequent readings are exact. The first cyclist keeps riding at 2 m/s. The second maintains 2.6 m/s.

![The two rides have the same first report. Later reports return to the old path on one ride and pull ahead on the other. The velocity estimates separate after the second report.](../assets/ch03-two-rides.png)

**Fig. 3.1.** Panel (a) subtracts the old path $-3+2t$ from each report. Panel (b) shows the velocity estimates with $\alpha=0.5$ and $\beta=0.2$. Both start at 2.12 m/s after the first correction.

At 3 s, both filters predict 3.42 m. We get 3.00 m on the first ride and 4.20 m on the second.

| Ride | Innovation at 3 s | Updated velocity |
| --- | ---: | ---: |
| One sensor error | $3.00-3.42=-0.42$ m | 2.036 m/s |
| Sustained speed change | $4.20-3.42=+0.78$ m | 2.276 m/s |

The same first correction helped on one ride and hurt on the other. Later measurements let the filter revise its estimate. Notice the slight overshoot above 2.6 m/s. For a few scans, the predicted position still trails the cyclist even as the velocity estimate catches up.

## 3.5 What does a larger beta cost?

Suppose we increase $\beta$ so the filter reacts faster. What happens on a steady ride when every report contains noise?

The [MATLAB experiment](../examples/ch03_alpha_beta.m) reuses the **same 500 sets of reports** from [Section 2.9](02-fundamentals-of-tracking-and-filtering.md#29-a-first-matlab-experiment). Each ride starts at $-3$ m with a velocity of 2 m/s. Both initial estimates are exact. The cyclist speeds up to 2.5 m/s just after 8 s. The sensor reports once per second. Its errors are independent, zero-mean Gaussian draws with a standard deviation of 1 m.

We hold $\alpha$ at 0.5. Only $\beta$ changes. The filter receives the reports without any warning about the speed change.

~~~matlab
addpath('examples')
[lab, figures] = ch03_alpha_beta();
disp(lab.hand)
disp(lab.experiment.summary)
~~~

![After the change in speed the velocity error stays at 0.5 meters per second for beta zero. Moderate gains reduce that error over time. The largest gain gives the noisiest estimates.](../assets/ch03-gain-errors.png)

**Fig. 3.2.** Each point gives the root mean square error (RMSE) across 500 rides after correction. The dashed vertical line separates scans 8 and 9. We score velocity against the speed during the interval that just ended.

For each window, we average the squared errors over all rides and scans. We then take one square root. Position and velocity have different units, so we score them separately.

| $\beta$ | Position RMSE, 1–8 s (m) | Position RMSE, 9–16 s (m) | Velocity RMSE, 1–8 s (m/s) | Velocity RMSE, 9–16 s (m/s) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.564 | 0.735 | 0.000 | 0.500 |
| 0.1 | 0.594 | 0.675 | 0.109 | 0.292 |
| 0.2 | 0.625 | 0.679 | 0.222 | 0.298 |
| 0.6 | 0.758 | 0.816 | 0.720 | 0.768 |

**Before the speed change**, the initial velocity is already correct. With $\beta=0$, it stays exact. Any velocity correction lets sensor noise into that estimate.

**After the speed change**, the fixed velocity is wrong by 0.5 m/s on every scan. With $\beta=0.1$, the velocity RMSE falls to 0.292 m/s over the second window. Raising $\beta$ to 0.6 pushes it up to 0.768 m/s. A faster response can cost more than it saves.

**Try a shorter window.** Which of 0.1 and 0.2 gives the smaller velocity RMSE over just the first three scans after the change?

~~~matlab
data = lab.experiment;
firstThree = data.time_s >= 9 & data.time_s <= 11;
shortRMSE = sqrt(mean(data.velocityRMSE_mps(:, firstThree).^2, 2));
disp(table(data.summary.beta, shortRMSE, 'VariableNames', {'beta', 'shortRMSE_mps'}))
~~~

<details>
<summary>Check the ranking</summary>

Over 9–11 s, $\beta=0.2$ gives about 0.375 m/s and $\beta=0.1$ gives about 0.402 m/s. Over 9–16 s the order reverses. The larger gain removes the initial speed error sooner. The smaller gain passes less noise into the later estimates. The ranking depends on the ride, the noise and the scoring window.

</details>

## 3.6 Will an initial velocity error disappear?

Remove all measurement noise. Start at the correct position with an estimated velocity of 1 m/s. The cyclist actually rides at 2 m/s. Set $\alpha=1$ so each correction puts the cyclist at the exact reported position.

Let $e_k=\hat v_k^+-v$ be the velocity error after correction. At the next scan the position prediction is off by $\Delta t\,e_k$. The innovation has the opposite sign. Substituting it into the velocity update gives

$$
e_{k+1}=e_k+\frac{\beta}{\Delta t}(-\Delta t\,e_k)=(1-\beta)e_k.
$$

We can now predict the entire sequence without running the code.

- With $\beta=0$, the error stays at $-1$ m/s.
- With $\beta=0.5$, its magnitude halves each second.
- With $\beta=2$, the error alternates between $-1$ and $+1$ m/s forever.

![The interior of a triangle marks gains for which both state errors decay. With alpha one, the velocity error stays fixed for beta zero, decays for beta one half and oscillates for beta two.](../assets/ch03-convergence.png)

**Fig. 3.3.** All three filters give exact positions after every correction. Only the blue curve approaches zero velocity error. The three markers in panel (a) use the same gains as the curves in panel (b).

For general fixed gains, both initial errors decay to zero for every starting state exactly when

$$
\alpha>0,\qquad \beta>0,\qquad 2\alpha+\beta<4.
$$

This statement assumes constant velocity, a fixed sampling interval and an exact report at every scan. It describes convergence from initial errors. It cannot tell us which gains give the lowest RMSE with noisy data.

<details>
<summary>Where does the triangle come from?</summary>

Stack the corrected position error and the velocity error scaled by $\Delta t$. Both entries now have units of meters.

$$
\mathbf e_k=\begin{bmatrix}
\hat p_k^+-p_k\\
\Delta t\,(\hat v_k^+-v)
\end{bmatrix}.
$$

Prediction adds the second entry to the first. With exact measurements, the innovation is the negative of that sum. Applying the two gains gives

$$
\mathbf e_{k+1}=
\begin{bmatrix}
1-\alpha & 1-\alpha\\
-\beta & 1-\beta
\end{bmatrix}
\mathbf e_k.
$$

Repeated updates remove every initial error if both eigenvalues lie strictly inside the unit circle. The characteristic polynomial is

$$
q(\lambda)=\lambda^2-(2-\alpha-\beta)\lambda+(1-\alpha).
$$

For this real quadratic, the conditions are $q(1)>0$, $q(-1)>0$ and $|1-\alpha|<1$. The first two expressions are $\beta$ and $4-2\alpha-\beta$. Combining all three gives the open triangle in Fig. 3.3.

See [Sklansky (1957), Eq. (7) and Fig. 3, pp. 167–168](https://www.worldradiohistory.com/ARCHIVE-RCA/RCA-Review/RCA-Review-1957-Jun.pdf#page=27). The paper includes the $\beta=0$ edge for its input-output stability test after a pole cancels. Here we also require an arbitrary initial velocity error to vanish. At $\beta=0$ it persists.

</details>

## 3.7 What should we check before using this filter?

1. **Do the reports belong to this cyclist?** A report from another cyclist can change both position and velocity. We have assumed the association is known.
2. **What is the scan interval?** For a 0.6 m innovation and $\beta=0.2$, the correction is 0.12 m/s at 1 s. At 0.5 s it doubles to 0.24 m/s.
3. **How did we initialize velocity?** The zero error before 8 s depended on knowing the initial speed. Figure 3.3 shows what happens if that guess is wrong.

<details>
<summary>Reproduce the plots and check the implementation</summary>

From the repository root, run the following commands. The [tests](../tests/test_ch03_alpha_beta.m) cover the two scans, the time scaling, the Chapter 2 baseline and the convergence examples.

~~~matlab
addpath('examples')
ch03_alpha_beta('figures')
checks = runtests('tests/test_ch03_alpha_beta.m');
assertSuccess(checks)
~~~

The example uses base MATLAB. If you have access to [MathWorks `trackingABF`](https://www.mathworks.com/help/fusion/ref/trackingabf.html), compare its one-dimensional constant velocity model with Section 3.3.

~~~matlab
ab = trackingABF('MotionModel', '1D Constant Velocity', ...
    'State', [-1; 2], 'Coefficients', [0.5, 0.2]);
predict(ab, 1);
reference = correct(ab, 1.6);
ours = ch03_ab_step([-1; 2], 1.6, 1, 0.5, 0.2);
assert(norm(reference - ours, inf) < 1e-12)
~~~

</details>

**Next question.** We chose two gains and kept them fixed. If the sensor becomes less precise, how should the gains change?

[Previous · Fundamentals of Tracking and Filtering](02-fundamentals-of-tracking-and-filtering.md) · [Next · The Kalman Filter](04-the-kalman-filter.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
