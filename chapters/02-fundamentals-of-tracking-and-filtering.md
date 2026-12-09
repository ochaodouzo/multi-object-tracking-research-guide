# Chapter 2. Fundamentals of Tracking and Filtering

The cyclist on the left started at $-3$ m and reached $-1$ m one second later. Keep the constant velocity assumption from [Chapter 1](01-understanding-the-tracking-problem.md). At 2 s, we predict a horizontal position of $1$ m. This time the sensor reports **1.6 m**.

**Where would you put the cyclist?** Write down a number before you read on. We will return to it after we examine what can go wrong with a prediction and a measurement.

Follow one cyclist for now. We know which reports belong to this cyclist. This lets us study estimation without solving the association problem at the same time.

[![A motion model predicts position. A fixed gain sets how far the estimate moves toward the new measurement.](../assets/diagrams/ch02-prediction-and-correction.png)](../assets/diagrams/ch02-prediction-and-correction.pdf)

[Diagram (PDF)](../assets/diagrams/ch02-prediction-and-correction.pdf) · [Run the experiment](#29-a-first-matlab-experiment) · [MATLAB source](../examples/ch02_fundamentals.m) · [Seven experiment figures (PDF)](../assets/ch02-fundamentals.pdf)

## 2.1 Why do we need filtering?

Imagine a cyclist riding at a steady speed. A position sensor reports once per second. Each dot below comes from the same cyclist. The solid line shows the true path, which we know because we simulated the ride.

![Eleven noisy position reports near a straight path. Velocity estimates from successive reports fluctuate around the true horizontal velocity of two meters per second.](../assets/ch02-trajectory.png)

**Fig. 2.1.** We extended the ride to ten seconds and generated a fresh set of noisy reports. Each coordinate has independent noise with a standard deviation of 0.6 m. Panel (b) assigns each velocity estimate to the end of its interval.

Take two horizontal reports, $z_{k-1}$ and $z_k$, separated by $\Delta t$ seconds. A quick estimate of the average velocity is

$$
\hat v_k=\frac{z_k-z_{k-1}}{\Delta t}.
$$

Suppose the first report is 0.3 m too far left. The second is 0.3 m too far right. The cyclist traveled 2 m in one second, yet the reports suggest 2.6 m/s.

A **filter** estimates the current state from observations collected so far. A motion model helps it predict what should happen between scans. A steady-speed assumption helps on a straight ride. What happens when the cyclist speeds up?

## 2.2 State and measurement

Work along the horizontal axis. Write $p$ for position in meters and $v$ for velocity in meters per second. The **state** collects the quantities we use to describe and predict the motion.

$$
\mathbf{x}_k=\begin{bmatrix}p_k \\ v_k\end{bmatrix},
\qquad z_k=p_k+\epsilon_k.
$$

Here $k$ indexes scans starting at zero and $\epsilon_k$ is the error in the position report. A hat marks an estimate. For example, $\hat p_k$ estimates the unknown $p_k$.

| Quantity | Size | What does it tell us? |
| --- | --- | --- |
| State $\mathbf{x}_k$ | $2\times1$ | Where the cyclist is and how fast they move along the axis. |
| Report $z_k$ | Scalar | A noisy reading of horizontal position. |
| Estimate $\hat{\mathbf{x}}_k$ | $2\times1$ | Our current values for both position and velocity. |

**Why keep velocity?** Two cyclists can pass the same point in opposite directions. Their positions agree now. Their predicted positions one second later can differ.

## 2.3 Motion models

### From velocity to the next position

Velocity tells us how much position changes per second. If velocity stays constant for $\Delta t$, the displacement is $v\Delta t$. It has units of meters.

![Position rises from minus three to one meter in two seconds. The shaded area under a horizontal velocity of two meters per second from one to two seconds equals two meters.](../assets/ch02-state-transition.png)

**Fig. 2.2.** The slope in panel (a) gives velocity. The shaded area in panel (b) gives displacement over the final second.

Write the two scalar relations first. Then read each row of the matrix from one relation.

$$
\begin{aligned}
p_k &= p_{k-1}+\Delta t\,v_{k-1},\\
v_k &= v_{k-1}.
\end{aligned}
\qquad
\mathbf F=\begin{bmatrix}1&\Delta t\\0&1\end{bmatrix},
\qquad \mathbf x_k=\mathbf F\mathbf x_{k-1}.
$$

The $2\times2$ **transition matrix** $\mathbf F$ advances our state by one interval. At 1 s the state is $[-1,2]^\top$. After 0.5 s the predicted position is 0 m. After a full second it is 1 m.

### Which motion should we expect?

Move back to two dimensions. Start all three rides at the origin, heading east at 2 m/s. The table describes the motion during the next six seconds.

| Model | What stays constant? | What changes here? |
| --- | --- | --- |
| Constant velocity (CV) | Velocity vector | Only position. |
| Constant acceleration (CA) | Acceleration vector | A northward acceleration of 0.5 m/s² changes speed and heading. |
| Constant turn (CT) | Speed and turn rate | The heading rotates counterclockwise by 15° each second. |

![Three paths share an initial position and velocity. The straight path keeps its heading. Constant acceleration bends one path and constant turn produces a circular arc.](../assets/ch02-motion-models.png)

**Fig. 2.3.** Markers are one second apart. Both CA and CT give curved paths. Only CT gives a straight line in the heading plot with a nonzero slope.

**Try it.** At 6 s, the CA velocity is $[2,3]^\top$ m/s. Its heading is about 56.3°. What is the CT heading? Multiply the turn rate by six to get 90°.

These are ideal motions. A filter can allow the actual motion to depart from its model. See the [MathWorks motion models and process noise reference](https://www.mathworks.com/help/fusion/ug/motion-model-state-and-process-noise.html).

## 2.4 Measurement models

Return to the horizontal state. The sensor reads position only. Which matrix picks the first entry out of a column vector?

$$
\mathbf H=\begin{bmatrix}1&0\end{bmatrix},
\qquad z_k=\mathbf H\mathbf x_k+\epsilon_k.
$$

The **measurement matrix** $\mathbf H$ maps a $2\times1$ state to one predicted reading. Multiplying out gives $1\cdot p_k+0\cdot v_k=p_k$. Velocity still affects the next position through $\mathbf F$.

**Check your model.** If the sensor measured only horizontal velocity, the row would be $[0,1]$ and the report would have units of m/s. Before subtracting any two quantities, check their units and coordinate frames.

## 2.5 Uncertainty and noise

The cyclist can move differently than expected. The sensor can also give an inaccurate reading even when our motion prediction is exact.

The **standard deviation** (SD) tells us how far random errors tend to spread around their mean. An SD of 0.6 m corresponds to a variance of $0.6^2=0.36$ m². A constant offset can shift all readings without changing their SD. For the examples below we assume zero bias.

### Process noise changes the path

Let $a_{k-1}$ be an unknown horizontal acceleration. Draw it independently for each interval and hold it constant within that interval. Over one step it adds $\tfrac12a_{k-1}\Delta t^2$ to position and $a_{k-1}\Delta t$ to velocity.

$$
\mathbf x_k=\mathbf F\mathbf x_{k-1}+\mathbf w_{k-1},\qquad
\mathbf w_{k-1}=\mathbf G a_{k-1},\qquad
\mathbf G=\begin{bmatrix}\Delta t^2/2\\ \Delta t\end{bmatrix}.
$$

Assume Gaussian acceleration with zero mean and variance $\sigma_a^2$. The covariance of the **state disturbance** is $\mathbf Q=\sigma_a^2\mathbf G\mathbf G^\top$. It is a $2\times2$ matrix. The same acceleration changes both state entries, so their errors are correlated.

![Twelve deviations from the constant velocity path under each of two acceleration noise levels. At larger acceleration noise the deviations spread more rapidly.](../assets/ch02-process-noise.png)

**Fig. 2.4.** Each curve starts from the same exact state. The panels reuse the same random draws at different scales. At any one time after the start, the dashed limits cover 95% of the Gaussian position distribution. They do not guarantee that 95% of complete paths stay inside.

### Measurement noise changes the reports

Freeze the cyclist at $(1,2)$ m. Imagine taking many independent readings of that position. Increasing the sensor noise spreads the dots, even though the cyclist stays put.

![Two sets of repeated position reports surround the same true point. The sensor standard deviation grows from 0.3 to 1.2 meters on each axis.](../assets/ch02-measurement-noise.png)

**Fig. 2.5.** Both panels show 160 reports on the same scale. We multiplied each coordinate error by four. Its variance grew by a factor of sixteen.

For one horizontal reading, write $R=\operatorname{Var}(\epsilon_k)=\sigma_z^2$ in m². For two independent coordinates with the same variance, $\mathbf R=\sigma_z^2\mathbf I_2$.

**Check the convention.** Some sources call the acceleration variance itself $Q$ and apply $\mathbf G$ separately. Here $\mathbf Q$ already includes $\mathbf G$. Inspect the units and dimensions before copying a formula. The model above assumes one acceleration draw per interval. A continuous white acceleration model gives a different covariance. See [Särkkä and Svensson, Section 4.2](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf).

## 2.6 Covariance and error ellipses

Can two sensors have the same accuracy on each axis but different error patterns? Consider a horizontal error $e_x$ and a vertical error $e_y$. Both are position errors in meters. Assume their means are zero.

The diagonal entries of a covariance matrix give the variances. The off-diagonal entry tells us how the errors vary together. Compare the following two position error covariances, in m².

$$
\mathbf C_1=\begin{bmatrix}4&0\\0&1\end{bmatrix},
\qquad
\mathbf C_2=\begin{bmatrix}4&1.5\\1.5&1\end{bmatrix}.
$$

Both have standard deviations of 2 m along $x$ and 1 m along $y$. In the second case the correlation is $1.5/(2\cdot1)=0.75$. A positive horizontal error tends to come with a positive vertical error.

![Two Gaussian clouds have equal horizontal and vertical variances. Positive correlation tilts and narrows the second 95 percent ellipse.](../assets/ch02-error-ellipses.png)

**Fig. 2.6.** Each panel shows 180 samples. The ellipse describes the distribution we sampled from. The crosses show draws outside the boundary.

For a zero-mean Gaussian error $\mathbf e=[e_x,e_y]^\top$ with positive definite covariance $\mathbf C$, the 95% region satisfies

$$
\mathbf e^\top \mathbf C^{-1}\mathbf e \leq \chi^2_{2,0.95}\approx 5.991.
$$

The left side measures squared distance in units that account for both spread and correlation. There are **two** coordinates, so we use two degrees of freedom. For $\mathbf C_1$, set $e_y=0$. The boundary crosses the horizontal axis at about $\pm4.90$ m.

<details>
<summary>How do we draw the ellipse?</summary>

Factor $\mathbf C=\mathbf L\mathbf L^\top$. Multiplying a unit circle by $\sqrt{5.991}\,\mathbf L$ stretches it into the desired ellipse. The MATLAB example uses `chol` for this factorization. To test a point, solve $\mathbf L\mathbf u=\mathbf e$ and compare $\mathbf u^\top\mathbf u$ with the threshold.

The eigenvectors of $\mathbf C$ give the principal directions. For an eigenvalue $\lambda_i$, the corresponding semiaxis has length $\sqrt{5.991\lambda_i}$. See [Penn State's multivariate normal notes](https://online.stat.psu.edu/stat505/Lesson04) and the [NIST chi-square table](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3674.htm).

</details>

**Watch the axes.** The state error covariance $\mathbf P$ for $[p,v]^\top$ also has two rows. Its axes are position and velocity. You cannot plot that matrix directly as an ellipse on an $x$–$y$ map.

Keep these three covariances separate.

| Symbol | Whose uncertainty does it describe? | Size in our horizontal model |
| --- | --- | --- |
| $\mathbf Q$ | The new state disturbance during one interval. | $2\times2$ |
| $R$ | The error in one position report. | Scalar |
| $\mathbf P$ | The error in our estimate of position and velocity. | $2\times2$ |

## 2.7 Prediction and correction

Come back to the opening question. The horizontal position at 1 s was $-1$ m. We expect a velocity of $2$ m/s for another second. The next predicted position is

$$
\hat p_2^-=-1+2\cdot1=1\ \mathrm{m}.
$$

A superscript $-$ means *before using the current report*. A superscript $+$ means *after using it*. The sensor gives $z_2=1.6$ m. Try a simple rule. Move a fraction $g$ of the way from the prediction to the report.

$$
\hat p_k^+=\hat p_k^-+g(z_k-\hat p_k^-).
$$

With $g=0.5$, the corrected position is $1+0.5(1.6-1)=1.3$ m. The gain is dimensionless. We chose 0.5 for illustration. The experiment below will test other choices.

| Gain | Corrected position | What did we do? |
| ---: | ---: | --- |
| 0 | 1.0 m | Keep the prediction. |
| 0.5 | 1.3 m | Move halfway to the report. |
| 1 | 1.6 m | Take the measurement as the estimate. |

For this experiment we correct **position only**. At the next scan we start from the corrected position and add the expected displacement.

$$
\hat p_{k+1}^-=\hat p_k^++v_{\mathrm{assumed}}\Delta t.
$$

That completes one cycle. Each new report starts the next correction.

## 2.8 Innovation and residual

Compare the report with the predicted measurement **before** correction. This difference is the *innovation*. Compare it again **after** correction to get the *post-fit residual*. For a linear sensor the two differences are

$$
\nu_k=z_k-\mathbf H\hat{\mathbf x}_k^-,
\qquad r_k=z_k-\mathbf H\hat{\mathbf x}_k^+.
$$

Both have the units of the report. In our example $\mathbf H$ selects horizontal position.

| Quantity | Calculation at 2 s | Available to the filter? |
| --- | --- | --- |
| Innovation $\nu_k=z_k-\hat p_k^-$ | $1.6-1=0.6$ m | Yes |
| Post-fit residual $r_k=z_k-\hat p_k^+$ | $1.6-1.3=0.3$ m | Yes |
| Position error $p_k-\hat p_k^+$ | Requires the true position | Only when a reference is available for scoring |

For this scalar rule, $r_k=(1-g)\nu_k$. Set $g=1$. The residual is now zero for **every** reading, including a badly biased one. We need a separate reference to assess accuracy.

Some papers use *residual* for the innovation as well. Check whether the equation uses the predicted or corrected state. See [Zhang et al., Section VI](https://pmc.ncbi.nlm.nih.gov/articles/PMC8638515/).

## 2.9 A first MATLAB experiment

Start in the repository root. The example runs in base MATLAB R2023b. First check the arithmetic with the [three-line correction rule](../examples/ch02_correct.m).

~~~matlab
addpath('examples')
[corrected, innovation, residual] = ch02_correct(1, 1.6, 0.5)
~~~

You should get 1.3, 0.6 and 0.3 m, respectively. Now predict what happens if the cyclist speeds up but our model keeps the old speed.

### Run the same ride with different gains

The cyclist starts at $-3$ m. The initial position is known exactly. The true speed is 2 m/s through 8 s, then 2.5 m/s. Our predictor always adds 2 m per second. The sensor reports once per second with independent Gaussian errors of standard deviation 1 m.

Every gain sees the same set of noisy rides. We use the true path only to generate observations and score the estimates. The corrector receives the prediction, the report and the gain.

~~~matlab
[lab, figures] = ch02_fundamentals();
scores = lab.experiment.summary;
disp(scores(ismember(scores.gain, [0, 0.25, 0.5, 0.75, 1]), :))
~~~

![For one report the corrected position moves linearly with gain. Across repeated rides, using a low gain helps before the speed change but can lead to large errors afterward.](../assets/ch02-correction.png)

**Fig. 2.7.** Panel (a) uses the single report from the opening question. Panel (b) compares 41 gains over 500 simulated rides. Each trial uses the same true path and a new noise sequence.

We score each time window separately. Square each position error, average across all trials and scans in that window, then take the square root. This gives the **root mean square error (RMSE)** in meters.

| Gain | RMSE at 1–8 s (m) | RMSE at 9–16 s (m) |
| ---: | ---: | ---: |
| 0 | 0.000 | 2.525 |
| 0.25 | 0.345 | 1.121 |
| 0.50 | 0.564 | 0.735 |
| 0.75 | 0.772 | 0.786 |
| 1 | 1.005 | 0.989 |

**Why is the first entry zero?** The initial position and the assumed speed are both exact in the first window. At zero gain, no measurement noise enters the estimate. After the speed change, the same rule falls behind by 0.5 m every second. By 16 s the error reaches 4 m.

**Try one change.** Compare gains 0.25 and 0.5. Which gives the smaller error in each window? Use the direction of the speed error to explain why the ranking flips.

<details>
<summary>Check the ellipse and reproduce the figures</summary>

The [experiment](../examples/ch02_fundamentals.m) uses a local random stream with seed 42. It tests 10,000 samples for each ellipse. The two cases reuse the same standardized draws.

~~~matlab
disp(lab.ellipse.coverage)
~~~

Both fractions are 0.9493 with this seed. The theoretical probability is 0.95. A new random sample will generally give a slightly different fraction.

Call `ch02_fundamentals('figures')` to save all seven plots in one vector PDF. To check the [tests](../tests/test_ch02_fundamentals.m), run the following from the repository root.

~~~matlab
checks = runtests('tests/test_ch02_fundamentals.m');
assertSuccess(checks)
~~~

</details>

## 2.10 Summary and further reading

Try to answer these questions without the plots.

1. If the sensor observes only position, why does the state also contain velocity?
2. If position errors spread even before the next report arrives, which uncertainty model should you inspect?
3. Can two error clouds have equal variances along both axes and different orientations?
4. How can the post-fit residual be zero while the position estimate is wrong?

<details>
<summary>Check your answers</summary>

1. Velocity lets us predict displacement between reports.
2. Inspect the motion model, the uncertainty in the previous state, and the assumed process noise.
3. Yes. The off-diagonal covariance can change even if both variances stay fixed.
4. A gain of one copies the report. This makes the post-fit residual zero even when the report contains error.

</details>

For a general treatment, read Sections 6.1 and 6.2 of Särkkä and Svensson's [*Bayesian Filtering and Smoothing*, 2nd ed.](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf). Match their state transition and observation model to the two matrices in this chapter.

**Next question.** After the cyclist speeds up, the reports tend to land ahead of our prediction. Could we use that same innovation to correct the velocity too?

[Previous · Understanding the Tracking Problem](01-understanding-the-tracking-problem.md) · [Next · The Alpha-Beta Filter](03-the-alpha-beta-filter.md) · [Back to the guide](../README.md) · [Optional reading and exercises](../resources/README.md)
