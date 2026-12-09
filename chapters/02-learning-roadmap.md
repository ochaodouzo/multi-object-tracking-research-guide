# Optional study · A Learning Roadmap for Multi-Object Tracking

Looking for the main chapter? Read [Chapter 2 · Fundamentals of Tracking and Filtering](02-fundamentals-of-tracking-and-filtering.md). This optional study explores what happens when we do not know which cyclist produced each report.

In [Chapter 1](01-understanding-the-tracking-problem.md), two pairs of paths fit the same six points. For the cyclist who started on the left, constant velocity favored the point on the right. **How much confidence should we put in that match?**

Keep this question in mind as you study. Work through the first task you find difficult. If you already know how to update a single track, skip to Section 2.3.

| Can you do this? | Where to start |
| --- | --- |
| Predict a position and say what the sensor measures. | [2.1 State and measurement](#21-state-and-measurement) |
| Combine a prediction with one noisy observation. | [2.2 One target](#22-one-target) |
| Weigh two ways to assign the same detections. | [2.3 Two targets](#23-two-targets) |
| Check the answer and explain what changes it. | [2.4 A MATLAB experiment](#24-a-matlab-experiment) |
| Choose a method for a new assumption. | [2.5 Where to go next](#25-where-to-go-next) |

## 2.1 State and measurement

Follow the cyclist who started on the left. Call this cyclist A. For now, work along the horizontal axis. At 1 s, A is at $-1$ m. Assume A is moving right at $2$ m/s.

Write the state as a column vector $x=[p,v]^\top$. Here $p$ is position and $v$ is velocity. Under constant velocity, the transition matrix $F$ advances the state by $\Delta t$. The measurement matrix $H$ picks out position.

$$
F = \begin{bmatrix}1 & \Delta t \\ 0 & 1\end{bmatrix},
\qquad H = \begin{bmatrix}1 & 0\end{bmatrix}.
$$

**Try it.** Set $\Delta t=1$ s. Compute $Fx$ and then $HFx$. The predicted state is $[1,2]^\top$. The sensor should report a position near $1$ m. Velocity influences the prediction, even though the sensor cannot measure it directly.

If that step felt unfamiliar, review [matrix multiplication at MIT OpenCourseWare](https://ocw.mit.edu/courses/18-06sc-linear-algebra-fall-2011/pages/ax-b-and-the-four-subspaces/multiplication-and-inverse-matrices/). Check the units of each term. Then change the interval to half a second. The predicted position should be $0$ m. The velocity should stay at $2$ m/s.

## 2.2 One target

Suppose we know which report came from A. We still have to decide how much to trust it.

Consider a separate one-dimensional example. Our predicted position has mean $m^-=0$ m and variance $P^-=4$ m². A sensor reports $z=1$ m. Its error has variance $R=1$ m². Assume a Gaussian prediction and independent, zero-mean Gaussian measurement noise.

For this direct position measurement, the scalar Kalman update gives

$$
K=\frac{P^-}{P^-+R}, \qquad
m^+=m^-+K(z-m^-), \qquad
P^+=(1-K)P^-.
$$

Here $-$ marks the prediction and $+$ marks the update. The gain $K$ tells us what fraction of the gap to close. With $K=0.8$, the updated mean is $0.8$ m. The updated variance is $0.8$ m².

**Try it.** Double the sensor's standard deviation. Its variance rises to $4$ m². Before calculating, decide which way the estimate should move. You should get $m^+=0.5$ m and $P^+=2$ m².

**What to study.** Review [conditional probability](https://ocw.mit.edu/courses/6-041sc-probabilistic-systems-analysis-and-applied-probability-fall-2013/), Gaussian densities, and covariance. Read §§6.1–6.3 of Särkkä and Svensson's [*Bayesian Filtering and Smoothing*, 2nd ed.](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf). Find our gain $K$ in Theorem 6.6. For the original formulation, see [Kalman (1960)](https://doi.org/10.1115/1.3662552).

**Code and lectures.** Open Särkkä and Svensson's MATLAB example [`car_track.m`](https://github.com/EEA-sensors/Bayesian-Filtering-and-Smoothing/blob/main/matlab/examples/car_track.m). Find the Kalman filter loop. Which lines predict the state? Which line first uses the new measurement? For lectures, try the [Chalmers course on sensor fusion and nonlinear filtering](https://www.edx.org/learn/mechanical-engineering/chalmers-university-of-technology-sensor-fusion-and-non-linear-filtering-for-automotive-systems).

## 2.3 Two targets

Bring back cyclist B and the six points. Keep the first two scans exact and their associations known. At 1 s, A is at $-1$ m and B is at $1$ m. **This time, allow noise in the last scan.**

Over the next second, assume A moves right at speed $u$ and B moves left at the same speed. Both reach $y=2$ m. For each chosen $u$, treat their predicted horizontal positions as fixed.

$$
\mu_A=-1\,\mathrm{m}+u\Delta t, \qquad \mu_B=1\,\mathrm{m}-u\Delta t,\qquad \Delta t=1\ \mathrm{s}.
$$

Each cyclist generates exactly one report. There are no false alarms. The horizontal errors are independent Gaussians with mean zero and standard deviation $\sigma>0$. Both vertical coordinates are exact.

The sensor shuffles the two columns uniformly. Before we read them, either column is equally likely to hold A's report. In this scan, column 1 holds $z_L=-1$ m and column 2 holds $z_R=1$ m. We name the two column assignments after the points we see.

| Assignment | Source of the reports | Sum of squared errors |
| --- | --- | --- |
| $H_R$ | A produced column 2 (right), B column 1 (left). | $D_R=(z_R-\mu_A)^2+(z_L-\mu_B)^2$ |
| $H_L$ | A produced column 1 (left), B column 2 (right). | $D_L=(z_L-\mu_A)^2+(z_R-\mu_B)^2$ |

Each assignment must explain **both** reports. Multiply the two Gaussian densities for each assignment. We can drop the common factors because they cancel when we normalize. The remaining weights are

$$
w_R=\exp\left(-\frac{D_R}{2\sigma^2}\right),\qquad
w_L=\exp\left(-\frac{D_L}{2\sigma^2}\right).
$$

With equal prior weights, Bayes' rule gives

$$
\Pr(H_R\mid z_L,z_R,u,\sigma)=\frac{w_R}{w_R+w_L}.
$$

At $u=2$ m/s, the squared errors sum to $0$ m² for $H_R$ and $8$ m² for $H_L$. With $\sigma=1$ m, the probability of $H_R$ is $1/(1+e^{-4})\approx 0.9820$.

This probability concerns the **source of a report** for a given speed. To infer whether the cyclists crossed, we would also need to weigh possible motions.

## 2.4 A MATLAB experiment

Suppose the two predicted positions coincide. Should a more precise sensor help us assign the two reports?

Run these lines from the repository root in base MATLAB R2023b. The [example](../examples/ch02_assignment.m) keeps the detections fixed and varies the assumed speed and noise level. The column `pRight` gives the probability of $H_R$. First, fix $\sigma$ at 1 m.

~~~matlab
addpath('examples')
[results, fig] = ch02_assignment();
rows = results.sigma_m == 1 & ismember(results.speed_mps, [0, 1, 2]);
disp(results(rows, :))
~~~

| Speed $u$ (m/s) | Predicted positions of A and B (m) | Probability that A produced the point on the right |
| ---: | --- | ---: |
| 0 | $-1$ and $1$ | 0.0180 |
| 1 | $0$ and $0$ | 0.5000 |
| 2 | $1$ and $-1$ | 0.9820 |

![The two costs meet at 1 m/s. All three probability curves pass through 0.5 there. Higher noise makes the curves flatter.](../assets/ch02-assignment.png)

**Fig. 2.** Panel (a) scores both assignments. Panel (b) shows how measurement noise changes the probability of the right-hand match. Each curve uses a different standard deviation. [Vector figure (PDF)](../assets/ch02-assignment.pdf)

At $u=1$ m/s, both predictions are zero. Swapping the reports leaves the total error unchanged. Even a very precise sensor cannot break this tie under our assumptions.

**Try one change.** Keep $u=2$ m/s and double $\sigma$ from 1 to 2 m.

~~~matlab
disp(results(results.speed_mps == 2 & results.sigma_m >= 1, :))
~~~

The probability drops from 0.9820 to 0.7311. The preferred assignment stays the same. Reporting only the winning match would hide this change.

**Read the code.** Find `logOdds` in the example. It stores $\log(w_R/w_L)=(D_L-D_R)/(2\sigma^2)$. Why does a positive value favor the point on the right?

<details>
<summary>Optional Monte Carlo experiment · Does 0.9820 mean 98.2% accuracy over many trials?</summary>

Keep the true positions at $1$ m for A and $-1$ m for B. Generate fresh measurements with $\sigma=1$ m. At this speed, the lower-cost assignment always gives A the larger measurement, except at a tie.

~~~matlab
stream = RandStream('mt19937ar', 'Seed', 42);
zA = 1 + randn(stream, 100000, 1);
zB = -1 + randn(stream, 100000, 1);
accuracy = mean(zA > zB)
~~~

Expect about 92% correct. With this seed, MATLAB R2023b gave 92,035 correct matches in 100,000 trials. We use the simulated source labels only to score the rule. The 0.9820 probability applies to the specific pair $(-1,1)$. The simulation averages over many pairs, including some that are much closer together.

</details>

## 2.5 Where to go next

Choose one assumption to relax. The choice tells you which paper to read first.

### What should a tracker do with an ambiguous match?

A Kalman filter can update a track once you supply a measurement. When its source is uncertain, the tracker also needs a way to handle association. You can use the same motion model with several association methods.

| Method | What happens to the alternatives? |
| --- | --- |
| [Global nearest neighbor (GNN)](https://www.mathworks.com/help/fusion/ug/introduction-to-multiple-target-tracking.html) | Select a feasible assignment with the lowest total cost. Break ties if needed. |
| Joint probabilistic data association (JPDA) · [Fortmann et al. (1983)](https://doi.org/10.1109/JOE.1983.1145560) | Pick a track–detection pair. Sum the probabilities of all joint assignments containing that pair. Use these pairwise probabilities in the track updates. |
| Multiple hypothesis tracking (MHT) · [Reid (1979)](https://doi.org/10.1109/TAC.1979.1102177) | Keep competing association histories. Later scans can change which history has the most support. |

Our two-target calculation stops at the assignment probabilities. A full tracker would also update the states and predict the next scan.

**Try it on paper.** Add a third cyclist and a third report. Keep the one-to-one rule. There are six complete assignments. How many give A the rightmost report? Fix A first. The other cyclists can swap, so two assignments contribute to that probability.

For the derivations, see Bar-Shalom, Willett, and Tian's *Tracking and Data Fusion*. Look for JPDA and MHT in the [book outline](https://isif.org/files/isif/2024-01/TDFBKPUBF.pdf). For a guided course, see [*Multi-Object Tracking for Automotive Systems*](https://www.edx.org/learn/autonomous-robotics/chalmers-university-of-technology-multi-object-tracking-for-automotive-systems).

### What if the number of cyclists can change?

Return to the missing point in Chapter 1. A cyclist may have left, or the sensor may have missed them. A **random finite set (RFS)** can represent both the unknown target count and the unknown states.

- [Mahler's 2003 paper on the probability hypothesis density (PHD) filter](https://doi.org/10.1109/TAES.2003.1261119) describes how to propagate the first moment of the random set. Integrating this intensity over a region gives the expected number of objects there. Can that number alone tell you which cyclist left?
- The [Poisson multi-Bernoulli mixture (PMBM) filter](https://arxiv.org/abs/1703.04264) models undetected objects separately from previously detected ones. In [García-Fernández's MATLAB repository](https://github.com/Agarciafernandez/MTT), compare `PMBMtarget_filter.m` with `PMBMtarget_filter_tracks_all.m`. Which example also forms tracks across scans?

### What if one cyclist produces several points?

Our two assignments no longer cover all possibilities. One cyclist could generate both points. We may also want to estimate the cyclist's spatial extent. Start with the measurement models in [Granström, Baum, and Reuter's tutorial on extended object tracking](https://arxiv.org/abs/1604.00970).

## Before reading a paper

Choose one paper above. Write down the measurements, the unknowns, and one assumption you could change. Then propose a comparison that isolates that change.

For example, hold both predictions and reports fixed. Change only the assumed sensor noise. Record the selected match **and** its probability. What difference would you miss if you recorded only the match?

Use these notes in the [guided reading exercise](03-reading-a-tracking-paper.md).

[Back to Chapter 2](02-fundamentals-of-tracking-and-filtering.md) · [Study resources](../resources/README.md) · [Back to the guide](../README.md)
