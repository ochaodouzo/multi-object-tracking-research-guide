# Optional study · How to Read a Tracking Paper and Choose a Baseline

In the [two-cyclist exercise](02-learning-roadmap.md#23-two-targets), both cyclists had the same predicted position in one example. Either cyclist could have produced the point on the left. Both assignments had probability 0.5.

**What should a tracker do with a tie?** Choose one assignment, or let both influence each estimate? We will follow this question through a paper, a calculation, and a MATLAB experiment.

Our paper is [Fortmann, Bar-Shalom, and Scheffe (1983), *Sonar Tracking of Multiple Targets Using Joint Probabilistic Data Association*](https://doi.org/10.1109/JOE.1983.1145560). The authors study passive sonar. We will borrow one idea and test it on the cyclists. Keep the two experiments separate in your notes.

[Open the reading template](../templates/paper-reading-template.md) · [See worked notes](../templates/fortmann-1983.md) · [Run the experiment](#36-from-reading-to-a-research-question)

## 3.1 How to read a paper for the first time

Start with a question you want the paper to answer. Then read in three passes. This adapts [S. Keshav's three-pass method](https://web.stanford.edu/class/ee384m/Handouts/HowtoReadPaper.pdf) to tracking.

| Pass | Where to look | What to write down |
| --- | --- | --- |
| 1. Find the claim | Abstract, introduction, headings, conclusion | One sentence about what changes and why it might help. |
| 2. Check the evidence | Model, figures, captions, tables, experiments | What each method knew, what varied, and how the authors scored it. |
| 3. Reconstruct one step | Definitions, equations, appendix, code if available | A calculation you can repeat and a case where it might fail. |

**First pass.** In the abstract, find the assumption behind ordinary probabilistic data association (PDA). It treats other reports as clutter when updating a single target. A nearby cyclist can also generate a plausible report. The second cyclist's motion makes their next report partly predictable.

Write a narrower claim to investigate. *When two tracks compete for a report, computing their association probabilities jointly can reduce confusion.* What evidence would support it?

## 3.2 Identify the tracking problem

Read Sections II and III for the general model. Turn to Sections IV and V for the application. For example, look for the symbol for detection probability. Then find its numerical value in the experiment.

| Question | Fortmann et al. | Our teaching example |
| --- | --- | --- |
| What is the state? | Motion and acoustic variables in the application. | Horizontal position and velocity for each cyclist. |
| What does the sensor report? | Several measurement types, including bearing and frequency. | Two unlabeled horizontal positions per second. |
| How do targets move? | The simulated targets follow straight courses. The tracker allows motion uncertainty. | Both cyclists have constant horizontal velocities. The filter allows acceleration noise. |
| Can a target be missed? | Yes. Section V uses a detection probability of 0.7. | No. Each cyclist produces one report per scan. |
| Can a report be clutter? | Yes. The model includes Poisson clutter. | No. Both reports come from cyclists. |
| Is the count known? | The example follows two established tracks. | Two tracks exist throughout the experiment. |
| What comes out? | Track estimates and their uncertainty. | Two updated means and covariances. We also measure their horizontal separation. |

**Second pass.** Compare the paper's Figures 4 and 5. They show ordinary PDA and joint probabilistic data association (JPDA). In their simulation, ordinary PDA pulls both tracks toward a common path. JPDA keeps the tracks closer to their respective true paths. Now find Table I. Which entries summarize the entire run? Which describe only the last instant?

Equation (5.1) scales the state error by the filter's own covariance. Table I summarizes this statistic over 71 time steps. The final position errors answer a different question. A small error at the last scan can hide earlier confusion.

The authors identify a key limitation at the end of Section V. They show one realization of the geometry, noise, and clutter. Those 71 time steps belong to the same run. They cannot tell us how often the result would repeat.

## 3.3 Read the mathematics

**Third pass.** Start with the quantity you need. Here we want the correction to A's predicted state. Work backward from the update to the probability of each assignment.

| Paper | Question | What to look for |
| --- | --- | --- |
| Eq. (2.15) | Which innovation drives the update? | A weighted average of innovations. An innovation is a report minus its prediction. |
| Eq. (3.19) | How much weight does one report get? | Sum the probabilities of all feasible assignments that link it to this track. |
| Eq. (3.18) | How plausible is a complete assignment? | Measurement likelihoods, detection and miss probabilities, and clutter density. |

Call a complete assignment $E$. Let $Z_{1:k}$ contain all reports through scan $k$. In our notation, the **marginal association probability** for track $i$ and report $j$ is

$$
\beta_{ij}=\sum_{E\,:\,i\to j\ \mathrm{in}\ E} \Pr(E\mid Z_{1:k}).
$$

A joint event describes the entire scan. A marginal asks about one link. With three cyclists and three reports, six assignments are possible under our rules. Two give A the leftmost report. Add their probabilities, even if they differ.

**Check the assumption.** If every track must get one report, each row of $\beta$ sums to one. With missed detections, include the probability of no report in that sum. Find that missing term in Eq. (3.20).

## 3.4 A guided reading example

Return to the two cyclists. The last scan contains $z_L=-1$ m and $z_R=1$ m. That exercise treated the predicted positions as fixed. Now each horizontal prediction is Gaussian with mean zero and variance $P^-=4$ m². The predictions are independent. Assume independent, zero-mean Gaussian measurement errors with variance $R=1$ m².

![Two matchings link tracks A and B to the same reports. In one, A gets the left report. In the other, A gets the right report. Each has probability one half.](../assets/ch03-events.png)

**Fig. 3.** Each line links one track to one report. The rows identify the tracks and reports, so a crossing of lines says nothing about physical paths. [Vector figure (PDF)](../assets/ch03-events.pdf)

### Score both assignments

For a predicted position $m_i^-$, the innovation is $\nu_{ij}=z_j-m_i^-$. Its variance is $S_i=P_i^-+R$. Both sources of uncertainty matter. Here $S_i=5$ m² for each track.

Each assignment uses both tracks exactly once. The sensor shuffles its two columns before we read them. With no misses or clutter, the common factors in Eq. (3.18) cancel. For example, the weight for A taking the left report is proportional to

$$
w_L=\exp\left[-\frac{1}{2}
\left(\frac{\nu_{AL}^2}{S_A}+\frac{\nu_{BR}^2}{S_B}\right)\right].
$$

Swap left and right to get $w_R$. Every squared residual is 1 m². The two weights match, so $\beta_{AL}=w_L/(w_L+w_R)=0.5$.

### Update a track

The position gain is $K=P^-/S=0.8$. A **global nearest neighbor (GNN)** update selects the assignment with the lowest total cost. Here that cost is the sum of the squared innovations divided by their respective variances. Our code breaks this tie by giving A the left report. The two updated means are then $-0.8$ m and $+0.8$ m. Reversing the tie rule would swap the labels.

**JPDA** uses both assignments. For A, the combined innovation is $0.5(-1)+0.5(1)=0$ m. Both updated means are zero. The sensor still reported two distinct positions.

![Two conditional densities for A have means of minus and plus 0.8 m. The GNN update keeps the left density. The JPDA mixture is centered at zero.](../assets/ch03-update.png)

**Fig. 4.** Panel (a) shows A's position density under each assignment. Panel (b) compares the selected density with the weighted mixture. Dotted lines mark their means. [Vector figure (PDF)](../assets/ch03-update.pdf)

### Check the uncertainty

Each conditional variance is $(1-K)P^-=0.8$ m². The conditional means also vary around the mixture mean. Measuring positions in meters, the law of total variance gives

$$
P_A^+=0.8+\tfrac12(-0.8-0)^2+\tfrac12(0.8-0)^2=1.44\ \mathrm{m}^2.
$$

Averaging the reports first and applying a single Kalman correction would lose the extra $0.64$ m². Find `within` and `spread` in [the update function](../examples/ch03_update.m).

Before the next prediction, our JPDA implementation keeps one Gaussian per track with the mixture's mean and covariance. This approximation discards the mixture shape and dependence between tracks. See [Kropfreiter et al., Eq. (16) and the discussion that follows](https://arxiv.org/pdf/2308.06326#page=7).

## 3.5 How to choose a baseline

A baseline gives a reference result for a specific question. Decide which difference you want to isolate before choosing an algorithm.

**Do joint probabilities help when two tracks compete?** Compare ordinary PDA with JPDA. Keep their filters and input data matched. The original paper also includes nearest neighbor and perfect association. The latter uses true origins, so it serves as a diagnostic reference.

**What changes when we commit to one assignment?** Compare GNN with JPDA. Both methods consider the two complete assignments. GNN selects one. JPDA uses their probabilities. This is the question our code tests. The paper's nearest-neighbor example chooses within each track's gate. Our GNN solves a joint assignment.

| Research question | Candidate baseline | What must match? |
| --- | --- | --- |
| Can a filter improve a linear Gaussian estimate? | [Kalman filter (KF)](https://doi.org/10.1115/1.3662552) | State, noise model, initial information and estimation time. |
| Does a nonlinear update help? | [Extended or unscented KF](https://www.mathworks.com/help/fusion/ug/tracking-and-tracking-filters.html) | Sensor model, observations and prior. |
| Can a tracker follow a maneuver? | [Interacting multiple model (IMM) filter](https://www.mathworks.com/help/fusion/ref/trackingimm.html) | Motion scenarios, sampling times and available sensor data. Report the modes and transition probabilities. |
| How should tracks share ambiguous reports? | [GNN or JPDA](https://www.mathworks.com/help/fusion/ug/introduction-to-multiple-target-tracking.html) | Predictions at initialization, eligible reports and track management. |
| How well are counts and positions estimated? | [Gaussian mixture PHD](https://www.mathworks.com/help/fusion/ref/gmphd.html) or [PMBM](https://arxiv.org/abs/1703.04264) | Birth, survival, detection and clutter models. Define how to extract a set of estimates. |
| Can we estimate spatial extent? | [A random matrix model](https://arxiv.org/abs/1604.00970) for roughly elliptical objects | Measurement generation, extent convention and scoring rule. |

A filter and an association method can work together. For example, both GNN and JPDA can use a Kalman predictor. A comparison labeled “KF versus JPDA” leaves the first tracker's association rule unspecified.

## 3.6 From reading to a research question

A zero gap between two estimates can be correct at a crossing. What if the cyclists stay a meter apart? **Will the estimates still converge?** This tendency for nearby tracks to become indistinguishable is called [track coalescence](https://arxiv.org/abs/2308.06326).

### Run the comparison

Start in the repository root. The [experiment](../examples/ch03_association.m) uses base MATLAB R2023b. It draws all three figures and returns the numbers behind them.

~~~matlab
addpath('examples')
[study, figures] = ch03_association();
disp(study.update)
disp(study.parallel(end, :))
~~~

The first table should give means of $-0.8$ and $0.8$ m for GNN. For JPDA, check that both means are zero and A's variance is $1.44$ m².

For the repeated trials, the measurement standard deviation is now **2 m**. The single-scan calculation used 1 m. Each trial has 32 scans, one second apart.

- **Crossing.** A starts at $-8$ m and moves right at 0.5 m/s. B starts at $8$ m and moves left at the same speed. They cross at 16 s.
- **Parallel.** A and B ride forward side by side. Their horizontal positions stay at $-0.5$ and $0.5$ m. Both horizontal velocities are zero.

For each scan, measure the absolute horizontal gap between the two estimates. Then average those gaps over 500 trials. Taking the absolute value first prevents opposite track orderings from canceling.

![At the crossing, the true gap falls to zero and widens again. With parallel paths the true gap stays at one meter. GNN estimates a wider gap and JPDA approaches zero.](../assets/ch03-separation.png)

**Fig. 5.** Each method receives the same measurements within a trial. The two panels use different vertical scales. The solid black line gives the true gap. [Vector figure (PDF)](../assets/ch03-separation.pdf)

| Scenario and time | True gap (m) | Mean GNN gap (m) | Mean JPDA gap (m) |
| --- | ---: | ---: | ---: |
| Crossing at 16 s | 0 | 1.744 | 1.419 |
| Crossing at 32 s | 16 | 15.815 | 15.920 |
| Parallel at 32 s | 1 | 2.423 | 0.022 |

The JPDA estimates nearly coincide while the parallel cyclists remain apart. GNN overestimates the gap. At 32 s, the mean paired difference (GNN minus JPDA) is 2.401 m. Its Monte Carlo standard error is 0.043 m.

How can this finding coexist with the paper's Figure 5? The paper compares JPDA with ordinary PDA during an encounter. Here the cyclists stay close for 32 scans. Our comparison uses GNN and a different sensor model. These experiments answer different questions.

**What can this figure tell us?** It measures separation. Swapping the labels leaves the gap unchanged. So does shifting both estimates by 10 m. To study identity or location accuracy, record labeled estimates and score those outcomes separately.

<details>
<summary>Reproduce the settings and check the code</summary>

Both methods start with the nominal true states at time zero. This controlled comparison assumes established tracks. The initial filter covariance for position and velocity is $\operatorname{diag}(4,0.04)$ in SI units. Each filter uses the same constant-velocity transition as Chapter 2.

For the filter's process noise, take one independent acceleration per interval. Its standard deviation is 0.15 m/s². With $G=[\Delta t^2/2,\Delta t]^\top$, the process covariance is $Q=0.15^2 GG^\top$ in SI units. The true paths have no acceleration.

The example uses a local `mt19937ar` stream with seed 42. It reuses the same standard normal draws across scenarios. Each method predicts from its own previous update. We take the standard deviation of the 500 paired gap differences at one scan and divide by $\sqrt{500}$.

Run the [tests](../tests/test_ch03_association.m) from the repository root. They check the tie, unequal predictions, a decisive assignment, and the repeated trials.

~~~matlab
results = runtests('tests/test_ch03_association.m');
assertSuccess(results)
~~~

To save the vector figures, pass a destination folder to `ch03_association`. For example, `ch03_association('figures')` writes three PDFs there.

</details>

### Design your next test

Change the sensor standard deviation to 1 m. This changes both the generated noise and the variance used by each filter. Predict the effect before running the code.

~~~matlab
quieter = ch03_association('', 1);
disp(quieter.parallel(end, :))
~~~

With the same seed, the final JPDA gap is about 0.007 m. Did you expect a quieter sensor to produce a smaller gap here? The gap measures how far apart the estimates are. To check position accuracy, compare each estimate with its true position.

Finish your [reading notes](../templates/paper-reading-template.md) with one testable question, a baseline, and a result that would change your mind. These notes can guide your first attempt to reproduce a result.

[Two-cyclist exercise](02-learning-roadmap.md) · [Study resources](../resources/README.md) · [Back to the guide](../README.md)
