# Chapter 19. The Poisson Multi-Bernoulli Mixture Filter

The Poisson multi-Bernoulli mixture (PMBM) filter represents riders who may be on the road before their first detection. We derive how an empty scan changes that population and how a first report starts a tentative track. We then let an existing track compete for the same report. Two hand calculations connect the probability of a report's origin to the probability that the road is occupied.

[![PMBM predicts the undetected population and old tracks. The undetected intensity passes directly to the next scan. First-detection and old-track scores meet in an exclusive association update.](../assets/diagrams/ch19-poisson-multi-bernoulli-mixture-filter.png)](../assets/diagrams/ch19-poisson-multi-bernoulli-mixture-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch19-poisson-multi-bernoulli-mixture-filter.pdf) · [One scan in MATLAB](../examples/ch19_pmbm_step.m) · [Run the experiments](../examples/ch19_pmbm.m) · [Three experiment figures (PDF)](../assets/ch19-pmbm.pdf)

## 19.1 Who is on the road before the first report?

A sensor watches one stretch of road. It records three empty scans, then one point appears. We want to answer two questions. What was the probability that someone was present after the third scan? What is the probability that the new point came from a rider? These probabilities refer to different events.

In [Chapter 18](18-the-labeled-multi-bernoulli-filter.md), each possible arrival had a birth label and a Bernoulli existence probability. Here we describe arrivals by a spatial rate. The filter carries two independent parts, given the measurement history.

| Part of the posterior | What it represents |
| --- | --- |
| Poisson point process (PPP) | Riders who are present and have never generated a detection. The integral of its intensity over a region is their expected number there. |
| Multi-Bernoulli mixture (MBM) | Riders that may have generated reports. Each global hypothesis has a probability and a collection of Bernoulli tracks. Within that hypothesis, a track has an existence probability and a state distribution given existence. |

A global hypothesis records a consistent explanation of the reports across scans. A tentative track can have low existence probability because its first report might have been clutter. A previously detected rider who misses the current scan stays in the tracked population in every hypothesis where the rider still exists.

We use the standard point-target model. A surviving rider moves independently and generates at most one report per scan. Detection probability can depend on its state. Births and clutter follow independent Poisson processes. Under these assumptions the PMBM family is closed under prediction and update. Williams derived the full Bayes structure and marginal approximations. García-Fernández and colleagues later gave a direct derivation of the point-target PMBM recursion. [Williams, *IEEE TAES*, 2015](https://doi.org/10.1109/TAES.2015.130550) · [García-Fernández et al., *IEEE TAES*, 54(4), 1883–1901, 2018](https://doi.org/10.1109/TAES.2018.2805153)

## 19.2 Predict both populations and process an empty scan

Let $\lambda^u(x)$ be the undetected intensity after the previous scan. A rider survives with probability $p_S(x)$ and then moves according to $f(x'|x)$. Add the birth intensity $\gamma(x')$ at the new scan. For an existing track, write $D_i(x)=r_i p_i(x)$ for its existence probability times its conditional state density. We suppress the parent hypothesis index here.

$$
\begin{aligned}
\lambda^-(x') &= \gamma(x')+\int f(x'|x)p_S(x)\lambda^u(x)\,dx,\\
D_i^-(x') &= \int f(x'|x)p_S(x)D_i(x)\,dx.
\end{aligned}
$$

Integrating $D_i^-$ gives the predicted track existence $r_i^-$. The global weights carry over through prediction. The MATLAB examples replace the integrals by sums over road cells. Several riders may occupy the same cell, and two separate reports may fall in the same bin. [Prediction in the original derivation, Sec. III-D](https://arxiv.org/pdf/1703.04264#page=6)

At the sensor, a rider at $x$ is detected with probability $p_D(x)$. Independent detection splits the predicted PPP into two independent Poisson populations. The intensity of those who remain undetected is

$$
\lambda^{u,+}(x)=(1-p_D(x))\,\lambda^-(x).
$$

This same intensity enters every posterior hypothesis. In a blind region, $p_D=0$ and the scan leaves the predicted intensity there intact. The probability that a region contains at least one undetected rider is $1-\exp(-\Lambda)$, where $\Lambda$ is the updated intensity integrated over that region. [Poisson update, Eqs. (16)–(18)](https://arxiv.org/pdf/1703.04264#page=4)

**Three empty scans by hand.** Start with a Poisson mean of 2 riders and no old tracks. All riders stay on the road. No new riders enter. Each rider is detected independently with probability $1/2$ per scan. Clutter has mean $1/16$ per scan and is independent of the riders. After three empty scans the Poisson mean is $2(1/2)^3=1/4$. The probability the road is occupied is $1-e^{-1/4}=0.2212$. The mean of $1/4$ is measured in riders. The probability of 0.2212 is dimensionless.

## 19.3 Turn a first report into a Bernoulli track

Let $g(z|x)$ describe a report given detection, and let $\kappa(z)$ be the clutter intensity. Consider a report $z_j$ that no old track uses in a particular assignment. It could be the first detection of a rider, or it could be clutter. The two sources contribute the following rates at the report.

$$
e_j=\int p_D(x)g(z_j|x)\lambda^-(x)\,dx,\qquad
\tau_j=e_j+\kappa(z_j).
$$

Dividing each source rate by their sum gives its conditional probability. If $\tau_j>0$, the new track has existence probability $r_j=e_j/\tau_j$. If $e_j>0$, its state density given existence is

$$
p_j(x)=\frac{p_D(x)g(z_j|x)\lambda^-(x)}{e_j}.
$$

When only clutter can explain the unused report, its track has zero existence. If both rates vanish, an assignment leaving that report unused has zero weight. An old track may still explain it. [First detection, Eqs. (20)–(24)](https://arxiv.org/pdf/1703.04264#page=4)

**The fourth scan brings one report.** In our one-bin example, the predicted undetected mean is still $1/4$. Its contribution to the report rate is $e=(1/2)(1/4)=1/8$. The clutter rate is $1/16$. There are no old tracks, so the probability that this point came from a rider is $(1/8)/(1/8+1/16)=2/3$.

What about the road as a whole? The residual undetected count has mean $1/8$. Independently, the new Bernoulli track exists with probability $2/3$. The road is empty only if both parts contain zero riders.

$$
N\mid Z_{1:4}\ \sim\ \operatorname{Poisson}(1/8)+\operatorname{Bernoulli}(2/3),
\qquad P(N\ge1\mid Z_{1:4})=1-e^{-1/8}/3=0.7058.
$$

![Occupancy drops over three empty scans and rises after the first report. The updated count distribution still assigns mass to two or more riders.](../assets/ch19-first-detection.png)

*Figure 19.1. Scan 0 is the prior. After scan 4, the expected count is $1/8+2/3=19/24$. More than one rider is possible even though the sensor has reported only one point.*

## 19.4 Let an existing track compete for a report

At scan 5 another point appears. Before deciding its origin, we need the two update options for each old track. A zero assignment means that this track generated no report. Its score includes absence and missed detection. A positive assignment means that the track generated a particular report and exists with certainty in that branch.

| Assignment for old track $i$ | Branch score | Updated track mass |
| --- | --- | --- |
| No report | $q_{i0}=1-\int p_D(x)D_i^-(x)\,dx$ | $(1-p_D(x))D_i^-(x)/q_{i0}$ |
| Report $j$ | $q_{ij}=\int p_D(x)g_j(x)D_i^-(x)\,dx$ | $p_D(x)g_j(x)D_i^-(x)/q_{ij}$ |

Here $g_j(x)$ is the likelihood of report $j$ given detection at $x$. Normalize a branch only when its score is positive. Integrating the updated mass gives the existence probability in that branch. [Bernoulli update, Eqs. (29)–(31)](https://arxiv.org/pdf/1703.04264#page=5)

For parent $h$, an assignment $\theta$ gives each old track either zero or one report index. Two tracks cannot use the same report. Write $U_\theta$ for the indices left unused. Each such report contributes its factor $\tau_j$ and a tentative Bernoulli. Normalize across **all parents and assignments**.

$$
\widetilde w_{h,\theta}
=w_h^-\prod_i q_{i,\theta(i)}\prod_{j\in U_\theta}\tau_j,
\qquad
w_{h,\theta}^+=\frac{\widetilde w_{h,\theta}}{\sum_{a,\phi}\widetilde w_{a,\phi}}.
$$

To find the overall probability that report $j$ is a first detection, add the weights of the children that leave it unused and multiply by $r_j$. Children that assign it to an old track contribute only to the old-track probability. [Full PMBM update, Eq. (35)](https://arxiv.org/pdf/1703.04264#page=6)

**The fifth scan by hand.** The track from scan 4 has existence $2/3$. Its hit score is $(2/3)(1/2)=1/3$ and its no-report score is $2/3$. The predicted undetected mean is $1/8$. This gives $e=1/16$, the same as the clutter rate. The two global scores are $1/3$ for an old-track hit and $(2/3)(1/8)=1/12$ for leaving the report unused. Their ratio is four to one.

| Origin of the fifth-scan report | Probability |
| --- | ---: |
| The existing track | $4/5=0.80$ |
| First detection of another rider | $(1/5)(1/2)=0.10$ |
| Clutter | $(1/5)(1/2)=0.10$ |

The conditional first-detection probability is $1/2$ **given that the old track does not use the report**. Averaging over the two assignments brings it down to $1/10$. This distinction matters whenever a new point lands near an existing track.

## 19.5 Move the report to the other side of the road

Keep one old track with existence 0.8. Given existence, it is in the left cell with probability 0.9. The predicted undetected means are 0.12 on the left and 1.20 on the right. Detection probability is 0.7 in both cells. Given detection, the sensor reports the correct cell with probability 0.9. Clutter has mean 0.07 per bin.

Run two separate updates from this same prior. In one, a single report falls in the left bin. In the other, it falls in the right bin.

| Report bin | Old track | First detection | Clutter |
| --- | ---: | ---: | ---: |
| Left | 0.8197 | 0.1253 | 0.0550 |
| Right | 0.2154 | 0.7188 | 0.0658 |

![Grouped bars show three possible report origins. A second panel compares the first-detection probability with and without conditioning on the report being free of an old match.](../assets/ch19-report-sources.png)

*Figure 19.2. The left report fits the old track. The right report falls where more undetected riders are expected. Open triangles condition on the old track leaving the report unused. Filled circles average over both assignments.*

## 19.6 Check the full count law across eight scans

A one-cell sensor makes an independent check possible. Give it the report counts **0, 0, 0, 1, 1, 0, 2, 1**. Start from an undetected mean of 0.8. Each scan has survival probability 0.90, birth mean 0.35, detection probability 0.65 and clutter mean 0.20.

The reference calculation sums over counts. Suppose $n$ previously tracked riders survive and $j$ of them report. Conditional on $n$, the number $j$ is binomial. If the sensor returns $m$ reports, the remaining $m-j$ must be first detections or clutter. Their total has a Poisson law with mean $e+\kappa$. Given that total, the number $k$ from first detections is binomial with success probability $e/(e+\kappa)$. The updated tracked count is $n+k$. Summing over $n,j,k$ gives its entire probability distribution and the probability of observing $m$ reports.

Both calculations retain a Poisson count with unbounded support for the remaining undetected riders. We compare its mean and every coefficient of the finite tracked-count distribution. Across the eight scans the largest coefficient difference is below $10^{-14}$. The log probabilities of the observed counts also agree within $10^{-14}$. This checks the bin multiplicity at scan 7, where both reports land in the same bin.

![The PMBM and independent count recursion give matching posterior means. The PMBM represents 37 distinct association histories at the eighth scan.](../assets/ch19-count-check.png)

*Figure 19.3. The calculation retains every feasible assignment. Histories grow from 2 to 10 to 37 over the last three scans. The count-only reference can check this one-cell result because positions are indistinguishable there. A separate [two-cell test](../tests/test_ch19_pmbm.m) checks the full spatial posterior of two old tracks against exact Bayes.*

~~~matlab
addpath('examples')
lab = ch19_pmbm();
disp(lab.hand.first.sourceProbability)    % Old track, first detection, clutter
disp(lab.hand.second.sourceProbability)
disp(lab.study.scans)
~~~

<details>
<summary>Reproduce the figures and examine one scan</summary>

~~~matlab
ch19_pmbm_figures(lab,"figures");
prior.undetected = 1/4;
prior.hypotheses = struct('weight',1,'mass',zeros(1,0));
model = struct('transition',1,'survival',1,'birth',0, ...
    'detection',0.5,'response',1,'clutter',1/16);
[post,info] = ch19_pmbm_step(prior,model,1);
stats = ch19_pmbm_counts(post);
disp([info.sourceProbability(2), stats.occupied, stats.mean])
assertSuccess(runtests('tests/test_ch19_pmbm.m'))
~~~

The code uses base MATLAB. Supply report bin indices to the scan function. For example, `[2;2]` means two reports in bin 2, and `zeros(0,1)` means an empty scan. The step function enumerates assignments in log space. Short records make it practical to keep all of them. [One-scan implementation](../examples/ch19_pmbm_step.m) · [Count distribution](../examples/ch19_pmbm_counts.m)

</details>

**Next question.** Can we replace the mixture of association histories with a single multi-Bernoulli distribution while retaining the undetected PPP? Which dependencies change when two tracks compete for one report?

[Previous · The Labeled Multi-Bernoulli Filter](18-the-labeled-multi-bernoulli-filter.md) · [Next · The Poisson Multi-Bernoulli Filter](20-the-poisson-multi-bernoulli-filter.md) · [Back to the guide](../README.md)
