# Chapter 15. The Cardinalized PHD Filter

The cardinalized probability hypothesis density (CPHD) filter estimates both where riders are and how many there might be. We derive its count and spatial updates, then use one report to calculate both by hand. Two MATLAB experiments examine what the filter learns from an empty scan and how the birth model affects its count estimates.

[![CPHD predicts the count distribution and spatial intensity, evaluates the scan likelihood for each possible count, and uses the same evidence to update both outputs.](../assets/diagrams/ch15-cardinalized-phd-filter.png)](../assets/diagrams/ch15-cardinalized-phd-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch15-cardinalized-phd-filter.pdf) · [One scan in MATLAB](../examples/ch15_cphd_step.m) · [Run the experiments](../examples/ch15_cphd.m) · [Three experiment figures (PDF)](../assets/ch15-cphd.pdf)

## 15.1 What does a count distribution add?

The weights in the [GM-PHD filter](14-the-gaussian-mixture-phd-filter.md) sum to the expected number of riders. An expectation of one is compatible with very different routes. One route always has one rider. Another has zero or two with equal probability. Give both the same spatial intensity and observe an empty scan with detection probability 0.8. For the first route the count is still one. For the second, missing two riders is unlikely and the posterior mean drops to $1/13$. We worked out this contrast in [Chapter 13](13-the-probability-hypothesis-density-filter.md).

**Cardinality** is the number of objects. CPHD keeps a probability $\rho(n)$ for every possible count $n$ and a spatial intensity $D(x)$. The two summaries must agree on the mean.

$$
\sum_{n\geq0}\rho(n)=1,\qquad
\bar N=\sum_{n\geq0}n\,\rho(n)=\int D(x)\,dx .
$$

To reconstruct a population model from those summaries, draw $N$ from $\rho$. Given $N=n$, draw $n$ positions independently from the same density $D(x)/\bar N$ when $\bar N>0$. This is an *independent and identically distributed* (IID) cluster. The count law can have any shape. The common spatial density carries less information than the joint positions of all riders.

Mahler presented the CPHD recursion in 2006 and developed it in a 2007 journal paper. The spatial intensity can still be a Gaussian mixture, as in Vo, Vo and Cantoni's 2007 analytic implementation. Here we use finite spatial cells so that readers can check the count likelihood by hand. [Mahler, SPIE 6235, 2006](https://doi.org/10.1117/12.667083) · [Mahler, *IEEE Transactions on Aerospace and Electronic Systems*, 43(4), 1523–1543, 2007](https://ieee-aess.org/media/phd-filters-higher-order-target-number) · [Vo, Vo and Cantoni, *IEEE Transactions on Signal Processing*, 55(7), 3553–3567, 2007](https://doi.org/10.1109/TSP.2007.894241)

## 15.2 Predict how many survive and how many enter

Write $d_i$ for the expected number in cell $i$ at the previous scan. If the previous count mean is positive, the probability that one randomly selected rider survives is $\bar p_S=\sum_i p_{S,i}d_i/\bar N$. Given $n$ IID riders with independent survival, the survivor count is binomial. Average over the old count law and add the independent birth count by convolution.

$$
\begin{aligned}
\rho_S(j)&=\sum_{n\ge j}\rho(n)\binom{n}{j}\bar p_S^j(1-\bar p_S)^{n-j},\\
\rho^-(n)&=\sum_{j=0}^{n}\rho_S(j)\,\rho_\gamma(n-j).
\end{aligned}
$$

Here $\rho_\gamma$ describes how many new riders enter. Let $b_i$ be the cell probability for a new rider, and $T_{ij}$ the probability of moving from $j$ to $i$ given survival. The intensity prediction is the one from Chapter 13.

$$
d_i^-=\sum_j T_{ij}\,p_{S,j}d_j+b_i\sum_{n\geq0}n\,\rho_\gamma(n).
$$

These predictions give the count law and first moment under the previous IID model. Births and survivors can have different spatial distributions. Their combined positions need not be IID given the new count. CPHD uses the predicted count law and intensity to form an IID model for the measurement update. [Vo, Vo and Cantoni, Proposition 1, equations (9)–(11)](https://ba-ngu.vo-au.com/vo/VVC_CPHD_SP07.pdf)

## 15.3 Evaluate the scan at each possible count

A rider in cell $i$ is detected with probability $p_{D,i}$ and produces at most one report. Given detection, $G_{bi}$ is the probability of reporting sensor bin $b$. Each bin receives independent Poisson clutter with mean $\kappa_b$ per scan. If the predicted mean count is zero, only clutter can explain a report. Otherwise let $s_i=d_i^-/\bar N^-$. For one rider drawn from this spatial distribution, the miss probability is $\eta$ and the probability of producing a report in bin $b$ is $a_b$.

$$
\eta=\sum_i s_i(1-p_{D,i}),\qquad
a_b=\sum_i s_i p_{D,i}G_{bi}.
$$

Suppose we observe $y_b$ distinct reports in each bin, for a total of $M$. For each report write down two possible sources. Its clutter term is $\kappa_b$. Its rider term is $a_b t$, where a power of $t$ counts a detected rider. Multiplying these factors sums over the source choices.

$$
H_Z(t)=\prod_b(\kappa_b+a_b t)^{y_b}=\sum_{j=0}^{M}h_jt^j .
$$

The coefficient $h_j$ collects the choices of $j$ rider reports. For two reports, $h_1=a_{b_1}\kappa_{b_2}+\kappa_{b_1}a_{b_2}$ because either one can be the rider report. When the clutter rates are positive, factoring out the product of those rates leaves the *elementary symmetric functions* of the rider-to-clutter ratios used in the original paper.

With $n$ riders, there are $(n)_j=n!/(n-j)!$ ways to assign distinct riders to the selected reports. The other $n-j$ riders must all miss. The resulting scan likelihood, up to a factor common to all $n$, is

$$
L_n(Z)=\sum_{j=0}^{\min(n,M)}(n)_j\,\eta^{n-j}h_j,\qquad
C=\sum_{n\geq0}\rho^-(n)L_n(Z),\qquad
\rho^+(n)=\frac{\rho^-(n)L_n(Z)}{C}.
$$

For an empty scan, $L_n=\eta^n$. For repeated reports in one bin, retain the exponent $y_b$. The actual probability of the observed bin counts given $n$ is $e^{-\sum_b\kappa_b} L_n(Z)/\prod_b y_b!$. This common factor cancels in the count update. The product also works when a bin has zero clutter.

**How does the same scan update a cell?** Hold one of the $n$ riders aside. If that rider missed, the other $n-1$ riders and clutter must explain all of $Z$. If it produced report $r$, they must explain $Z_{-r}$, the observations with that single report removed. There are $n$ choices for the rider held aside. These two possibilities give the factors $A$ and $B_r$.

$$
A=\frac{\sum_{n\ge1}n\rho^-(n)L_{n-1}(Z)}{C},\qquad
B_r=\frac{\sum_{n\ge1}n\rho^-(n)L_{n-1}(Z_{-r})}{C}.
$$

If report $r$ fell in bin $b_r$, add the contributions from a miss and from all possible reports to obtain

$$
d_i^+=s_i(1-p_{D,i})A+\sum_{r=1}^{M}s_i p_{D,i}G_{b_r i}B_r .
$$

Both updates use the same evidence $C$. Summing $d_i^+$ over cells must give $\sum_n n\rho^+(n)$. The formulas are the finite-cell, Poisson-clutter specialization of the CPHD update. For a genuinely IID prediction, they give its exact one-scan posterior count distribution and intensity. The recursive approximation enters when we represent the population again using only those two summaries. [Vo, Vo and Cantoni, Proposition 2, equations (12)–(16)](https://ba-ngu.vo-au.com/vo/VVC_CPHD_SP07.pdf)

## 15.4 Update two road cells by hand

Start with one rider, equally likely to be on the left or right. The rider stays in its cell if it survives, with survival probability $1/2$. One new rider enters with probability $1/2$, independently of survival. It is also equally likely to start in either cell. The predicted law for zero, one and two riders is $(1/4,1/2,1/4)$. The predicted cell masses are $(1/2,1/2)$.

Take $p_D=1/2$. A detected rider reports the correct cell with probability $3/4$. Each bin has mean clutter 1/4. The scan contains one left report and no right report. For a randomly selected rider, $\eta=1/2$ and $a_{\mathrm L}=1/4$. Thus $H_Z(t)=1/4+t/4$.

| Rider count | Predicted probability | Scan likelihood $L_n$ | Updated probability |
| ---: | ---: | ---: | ---: |
| 0 | 1/4 | 1/4 | 4/21 |
| 1 | 1/2 | 3/8 | 12/21 |
| 2 | 1/4 | 5/16 | 5/21 |

For example, with two riders the report may be clutter while both riders miss. That contributes $(1/2)^2(1/4)=1/16$. Or either rider can produce the left report while the other misses. That contributes $2(1/4)(1/2)=1/4$. The total is $5/16$. The normalizer across the three counts is $C=21/64$.

The spatial factors are $A=20/21$ and $B_1=48/21$. They multiply the cell-specific miss and hit terms. This gives a second check on the count.

| Cell | Expected missed riders | Contribution from the report | Updated cell mass |
| --- | ---: | ---: | ---: |
| Left | 5/21 | 9/21 | 14/21 |
| Right | 5/21 | 3/21 | 8/21 |

The report has probability $12/21$ of coming from a rider and $9/21$ of being clutter. The cell masses sum to **22/21 expected riders**. The count table gives the same result, $1(12/21)+2(5/21)=22/21$. The most probable integer count is one.

![The left panel compares predicted and updated count probabilities. The right panel splits the updated left and right cell masses into missed riders and the report contribution.](../assets/ch15-count-and-intensity.png)

*Figure 15.1. The updated probabilities on the left sum to one. On the right the two bar heights sum to the posterior mean count.*

~~~matlab
addpath('examples')
h = ch15_cphd_hand();
disp([(0:2).', h.info.predicted.pmf, exp(h.info.logCountLikelihood), h.post.pmf])
disp([h.info.missedMass, sum(h.info.fromReports,2), h.post.mass])
~~~

## 15.5 What does the IID approximation leave out?

Consider two routes with **exactly two riders** and initial cell masses $(1,1)$. On the first route each rider independently chooses left or right with equal probability. On the second route there is exactly one rider in each cell. Both routes have the same count distribution and the same intensity. Only their spatial dependence differs.

Point a sensor at the left cell. It detects a left rider with probability $p<1$. A right rider is outside coverage. There is no clutter or motion. Suppose the scan is empty. For independent positions, one rider has probability $(1-p)/(2-p)$ of being on the left after the scan and $1/(2-p)$ of being on the right. At $p=0.8$, CPHD therefore assigns **1/3 expected rider to the left and 5/3 to the right**.

For the one-per-cell route, the empty scan means that the left rider was missed. Exactly one rider remains on each side. CPHD receives identical inputs for the two routes and gives the IID answer for both. Even perfect knowledge of the *total* count cannot recover a spatial constraint that the model discarded.

![The two prior laws for occupancy of the left cell differ. After an empty scan, the IID model raises the expected right-cell count while the one-per-cell model holds it at one.](../assets/ch15-spatial-dependence.png)

*Figure 15.2. The sensor never observes the right cell. Its estimated count can still change because the total is fixed at two and the empty scan changes what we know about the left.*

## 15.6 Compare paired and independent births

We simulate 200 independent 16-scan rides from an empty route, using seed 2007. At scans 1 and 9, a pair enters with probability 0.55. Otherwise nobody enters. Each member of an entering pair independently starts in the left cell with probability 0.8. The pairing concerns the **arrival count**. It does not require both riders to occupy the same cell.

| Model quantity | Left cell | Right cell |
| --- | ---: | ---: |
| Survival probability | 0.96 | 0.92 |
| Probability of moving to the left given survival | 0.75 | 0.20 |
| Detection probability | 0.75 | 0.55 |
| Probability of reporting left given detection | 0.85 | 0.20 |
| Mean clutter reports per scan in this bin | 0.15 | 0.10 |

Three filters receive the same unlabelled bin counts. One CPHD filter uses the true paired birth law. A second CPHD filter models the two potential arrivals as independent Bernoulli draws, each with probability 0.55. The [Chapter 13 PHD implementation](../examples/ch13_phd_step.m) uses only the birth intensity. All three know the two entry times, the mean of 1.10 arrivals at each entry, and the same spatial and sensor models. Only the simulation sees the realized arrivals.

| Method | Count RMSE (riders) | Cell RMSE (riders) | Count log loss (nats) |
| --- | ---: | ---: | ---: |
| CPHD, paired births | 0.478 | 0.515 | 0.480 |
| CPHD, independent births | 0.516 | 0.526 | 0.646 |
| PHD | 0.615 | 0.554 | — |

Count RMSE compares the posterior mean with the true count over all 3,200 trial-scans. Cell RMSE compares expected and true counts separately in each of the two cells. For count log loss, we average $-\log\rho^+(N_{\rm true})$. A smaller value means the model assigned more probability to the realized counts on a geometric-average basis. PHD supplies no count law to score in the last column.

Both CPHD settings gave lower count RMSE than PHD on these trials. The difference between the two CPHD rows isolates the effect of the assumed birth count law. The paired model can immediately rule out a single arrival at scan 1, even if the sensor reports one point. Later departures can still leave one rider on the route.

![The first trial compares true and estimated total rider counts. The second panel shows count RMSE at each scan for two CPHD birth models and PHD on the same trials.](../assets/ch15-paired-entries.png)

*Figure 15.3. Dotted vertical lines mark the two entry opportunities. The left panel uses the first trial. The right panel averages squared errors across all 200 trials before taking the square root.*

~~~matlab
addpath('examples')
lab = ch15_cphd();
disp(lab.rides.summary)
~~~

<details>
<summary>Export the figures and verify a scan</summary>

~~~matlab
ch15_cphd_figures(lab, "figures");
checks = runtests('tests/test_ch15_cphd.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch15_cphd.m) independently enumerate rider occupancies and individual detection outcomes for a scan with repeated reports. They check the posterior count law, cell intensity and probability of the observed scan. They also check the Poisson-prediction limit against Chapter 13 and an observation whose probability underflows ordinary floating-point arithmetic. The examples use base MATLAB and retain the full finite support of their count laws.

</details>

**Next question.** How can we keep a separate existence probability and state distribution for each possible rider?

[Previous · The Gaussian Mixture PHD Filter](14-the-gaussian-mixture-phd-filter.md) · [Next · The Multi-Bernoulli Filter](16-the-multi-bernoulli-filter.md) · [Back to the guide](../README.md)
