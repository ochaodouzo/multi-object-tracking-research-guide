# Chapter 20. The Poisson Multi-Bernoulli Filter

The Poisson multi-Bernoulli (PMB) filter carries the undetected population and one Bernoulli distribution per track into the next scan. We derive the track-oriented update from the PMBM in Chapter 19. We calculate which probabilities survive the approximation, then follow two riders through an ambiguous crossing. A MATLAB experiment measures how the discarded dependence affects later scans.

[![The exact scan update passes the undetected Poisson intensity to the output. The other path combines old-track branches and first-report candidates into one Bernoulli marginal per track.](../assets/diagrams/ch20-poisson-multi-bernoulli-filter.png)](../assets/diagrams/ch20-poisson-multi-bernoulli-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch20-poisson-multi-bernoulli-filter.pdf) · [One scan in MATLAB](../examples/ch20_pmb_step.m) · [Run the experiments](../examples/ch20_pmb.m) · [Three experiment figures (PDF)](../assets/ch20-pmb.pdf)

## 20.1 What does a PMB carry?

At the end of [Chapter 19](19-the-poisson-multi-bernoulli-mixture-filter.md), one report had three possible origins. It could belong to an old track, be the first detection of another rider, or be clutter. The PMBM kept the competing assignments. A PMB summarizes what each assignment tells us about each track.

The representation has two independent parts. A Poisson point process (PPP) with intensity $\lambda^u(x)$ describes riders who have never generated a report. A single multi-Bernoulli describes the potentially detected riders. Track $i$ has existence probability $r_i$ and conditional state density $p_i(x)$. Keeping their product $D_i(x)=r_i p_i(x)$ is convenient. Its integral over a road segment is the probability that track $i$ exists **and** is in that segment.

“PMB” names this distribution family. Here we implement the **track-oriented** marginal filter, known as TOMB/P. It groups hypotheses that began with the same first detection. Williams also derived a measurement-oriented grouping (MOMB/P). The choice matters when tracks compete for reports. The paper appeared as a preprint in 2012 and in *IEEE Transactions on Aerospace and Electronic Systems* in 2015. Chapter 19 used the later direct PMBM derivation to establish the exact update that we now approximate. [Williams, Sec. IV-A and IV-B, 51(3), 1664–1687](https://doi.org/10.1109/TAES.2015.130550) · [Author's paper and MATLAB files](https://arxiv.org/abs/1203.2995) · [García-Fernández et al., 2018](https://doi.org/10.1109/TAES.2018.2805153)

## 20.2 Update jointly, then average one track at a time

We use the same independent survival, Poisson births, point detections and Poisson clutter as in Chapter 19. Prediction keeps the PMB form. The sensor update generally produces a PMBM. It gives us a normalized weight $w_a$ for each feasible joint assignment $a$. Positive report indices are exclusive. We enforce that rule before taking any marginals.

**The undetected population.** The updated PPP is common to every assignment. Its intensity passes directly into the PMB.

$$
\lambda^{u,+}(x)=(1-p_D(x))\lambda^-(x).
$$

**An existing track.** Write $D_{ia}(x)=r_{ia}p_{ia}(x)$ for its mass in assignment $a$. Sum the mass for the same track over all assignments. Then integrate to obtain its existence probability.

$$
\bar D_i(x)=\sum_a w_a D_{ia}(x),\qquad
\bar r_i=\sum_a w_a r_{ia},\qquad
\bar p_i(x)=\frac{\bar D_i(x)}{\bar r_i}\quad(\bar r_i>0).
$$

The factor $r_{ia}$ matters. A branch in which a track scarcely exists should contribute little to its position estimate. A track with zero existence contributes zero mass.

**A candidate from a new report.** Suppose there are $n$ old tracks. Reserve index $n+j$ for report $j$ even in branches where an old track uses that report. Its candidate mass in those branches is zero. Let $U_a$ contain the reports that no old track uses in assignment $a$. In those branches, Chapter 19 gives the candidate existence $r_j=e_j/(e_j+\kappa_j)$ and state density $p_j(x)$, where $e_j$ and $\kappa_j$ are its first-detection and clutter rates. Sum the weights of those branches first.

$$
s_j=\sum_{a:\,j\in U_a} w_a,\qquad
\bar r_{n+j}=s_jr_j,\qquad
\bar D_{n+j}(x)=s_j r_j p_j(x).
$$

A report with no possible first detection contributes zero new mass. Two reports can land in the same sensor bin. They still have distinct indices in the update. [Original marginal filter, Eqs. (61)–(66)](https://arxiv.org/pdf/1203.2995#page=7) · [MATLAB implementation](../examples/ch20_pmb_step.m)

## 20.3 What survives the approximation?

Let $Y_i$ be empty when track $i$ is absent and equal to its state when present. The PMB takes the product of the marginal laws $q_i$ of these variables. Under this product, the existence and state of an old track vary independently of those of the candidate from the new report.

$$
Q(y_1,\ldots,y_m)=\prod_{i=1}^{m}q_i(y_i),\qquad
q_i(\varnothing)=1-\bar r_i,\qquad q_i(x)=\bar D_i(x).
$$

Here $m$ includes old tracks and report-born candidates. The index identifies a track within this representation. In Williams' derivation, the product of marginals minimizes the forward Kullback–Leibler divergence for the chosen **association variables**. A different grouping defines different variables. [Williams, Eq. (66)](https://arxiv.org/pdf/1203.2995#page=7)

The expected number of riders in any region is preserved **for this scan and this input prior**. To see why, add the undetected intensity to the track masses. Interchanging the sums over tracks and assignments gives the intensity of the exact update.

$$
v(x)=\lambda^{u,+}(x)+\sum_i\bar D_i(x)
=\lambda^{u,+}(x)+\sum_a w_a\sum_i D_{ia}(x).
$$

Integrating $v$ over the road gives the same mean count. Joint events involve products across tracks. For distinct $i$ and $j$, the mixture gives simultaneous existence probability $\sum_a w_a r_{ia}r_{ja}$. The PMB gives $\bar r_i\bar r_j$. Subtracting the product value from the mixture value gives the existence covariance in the mixture. [Williams, Eqs. (70)–(72)](https://arxiv.org/pdf/1203.2995#page=8)

## 20.4 Hand calculation from the fifth scan

Reuse the fifth scan of Chapter 19. There is one old candidate and one new report. The two assignment weights and their conditional existence probabilities are

| Assignment | Weight | Old track exists | New track exists |
| --- | ---: | ---: | ---: |
| Old track generated the report | 0.80 | 1 | 0 |
| Old track generated no report | 0.20 | 0.50 | 0.50 |

The old track's marginal existence is $0.80+0.20(0.50)=0.90$. The new track's is $0.20(0.50)=0.10$. Inside the second assignment the two Bernoullis are independent. Both can therefore exist with probability $0.20(0.50)(0.50)=0.05$ after averaging over assignments. The projected PMB assigns $0.90(0.10)=0.09$ to that event.

| Number of tracked riders | Exact PMBM | Track-oriented PMB |
| --- | ---: | ---: |
| 0 | 0.05 | 0.09 |
| 1 | 0.90 | 0.82 |
| 2 | 0.05 | 0.09 |

Both columns have mean 1. Both filters also retain an independent undetected Poisson count with mean $1/16$. Thus both give a total mean of $17/16$. Yet the probability that the entire road is empty is $0.05e^{-1/16}$ in the PMBM and $0.09e^{-1/16}$ in the PMB.

![The two existence probabilities match. The bars for both tracks existing and for each possible tracked count differ after projection.](../assets/ch20-track-counts.png)

*Figure 20.1. The table and the right panel count the Bernoulli tracks. The undetected Poisson population enters the total road count separately.*

**One more empty scan.** Keep survival at one, births at zero and detection probability at $1/2$. If there are $k$ tracked riders, their chance of producing no report is $(1/2)^k$. Multiply each row of the table by this factor and normalize each column. The common clutter and Poisson evidence cancel. The resulting tracked-count distributions are $(4,36,1)/41$ and $(36,164,9)/209$. The residual undetected mean is now $1/32$. Adding it gives total means of **0.9581** and **0.9021**, respectively. An empty scan was enough for the earlier loss of dependence to reach the mean.

## 20.5 Two riders cross in two road cells

Call the two old tracks A and B. Both riders certainly exist. One report lands in each of two cells, left and right. The sensor detects every rider and returns the correct cell. There are no undetected riders, births or clutter. These reports establish that **exactly one rider occupies each cell**.

Start from independent predictions. Let $p$ be the probability that A is on the left and also the probability that B is on the right. The direct assignment (A left, B right) has score $p^2$. The swapped assignment has score $(1-p)^2$. After normalization, the direct assignment has probability $w$.

$$
w=\frac{p^2}{p^2+(1-p)^2},\qquad
P_{\mathrm{PMBM}}(\text{same cell})=0,\qquad
P_{\mathrm{PMB}}(\text{same cell})=2w(1-w).
$$

Why does the last expression appear? The PMB assigns A to the left with probability $w$ and B to the left with probability $1-w$. Their product is the probability of both on the left. Both on the right contributes the same amount.

![Two joint probability matrices at a symmetric crossing and the probability of placing both riders in the same cell as the prior preference varies.](../assets/ch20-crossing-cells.png)

*Figure 20.2. Rows are A's cell and columns are B's cell. At $p=0.50$, the exact joint law has two possible assignments. The PMB has four possible cell pairs. As the prior favors one assignment, the same-cell probability falls.*

At $p=0.50$, both representations give each track the same midpoint as its mean position. The exact joint law still puts zero mass on sharing a cell. The PMB puts half its mass there. Comparing only the two mean positions would miss the difference. At $p=0.75$, the direct assignment has probability 0.90 and the PMB same-cell probability falls to 0.18. The count stays exactly two throughout this experiment.

## 20.6 Compare one projection with six recursive updates

Run two filters on the same six scans. The full PMBM retains every feasible history. The recursive PMB enumerates the current assignments from its own prior, averages the branches and carries one multi-Bernoulli to the next scan. Both use the same two-cell motion and sensor model. The left and right detection probabilities are 0.87 and 0.60. A report has the correct bin with probabilities 0.92 and 0.85, respectively. The initial undetected means are 0.50 and 0.45. The remaining model parameters are in the [MATLAB experiment](../examples/ch20_pmb.m).

We make two comparisons. For the **one-step check**, compare the PMB with the exact posterior from the same PMB prior, immediately before projection. For the **recursive comparison**, compare it with the full PMBM that kept all earlier histories. In each case, sum the absolute differences in expected rider counts over the two cells.

| Scan | Reports | Full PMBM histories | PMB branches before projection | Recursive cell-count difference |
| ---: | --- | ---: | ---: | ---: |
| 1 | Left | 1 | 1 | 0.0000 |
| 2 | Right | 2 | 2 | 0.0000 |
| 3 | Left, right | 10 | 7 | 0.0588 |
| 4 | Empty | 10 | 1 | 0.1495 |
| 5 | Left | 37 | 5 | 0.0599 |
| 6 | Right | 151 | 6 | 0.0801 |

The one-step difference stays below $10^{-14}$ on every scan. The recursive difference first appears at scan 3. By scan 6, the full PMBM gives the empty road probability **0.0496** and the PMB gives **0.2382**. The shared undetected PPP still agrees. The difference comes from the tracked population. The branch counts describe this fixed sequence under exact enumeration. The PMB must still solve the current association problem before projecting it.

![The intensity check from a common prior stays at zero to numerical precision. The recursive cell-count difference becomes visible, while the number of histories retained by the full PMBM grows.](../assets/ch20-recursive-projection.png)

*Figure 20.3. The right panel uses a logarithmic scale. On scan 6 the full PMBM retains 151 histories. The PMB considers six branches from its own prior and carries one product to the following scan.*

~~~matlab
addpath('examples')
lab = ch20_pmb();
disp([lab.hand.exactCount.finitePmf; lab.hand.pmbCount.finitePmf])
disp([lab.hand.sixthExactCount.mean, lab.hand.sixthPMBCount.mean])
disp(lab.study.scans)
~~~

<details>
<summary>Reproduce the figures and inspect a single projection</summary>

~~~matlab
[post,info,joint] = ch20_pmb_step(lab.hand.prior,lab.hand.model,1);
disp(post.hypotheses.mass)        % One row here, so each column is its track's existence
disp([joint.hypotheses.weight])   % Normalized weights before taking the product
disp(info.sourceProbability)     % Old track, first detection, clutter
ch20_pmb_figures(lab,"figures");
assertSuccess(runtests('tests/test_ch20_pmb.m'))
~~~

The code uses base MATLAB and keeps the full cell distribution within each Bernoulli. The [tests](../tests/test_ch20_pmb.m) check old-track marginals against independent two-cell Bayes, new-track probabilities for repeated report bins, and the count calculation after an empty scan.

</details>

**Next question.** If the quantity we want is each rider's whole journey, how do we define the state so that a single estimate includes a start time and a sequence of positions?

[Previous · The Poisson Multi-Bernoulli Mixture Filter](19-the-poisson-multi-bernoulli-mixture-filter.md) · [Next · The Trajectory Poisson Multi-Bernoulli Mixture Filter](21-the-trajectory-poisson-multi-bernoulli-mixture-filter.md) · [Back to the guide](../README.md)
