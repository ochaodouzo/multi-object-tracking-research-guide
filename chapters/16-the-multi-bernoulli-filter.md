# Chapter 16. The Multi-Bernoulli Filter

A multi-Bernoulli filter gives each possible rider a probability of existence and a location distribution. We derive how these two quantities change when the sensor reports a detection or misses a rider. We then compare Mahler's original MeMBer filter with its cardinality-balanced version, CBMeMBer. A hand calculation and a MATLAB experiment show what balancing the expected count achieves.

[![MeMBer and CBMeMBer predict each possible rider, retain a missed-detection component and form one new component per observed report. The filters use different existence and location weights for these reports.](../assets/diagrams/ch16-multi-bernoulli-filter.png)](../assets/diagrams/ch16-multi-bernoulli-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch16-multi-bernoulli-filter.pdf) · [One scan in MATLAB](../examples/ch16_member_step.m) · [Run the experiments](../examples/ch16_member.m) · [Three experiment figures (PDF)](../assets/ch16-member.pdf)

## 16.1 Give each possible rider an existence probability

The [CPHD filter](15-the-cardinalized-phd-filter.md) keeps one count distribution and one population intensity. Suppose one rider may be near the west entrance and another may be near the east entrance. We would like to keep a separate location distribution for each.

A **Bernoulli component** is empty with probability $1-r_i$. With probability $r_i$ it contains one rider whose state has conditional density $p_i(x)$. On a road divided into cells, $r_i p_i(x)$ is the probability that this candidate exists **and** occupies cell $x$. Two riders can occupy the same cell. The cell records a region of the road.

A **multi-Bernoulli** population is the union of independent Bernoulli components. The total count $N$ is a sum of independent zero-or-one variables. Multiplying their generating functions gives the full count law. Adding their contributions gives the intensity.

$$
G(t)=\prod_i(1-r_i+r_i t),\qquad
P(N=n)=[t^n]G(t),\qquad
D(x)=\sum_i r_i p_i(x).
$$

Here $[t^n]$ means the coefficient of $t^n$. The expected count is $\sum_i r_i$ and the variance is $\sum_i r_i(1-r_i)$. For two components with $r_1=0.8$ and $r_2=0.5$, the probabilities of zero, one and two riders are $0.1$, $0.5$ and $0.4$. The mean is $1.3$. The component indices describe the current representation. A persistent rider identity would require additional information.

Mahler developed the multi-target multi-Bernoulli (MeMBer) filter in Chapter 17 of his 2007 book. Vo, Vo and Cantoni traced a source of overcounting to its measurement update and presented a balanced update in 2007. Their 2009 journal paper gives both recursions side by side. [Mahler, *Statistical Multisource-Multitarget Information Fusion*, Chapter 17, Artech House, 2007](https://us.artechhouse.com/Statisical-Multisource-Multitarget-Information-Fusion-P2231.aspx) · [Vo, Vo and Cantoni, 2007 paper](https://ba-ngu.vo-au.com/vo/VVC_MEMBER_ICIF07.pdf) · [2009 journal paper, *IEEE Transactions on Signal Processing*, 57(2), 409–423](https://doi.org/10.1109/TSP.2008.2007924)

## 16.2 Predict survivors and append arrivals

Let $p_S(x)$ be the survival probability at the old state. Let $T(x'|x)$ describe motion given survival. In the cell model, $\langle p,f\rangle=\sum_x p(x)f(x)$. For a single component, average survival over its old position and then move the surviving probability mass.

$$
\bar p_{S,i}=\langle p_i,p_S\rangle,\qquad
r_i^-=r_i\bar p_{S,i},\qquad
p_i^-(x')=\frac{\sum_x T(x'|x)p_S(x)p_i(x)}{\bar p_{S,i}}.
$$

If survival is zero, the component drops out. Each independent birth arrives with its own pair $(r_\gamma,p_\gamma)$. Append these pairs after moving the survivors. This prediction is exact under independent motion, survival and multi-Bernoulli births. The approximation enters when several candidates can explain a scan. [Vo, Vo and Cantoni, Proposition 1](https://ba-ngu.vo-au.com/vo/VVCmemberSP09.pdf#page=3)

## 16.3 Update the components using one scan

From here on, $r_i$ and $p_i$ denote **predicted** parameters. A present rider generates at most one report. Its detection probability is $p_D(x)$. If detected, it reports bin $b$ with probability $g(b|x)$. Clutter is independent Poisson with mean $\kappa_b$ in that bin.

**Start with a missed detection.** The probability that candidate $i$ supplies no report is $a_i=1-r_i\bar p_{D,i}$, where $\bar p_{D,i}=\langle p_i,p_D\rangle$. This event includes absence and a missed rider. Conditioning on it gives the *legacy* component.

$$
r_{L,i}=\frac{r_i(1-\bar p_{D,i})}{a_i},\qquad
p_{L,i}(x)=\frac{p_i(x)(1-p_D(x))}{1-\bar p_{D,i}}.
$$

With an empty scan these components give the exact posterior. A road cell outside sensor coverage can gain conditional probability after a miss. Its occupant could have gone unseen more easily.

**Now consider one report in bin $b$.** Write $\psi_b(x)=p_D(x)g(b|x)$. Relative to every candidate supplying no report, the weight for candidate $i$ supplying this one is $u_i(b)$. Add the clutter weight to normalize the alternatives.

$$
u_i(b)=\frac{r_i\langle p_i,\psi_b\rangle}{a_i},
\qquad D_b=\kappa_b+\sum_i u_i(b).
$$

With exactly one report, $u_i(b)/D_b$ is the posterior probability that candidate $i$ supplied it. If $i$ supplied the report, its existence probability changes from the legacy value $r_{L,i}$ to one. Its increment is $1-r_{L,i}=(1-r_i)/a_i$. This explains the difference between the two report-component weights.

| Quantity for one observed report | Original MeMBer | CBMeMBer |
| --- | --- | --- |
| Existence probability | $r_b^{M}=\sum_i u_i(b)/D_b$ | $r_b^{C}=\sum_i u_i(b)(1-r_{L,i})/D_b$ |
| Conditional state, before normalization | $\psi_b(x)\sum_i r_i p_i(x)/a_i$ | $\psi_b(x)\sum_i r_i p_i(x)/(1-r_i)$ |

Normalize each conditional state over the cells. The two spatial formulas give different weights to competing candidates. For either filter, retain the legacy components and append one report component per observed point. Two reports in the same bin contribute twice. A zero-existence component can be removed.

For one report the balanced increment gives the exact **mean count**. With several reports, exact Bayes sums joint assignments in which each rider supplies at most one report. Both MeMBer updates approximate that dependence by separate report factors. The paper's cardinality result applies to its factorized update. Its authors discuss high detection probability and relatively sparse clutter as favorable conditions. [Vo, Vo and Cantoni, equations (13)–(18), (26)–(27) and (37)–(38)](https://ba-ngu.vo-au.com/vo/VVCmemberSP09.pdf#page=4)

## 16.4 Calculate the effect of one left report

One possible rider exists with probability $1/2$. Given presence, the left and right cells are equally likely. Detection probability is $1/2$ in either cell. A detected rider reports the correct side with probability $3/4$. The mean clutter count is $1/8$ in each bin. We observe one left report and zero right reports.

There are three mutually exclusive explanations. The common Poisson factor cancels. For a rider report, the probability of reporting left given detection is $(3/4+1/4)/2=1/2$.

| Explanation | Weight before normalization | Posterior probability |
| --- | ---: | ---: |
| Rider absent, report is clutter | $(1/2)(1/8)=1/16$ | $2/7$ |
| Rider present and missed, report is clutter | $(1/2)(1/2)(1/8)=1/32$ | $1/7$ |
| Rider present and detected, report is from the rider | $(1/2)(1/2)(1/2)=1/8$ | $4/7$ |

Exact Bayes gives $P(N=1)=5/7$. Given a miss, the rider is equally likely to occupy either cell. Given a rider report, the left cell has probability $3/4$. Its exact expected occupancy is therefore $(1/7)(1/2)+(4/7)(3/4)=1/2$.

Both filters keep a legacy component with existence $1/3$. MeMBer adds a report component with existence $4/7$. CBMeMBer adds $(4/7)(1-1/3)=8/21$. Once these components are treated as independent, they can both be present.

| Posterior quantity | Exact Bayes | MeMBer | CBMeMBer |
| --- | ---: | ---: | ---: |
| Expected count | $5/7$ | $19/21$ | $5/7$ |
| Probability of two riders | $0$ | $4/21$ | $8/63$ |
| Expected riders in the left cell | $1/2$ | $25/42$ | $19/42$ |

![Count probabilities and expected cell counts for exact Bayes, MeMBer and CBMeMBer after one left report.](../assets/ch16-one-report.png)

*Figure 16.1. Only one rider can physically exist. CBMeMBer recovers the mean count. The count bars and cell masses show which parts of the exact posterior it loses.*

## 16.5 Vary the probability of detection

Keep the same prior, clutter and single left report. Vary $p_D$ from zero to one. At zero the report must be clutter. At one a present rider cannot be missed, so the legacy component vanishes. Between these endpoints both a miss and a detection are plausible. The independent components can assign positive probability to two riders.

![Error in the posterior mean and probability of two riders as detection probability varies from zero to one.](../assets/ch16-detection-sweep.png)

*Figure 16.2. The left panel subtracts the exact mean. The exact and balanced curves coincide there. In the right panel the exact probability of two stays at zero throughout the sweep.*

## 16.6 Replay ten scans against exact Bayes

The route now has two potential riders at the start, with existence probabilities $0.8$ and $0.55$. Their initial left-cell probabilities are $0.85$ and $0.20$. Each rider can move or leave. Detection probabilities are $0.89$ in the left cell and $0.76$ in the right. Poisson clutter adds an average of $0.20$ reports per scan in total. With no later births, the true count always lies between zero and two.

The reference filter stores a $3\times3$ table. Each slot can be absent, left or right. It predicts the two slots jointly, then sums all ways they and the clutter could produce the observed bin counts. The slot names are internal bookkeeping. All three filters receive the same unlabelled counts. We keep every positive-weight component in both approximations. [Exact two-candidate MATLAB reference](../examples/ch16_exact_two.m)

The table uses 200 independent ten-scan trials, with private seed 2009. Bias is the estimated mean count minus the true count, averaged over scans and trials. Count RMSE is in riders. Total variation (TV) measures the distance between estimated and exact count laws, $\tfrac12\sum_n|\hat\rho(n)-\rho_{\rm exact}(n)|$.

| Method | Count bias | Count RMSE | Mean count TV | Mean probability of more than two riders |
| --- | ---: | ---: | ---: | ---: |
| Exact Bayes | 0.011 | 0.325 | 0 | 0 |
| MeMBer | 0.997 | 1.366 | 0.540 | 0.367 |
| CBMeMBer | 0.057 | 0.463 | 0.355 | 0.108 |

Balancing reduced the mean overcount on this route. The balanced filter still put an average of $0.108$ probability on more riders than the route could contain. The small empirical bias of the exact filter is sampling variation. Its TV distance is zero because it supplies the reference law.

![One ten-scan ride and the average distance from the exact count law over 200 paired trials.](../assets/ch16-repeated-scans.png)

*Figure 16.3. The first trial contains one rider throughout. Each point on the right averages the count-law distance at that scan over all 200 trials.*

~~~matlab
addpath('examples')
lab = ch16_member();
disp(lab.hand.balanced.pmf)
disp(lab.rides.summary)
~~~

<details>
<summary>Export the figures and check the equations</summary>

~~~matlab
ch16_member_figures(lab, "figures");
assertSuccess(runtests('tests/test_ch16_member.m'))
~~~

The examples use base MATLAB. The [tests](../tests/test_ch16_member.m) check the hand fractions, distinct report-state weights, repeated reports in one bin, an empty scan, independent births and impossible scans. For the report-factor equations we assume $a_i>0$. The odds formula for CBMeMBer also needs finite odds or a unique normalized limit. The step function reports singular cases explicitly. The exact two-candidate reference can also handle certain, perfectly detected riders.

</details>

**Next question.** If two riders cross, what would a filter need to keep a probability for each possible identity history?

[Previous · The Cardinalized PHD Filter](15-the-cardinalized-phd-filter.md) · [Next · The Delta-GLMB Filter](17-the-delta-glmb-filter.md) · [Back to the guide](../README.md)
