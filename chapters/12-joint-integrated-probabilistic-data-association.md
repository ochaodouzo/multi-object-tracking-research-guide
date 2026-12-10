# Chapter 12. Joint Integrated Probabilistic Data Association

We derive joint integrated probabilistic data association (JIPDA) for two tentative tracks. We show how one unlabelled report changes both existence probabilities without being assigned to two riders at once. A hand calculation gives the distribution of the number of riders. Paired MATLAB experiments compare the joint update with two separate IPDA filters.

[![JIPDA scores exclusive assignments, splits each unassigned track into absent and missed cases, and updates its existence probability and conditional state.](../assets/diagrams/ch12-joint-integrated-probabilistic-data-association.png)](../assets/diagrams/ch12-joint-integrated-probabilistic-data-association.pdf)

[Diagram (PDF)](../assets/diagrams/ch12-joint-integrated-probabilistic-data-association.pdf) · [One scan in MATLAB](../examples/ch12_jipda_step.m) · [Run the experiments](../examples/ch12_jipda.m) · [Three experiment figures (PDF)](../assets/ch12-jipda.pdf)

## 12.1 What changes when both candidates are tentative?

In [Chapter 10](10-the-joint-probabilistic-data-association-filter.md), two known riders competed for reports. In [Chapter 11](11-integrated-probabilistic-data-association.md), one rider's presence was uncertain. Now we have candidates A and B, and either, both or neither may be present. A single point between their predicted positions could come from A, from B or from clutter.

Mušicki and Evans presented JIPDA at FUSION 2002 and published the journal version in 2004. They formed joint assignment events and used their probabilities for both data association and track existence. Their method groups competing tracks and deals with clutter inside each cluster. We work through one group of two candidates with a known Poisson clutter intensity. [2002 conference paper](https://doi.org/10.1109/ICIF.2002.1020938) · [2004 journal paper, *IEEE Transactions on Aerospace and Electronic Systems*, 40(3), 1093–1099](https://doi.org/10.1109/TAES.2004.1337482)

## 12.2 Build a joint event for one scan

Each candidate $i$ has predicted existence probability $r_i^-=p_S r_{i,k-1}$. Here $p_S$ is the probability of surviving one scan. Absence is absorbing for these two labels. Conditional on presence, the predicted state is Gaussian with mean $m_i^-$ and covariance $P_i^-$. We start each scan with independent candidate priors. Each present rider produces at most one report, with probability $P_D$.

All positions in the scan $Z=\{z_1,\ldots,z_m\}$ enter the update. This gives validation probability $P_G=1$. The measurement matrix $H$ selects the two position coordinates. The predicted density for report $j$ is

$$
S_i=H P_i^-H^{\mathsf T}+R,\qquad
\ell_{ij}=\mathcal N(z_j;H m_i^-,S_i).
$$

A joint event $a=(a_A,a_B)$ assigns each candidate either a report index or zero. Positive indices must differ. **Zero means unassigned.** The rider could be absent, or it could be present and missed. Add these two prior-weighted probabilities to get the local weight $u_i$.

$$
w_i(0)=u_i=(1-r_i^-)+r_i^-(1-P_D),\qquad
w_i(j)=r_i^-P_D\,\ell_{ij}\quad(j>0).
$$

Let $U(a)$ be the indices of unused reports. Each contributes its clutter intensity $\kappa(z_j)$. Multiply these factors and normalize once across the legal assignments $\mathcal A$.

$$
L(a)=w_A(a_A)w_B(a_B)\prod_{j\in U(a)}\kappa(z_j),
\qquad
p(a)=\frac{L(a)}{\sum_{b\in\mathcal A}L(b)}.
$$

The Poisson factor common to all events cancels. With $m$ reports, the two-track group has $1+2m+m(m-1)$ legal assignments before zero-probability events are removed. This is the same event list as in Chapter 10. The product form also covers a spatially bounded clutter model. If $\kappa(z_j)=0$, an event leaving report $j$ unused has zero probability.

## 12.3 Split the unassigned case before updating the state

Let $h_{ij}=\sum_{a:\,a_i=j}p(a)$. For $j>0$, this is the probability that rider $i$ generated report $j$, including uncertainty about its presence. For example, $h_{A1}+h_{B1}$ is the probability that report 1 came from either rider. Its remaining probability belongs to clutter.

For an unassigned candidate, the other track and clutter have the same likelihood whether this candidate is absent or present but missed. Divide the missed mass by the total unassigned mass. This gives $\eta_i$, the chance that the rider is present given that it was unassigned.

$$
\eta_i=\frac{r_i^-(1-P_D)}{u_i},\qquad
r_i^+=h_{i0}\eta_i+\sum_{j=1}^m h_{ij}.
$$

A hit implies presence. An unassigned candidate contributes only its missed share to $r_i^+$. When $u_i=0$, no positive-probability event leaves that track unassigned, so the term $h_{i0}\eta_i$ is zero.

The state estimate tells us where the rider is **given that it is present**. Divide each present branch by $r_i^+$ to obtain the weights for the Gaussian state update.

$$
\beta_{i0}=\frac{h_{i0}\eta_i}{r_i^+},\qquad
\beta_{ij}=\frac{h_{ij}}{r_i^+}\quad(j>0).
$$

Use the predicted state and covariance for a miss and the conditional Kalman update for each hit. If these branches have means $m_{ij}$ and covariances $P_{ij}$, the updated moments are

$$
m_i^+=\sum_{j=0}^m\beta_{ij}m_{ij},\qquad
P_i^+=\sum_{j=0}^m\beta_{ij}
\left[P_{ij}+(m_{ij}-m_i^+)(m_{ij}-m_i^+)^{\mathsf T}\right].
$$

If $r_i^+=0$, a conditional state has no posterior mass. The code returns a zero weight row and keeps the prediction as a placeholder. Two limits connect this update to earlier chapters. With both predicted existence probabilities equal to one, it reduces to [JPDAF](10-the-joint-probabilistic-data-association-filter.md). With one candidate's prior equal to zero, the other follows [IPDA](11-integrated-probabilistic-data-association.md) under the same full-scan observation model.

## 12.4 Work one shared report by hand

Place A at $(-d,0)$ and B at $(d,0)$, with $d=\sqrt{2\ln 2}$ m. The report is at the origin. Both predicted existence probabilities are $1/2$. Take $P_D=0.8$ and give the predicted position and the measurement noise covariance $0.5I_2$ m² each. The predicted report covariance is therefore $I_2$ m². At the origin, both report densities equal $1/(4\pi)$ m⁻². The clutter intensity there is $1/(8\pi)$ m⁻² per scan.

For each candidate the unassigned weight is $0.5+0.5(0.2)=0.6$. Its hit weight divided by the clutter intensity is $0.5(0.8)(2)=0.8$. Divide every joint score by the likelihood of the report under clutter alone.

| Origin of the report | Assignment $(a_A,a_B)$ | Relative score | Probability |
| --- | --- | ---: | ---: |
| Clutter | $(0,0)$ | $0.6\times0.6=0.36$ | $3/11$ |
| A | $(1,0)$ | $0.8\times0.6=0.48$ | $4/11$ |
| B | $(0,1)$ | $0.6\times0.8=0.48$ | $4/11$ |

A is unassigned with probability $7/11$. Within that case, its chance of being present is $\eta_A=0.1/0.6=1/6$. Add the hit and missed shares to obtain $r_A^+=4/11+(7/11)(1/6)=31/66$. B has the same probability. Each isolated IPDA filter would claim the one report with probability $0.8/(0.6+0.8)=4/7$. Those two claims sum to $8/7$. The joint update gives total hit probability $8/11$.

For A's state, the conditional hit weight is $(4/11)/(31/66)=24/31$. The miss weight is $7/31$. The position gain is $1/2$, so A's horizontal mean is $-d$ after a miss and $-d/2$ after a hit. Averaging gives $-19d/31=-0.7216$ m.

### How many riders are present?

Let $N$ be the number of present riders among these two candidates. For $N=0$ the report must be clutter, and both unassigned candidates must be absent. This gives $P(N=0\mid Z)=(3/11)(5/6)^2=25/132$. For $N=2$, either both riders were missed, or one produced the report and the other was missed. This gives the three count probabilities

$$
\left[P(N=0\mid Z),\,P(N=1\mid Z),\,P(N=2\mid Z)\right]
=\frac{1}{132}[25,\,90,\,17].
$$

![The report has probabilities 4/11, 4/11 and 3/11 for A, B and clutter. The most probable number of riders is one.](../assets/ch12-origins-and-counts.png)

*Figure 12.1. A clutter report is compatible with zero, one or two riders. Either rider could have been missed.*

The expected count is $r_A^++r_B^+=31/33$. Adding existence probabilities always gives the expected count. Multiplying them to find the probability of two riders requires independence. Here that product is $0.2206$, while the joint events give $17/132=0.1288$. The code records the **one-scan joint count distribution** before it carries two separate existence probabilities and Gaussian states to the next scan. That last step drops the dependence induced by competition.

~~~matlab
addpath('examples')
h = ch12_jipda_hand();
disp([h.info.pairs, h.info.eventProbability])
disp([h.existence, h.info.assignment, h.info.beta])
disp(h.info.cardinality)            % Columns are N = 0, 1, 2
~~~

## 12.5 Move the competing prediction away

Place A and the report at the origin. Move B's predicted position from 0 to 4 m along the horizontal axis. Keep the priors, noise and clutter intensity from the hand example. Each distance starts a fresh single-scan update. B's likelihood relative to A's falls as a Gaussian with the distance.

| Distance of B (m) | JIPDA assigns A | JIPDA assigns B | JIPDA assigns clutter |
| ---: | ---: | ---: | ---: |
| 0 | 0.4211 | 0.4211 | 0.1579 |
| 1 | 0.5047 | 0.3061 | 0.1892 |
| 2 | 0.6621 | 0.0896 | 0.2483 |
| 4 | 0.7271 | 0.0002 | 0.2727 |

The isolated filter for A gives the report probability $8/11=0.7273$ at every distance. JIPDA has exactly the same local likelihood for A. Its assignment probability still rises, because B becomes a less plausible source.

![Joint probabilities change with B's distance from the report. The two separate IPDA hit probabilities sum to more than one at small distances.](../assets/ch12-report-competition.png)

*Figure 12.2. At zero separation the isolated claims sum to 1.455. Every point on the JIPDA curve lies at or below one. The dotted horizontal line marks that limit.*

## 12.6 Compare two filters on the same rides

Each of 120 repetitions produces four eight-scan records. The records contain neither rider, A only, B only, or both riders. They share the same clutter and potential rider reports. Simulation labels are used to remove reports for absent riders. Both methods receive the same shuffled, unlabelled scan in each record.

The initial horizontal predictions are $-0.30$ and $+0.30$ m. They move apart at 0.14 m/s each and both move forward at 0.65 m/s. Initial states are sampled from the tracker priors. The scan interval is 1 s, the motion has constant velocity and the measurement standard deviation is 1.2 m per axis. Both candidates start with existence probability 0.5. Within a record, the true presence pattern stays fixed, so we use $p_S=1$. Detection probability is 0.85. The clutter count is Poisson with mean 3 per scan on a 24 m by 26 m rectangle. The seed is 2004.

For **separate IPDA**, each candidate processes the entire scan with the competitor's prior set to zero. For **JIPDA**, both candidates enter the same assignment calculation. This keeps the motion model, clutter intensity and validation settings identical. All candidates are followed through scan 8.

| Method | Final existence Brier score | Final count RMSE (riders) | Both probabilities ≥ 0.90 with one real rider |
| --- | ---: | ---: | ---: |
| Separate IPDA | 0.2383 | 0.6886 | 226 / 240 |
| JIPDA | 0.0836 | 0.2044 | 5 / 240 |

The Brier score averages $(r_i^+-e_i)^2$ over both labelled candidates and all 480 records, where $e_i$ is 0 or 1. The count RMSE compares $r_A^++r_B^+$ with the true count in each record. The last column is a **final-scan** measurement over the 240 one-rider records. It counts how often both candidates have high existence probabilities at that scan.

![Separate IPDA approaches a mean count of two when only one rider is present. The right panel compares mean estimates at scan eight for each true count.](../assets/ch12-paired-rides.png)

*Figure 12.3. On one-rider records the final mean estimated count is 1.959 for separate IPDA and 1.066 for JIPDA. On two-rider records the corresponding means are 2.000 and 1.972, rounded to three decimals.*

These results concern two tentative tracks initialized close together. They measure existence and counting error for those labels. A tracker that discovers a new rider also needs a way to initialize a candidate from incoming reports. MathWorks documents that broader workflow in `trackerJPDA` with `TrackLogic` set to `'Integrated'`. [MathWorks trackerJPDA documentation](https://www.mathworks.com/help/fusion/ref/trackerjpda-system-object.html)

~~~matlab
addpath('examples')
lab = ch12_jipda();
disp(lab.rides.summary)
disp(squeeze(lab.rides.meanCount(end,:,:)))  % Rows are methods. Columns are 0, 1, 2 riders.
~~~

<details>
<summary>Export the figures and check the update</summary>

~~~matlab
ch12_jipda_figures(lab, "figures");
checks = runtests('tests/test_ch12_jipda.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch12_jipda.m) use a second implementation that explicitly enumerates absence, misses and hits. They compare the existence probabilities, state means, covariances and count distribution. They also check the IPDA and JPDAF limits, report order, candidate order and impossible scans.

</details>

**Next question.** How can we estimate a changing population when a new rider has no candidate track yet?

[Previous · Integrated Probabilistic Data Association](11-integrated-probabilistic-data-association.md) · [Next · The Probability Hypothesis Density Filter](13-the-probability-hypothesis-density-filter.md) · [Back to the guide](../README.md)
