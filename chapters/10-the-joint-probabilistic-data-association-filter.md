# Chapter 10. The Joint Probabilistic Data Association Filter

We derive the joint probabilistic data association filter (JPDAF) for two established tracks. We calculate the probability of each feasible assignment, then sum the assignments that give a particular report to a particular cyclist. A hand calculation shows how those probabilities change a track's position and covariance. Two MATLAB experiments examine identity through a crossing and the estimated distance between riders in parallel lanes.

[![JPDA scores feasible assignments for both tracks, sums the event probabilities for each track–report link and uses those weights to update each track’s mean and covariance.](../assets/diagrams/ch10-joint-probabilistic-data-association-filter.png)](../assets/diagrams/ch10-joint-probabilistic-data-association-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch10-joint-probabilistic-data-association-filter.pdf) · [One scan in MATLAB](../examples/ch10_jpdaf_step.m) · [Run the experiments](../examples/ch10_jpdaf.m) · [Three experiment figures (PDF)](../assets/ch10-jpdaf.pdf)

## 10.1 Who could have generated this report?

A sensor returns one point between two predicted cyclist positions. Suppose each track, considered on its own, gives that point odds of 4 to 1 against a miss with a clutter report. Two separate [PDA filters](08-the-probabilistic-data-association-filter.md) would each assign the report probability $4/5$. Adding those two numbers gives $1.6$. The single report has only one origin.

Treat both tracks together. There are three feasible explanations for the point. The relative weights are 1 for clutter, 4 for cyclist A and 4 for cyclist B. After dividing by 9, the probabilities are $1/9$, $4/9$ and $4/9$. Each track's association probability now accounts for the other cyclist's claim.

Fortmann, Bar-Shalom and Scheffe presented joint probabilistic data association (JPDA) in 1980. Their 1983 journal paper derived event and marginal probabilities and applied them to passive sonar. This chapter uses a Cartesian position sensor and the two cyclists from the guide. [1980 conference paper](https://doi.org/10.1109/CDC.1980.271915) · [1983 journal paper, Sections II–III](https://doi.org/10.1109/JOE.1983.1145560)

## 10.2 Assign probabilities to complete events

At scan $k$, the sensor supplies an unordered set $Z=\{z_1,\ldots,z_m\}$ of 2-D positions. An event $a=(a_A,a_B)$ specifies a report index for each track. Zero means a missed detection. Positive indices must be distinct. Reports unused by either track are clutter. Both tracks are known to exist.

Use the same model as [Chapter 9](09-multiple-hypothesis-tracking.md). The two predicted track states are independent Gaussians at the start of this update. Detections have probability $P_D$ independently for each cyclist. Clutter is an independent Poisson point process with intensity $\kappa(z)$ per unit area per scan. All reports enter the calculation.

For track $i$, let $m_i^-$ and $P_i^-$ denote its predicted mean and covariance. The measurement matrix $H$ selects position from $[x,y,v_x,v_y]^{\mathsf T}$. The predicted report density is

$$
S_i=H P_i^- H^{\mathsf T}+R,\qquad
\ell_i(z)=\mathcal N(z;H m_i^-, S_i).
$$

A miss supplies the factor $\psi_i(0)=1-P_D$. Assigning report $j>0$ to track $i$ supplies $\psi_i(j)=P_D\,\ell_i(z_j)$. Let $U(a)$ be the indices of the unused reports. Each of those contributes one clutter factor. Normalize once over the set $\mathcal A$ of feasible events.

$$
L(a)=\psi_A(a_A)\psi_B(a_B)\prod_{j\in U(a)}\kappa(z_j),
\qquad p(a)=\frac{L(a)}{\sum_{b\in\mathcal A}L(b)}.
$$

The common Poisson factor $\exp(-\int\kappa(z)\,dz)$ cancels. With two tracks and $m$ reports there are $1+2m+m(m-1)$ legal pairs before removing events of zero probability. The three terms count zero, one and two hits. Our MATLAB implementation enumerates these pairs and normalizes in the log domain. The paper also discusses validation gates. [Fortmann et al. (1983), Section III](https://doi.org/10.1109/JOE.1983.1145560)

## 10.3 Sum the events containing a link

Suppose we want the probability that A generated report 1. Several events may allow it. In $(1,0)$, B was missed. In $(1,2)$, B generated report 2. These events are mutually exclusive, so their probabilities add. For each track $i$ and report index $j$, including zero, define

$$
\beta_{ij}=\sum_{a\in\mathcal A:\,a_i=j} p(a).
$$

This sum is the **marginal association probability**. Each track receives one entry for a miss and one entry for each report. Each row sums to one. For a real report $j>0$, the probabilities across tracks sum to at most one. The remaining probability belongs to clutter. Several tracks can miss on the same scan, so the miss column has no such upper bound. [Fortmann et al. (1983), equation (3.19)](https://doi.org/10.1109/JOE.1983.1145560)

### Work through seven events by hand

Measure position in meters. Set $d=\sqrt{\ln 2}$ m. A and B have predicted positions $(-d,0)$ and $(d,0)$. Report 1 lies exactly at A's prediction, and report 2 lies exactly at B's. Both tracks have position covariance $0.5I_2$ m². The measurement covariance is also $0.5I_2$ m², so the innovation covariance is $I_2$ m².

Set $P_D=0.8$ and use uniform clutter intensity $\kappa=1/(2\pi)$ m⁻² per scan at both points. A near report has Gaussian density $1/(2\pi)$. A far report is $2d$ away and has one quarter of that density, since $\exp[-(2d)^2/2]=1/4$.

Divide every event score by the score for $(0,0)$. Assigning one point to a track replaces one miss and one clutter factor with a detection factor. The multiplier is $P_D\ell_i(z_j)/[(1-P_D)\kappa]$. It equals **4 for a near report** and **1 for a far report**.

| A's report | B's report | Relative score | Event probability |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 1 | 1/28 |
| 1 | 0 | 4 | 4/28 |
| 2 | 0 | 1 | 1/28 |
| 0 | 1 | 1 | 1/28 |
| 0 | 2 | 4 | 4/28 |
| 1 | 2 | 16 | 16/28 |
| 2 | 1 | 1 | 1/28 |

The event $(1,2)$ scores $4\times4=16$. The seven scores sum to 28. For the link $A\leftarrow1$, add the rows $(1,0)$ and $(1,2)$. Its marginal probability is $(4+16)/28=20/28$. Repeating the sum gives the full matrix, with columns ordered as miss, report 1 and report 2.

$$
\beta=\frac{1}{28}\begin{bmatrix}6&20&2\\6&2&20\end{bmatrix}.
$$

![A grid of seven legal events and their probabilities beside a matrix of marginal probabilities. The two cells in which A takes report 1 contribute 4/28 and 16/28.](../assets/ch10-event-marginals.png)

*Figure 10.1. Follow the middle row of the left panel to obtain the A–report 1 entry on the right. For report 1, the probabilities for A, B and clutter are 20/28, 2/28 and 6/28.*

~~~matlab
addpath('examples')
h = ch10_jpdaf_hand();
disp(h.events)
disp(h.info.beta)                 % Rows A/B, columns miss/1/2
disp(h.info.clutterProbability)
~~~

## 10.4 Update each track and its uncertainty

The JPDAF uses these link weights to update a separate state estimate for each cyclist. Given a hit, use the conditional Kalman mean and covariance for that report. Given a miss, carry the predicted mean and covariance forward.

$$
\begin{aligned}
K_i &= P_i^-H^{\mathsf T}S_i^{-1},\\
m_{i0}&=m_i^-,\qquad P_{i0}=P_i^-,\\
m_{ij}&=m_i^-+K_i(z_j-Hm_i^-),\qquad j>0,\\
P_{ij}&=(I-K_iH)P_i^-(I-K_iH)^{\mathsf T}+K_iRK_i^{\mathsf T},\qquad j>0 .
\end{aligned}
$$

Average the conditional means first. The law of total covariance then gives a within-event term and a term for the spread of those means.

$$
m_i^+=\sum_{j=0}^{m}\beta_{ij}m_{ij},\qquad
P_i^+=\sum_{j=0}^{m}\beta_{ij}
\left[P_{ij}+(m_{ij}-m_i^+)(m_{ij}-m_i^+)^{\mathsf T}\right].
$$

In the hand example the horizontal position gain is $1/2$. A stays at $-d$ after a miss or a near hit. A far hit moves A's conditional mean to zero. Its horizontal posterior mean is therefore $-(6+20)d/28=-0.77309$ m. B's is $+0.77309$ m.

For A, a miss leaves horizontal variance 0.5 m² and a hit leaves 0.25 m². Their weighted average is $17/56$ m². The rare far hit moves A's conditional mean away from the other two. This spread adds $13d^2/196$ m², giving **0.34955 m²** in total.

**What gets carried to the next scan?** For the independent Gaussian predictions entering this scan, the enumeration gives exact event probabilities and marginal moments under the stated model. The two updated tracks are now dependent. In the hand example the cross-covariance of their horizontal positions is $-3d^2/98=-0.02122$ m². The tracker propagates two marginal Gaussians and drops that cross-covariance. MHT from Chapter 9 instead carries separate conditional track estimates in each surviving association history. [Original derivation, Sections II–III](https://doi.org/10.1109/JOE.1983.1145560)

## 10.5 Compare GNN, MHT and JPDAF on the same crossing

The MATLAB experiment replays the 240 paired rides from Chapter 9 with seed 1979. The trackers share the labelled initial estimates, process model, detection probability (0.90) and clutter process (1.5 reports on average per scan). Each receives the same shuffled reports. The cyclists cross at 4 s. Measurement noise has standard deviation 1 m per Cartesian axis. Ground truth is used for scoring.

~~~matlab
addpath('examples')
lab = ch10_jpdaf();
disp(lab.crossing.summary)
disp([lab.crossing.time, lab.crossing.trueGap, lab.crossing.meanGap])
~~~

| Method | Pair exchanges after the crossing | Final labels reversed | Labelled position RMSE (m) |
| --- | ---: | ---: | ---: |
| GNN | 65 | 21 / 240 | 2.808 |
| MHT | 80 | 0 / 240 | 1.343 |
| JPDAF | 22 | 0 / 240 | 1.192 |

For identity scoring we match estimates to true positions by the smaller sum of squared distances. We score scans with true separation of at least 2 m. A change of pairing after the crossing counts once, including a return to the correct labels. For labelled RMSE we compare estimate A with truth A, and B with B, on **every** scan. We average their squared 2-D distances over both cyclists and all rides before taking the square root. [Identity scoring definition from Chapter 9](09-multiple-hypothesis-tracking.md#measure-identity-and-search-cost)

![Reversed-label rates and mean distances between track estimates for all three methods. Identity scores have a gap at scans 3 to 5.](../assets/ch10-crossing.png)

*Figure 10.2. The identity score omits scans 3–5, when the true cyclists are too close for a reliable position-based match. The separation panel uses every scan.*

At 6 s the cyclists are 3 m apart. The current estimates have reversed labels on 35 GNN rides, 30 MHT rides and 5 JPDAF rides. The mean estimated distances are 3.731, 3.384 and 3.001 m, respectively. In this crossing, averaging gives the JPDAF a good mean separation at 6 s. To see when averaging can draw two tracks too close, hold the true distance fixed.

## 10.6 How can two tracks draw together?

Consider two cyclists riding in parallel lanes 2 m apart. Their horizontal coordinates stay at $-1$ and $+1$ m. Both travel upward at 0.6 m/s. Start the tracks at the true positions with known velocities. Give each initial position a variance of 1 m² per axis. On each of 20 scans, supply the two distinct true positions and alternate their column order. Set $P_D=1$ and clutter intensity and process noise to zero.

Change just the **assumed** measurement standard deviation, from 0.5 m to 2 m. The actual reports are identical in both runs. This controlled sequence lets us isolate the effect of uncertainty about which cyclist produced which point.

Suppose one scan starts with horizontal predictions $-u$ and $+u$, reports at $-d$ and $+d$, and common horizontal innovation variance $S$. The direct pairing puts A on the left. Both horizontal residual magnitudes are $|d-u|$ for the direct pairing and $d+u$ for the swapped pairing. Both reports have the same vertical coordinate, so the vertical likelihood factors cancel. Multiplying the two horizontal Gaussian densities gives

$$
\frac{L_{\mathrm{direct}}}{L_{\mathrm{swap}}}
=\exp(4ud/S),\qquad
p_{\mathrm{direct}}=\frac{1}{1+\exp(-4ud/S)}.
$$

The probability-weighted horizontal report for B is $d(2p_{\mathrm{direct}}-1)$. If the two pairings have nearly equal weight, this value is near the middle of the lanes. Updating both tracks with such averages can cause **track coalescence**. The sensor still supplies two separate reports. [Blom and Bloem, *Probabilistic Data Association Avoiding Track Coalescence* (2000)](https://doi.org/10.1109/9.839947)

| Assumed noise std. (m) | A takes left report, scan 1 | A takes left report, scan 20 | JPDAF final separation (m) |
| ---: | ---: | ---: | ---: |
| 0.5 | 0.961 | 1.000 (rounded) | 1.994 |
| 2.0 | 0.690 | 0.579 | 0.657 |

![The two lanes stay 2 m apart. At assumed position noise of 2 m the JPDAF distance shrinks as the probability for the original pairing approaches one half.](../assets/ch10-parallel.png)

*Figure 10.3. In this prescribed sequence GNN always selects the direct pairing and estimates the true 2 m gap. With larger assumed noise the JPDAF estimates a gap below 0.7 m at scan 20.*

The smaller gap in this experiment is an error because the true separation stays at 2 m. In the crossing experiment the true gap reaches zero. A separation plot needs that reference curve before we can interpret it.

<details>
<summary>Export the figures and run the checks</summary>

~~~matlab
ch10_jpdaf_figures(lab, "figures");
checks = runtests('tests/test_ch10_jpdaf.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch10_jpdaf.m) compare the per-track moments with an independent eight-state Gaussian calculation for every feasible event. They also check empty scans, exclusivity, report order, label symmetry and exact replay of the Chapter 9 baselines. The experiments use base MATLAB. MathWorks also documents a configurable JPDA tracker in Sensor Fusion and Tracking Toolbox. [MathWorks trackerJPDA reference](https://www.mathworks.com/help/fusion/ref/trackerjpda-system-object.html)

</details>

**Next question.** Both tracks have been assumed to exist throughout the ride. How could repeated misses change our probability that a track still exists?

[Previous · Multiple Hypothesis Tracking](09-multiple-hypothesis-tracking.md) · [Next · Integrated Probabilistic Data Association](11-integrated-probabilistic-data-association.md) · [Back to the guide](../README.md)
