# Chapter 9. Multiple Hypothesis Tracking

This chapter follows two cyclists through a crossing. We build a tree of possible measurement assignments and use Bayes' rule to update the probability of each history. We calculate a two-scan example by hand. In MATLAB, we compare immediate and delayed association decisions on the same noisy reports.

[![Two feasible assignments extend the same parent into distinct children. MHT ranks child weights across all parents and carries the surviving histories into the next scan.](../assets/diagrams/ch09-multiple-hypothesis-tracking.png)](../assets/diagrams/ch09-multiple-hypothesis-tracking.pdf)

[Diagram (PDF)](../assets/diagrams/ch09-multiple-hypothesis-tracking.pdf) · [Run the MATLAB experiment](../examples/ch09_mht.m) · [Hypothesis tree (PDF)](../assets/ch09-hypothesis-tree.pdf) · [Three experiment figures (PDF)](../assets/ch09-mht.pdf)

## 9.1 From a single assignment to a history

In [Chapter 1](01-understanding-the-tracking-problem.md), we could draw two paths through the same set of detections. In [Chapter 8](08-the-probabilistic-data-association-filter.md), one track could give weight to several reports. Now both tracks can claim the same report. We need a rule for deciding which claims can hold together.

Suppose cyclist A and cyclist B are already identified. During one scan, each cyclist can generate at most one report. We write an assignment as a pair $(a_A,a_B)$. A positive index identifies a column of that scan's measurement matrix. Zero means that the cyclist was missed. Each positive index can appear only once.

| Assignment | Interpretation for two reports |
| --- | --- |
| $(1,2)$ | A generated report 1 and B generated report 2. |
| $(2,1)$ | A generated report 2 and B generated report 1. |
| $(0,1)$ | A was missed, B generated report 1, and report 2 is clutter. |
| $(0,0)$ | Both cyclists were missed. Both reports are clutter. |

A *global hypothesis* gives an assignment for both tracks at every scan so far. Each new assignment extends one parent history. The resulting child has its own probability and its own state estimates for A and B. Even when two parents choose the same assignment today, their earlier updates can give them different predictions tomorrow.

Donald B. Reid described this branching construction in 1979. Later measurements can change the relative probabilities of earlier associations. His paper also allows a report to start a new track. Here the two cyclists are known to exist for the whole ride. [Reid, *An Algorithm for Tracking Multiple Targets*, Sections III–IV](https://doi.org/10.1109/TAC.1979.1102177)

## 9.2 How much probability does a child receive?

Consider a parent history $h$ with probability $w_h$. Predict each cyclist separately within that parent. For cyclist $i$, let $m_i^-$ and $P_i^-$ be the predicted state and covariance. The state contains $[x,y,v_x,v_y]^{\mathsf T}$. A report measures the first two components with Gaussian noise covariance $R$.

$$
S_i=H P_i^- H^{\mathsf T}+R,\qquad
\ell_i(z)=\mathcal N(z;H m_i^-,S_i).
$$

Each cyclist is detected independently with probability $P_D$. Clutter comes from an independent Poisson point process with spatial intensity $\kappa(z)$, in reports per square meter per scan. Let $U(a)$ contain the report indices left unassigned by $a$. A child receives the following unnormalized weight.

$$
\widetilde w_{h,a}
=w_h
\prod_{i:\,a_i=0}(1-P_D)
\prod_{i:\,a_i>0}P_D\,\ell_i(z_{a_i})
\prod_{j\in U(a)}\kappa(z_j).
$$

To read this expression, take $(0,1)$ from the table. Multiply the parent weight by the probability of missing A, the detection probability and predicted density for B's report, and the clutter intensity at report 2. The common Poisson factor $\exp(-\int\kappa(z)\,dz)$ cancels when we normalize. Two missed cyclists and an empty scan contribute $(1-P_D)^2$ to every parent.

For the full tree, divide each child weight by the sum over **all parents and all feasible assignments** at this scan. Normalizing each sibling group to one would erase the evidence that favors one parent over another. This is Reid's Bayesian recursion specialized to known tracks and a finite set of point reports. [Reid (1979), Section IV-A, equations (7)–(9)](https://graphics.stanford.edu/courses/cs428-03-spring/Papers/readings/CollaborativeProcessing/Reid_MHT_ieee_trans_ac_1979.pdf#page=5)

An assigned track takes the [Kalman update from Chapter 4](04-the-kalman-filter.md) with its chosen report. A missed track carries its prediction forward. For a hit, the conditional mean is

$$
K_i=P_i^-H^{\mathsf T}S_i^{-1},\qquad
m_i^+=m_i^-+K_i(z_{a_i}-H m_i^-).
$$

The code uses the Joseph covariance update. Track errors start independent and remain conditionally independent within each fully specified branch under this model. The assignment probabilities couple the tracks across branches.

## 9.3 Work through two scans by hand

Both cyclists are detected at both scans. Clutter intensity is zero. Call the left and right reports **L** and **R** at each scan. Once we choose A's report, B must take the other. The lateral coordinates and predictions are zero, with identical lateral covariances in every branch. Their likelihood factors cancel, so we can do the arithmetic using the horizontal coordinate alone.

### Scan 1 gives two plausible parents

Set the scan interval to 1 s. Just before the first update, A has predicted position $-0.1$ m and velocity $+1$ m/s. B has the opposite values. For each cyclist, the horizontal state is position followed by velocity. Use the following predicted covariance, measurement variance, innovation variance and gain.

$$
P^-=\begin{bmatrix}1&0.5\\0.5&1\end{bmatrix},\qquad
R=1,\qquad S=2,\qquad K=\begin{bmatrix}0.5\\0.25\end{bmatrix}.
$$

The reports are $-0.5$ and $+0.5$ m. If A takes L, the two residuals are $-0.4$ and $+0.4$ m. If A takes R, their magnitudes are both $0.6$ m. Multiplying the two Gaussian densities and dropping their common constant gives scores $e^{-0.4^2/2}$ and $e^{-0.6^2/2}$. After normalization, the parent weights are **52.50% for L** and **47.50% for R**.

| Scan 1 report for A | Updated position (m) | Updated velocity (m/s) | Predicted position at scan 2 (m) |
| --- | ---: | ---: | ---: |
| L | −0.30 | +0.90 | +0.60 |
| R | +0.20 | +1.15 | +1.35 |

### Scan 2 changes the ranking

The second scan gives $-2$ and $+2$ m. Use constant velocity and zero process noise for this example. The first posterior covariance has horizontal entries $P_{11}^+=0.5$, $P_{12}^+=0.25$, and $P_{22}^+=0.875$. The next innovation variance is $S_2=0.5+2(0.25)+0.875+1=2.875$ m² for either parent.

Take the branch in which A receives R at both scans. Its parent weight is $0.47502$. It predicts A at $+1.35$ m and B at $-1.35$ m. Their residuals have opposite signs and magnitude $0.65$ m. After dropping the same Gaussian constant from all four leaves, this child's score is $0.47502\exp(-0.65^2/2.875)=0.41010$.

| Scan 1 report for A | Scan 2 report for A | Child score | Probability given both scans |
| --- | --- | ---: | ---: |
| L | L | 0.05000 | 6.80% |
| L | R | 0.26550 | 36.11% |
| R | L | 0.00958 | 1.30% |
| R | R | 0.41010 | **55.78%** |

[![A two-scan tree for two cyclists. The leading first-scan assignment gives A the left report. The leading two-scan path gives A the right report twice.](../assets/ch09-hypothesis-tree.png)](../assets/ch09-hypothesis-tree.pdf)

*Figure 9.1. Follow an edge to extend one history. Weights in each scan column sum to one before rounding. The two shaded nodes are the most likely histories at their respective times.*

We can now ask two different questions. The probability of the **entire R–R history** is 55.78%. The probability that **A received R at scan 1**, given both scans, is the sum of its two descendants, **57.09%**. The same first-scan event had probability 47.50% when scan 1 was all we had.

~~~matlab
addpath('examples')
h = ch09_mht_hand();
disp(h.leaves)
disp(h.firstGivenBoth)      % Scan 1 L and R probabilities after scan 2
~~~

## 9.4 Keeping the tree small

With two detected cyclists and zero clutter, the full tree has $2^k$ leaves after $k$ two-report scans. With misses and clutter, a parent facing $m$ reports has $1+2m+m(m-1)$ legal assignments. These terms count two misses, exactly one hit, and two distinct hits. Some assignments can have zero probability.

The MATLAB example uses the same assignment scores for both methods.

- **Global nearest neighbor (GNN)** selects the highest-scoring joint assignment for the current pair of tracks. Equivalently, it minimizes the sum of negative log factors for both tracks and the unused reports. Only the winning history advances.
- **Multiple hypothesis tracking (MHT)** extends each surviving parent. It ranks all positive-weight children together and drops those below 1% of the best child's weight. It keeps at most 16 histories and renormalizes their weights. A discarded history cannot return. The reported probabilities then refer to the retained set.

These are choices for this experiment. The code enumerates every legal pair before pruning. Its small search is practical with two tracks. A production track-oriented MHT can organize track branches across clusters. [MathWorks GNN tracker](https://www.mathworks.com/help/fusion/ref/trackergnn-system-object.html) · [MathWorks track-oriented MHT](https://www.mathworks.com/help/fusion/ref/trackertomht-system-object.html)

At each scan, both methods output the current winning branch's two state estimates. Later decisions can select a different ancestor. The stored output at an earlier time still contains the estimate that was available then. In the hand example, both methods publish A at $-0.30$ m at scan 1. At scan 2, both give A the right report, yet GNN puts A at $1.513$ m and MHT at $1.774$ m. Their parent histories explain the difference.

## 9.5 Compare the trackers in MATLAB

The experiment runs in base MATLAB. Each paired trial uses the same labelled initial estimate and the same shuffled sets of unlabelled reports for both methods. The tracker receives only the initial estimates, model and reports. Ground truth enters the scoring step.

~~~matlab
addpath('examples')
lab = ch09_mht();           % 240 paired rides, seed 1979
disp(lab.summary)
disp([lab.time lab.meanKept lab.meanExpanded])
~~~

### Set up the crossing

The cyclists start at $(-3,-3.6)$ and $(3,-3.6)$ m. Their velocities are $(0.75,0.9)$ and $(-0.75,0.9)$ m/s. They cross at the origin at 4 s. The same straight paths are observed in each trial. Initial estimates, detections, measurement noise, clutter and report order vary across trials.

| Quantity | Value |
| --- | --- |
| Duration and interval | 12 scans at 1 s intervals |
| Initial estimate errors | Independent Gaussian errors with standard deviations 0.6 m per position axis and 0.55 m/s per velocity axis |
| Tracker motion uncertainty | Independent per-axis acceleration with standard deviation 0.12 m/s², held constant over one interval |
| Sensor | Independent detection probability 0.90 for each cyclist and Gaussian position noise with standard deviation 1 m per axis |
| Clutter | Poisson count with mean 1.5 per scan, uniform on $[-9,9]\times[-10,14]$ m² |
| Candidate reports | Every reported point enters the search. Clutter intensity is zero outside the rectangle. |

![First paired ride. The left panel shows the two true paths and all reports. The right panel follows the estimated horizontal position of cyclist A through the crossing.](../assets/ch09-crossing.png)

*Figure 9.2. The first random trial, selected by its index. A report's marker gives no indication of its source. The vertical line in panel (b) marks the crossing time.*

### Measure identity and search cost

At each scan, compare the two labelled position estimates with the two true positions. Choose the pairing with the smaller sum of squared distances. An exact tie carries the previous pairing forward. Score identities when the true cyclists are at least 2 m apart. This excludes scans 3–5, where small position errors can flip a nearest-position match.

Use the last clear scan before the crossing as the reference. Count one **pair exchange** each time the pairing changes on subsequent clear scans. A reversal followed by a recovery counts twice. Record separately whether the final clear scan still has the labels reversed. This scoring rule counts a single exchange of the two labels as one event.

| Method | Pair exchanges after crossing | Rides reversed at the final scan | Mean histories retained per scan | Mean positive-weight children scored per scan |
| --- | ---: | ---: | ---: | ---: |
| GNN | 65 | 21 / 240 (8.75%) | 1.00 | 16.72 |
| MHT | 80 | 0 / 240 (0.00%) | 12.21 | 185.10 |

At 6 s, the first clear scan after the crossing, **35 GNN rides** and **30 MHT rides** have reversed labels. By 9 s, all current MHT outputs match the cyclists' original labels. Across the full scoring interval, MHT has more pair exchanges. A switch back to the original identities improves the final result while adding one exchange. Counting expanded children also shows work that the cap on retained histories hides.

![Two graphs show the fraction of rides with reversed labels over time and the mean number of retained histories per scan. GNN keeps one history. MHT retains about fifteen near the end.](../assets/ch09-identities.png)

*Figure 9.3. Points in panel (a) are omitted when true separation is below 2 m. Panel (b) counts surviving histories after pruning on every scan. Both curves use all 240 paired trials.*

The figures describe this crossing geometry, noise level and initial uncertainty. Readers can change the history cap and relative-weight threshold in the [configuration](../examples/ch09_mht_config.m) and rerun the paired trials. A history removed early may have fit a later observation well.

<details>
<summary>Reproduce the figures and run the checks</summary>

~~~matlab
ch09_mht_figures(lab, "figures");
checks = runtests('tests/test_ch09_mht.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch09_mht.m) reconstruct the four leaf probabilities independently. They also check Poisson clutter odds, two missed cyclists, exclusive assignments, report reordering and the identity count. The [tracker](../examples/ch09_mht_track.m) exposes each surviving child's parent and its two report indices so you can trace a branch.

</details>

**Next question.** Given all feasible joint assignments for one scan, how can we calculate the probability that a particular report belongs to a particular track?

[Previous · The Probabilistic Data Association Filter](08-the-probabilistic-data-association-filter.md) · [Next · The Joint Probabilistic Data Association Filter](10-the-joint-probabilistic-data-association-filter.md) · [Back to the guide](../README.md)
