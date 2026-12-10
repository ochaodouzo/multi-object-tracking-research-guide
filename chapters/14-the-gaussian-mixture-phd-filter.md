# Chapter 14. The Gaussian Mixture PHD Filter

We derive the Gaussian mixture probability hypothesis density (GM-PHD) filter for continuous position and velocity. We follow one report through the filter by hand. We then show how merging two components can preserve the expected number of riders while changing where the filter places them. A paired MATLAB experiment measures both effects.

[![GM-PHD predicts a mixture of survivors and births, creates one Kalman-updated copy per component and report, then prunes, merges and caps the mixture.](../assets/diagrams/ch14-gaussian-mixture-phd-filter.png)](../assets/diagrams/ch14-gaussian-mixture-phd-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch14-gaussian-mixture-phd-filter.pdf) · [One scan in MATLAB](../examples/ch14_gmphd_step.m) · [Run the experiments](../examples/ch14_gmphd.m) · [Three experiment figures (PDF)](../assets/ch14-gmphd.pdf)

## 14.1 Represent an intensity with Gaussians

In [Chapter 13](13-the-probability-hypothesis-density-filter.md), each cell stored the expected number of riders in one stretch of a route. Adding a velocity axis would require a row of velocity cells for every position cell. A Gaussian mixture gives us another way to store the same kind of quantity. A component can move with a rider and describe uncertainty in position and velocity together.

Let $x$ be the state of one rider. Write the intensity as a sum of $J$ normalized Gaussian densities.

$$
D(x)=\sum_{j=1}^{J} w_j\,\mathcal N(x;m_j,P_j),
\qquad
\bar N=\int D(x)\,dx=\sum_{j=1}^{J} w_j .
$$

The mean $m_j$ locates component $j$. The covariance $P_j$ describes its spread. Its weight $w_j$ is the expected rider count contributed by that component over all state space. For a region $B$, multiply each weight by its Gaussian probability of landing in $B$, then add the results. A wide component can contribute to several regions.

The [Gaussian sum filter in Chapter 7](07-the-gaussian-sum-filter.md) used weights summing to one to describe alternative states of a single rider. Here a mixture with weights 0.8 and 0.4 represents **1.2 expected riders**. The two components may overlap. Their indices carry no persistent rider identity.

## 14.2 Predict the mixture

Vo and Ma showed that Gaussian mixtures are closed under the linear Gaussian PHD recursion. We use their point-target model with state-independent survival probability $p_S$ and detection probability $p_D$. Births form an independent Poisson process with a Gaussian mixture intensity. We omit spawning, which the paper also treats. [B.-N. Vo and W.-K. Ma, *The Gaussian Mixture Probability Hypothesis Density Filter*, IEEE Transactions on Signal Processing, 54(11), 4091–4104, 2006, Propositions 1–2](https://doi.org/10.1109/TSP.2006.881190) · [Author manuscript](https://eews1.ee.cuhk.edu.hk/~wkma/publications/gmphd_2col.pdf)

The Gaussian formulas evaluate each PHD step exactly before mixture reduction. As in Chapter 13, a Poisson prediction gives the exact one-scan posterior intensity. Repeated scans still use the PHD approximation because the filter carries forward only that intensity.

Let $F$ be the motion matrix and $Q$ the process noise covariance. For each previous component, form a survivor component.

$$
w_j^-=p_S w_j,\qquad m_j^-=F m_j,\qquad P_j^-=F P_j F^{\mathsf T}+Q .
$$

Survival scales the weight. The [Kalman prediction](04-the-kalman-filter.md) moves the mean and spreads the covariance. Now append the birth components, with their weights, means and covariances at the current scan. New arrivals have already been specified at this scan, so their weights enter directly. The predicted count is $p_S\sum_j w_j+\sum_b w_b^{\mathrm{birth}}$.

## 14.3 Share each report across the predicted components

A detected rider produces one report $z=Hx+v$, with Gaussian noise $v$ of covariance $R$. Clutter is an independent Poisson process with known measurement intensity $\kappa(z)$. Every predicted component, including each birth component, can explain the report. First calculate the report likelihood under component $j$.

$$
S_j=H P_j^- H^{\mathsf T}+R,\qquad
q_j(z)=\mathcal N(z;H m_j^-,S_j),\qquad
c(z)=\kappa(z)+p_D\sum_i w_i^-q_i(z).
$$

The likelihood $q_j(z)$ lives in measurement space. For a position sensor on a straight route it is a density per metre. The numerator $p_D w_j^-q_j(z)$ is the predicted report intensity from component $j$. The denominator $c(z)$ adds all possible sources, including clutter. Use a fresh denominator for **each report**.

The update has two branches.

1. **Missed detection.** Keep a copy of each predicted Gaussian. Its weight becomes $w_j^0=(1-p_D)w_j^-$. Its mean and covariance stay at $m_j^-$ and $P_j^-$.
2. **Detection.** For each report $z$ and each predicted component $j$, make a corrected copy. Its weight is the share of this report attributed to $j$. Its state follows a Kalman correction.

$$
\begin{aligned}
w_j^z &= \frac{p_D w_j^-q_j(z)}{c(z)}, &
K_j &= P_j^- H^{\mathsf T} S_j^{-1},\\
m_j^z &= m_j^-+K_j(z-Hm_j^-), &
P_j^z &= (I-K_jH)P_j^- .
\end{aligned}
$$

Why do these copies stay Gaussian? Multiply a Gaussian prior by the linear Gaussian report likelihood. The product is the posterior Gaussian times the scalar $q_j(z)$. This is the identity in Lemma 2 of Vo and Ma. The MATLAB code uses a Cholesky solve for the gain and the Joseph form for the covariance. [Original derivation, equations (40)–(44)](https://eews1.ee.cuhk.edu.hk/~wkma/publications/gmphd_2col.pdf)

Collect both branches into one mixture. For each report, its component weights and its clutter share $\kappa(z)/c(z)$ sum to one. The weights of the **whole mixture** sum to the updated expected count.

$$
\bar N^+=(1-p_D)\sum_j w_j^-+
\sum_{z\in Z}\left(1-\frac{\kappa(z)}{c(z)}\right).
$$

An empty scan leaves the missed-detection branch alone. With $J^-$ predicted components and $M$ reports, the unreduced update can contain $J^-(1+M)$ components. This growth motivates mixture reduction.

## 14.4 Update two components by hand

Work on a line with $F=H=1$. Start with one component of weight 1, mean 0 m and variance 0.75 m². Use $p_S=0.8$ and $Q=0.25$ m². The survivor prediction has weight 0.8, mean 0 and variance 1. Append a birth component of weight 0.4, mean 2 m and variance 1 m².

Take one position report at $z=1$ m. Use $p_D=0.75$ and $R=1$ m². Both components have innovation variance $S=2$ m² and Kalman gain $K=1/2$. The report lies halfway between their means, so both likelihoods equal $q=\exp(-1/4)/\sqrt{4\pi}$. For easy arithmetic, set the clutter intensity at this location to $0.3q$.

The two rider sources contribute $0.6q$ and $0.3q$. Clutter contributes another $0.3q$. Divide by $1.2q$ to obtain source shares of **0.50, 0.25 and 0.25**. Equal likelihoods gave different shares because the survivor carried twice the birth weight.

| Updated component | Weight (riders) | Mean (m) | Variance (m²) |
| --- | ---: | ---: | ---: |
| Missed survivor | 0.20 | 0.00 | 1.00 |
| Missed birth | 0.10 | 2.00 | 1.00 |
| Survivor given the report | 0.50 | 0.50 | 0.50 |
| Birth given the report | 0.25 | 1.50 | 0.50 |

The updated mixture has four components and **1.05 expected riders**. Of that mass, 0.30 comes from undetected riders and 0.75 from the report. The remaining 0.25 of the report's source probability belongs to clutter.

![The updated position intensity concentrates near one metre. The report has probabilities 0.50, 0.25 and 0.25 of coming from a survivor, a new rider or clutter.](../assets/ch14-report-branches.png)

*Figure 14.1. The area under the updated blue curve is 1.05 riders. The bars on the right describe the origin of a single report.*

~~~matlab
addpath('examples')
h = ch14_gmphd_hand();
disp([h.post.w(:), h.post.m(:), h.post.P(:)])  % Weight, mean, variance
~~~

## 14.5 Reduce the mixture and check what survives

The [reduction code](../examples/ch14_gmphd_reduce.m) follows Table II of Vo and Ma. First discard components with $w_j\leq T$, where $T$ is an absolute weight. Among the remaining components, take the heaviest as a seed with mean $m_s$. A candidate $i$ joins its group $L$ if

$$
(m_i-m_s)^{\mathsf T}P_i^{-1}(m_i-m_s)\leq U .
$$

This uses the **candidate's covariance**. A broad candidate can therefore join a narrow seed from farther away. Replace the group with a single Gaussian.

$$
\begin{aligned}
W_L &= \sum_{i\in L}w_i, &
\tilde m_L &= W_L^{-1}\sum_{i\in L}w_i m_i,\\
\delta_i &= m_i-\tilde m_L, &
\tilde P_L &= W_L^{-1}\sum_{i\in L}w_i(P_i+\delta_i\delta_i^{\mathsf T}).
\end{aligned}
$$

The outer product accounts for the separation of the means. Repeat with the heaviest remaining seed. If more than $J_{\max}$ groups remain, keep the heaviest $J_{\max}$. Merging preserves group mass and its first two spatial moments. Truncation and capping discard mass, which the code reports separately. [Vo and Ma, Table II](https://eews1.ee.cuhk.edu.hk/~wkma/publications/gmphd_2col.pdf)

Consider two components centered at $-2$ and $+2$ m. Each has weight 0.9 and variance 0.25 m². Their squared merge distance is $4^2/0.25=64$. At $U=64$ the merged Gaussian has weight 1.8, mean 0 m and variance 4.25 m². How many riders does each representation place in the central metre, from $-0.5$ to $+0.5$ m? Integrating the original components gives **0.0024** expected riders. The merged Gaussian gives **0.3449**. It preserves the whole-route count but fills the gap between the riders.

![Two narrow peaks merge into a broad peak at the midpoint. A second panel compares expected counts inside intervals centered on that midpoint.](../assets/ch14-merge-resolution.png)

*Figure 14.2. The shaded strip spans one metre. The circle and square show its expected count before and after merging. Widening the interval makes both counts approach 1.8.*

## 14.6 Measure count and position on the same rides

Two riders travel four metres apart at 1.5 m/s. We observe them once per second for 20 scans. The true paths are fixed. Across 120 independent trials, we resample missed detections, position noise and clutter. Both filters receive exactly the same shuffled, unlabelled reports in each trial.

The filter state is $x=[p,v]^{\mathsf T}$. At scan 1 we supply two birth components centered on the initial positions and speed. Each has weight 1, position standard deviation 1 m and speed standard deviation 0.25 m/s. Later birth intensity is zero. We use $p_S=1$, $p_D=0.9$ and measurement standard deviation 1 m. Clutter is uniform on $[-12,48]$ m, with a mean of 0.6 reports per scan. At the one-second interval the filter uses

$$
F=\begin{bmatrix}1&1\\0&1\end{bmatrix},\qquad
H=\begin{bmatrix}1&0\end{bmatrix},\qquad
Q=0.12^2\begin{bmatrix}1/3&1/2\\1/2&1\end{bmatrix}.
$$

We vary only the squared merge threshold $U$. Both settings use $T=0.001$ and $J_{\max}=40$. The experiment isolates spatial resolution for two nearby riders whose approximate starting states are known.

We score **count** using the sum of the reduced weights. To score **positions**, we extract one mean from each component with weight above 0.5. This lists each qualifying location once. Vo and Ma's Table III also uses rounded weights to express multiplicity. Here we want to know whether the output locates both riders separately. A single broad component of weight two supplies one location under our extraction rule.

We compare those locations with the two true positions using the optimal subpattern assignment (OSPA) distance. We use order one and a cutoff of 10 m. Match positions one-to-one at the smallest total cost, capping each distance at 10 m. Charge 10 m for each unmatched position and divide by the larger set size. The score measures errors in both extracted locations and their number. [D. Schuhmacher, B.-T. Vo and B.-N. Vo, *IEEE Transactions on Signal Processing*, 56(8), 3447–3457, 2008](https://doi.org/10.1109/TSP.2008.920469)

| Squared merge threshold | Count RMSE (riders) | Mean position OSPA (m) | Mean retained components | Scans returning two positions |
| --- | ---: | ---: | ---: | ---: |
| 4 | 0.534 | 2.008 | 4.765 | 70.08% |
| 64 | 0.547 | 5.716 | 1.064 | 0.46% |

Each row uses the same 2,400 trial-scans and the same random seed, 2006. The count RMSE changes by about 0.014 riders using unrounded values. The wide merge reduces storage to just over one component per scan, but the extracted positions have much larger errors. A count-only comparison would largely miss that loss of resolution.

![Estimated positions relative to the riders' midpoint for one trial and mean OSPA for the two merge thresholds across all trials.](../assets/ch14-paired-rides.png)

*Figure 14.3. The true offsets are always −2 and +2 m. Left, each symbol is one extracted position in the first trial. Right, position OSPA averaged over all 120 trials at each scan.*

~~~matlab
addpath('examples')
lab = ch14_gmphd();
disp(lab.rides.summary)
~~~

<details>
<summary>Export the figures and verify the recursion</summary>

~~~matlab
ch14_gmphd_figures(lab, "figures");
checks = runtests('tests/test_ch14_gmphd.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch14_gmphd.m) integrate the original continuous PHD update on a fine position grid and compare it point by point with the Gaussian mixture. They also check a vector-valued report, empty scans, mass lost to reduction and the paired position scores. The examples use base MATLAB. MathWorks documents its toolbox implementation in the [official gmphd reference](https://www.mathworks.com/help/fusion/ref/gmphd.html).

</details>

**Next question.** Two populations can share an intensity and still have different probabilities of containing exactly two riders. How can a filter propagate the count distribution alongside the intensity?

[Previous · The Probability Hypothesis Density Filter](13-the-probability-hypothesis-density-filter.md) · [Next · The Cardinalized PHD Filter](15-the-cardinalized-phd-filter.md) · [Back to the guide](../README.md)
