# Chapter 7. The Gaussian Sum Filter

We use a Gaussian sum filter (GSF) to track one object when several positions remain plausible. We derive the prediction, update each component and calculate its probability. Three MATLAB experiments show what a single Gaussian can lose, where local linearization fails and how merging changes a density.

[![The Gaussian sum filter updates each component separately and normalizes its weight using the measurement likelihood.](../assets/diagrams/ch07-gaussian-sum-filter.png)](../assets/diagrams/ch07-gaussian-sum-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch07-gaussian-sum-filter.pdf) · [One filter step](../examples/ch07_gsf_step.m) · [Run the experiments](#78-matlab-experiments-and-limitations) · [Three figures in one vector PDF](../assets/ch07-gaussian-sum-filter.pdf)

## 7.1 Beyond a single Gaussian

In [Chapter 6](06-the-iterated-extended-kalman-filter.md), the IEKF refined one local estimate. Now suppose a cyclist rides on a straight path through a sensor at the origin. A range of 5 m is consistent with positions near both $-5$ m and $+5$ m. More iterations on the positive side may never explore the negative side.

A Gaussian with a large variance can cover both positions. Its density still peaks at its mean. If the two sides are equally likely, the mean is zero. The range report makes that position unlikely.

The mean minimizes the expected squared error. It answers one question about position. To decide which side of the sensor the cyclist is on, we also need the probability on each side. Keeping a density lets us compute both.

[Sorenson and Alspach (1971)](https://doi.org/10.1016/0005-1098(71)90097-5) studied recursive estimation with Gaussian sums, including linear systems with non-Gaussian noise. [Alspach and Sorenson (1972)](https://doi.org/10.1109/TAC.1972.1100034) developed the approach for nonlinear Bayesian estimation. We start with a case where every step is exact.

## 7.2 Gaussian mixture distributions

Let $\mathbf x$ describe **one** object. Let $i$ label a possible explanation of its state. Conditional on label $i$, the state has mean $\mathbf m_i$ and covariance $\mathbf P_i$. Add the conditional densities with their probabilities as weights.

$$
p(\mathbf x)=\sum_{i=1}^{M}w_i\,\mathcal N(\mathbf x;\mathbf m_i,\mathbf P_i),
\qquad w_i\geq 0,\qquad \sum_{i=1}^{M}w_i=1.
$$

A **component** is one term in this sum. A **mode** is a local peak of the combined density. Several overlapping components can form a single peak. The component count tells us how we represent uncertainty about the cyclist. It does not count cyclists.

### Where does the variance come from?

Average the component means to get the mixture mean. Then write the error as
$\mathbf x-\bar{\mathbf m}=(\mathbf x-\mathbf m_i)+(\mathbf m_i-\bar{\mathbf m})$.
Within component $i$, the first term has mean zero. The cross terms therefore vanish when we take expectations.

$$
\begin{aligned}
\bar{\mathbf m} &= \sum_i w_i\mathbf m_i,\\
\bar{\mathbf P} &= \sum_i w_i\mathbf P_i
 + \sum_i w_i(\mathbf m_i-\bar{\mathbf m})(\mathbf m_i-\bar{\mathbf m})^\top.
\end{aligned}
$$

The first sum describes the spread **within** components. The second describes the separation **between** their means. Replacing a mixture by one Gaussian with these two moments is called *moment matching*.

Consider two equally likely positions. In scalar notation, the last argument of $\mathcal N$ is a variance.

$$
p_A(x)=\tfrac12\mathcal N(x;-3,0.25)+\tfrac12\mathcal N(x;3,0.25).
$$

The mean is 0 m. The within-component variance is 0.25 m². The separation adds 9 m². The matched Gaussian is $p_B(x)=\mathcal N(x;0,9.25)$. Section 7.5 gives both priors the same measurement.

## 7.3 The Bayesian prediction step

Write $Z_{1:k-1}$ for the reports received before scan $k$. Suppose the last posterior is a mixture with weights $w_i$, means $\mathbf m_i$ and covariances $\mathbf P_i$. The prediction integrates over the previous state $\boldsymbol\xi$.

$$
p^-(\mathbf x)=\int p(\mathbf x\mid\boldsymbol\xi)\,
p(\boldsymbol\xi\mid Z_{1:k-1})\,d\boldsymbol\xi.
$$

Substitute the mixture and move its finite sum outside the integral.

$$
p^-(\mathbf x)=\sum_i w_i
\int p(\mathbf x\mid\boldsymbol\xi)\,
\mathcal N(\boldsymbol\xi;\mathbf m_i,\mathbf P_i)\,d\boldsymbol\xi.
$$

Assume the same linear motion for every component. Let $\mathbf x=\mathbf F\boldsymbol\xi+\mathbf q$, where $\mathbf q$ is independent Gaussian noise with zero mean and covariance $\mathbf Q$. Each integral is Gaussian. The prediction becomes

$$
w_i^-=w_i,\qquad
\mathbf m_i^-=\mathbf F\mathbf m_i,\qquad
\mathbf P_i^-=\mathbf F\mathbf P_i\mathbf F^\top+\mathbf Q.
$$

Why do the weights stay fixed? Each conditional transition integrates to one. It moves probability mass without changing the total mass assigned to that label. We have received no new evidence about the label.

The [scalar implementation](../examples/ch07_gsf_step.m) accepts `[]` to stop after prediction. This assumes the absence of a report carries no information about position. A sensor with a limited field of view may violate that assumption.

## 7.4 The measurement update

Suppose $\mathbf z=\mathbf H\mathbf x+\mathbf v$. The noise $\mathbf v$ is Gaussian with zero mean and positive definite covariance $\mathbf R$. It is independent of the predicted state and process noise. We assume the report belongs to this track.

### How well did each component predict the report?

Given label $i$, project its predicted distribution through the sensor. The innovation and its covariance are

$$
\mathbf r_i=\mathbf z-\mathbf H\mathbf m_i^-,
\qquad
\mathbf S_i=\mathbf H\mathbf P_i^-\mathbf H^\top+\mathbf R.
$$

The predictive likelihood $\ell_i$ is the density of the observed report under that component. For a report with $q$ entries,

$$
\ell_i=\mathcal N(\mathbf z;\mathbf H\mathbf m_i^-,\mathbf S_i)
=\frac{\exp(-\tfrac12\mathbf r_i^\top\mathbf S_i^{-1}\mathbf r_i)}
{(2\pi)^{q/2}\sqrt{\det\mathbf S_i}}.
$$

Two components can predict the same measurement mean with different uncertainty. At zero residual, the narrower prediction has the higher density. Dropping the determinant would give them identical likelihoods.

### Where does each component move?

Within a component we have the linear Gaussian problem from [Chapter 4](04-the-kalman-filter.md). Apply one Kalman correction per component.

$$
\begin{aligned}
\mathbf K_i &= \mathbf P_i^-\mathbf H^\top\mathbf S_i^{-1},\\
\mathbf m_i^+ &= \mathbf m_i^-+\mathbf K_i\mathbf r_i,\\
\mathbf P_i^+ &= \mathbf P_i^- - \mathbf K_i\mathbf S_i\mathbf K_i^\top.
\end{aligned}
$$

The code uses the equivalent Joseph covariance form. A component's gain determines how far its mean moves. Its likelihood determines how much support the measurement gives that component.

### How likely is each explanation now?

Bayes' rule for the label gives the posterior weights. The denominator is the total predictive density of the report.

$$
w_i^+=\frac{w_i^-\ell_i}{\sum_j w_j^-\ell_j},
\qquad
p^+(\mathbf x)=\sum_i w_i^+\mathcal N(\mathbf x;\mathbf m_i^+,\mathbf P_i^+).
$$

Use the **predicted** means and covariances to compute $\ell_i$. Scoring a component after it moves toward the report would let that report influence its own prediction.

For a very unlikely report, every likelihood can round to zero. The code forms $a_i=\log w_i^-+\log\ell_i$, subtracts $\max_j a_j$, then exponentiates and normalizes. The common shift cancels. At least one shifted exponential equals one when the maximum is finite.

## 7.5 A worked example

The sensor now reports **signed position**. Let $z=x+v$, with $v\sim\mathcal N(0,1)$. We observe $z=1$ m. Use $F=1$ and $Q=0$ so the two priors in Section 7.2 pass through prediction unchanged.

### Update the two components

Both components have $S_i=0.25+1=1.25$ m² and $K_i=0.25/1.25=0.2$. The predicted means differ, so the innovations differ.

| Component | Prior mean (m) | Innovation (m) | Posterior mean (m) | Posterior variance (m²) |
| --- | ---: | ---: | ---: | ---: |
| Left | −3 | 4 | −2.2 | 0.2 |
| Right | 3 | −2 | 2.6 | 0.2 |

The prior weights are equal. The two predictive variances are also equal, so their normalization factors cancel in the odds.

$$
\frac{w_{\mathrm{right}}^+}{w_{\mathrm{left}}^+}
=\frac{\ell_{\mathrm{right}}}{\ell_{\mathrm{left}}}
=\exp\left(\frac{4^2-(-2)^2}{2(1.25)}\right)
=\exp(4.8)\approx121.51.
$$

Normalizing gives $w_{\mathrm{left}}^+=0.008163$ and $w_{\mathrm{right}}^+=0.991837$. Use the unrounded weights to compute the new mean.

$$
\bar m^+=w_{\mathrm{left}}^+(-2.2)+w_{\mathrm{right}}^+(2.6)
\approx2.5608\ \mathrm m.
$$

### Update the matched Gaussian

Starting from $p_B$, the gain is $9.25/(9.25+1)$. The prior mean is zero, so the corrected mean is $0.9024$ m.

| Prior representation | Posterior mean (m) | Posterior variance (m²) |
| --- | ---: | ---: |
| Single Gaussian | 0.9024 | 0.9024 |
| Two-component mixture | 2.5608 | 0.3865 |

Both updates are exact for their own priors. The single Gaussian treats most of the uncertainty as a broad spread around zero. The mixture assigns much of it to the separation between two narrow peaks. The report shifts probability toward the right peak while moving each component only a little.

![The two priors have the same moments. After a signed report of 1 m, one posterior peaks near 0.9 m and the other near 2.6 m.](../assets/ch07-priors.png)

*Figure 7.1. The dotted line marks the report. The panels use different vertical scales. The small peak near −2.2 m still carries about 0.82% of the posterior mass.*

Run the calculation in base MATLAB R2023b from the repository root. The [mixture constructor](../examples/ch07_mixture.m) takes weights, means and variances in that order.

~~~matlab
addpath('examples')
g = ch07_mixture([0.5, 0.5], [-3, 3], [0.25, 0.25]);
[m, P] = ch07_moments(g);
singlePrior = ch07_mixture(1, m, P);
[post, info] = ch07_gsf_step(g, 1, 1, 0, 1, 'position');
singlePost = ch07_gsf_step(singlePrior, 1, 1, 0, 1, 'position');
disp([info.innovation; info.K; post.w; post.m; post.P])
[meanSum, varianceSum] = ch07_moments(post);
disp([singlePost.m, singlePost.P; meanSum, varianceSum])
~~~

## 7.6 Nonlinear Gaussian sum filtering

For a nonlinear sensor, the exact conditional posterior of a component may have a curved shape or several modes. We use an EKF for each component. This introduces a local approximation **inside** the mixture.

Evaluate the sensor at each predicted mean. Linearize there and use the resulting Jacobian in the gain and covariance calculations.

$$
\begin{aligned}
\mathbf H_i &= \left.\frac{\partial\mathbf h}{\partial\mathbf x}\right|_{\mathbf m_i^-},\\
\mathbf r_i &= \mathbf z-\mathbf h(\mathbf m_i^-),\\
\mathbf S_i &= \mathbf H_i\mathbf P_i^-\mathbf H_i^\top+\mathbf R,\\
\ell_i &\approx\mathcal N(\mathbf z;\mathbf h(\mathbf m_i^-),\mathbf S_i).
\end{aligned}
$$

The same local approximation affects both the corrected state and its weight. With nonlinear motion, we can also propagate each mean through the motion function and use its local Jacobian to propagate covariance. The lab keeps motion linear to isolate the sensor approximation.

### A sensor that loses the sign

Return to the cyclist. This time the report is $z=|x|+v$ with $v\sim\mathcal N(0,0.25)$. The derivative is $+1$ to the right of the origin and $-1$ to the left. At zero the derivative is undefined. The code raises an error if a range update needs that derivative.

Use a common prior $x\sim\mathcal N(0.5,16)$. The mean lies just to the right of zero. A single EKF uses the positive branch. For either positive report in our experiment, the corrected position stays positive. Every IEKF iteration then sees the same derivative. It returns the same estimate as the EKF.

A GSF with just one component would do the same. To represent both branches, we split the prior **before** the report arrives. We write $x=0.5+u+e$, where $u\sim\mathcal N(0,15)$ and $e\sim\mathcal N(0,1)$ are independent. Integrating over $u$ recovers the common prior exactly.

$$
p^-(x)=\int\mathcal N(x;0.5+u,1)\,\mathcal N(u;0,15)\,du.
$$

We approximate this integral at 49 equally spaced centers. For integer $j$ from $-24$ to $24$, take

$$
m_j^-=0.5+j,\qquad P_j^-=1,\qquad
w_j^-=\frac{\exp(-j^2/30)}{\sum_{a=-24}^{24}\exp(-a^2/30)}.
$$

All centers lie away from zero. This finite sum approximates the original Gaussian. The prior density error is about $6.0\times10^{-9}$ in the total variation distance defined in Section 7.8. We use the same split for both reports.

**A remaining difficulty.** A component centered at $+0.5$ m has some mass on the negative side. Its EKF applies the positive slope to that entire component. When a report favors positions close to zero, this choice can distort the density near the origin.

## 7.7 Mixture reduction

The linear recursion above keeps the number of components fixed. Other models can increase it. For example, combining $M$ prior components with $L$ independent Gaussian noise components can produce $ML$ terms in a single prediction. Repeated splitting can also increase the cost.

**Pruning** removes components with very small weights. We record the discarded mass and renormalize the survivors. A weak explanation today may fit a future report well. Pruning permanently removes that possibility from the current mixture.

**Merging** replaces two components by one. Denote their combined weight by $w=w_i+w_j$. Set $a=w_i/w$ and $b=w_j/w$. Apply Section 7.2 to this pair.

$$
\begin{aligned}
m_{ij} &= a m_i+b m_j,\\
P_{ij} &= a P_i+b P_j+ab(m_i-m_j)^2.
\end{aligned}
$$

The last term preserves the spread between the means. The merge preserves the first two moments of the whole mixture. Two peaks can still become one.

### Which pair should we merge?

We use the scalar form of [Runnalls (2007), equation (21)](https://www.cs.kent.ac.uk/pubs/2007/2797/content.pdf#page=5). For positive variances, the score is

$$
B(i,j)=\tfrac12\left[
w_i\log\frac{P_{ij}}{P_i}+w_j\log\frac{P_{ij}}{P_j}
\right].
$$

This score bounds the Kullback–Leibler divergence from the current mixture to the mixture after **one** merge. The logarithms are natural. We use the current mixture weights $w_i,w_j$ in the score, and the pair fractions $a,b$ in the moment calculation.

The [reduction code](../examples/ch07_reduce.m) chooses the smallest score. It accepts the pair if $B(i,j)\leq\tau$, then recomputes the scores. It stops when no pair qualifies or only one component remains. The threshold $\tau$ is our stopping rule. It gives no guarantee on the final total variation distance.

For clarity, the code checks every pair after a merge. With $M$ starting components, one search examines $M(M-1)/2$ pairs. Merging down to one component this way takes $O(M^3)$ work. We measure that cost separately from evaluating the smaller mixture.

## 7.8 MATLAB experiments and limitations

Run the [lab](../examples/ch07_gaussian_sum_filter.m) from the repository root. All three experiments are deterministic. They use a single report at a time, with no simulated trajectory or random seed.

~~~matlab
addpath('examples')
[lab, figures] = ch07_gaussian_sum_filter();
disp(lab.linear.summary)
disp(lab.range(1).summary)
disp(lab.range(2).summary)
disp(lab.reduction.summary)
~~~

### Experiment 1. Match the moments before the update

Check `lab.linear.summary` against Section 7.5. The posterior means differ by about 1.66 m even though the observation is linear. The difference comes entirely from replacing the prior mixture by a Gaussian **before** observing $z$. Matching the moments after the update would preserve the mixture's posterior mean and variance for this scan.

### Experiment 2. Recover both sides of the sensor

For each range report, compute an independent posterior on a grid. At each position we multiply the original Gaussian prior by the likelihood of the actual sensor.

$$
p_{\mathrm{grid}}(x\mid z)\propto
\mathcal N(x;0.5,16)\exp\left[-\frac{(z-|x|)^2}{2(0.25)}\right].
$$

We normalize by trapezoidal integration on $[-32,32]$ m with spacing 0.002 m. We compare the entire density using **total variation distance** (TV).

$$
D_{\mathrm{TV}}(p,q)=\tfrac12\int |p(x)-q(x)|\,dx.
$$

This distance ranges from zero for identical densities to one for distributions with disjoint support. The tables report numerical integrals. The [tests](../tests/test_ch07_gaussian_sum_filter.m) halve the grid spacing and independently integrate the two linear branches over their own half-lines to check the probability on the left.

| Report | Method | Probability of $x<0$ | Mean (m) | TV from grid |
| ---: | --- | ---: | ---: | ---: |
| 5 m | Grid | 42.37% | 0.7592 | 0 |
| 5 m | EKF | <0.01% | 4.9308 | 0.42368 |
| 5 m | IEKF | <0.01% | 4.9308 | 0.42368 |
| 5 m | GSF | 42.37% | 0.7592 | 0.00000319 |
| 0.5 m | Grid | 49.01% | 0.0175 | 0 |
| 0.5 m | EKF | 15.68% | 0.5000 | 0.34516 |
| 0.5 m | IEKF | 15.68% | 0.5000 | 0.34516 |
| 0.5 m | GSF | 48.47% | 0.0249 | 0.03555 |

![The grid and Gaussian sum agree at both peaks for a 5 m report. For a 0.5 m report, the Gaussian sum fills in part of the dip at zero.](../assets/ch07-range.png)

*Figure 7.2. Circles sample the grid reference. The EKF and IEKF curves coincide. The two panels use different position scales.*

At 5 m, the grid assigns 42.37% probability to the left half-line. The single Gaussian effectively loses that possibility. The GSF recovers both peaks. Its mean near 0.76 m falls in the low-density region between them. Reporting the mean alone would hide the main result.

At 0.5 m, more probability lies near the change of slope at zero. The mixture still captures much of the uncertainty about the sign, but the dip at the origin is too shallow. A good approximation of the prior alone cannot guarantee an accurate nonlinear update.

### Experiment 3. How many components can we remove?

Start from the 49-component GSF posterior for the 5 m report. First discard weights below $10^{-8}$. This removes 27 components with a combined probability of about $4.75\times10^{-10}$. Each row below starts from the original posterior and repeats that same pruning step.

We now measure TV against the **unreduced GSF**, so the comparison isolates the effect of reduction. We integrate on $[-40,40]$ m with spacing 0.002 m to include the tails of the broadest merged Gaussian.

~~~matlab
fullPosterior = lab.range(1).gsf;
[reduced, details] = ch07_reduce(fullPosterior, 1e-8, 0.05);
disp([reduced.w; reduced.m; reduced.P])
disp(details.removedMass)
disp(details.mergeCosts)
~~~

| Maximum pair score (nats) | Components | TV from original sum | Reduction (µs) | Density evaluation (µs) |
| ---: | ---: | ---: | ---: | ---: |
| Unreduced | 49 | 0 | — | 206.1 |
| 0 | 22 | $4.06\times10^{-10}$ | 77.4 | 133.7 |
| 0.00001 | 18 | $1.39\times10^{-7}$ | 297.6 | 118.6 |
| 0.001 | 10 | 0.000171 | 532.0 | 86.8 |
| 0.01 | 6 | 0.001343 | 710.3 | 69.2 |
| 0.05 | 2 | $3.66\times10^{-6}$ | 779.5 | 67.9 |
| 3 | 1 | 0.760690 | 865.4 | 11.6 |

![Two merged Gaussians preserve both peaks. One broad Gaussian places its peak between them. The error falls from six components to two, then rises sharply at one.](../assets/ch07-reduction.png)

*Figure 7.3. The right panel shows the six threshold settings in table order. Each tick labels the resulting component count. The vertical axis is logarithmic.*

**Why can two components beat six?** Each side of this particular posterior is nearly Gaussian. At the two-component setting, one Gaussian fits the whole left peak and the other fits the right peak. Intermediate merges can distort parts of a peak. The greedy score bounds the effect of each individual merge. TV relative to the starting density need not increase at every step.

The last merge combines the two sides. It preserves the mean and variance of the pruned mixture, yet the density changes sharply. The two-component result works well for this sensor and report. A different posterior may need many more components.

### Measure the cost on your machine

~~~matlab
[timing, samples_us] = ch07_benchmark();
disp(timing)
~~~

The [benchmark](../examples/ch07_benchmark.m) times two operations separately. The first reduces the full sum once. The second evaluates a saved density at 1,001 positions from −10 m to 10 m. We warm up each configuration with 20 calls. We rotate the order over seven passes and report the median time per call. Each pass averages 100 calls.

The table shows one run on an AMD Ryzen 5 5600H with MATLAB R2023b. Reducing to two components took about 780 µs. Each subsequent density evaluation saved about 138 µs. On that run it took about six evaluations to recover the reduction cost. This estimate applies to the stated grid and hardware. A live tracker may spend its time on different operations.

<details>
<summary>Export all figures and run the tests</summary>

~~~matlab
addpath('examples')
ch07_gaussian_sum_filter('figures')
checks = runtests('tests/test_ch07_gaussian_sum_filter.m');
assertSuccess(checks)
~~~

The tests also check unequal component variances, log weights under numerical underflow, prediction without a report and moment preservation after merging.

</details>

**What carries over to multi-object tracking?** A Gaussian sum can represent several possible states of one cyclist. To track two cyclists, we also need to reason about which report belongs to which rider. Counting peaks cannot answer that question.

**Next question.** When either of two reports could belong to one track, how should we weigh those alternatives?

[Previous · The Iterated Extended Kalman Filter](06-the-iterated-extended-kalman-filter.md) · [Next · The Probabilistic Data Association Filter](08-the-probabilistic-data-association-filter.md) · [Back to the guide](../README.md) · [Study resources](../resources/README.md)
