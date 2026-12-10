# Chapter 13. The Probability Hypothesis Density Filter

We derive the probability hypothesis density (PHD) filter for a changing population. We show how to estimate the number of riders on any stretch of a route, even when new riders have no track yet. A two-cell example follows one report through the update. Two MATLAB experiments explore what an empty scan tells us and what happens when the model omits an entrance.

[![The PHD filter predicts intensity from surviving and new riders, then adds the contributions from missed riders and individual reports.](../assets/diagrams/ch13-probability-hypothesis-density-filter.png)](../assets/diagrams/ch13-probability-hypothesis-density-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch13-probability-hypothesis-density-filter.pdf) · [One scan in MATLAB](../examples/ch13_phd_step.m) · [Run the experiments](../examples/ch13_phd.m) · [Three experiment figures (PDF)](../assets/ch13-phd.pdf)

## 13.1 What does an intensity measure?

In [Chapter 12](12-joint-integrated-probabilistic-data-association.md), we started with two candidate tracks. Their existence probabilities told us how many of those candidates we expected to be present. A rider entering through a side gate may have no candidate yet. The PHD filter lets us describe where new riders may appear and estimate how many riders occupy each region.

Let $X_k$ be the random finite set of rider states at scan $k$. Let $Z_{1:k}$ denote all report sets through that scan. The count in a region $B$ is $N_k(B)=\sum_{x\in X_k}\mathbf{1}_B(x)$, where the indicator is one when $x$ lies in $B$. The **intensity** $D_k$ is defined by

$$
\int_B D_k(x)\,dx
= \mathrm{E}\!\left[N_k(B)\mid Z_{1:k}\right].
$$

On a one-dimensional route, a position intensity has units of riders per metre. Its integral over 10 metres might be 1.7 riders. This is an expected count and can exceed one. Integrating over the whole route gives the expected total count. The intensity alone does not tell us the probability of exactly two riders or which rider crossed the finish line. Mahler derived the PHD recursion using this first moment of a random finite set. [R. P. S. Mahler, *IEEE Transactions on Aerospace and Electronic Systems*, 39(4), 1152–1178, 2003](https://doi.org/10.1109/TAES.2003.1261119)

## 13.2 Predict survivors and births

A rider at state $\xi$ survives to the next scan with probability $p_S(\xi)$. Given survival, the new state has transition density $f_k(x\mid\xi)$. New riders enter independently with birth intensity $\gamma_k(x)$. In this chapter births follow a Poisson process, and existing riders do not generate other riders.

$$
D_k^-(x)=\gamma_k(x)
+\int f_k(x\mid\xi)\,p_S(\xi)\,D_{k-1}^+(\xi)\,d\xi .
$$

Here $-$ denotes the prediction and $+$ the update after observing the scan. To predict the total count, integrate this equation over $x$. The transition density integrates to one for every surviving rider. The result is the expected number of births plus the expected number of survivors. This prediction of the first moment holds for any previous count distribution under the stated motion and birth model.

## 13.3 Update with one contribution per report

Each rider generates at most one report per scan. A rider at $x$ is detected with probability $p_D(x)$. Given detection, its report has density $g_k(z\mid x)$. Riders are detected independently. Clutter is an independent Poisson process with known intensity $\kappa_k(z)$.

For this update, assume the predicted population is a Poisson point process. Define three quantities for a report at $z$.

$$
a_z(x)=p_D(x)\,g_k(z\mid x)\,D_k^-(x),\qquad
q(z)=\int a_z(x)\,dx,\qquad
\mu(z)=\kappa_k(z)+q(z).
$$

The total predicted report intensity is $\mu(z)$. The fraction $q(z)/\mu(z)$ is the probability that the report came from a rider. Given a rider origin and $q(z)>0$, the source state has density $a_z(x)/q(z)$. Multiplying these factors gives $a_z(x)/\mu(z)$, the intensity contributed by this report. Add one such term per report to the intensity of undetected riders.

$$
D_k^+(x)
=(1-p_D(x))D_k^-(x)
+\sum_{z\in Z_k}\frac{a_z(x)}{\mu(z)} .
$$

Integrating the update gives a useful check. The updated expected count equals the expected number of missed riders plus the sum of the rider-origin probabilities of all reports. Assigning a probability of one to every report would count clutter as riders.

This is the exact one-scan posterior intensity for a Poisson prediction under these sensor assumptions. The posterior population is generally no longer Poisson. The recursive PHD filter keeps its intensity and uses the Poisson assumption for the next measurement update. Vo and Ma state the assumptions and give the recursion in equations (15)–(16). [B.-N. Vo and W.-K. Ma, *IEEE Transactions on Signal Processing*, 54(11), 4091–4104, 2006](https://doi.org/10.1109/TSP.2006.881190) · [Author manuscript](https://eews1.ee.cuhk.edu.hk/~wkma/publications/gmphd_2col.pdf)

### From the equations to MATLAB

Divide the route into cells. Store $d_i=\int_{\mathcal C_i}D(x)\,dx$, the expected number of riders in cell $i$. Let $T_{ij}$ be the probability of moving from cell $j$ to cell $i$ given survival. Let $G_{bi}$ be the probability that a detected rider in cell $i$ produces a report in sensor bin $b$. Each column of either matrix sums to one. Write $y_b$ for the number of reports in bin $b$ and $\kappa_b$ for its expected clutter count per scan.

$$
\begin{aligned}
d_i^- &= \gamma_i+\sum_j T_{ij}\,p_{S,j}\,d_j,\\
a_{bi} &= G_{bi}\,p_{D,i}\,d_i^-,\qquad
\mu_b=\kappa_b+\sum_i a_{bi},\\
d_i^+ &= (1-p_{D,i})d_i^-+
\sum_{b:\,y_b>0} y_b\,\frac{a_{bi}}{\mu_b}.
\end{aligned}
$$

Two distinct reports can fall in the same bin. Keeping their multiplicity lets both contribute to the update. An occupied bin with $\mu_b=0$ is impossible under the model. The [MATLAB update](../examples/ch13_phd_step.m) flags this case.

## 13.4 Update two cells by hand

The left and right cells start with expected counts of 1 and 0.25. Each rider survives with probability 0.8. Of the left-cell survivors, 75% stay and 25% move right. Right-cell survivors stay there. The expected survivor counts are therefore 0.60 and 0.40. Add birth masses of 0.40 and 0.10 to obtain predicted counts of **1.00 and 0.50**.

Suppose each rider is detected with probability 0.8. A detected rider reports in its own bin with probability 0.75 and in the other bin with probability 0.25. The expected clutter counts are 0.10 on the left and 0.20 on the right. We receive one report in the left bin and none on the right.

The left report has three possible origins. A left rider contributes $1.00\times0.8\times0.75=0.60$ to the predicted report rate. A right rider contributes $0.50\times0.8\times0.25=0.10$. Clutter contributes 0.10. Dividing each by their sum, 0.80, gives probabilities of **0.750, 0.125 and 0.125**. Only the first two contribute to the rider count.

| State cell | Predicted | Missed | From one left report | Updated, one report | Updated, two left reports |
| --- | ---: | ---: | ---: | ---: | ---: |
| Left | 1.000 | 0.200 | 0.750 | 0.950 | 1.700 |
| Right | 0.500 | 0.100 | 0.125 | 0.225 | 0.350 |

With one report, the total is $0.300+0.875=1.175$ expected riders. If the same scan instead contains two distinct left reports, the total is $0.300+2(0.875)=2.050$. The left cell alone then carries 1.700 expected riders.

![The two-report update raises the left-cell estimate to 1.7 riders. A separate panel splits one report among its three possible origins.](../assets/ch13-cell-mass.png)

*Figure 13.1. The left panel shows expected counts. The right panel shows source probabilities for a single report. Only the probabilities in the right panel must sum to one.*

~~~matlab
addpath('examples')
h = ch13_phd_hand();
disp([h.info.predicted, h.info.missed, h.info.fromReports, h.mass, h.twoReports])
~~~

## 13.5 What does an empty scan say about the count?

Consider three populations on the same route. One has exactly one rider. Another has zero or two riders with equal probability. The third has a Poisson count with mean one. For all three, draw rider positions independently from the same spatial density given the count. The three prior intensities are identical.

For a single scan, set survival to one, turn off births and clutter, and use a constant detection probability $p_D$. Write $m=1-p_D$. If $n$ riders are present, all are missed with probability $m^n$. Bayes' rule therefore gives

$$
\Pr(N=n\mid Z=\emptyset)
=\frac{m^n\,\Pr(N=n)}{\sum_{j\geq 0}m^j\,\Pr(N=j)}.
$$

At $p_D=0.8$, the exactly-one population still has one rider after an empty scan. For the zero-or-two population, the posterior odds of two riders against zero are $0.2^2$ to one. Its mean is $2m^2/(1+m^2)=1/13$, about 0.077. The Poisson population has posterior mean $m=0.2$, just as the missed-rider term predicts. The same prior intensity and the same observation led to three different exact posterior means. This is where the assumed count law matters.

![Three prior count distributions all have mean one. Their exact expected counts after an empty scan separate as the detection probability increases.](../assets/ch13-count-priors.png)

*Figure 13.2. The last bar contains all counts of five or more. The detection probabilities stay below one so that an empty scan is possible for every prior.*

## 13.6 Open a second entrance

The MATLAB experiment starts with an empty 120 m route split into twelve 10 m cells. We generate 300 independent rides of 24 scans each, using seed 2003. At every scan, cell 1 receives a Poisson number of new riders with mean 0.35. A side entrance at cell 8 also admits a mean of 0.80 riders per scan during scans 5–10.

A rider survives with probability 0.97 in cells 1–11 and 0.35 in the last cell. A survivor stays with probability 0.30 or moves one cell forward with probability 0.70. At the route end, survivors stay in the final cell. Detection probability is 0.80. Of the detected reports, 80% fall in the correct bin and 10% in each neighboring bin. At an end cell the out-of-route share stays in the end bin. Each bin also receives independent Poisson clutter with mean 0.08 per scan.

We run two filters on exactly the same unlabelled report counts. One knows both entrance rates and the opening schedule. The other omits the side entrance. Neither sees the realized births or true rider counts. Both use the same motion, detection and clutter models.

| Birth model | Whole-route count RMSE | Downstream count RMSE | Downstream count bias |
| --- | ---: | ---: | ---: |
| Both entrances | 1.091 | 0.868 | +0.006 |
| Main entrance only | 1.924 | 3.023 | -2.396 |

All entries are in riders. The whole-route root mean square error (RMSE) uses all 7,200 trial-scans. The downstream scores use cells 8–12 during the six open scans, or 1,800 trial-scans. For RMSE we square each trial's count error before averaging. Bias is the mean estimate minus the mean true count.

![A heatmap shows expected riders moving down the route. Count estimates with both entrances follow the true mean as the side entrance opens.](../assets/ch13-route-intensity.png)

*Figure 13.3. Left, mean updated cell counts with both entrances. The white outline marks the open side entrance. Right, mean whole-route counts across the same 300 rides. Shading marks scans 5–10.*

At scan 5 the true downstream count averages 0.757 riders. The two-entrance estimate averages 0.773. The model with only the main entrance assigns exactly zero there. Its first possible rider enters cell 1 at scan 1 and cannot reach cell 8 before scan 8. The update multiplies the predicted intensity by a report-dependent factor. Where that intensity is zero, a report cannot create a rider. This explains the early undercount and why the birth model matters.

~~~matlab
addpath('examples')
lab = ch13_phd();
disp(lab.route.summary)
~~~

<details>
<summary>Export the figures and check the update</summary>

~~~matlab
ch13_phd_figures(lab, "figures");
checks = runtests('tests/test_ch13_phd.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch13_phd.m) independently enumerate two-cell Poisson populations and the ways they can generate a scan. They compare the resulting posterior cell means with the filter update. Other checks cover repeated reports, impossible observations and the side entrance.

</details>

**Next question.** How can we represent an intensity over continuous position and velocity without dividing every axis into fine cells?

[Previous · Joint Integrated Probabilistic Data Association](12-joint-integrated-probabilistic-data-association.md) · [Next · The Gaussian Mixture PHD Filter](14-the-gaussian-mixture-phd-filter.md) · [Back to the guide](../README.md)
