# Chapter 18. The Labeled Multi-Bernoulli Filter

The labeled multi-Bernoulli (LMB) filter summarizes a joint tracking posterior with one existence probability and one state distribution per label. We derive the prediction, the joint measurement update, and the step that turns the update back into an LMB. A hand calculation shows how this step can preserve the expected number of riders while changing the probability of every possible count. MATLAB experiments trace the effect into the next scan.

[![The LMB filter predicts independent labeled Bernoullis, scores exclusive assignments for the current scan, and sums those events to recover one existence probability and one conditional state per label.](../assets/diagrams/ch18-labeled-multi-bernoulli-filter.png)](../assets/diagrams/ch18-labeled-multi-bernoulli-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch18-labeled-multi-bernoulli-filter.pdf) · [One scan in MATLAB](../examples/ch18_lmb_step.m) · [Run the experiments](../examples/ch18_lmb.m) · [Three experiment figures (PDF)](../assets/ch18-lmb.pdf)

## 18.1 What do we carry from one scan to the next?

The [δ-GLMB filter in Chapter 17](17-the-delta-glmb-filter.md) kept a weight for each combination of live labels and association history. Several histories could place A in the left cell. To answer a question about A alone, we added their contributions. The LMB filter keeps the result of that sum for every label.

Write $r_\ell$ for the probability that label $\ell$ is present and $p_\ell(x)$ for its state density given presence. In our finite-cell model, the complete distribution of one label is

$$
P(Y_\ell=\varnothing)=1-r_\ell,\qquad
P(Y_\ell=x)=r_\ell p_\ell(x).
$$

An LMB treats these label variables as independent. It gives a live label set $I$ probability $w(I)$, and its count generating function is $G(t)$.

$$
w(I)=\prod_{\ell\in I}r_\ell\prod_{\ell\notin I}(1-r_\ell),
\qquad
G(t)=\prod_\ell(1-r_\ell+r_\ell t).
$$

The coefficient of $t^n$ is the probability of $n$ riders. The expected count is $\sum_\ell r_\ell$. As in [Chapter 16](16-the-multi-bernoulli-filter.md), a Bernoulli component can carry a multimodal state density. Here its label stays with the rider across scans. The measurement update also uses a joint assignment before applying independence again.

Reuter, Vo, Vo and Dietmayer derived the LMB filter in 2014 using the labeled conjugate family developed by Vo and Vo. The original paper also describes grouping tracks and measurements to reduce the size of the association problem. Our small examples enumerate all feasible events so we can isolate the effect of the LMB approximation. [Reuter et al., *The Labeled Multi-Bernoulli Filter*, IEEE Transactions on Signal Processing, 62(12), 3246–3260, 2014](https://doi.org/10.1109/TSP.2014.2323064) · [Vo and Vo, *Labeled Random Finite Sets and Multi-Object Conjugate Priors*, 2013](https://doi.org/10.1109/TSP.2013.2259822)

## 18.2 Predict each labeled Bernoulli

A rider in cell $x$ survives with probability $p_S(x)$. Given survival, it moves from $x$ to $x'$ with probability $T_\ell(x'|x)$. Average survival over the old state and transport the surviving mass.

$$
s_\ell=\sum_x p_\ell(x)p_S(x),\qquad
r_\ell^-=r_\ell s_\ell,\qquad
r_\ell^-p_\ell^-(x')=
r_\ell\sum_xT_\ell(x'|x)p_S(x)p_\ell(x).
$$

The last expression is the probability that the rider exists **and** occupies the destination cell. Its sum over destinations gives $r_\ell^-$. Dividing by that sum gives the conditional state when $r_\ell^->0$.

Append an independent Bernoulli pair for each possible arrival. A birth has a fresh label and starts in its birth distribution at this scan. Independent survival, motion and labeled Bernoulli births preserve the LMB form exactly. [Reuter et al., Proposition 2, equations (36)–(38)](https://ba-ngu.vo-au.com/vo/RVVD_LMB_TSP14.pdf#page=6)

## 18.3 Update jointly, then sum by label

Suppose the scan contains $m$ reports. A hypothesis $h=(I,\theta)$ selects the live label set and an assignment. Each live label gets one report index or zero for a miss. Positive indices must be distinct. Unused reports must come from clutter. This is the same exclusivity rule as in Chapter 17.

For a miss, set $\psi_0(x)=1-p_D(x)$. For report $j$, set $\psi_j(x)=p_D(x)g(z_j|x)$, where $g$ is the report-bin probability given detection. Average these terms under each predicted label state. Let $C_\theta$ be the product of the Poisson clutter intensities for the unused reports.

$$
\eta_{\ell j}=\sum_xp_\ell^-(x)\psi_j(x),\qquad
\widetilde w_h=w^-(I)C_\theta\prod_{\ell\in I}\eta_{\ell,\theta(\ell)},
\qquad w_h=\frac{\widetilde w_h}{\sum_a\widetilde w_a}.
$$

For a live label in a positive-weight event, the conditional state is $p_{h,\ell}(x)=p_\ell^-(x)\psi_{\theta(\ell)}(x)/\eta_{\ell,\theta(\ell)}$. Together the event weights and conditional states describe the exact joint update **of the predicted LMB**. Multiplying clutter intensities for unused reports gives the same normalized weights as the paper's likelihood ratios when the intensities are positive. This form also works for a clutter-free bin. [MATLAB event scoring](../examples/private/labeledEventScores.m)

Now fix one label. Each hypothesis in which it is live contributes $w_h p_{h,\ell}(x)$ to its cell mass. Sum first, then normalize.

$$
D_\ell(x)=\sum_{h:\,\ell\in I_h}w_h p_{h,\ell}(x),\qquad
r_\ell^+=\sum_{h:\,\ell\in I_h}w_h=\sum_xD_\ell(x),\qquad
p_\ell^+(x)=\frac{D_\ell(x)}{r_\ell^+}\quad(r_\ell^+>0).
$$

The collection $D_\ell(x)$ is the **labeled first moment**. The LMB projection preserves each label's complete marginal, including absence, and hence the mean count. It then forms the product of those marginals for the next scan. The common event index that coupled the labels has been summed out. [Reuter et al., Proposition 4, equations (42)–(46)](https://ba-ngu.vo-au.com/vo/RVVD_LMB_TSP14.pdf#page=6)

## 18.4 One anonymous report, exactly one rider

A can be present only in the left cell and B only in the right. Their prior existence probabilities are $3/5$ and $1/2$, independently. Both cells map to one sensor bin. Every present rider generates one report, including when both are present. There is no clutter. We receive exactly one report. The count is certain, but the label is ambiguous.

| Feasible explanation | Prior weight | Probability after the report |
| --- | ---: | ---: |
| Only A exists | $(3/5)(1/2)=3/10$ | $3/5$ |
| Only B exists | $(2/5)(1/2)=1/5$ | $2/5$ |

The normalized weights give $r_A^+=3/5$ and $r_B^+=2/5$. The exact posterior assigns zero probability to A and B existing together. The LMB product assigns $(3/5)(2/5)=6/25$ to that event. It also assigns $(2/5)(3/5)=6/25$ to an empty road.

| Quantity | Exact update | LMB projection |
| --- | ---: | ---: |
| $P(N=0)$ | $0$ | $6/25$ |
| $P(N=1)$ | $1$ | $13/25$ |
| $P(N=2)$ | $0$ | $6/25$ |
| Expected count | $1$ | $1$ |
| Count variance | $0$ | $12/25$ |

With $E_A,E_B$ denoting the zero-or-one existence indicators, the exact covariance is $-6/25$. In the variance of $E_A+E_B$, twice this covariance cancels the two individual variances. The product sets the covariance to zero. This explains how the mean can stay fixed while the count law changes.

![Exact and projected existence probabilities coincide for both labels, while the projected count law puts probability on zero and two riders.](../assets/ch18-one-report.png)

*Figure 18.1. The left panel asks about one label at a time. The right panel asks a joint question about both labels.*

## 18.5 What does a later miss tell us about the other rider?

Both possible riders stay in place and survive. At scan 2 the sensor covers only the left cell. It would detect A with probability $d$. B is outside coverage. We receive no report.

With the exact first posterior, the two remaining explanations have weights $(3/5)(1-d)$ and $2/5$. An empty scan has probability $1-3d/5$. The updated existence probabilities are therefore

$$
P(A\mid\emptyset)=\frac{(3/5)(1-d)}{1-3d/5},\qquad
P(B\mid\emptyset)=\frac{2/5}{1-3d/5}.
$$

With the projected prior, A has the same marginal and undergoes the same update. B is independent of A and produces no reports in this scan. Its existence probability stays at $2/5$. At $d=1$, both filters rule out A. Exact Bayes then puts probability one on B because the first scan established that someone was present. The recursive LMB gives B probability $2/5$. Both priors predicted the same probability for the empty scan.

![After an empty scan covering only the left cell, exact Bayes raises the existence of the right rider while recursive LMB leaves it at two fifths.](../assets/ch18-empty-coverage.png)

*Figure 18.2. Information reaches B through its earlier dependence on A. The second panel shows the resulting difference in expected count.*

## 18.6 Separate a single projection from repeated filtering

We now allow each rider to occupy either cell. Both have a birth opportunity at scan 1, with existence probabilities $0.72$ and $0.55$. Riders can move, leave or go undetected. Both report bins are noisy. We use zero clutter in this experiment so each scan has exactly six possible bin-count patterns: empty, L, R, LL, LR and RR. There are $6^4=1296$ possible sequences over four scans. We enumerate every sequence and weight it by its probability under the [dense two-label Bayes reference](../examples/ch16_exact_two.m).

We compare two products. **Project exact at this scan** takes the marginals of the reference posterior afresh at each scan. This diagnostic has access to the exact joint law. **Recursive LMB** feeds the projected state back into its next prediction and update. Their products agree at scan 1.

The table reports errors at scan 4. Total variation (TV) is half the sum of absolute probability differences. Label TV averages the distances for A and B separately, with absence included. Joint TV compares all nine combinations of absent, left and right. The count gap is the absolute difference in posterior means, evaluated before averaging over observations.

| Method | Mean label TV | Mean count TV | Mean joint TV | Mean count gap (riders) |
| --- | ---: | ---: | ---: | ---: |
| Project exact at this scan | 0.000 | 0.174 | 0.200 | 0.000 |
| Recursive LMB | 0.072 | 0.137 | 0.191 | 0.063 |

The direct projection reproduces the label marginals and expected count at every scan. Its joint TV is slightly larger here at scan 4. Matching marginals does not minimize TV. In the recursive run, each projection matches the update made from its own prior. That prior can already differ from the reference, as the empty-scan example showed.

![Direct and recursive projection agree at scan one. Only the direct projection maintains zero error in the individual label marginals at later scans.](../assets/ch18-recursive-projection.png)

*Figure 18.3. The averages use exact sequence probabilities. The two curves in the right panel compare full joint laws, which can differ even when both individual label marginals agree.*

~~~matlab
addpath('examples')
lab = ch18_lmb();
disp([lab.hand.exactCount, lab.hand.projected.countPmf])
disp(lab.study.summary)
~~~

<details>
<summary>Reproduce the figures and inspect a scan</summary>

~~~matlab
disp(lab.hand.info.assignments)   % Rows are feasible joint events
disp(lab.hand.info.weights)
ch18_lmb_figures(lab, "figures");
assertSuccess(runtests('tests/test_ch18_lmb.m'))
~~~

The examples use base MATLAB. The [tests](../tests/test_ch18_lmb.m) also cover positive Poisson clutter, repeated report bins, certain and absent labels, staggered births, label-dependent motion and impossible scans. The exhaustive experiment is intentionally small. Its number of final observation sequences grows sixfold with each additional scan.

</details>

**Next question.** How can a filter represent riders who may already be on the road but have never generated a detection?

[Previous · The Delta-GLMB Filter](17-the-delta-glmb-filter.md) · [Next · The Poisson Multi-Bernoulli Mixture Filter](19-the-poisson-multi-bernoulli-mixture-filter.md) · [Back to the guide](../README.md)
