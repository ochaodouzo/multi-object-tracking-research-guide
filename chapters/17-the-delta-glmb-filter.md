# Chapter 17. The Delta-GLMB Filter

The delta-generalized labeled multi-Bernoulli (δ-GLMB) filter keeps several explanations for which riders are present and which reports they generated. We derive the weight of each explanation and the state estimate for each rider within it. A two-scan example shows how later reports can reverse an earlier assignment. MATLAB experiments measure what we lose when we keep only the leading hypotheses.

[![The delta-GLMB recursion predicts sets of surviving and newborn labels, extends each history by an exclusive assignment, and updates its weight and conditional label states.](../assets/diagrams/ch17-delta-glmb-filter.png)](../assets/diagrams/ch17-delta-glmb-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch17-delta-glmb-filter.pdf) · [One scan in MATLAB](../examples/ch17_glmb_step.m) · [Run the experiments](../examples/ch17_glmb.m) · [Three experiment figures (PDF)](../assets/ch17-glmb.pdf)

## 17.1 What does a label add?

In [Chapter 16](16-the-multi-bernoulli-filter.md), component indices referred to possible riders at the current scan. Now give each candidate a permanent label $\ell$. For example, $(k,i)$ can identify the $i$th possible arrival at scan $k$. A surviving rider keeps that label. The sensor still reports anonymous detections.

A labeled state $(x,\ell)$ pairs a physical state with a label. Let $\mathbf X$ be a set of such pairs and $\mathcal L(\mathbf X)$ its set of labels. The indicator $\Delta(\mathbf X)$ equals one when every element has a distinct label. Two riders can occupy the same road cell. They must have different labels.

A **hypothesis** $h=(I_h,\xi_h)$ gives the current set of live labels $I_h$ and an association history $\xi_h$. It has a probability $w_h$ and a state density $p_{h,\ell}$ for each live label. Within a hypothesis, these densities factor. Across hypotheses, the label states can depend strongly on one another. The δ-GLMB density records that distinction.

$$
\pi(\mathbf X)=\Delta(\mathbf X)\sum_h
w_h\,\delta_{I_h}\bigl(\mathcal L(\mathbf X)\bigr)
\prod_{(x,\ell)\in\mathbf X}p_{h,\ell}(x),
\qquad \sum_h w_h=1 .
$$

The delta here tests **set equality**. A hypothesis contributes only when its label set matches the one in $\mathbf X$. To find the probability of two riders, add the weights with $|I_h|=2$. To find the probability that A is present, add the weights with $\mathrm A\in I_h$. The same principle gives the probability of a past assignment by summing its descendants.

Vo and Vo presented a labeled conjugate prior in 2011 and developed the theory in their 2013 journal paper. Under their motion and observation models, exact prediction and Bayes update stay in the family. Vo, Vo and Phung described a practical δ-GLMB implementation in 2014. [Vo and Vo, ISSNIP 2011](https://ba-ngu.vo-au.com/vo/VV_ISSNIP11.pdf) · [Vo and Vo, *IEEE Transactions on Signal Processing*, 61(13), 3460–3475, 2013](https://doi.org/10.1109/TSP.2013.2259822) · [Vo, Vo and Phung, *IEEE Transactions on Signal Processing*, 62(24), 6554–6567, 2014](https://doi.org/10.1109/TSP.2014.2364014)

Readers of [Chapter 9 on multiple hypothesis tracking](09-multiple-hypothesis-tracking.md) will recognize the competing association histories. Here their weights also give probabilities for different sets of live labels.

## 17.2 Predict which labels survive and which appear

Start from a parent hypothesis $a$. A live label $\ell$ survives with probability $s_\ell$ averaged over its current position. Conditional on survival, move its state through the transition matrix $T_\ell$. For finite cells,

$$
s_\ell=\sum_x p_{a,\ell}(x)p_S(x),\qquad
p_\ell^-(x')=\frac{\sum_x T_\ell(x'|x)p_S(x)p_{a,\ell}(x)}{s_\ell}.
$$

When $s_\ell=0$, there is no survivor branch for that label. Let $J$ be the subset that survives. Independent survival gives its probability $q_S(J)$. Suppose each new label in the birth catalogue $\mathbb B_k$ arrives independently with probability $r_{B,\ell}$. The probability of a particular birth set $B$ is $q_B(B)$.

$$
\begin{aligned}
q_S(J)&=\prod_{\ell\in J}s_\ell
         \prod_{\ell\in I_a\setminus J}(1-s_\ell),\\
q_B(B)&=\prod_{\ell\in B}r_{B,\ell}
         \prod_{\ell\in\mathbb B_k\setminus B}(1-r_{B,\ell}).
\end{aligned}
$$

The predicted child has live set $I=J\cup B$ and weight $w_h^-=w_a q_S(J)q_B(B)$. Each newborn starts with its own birth density. New birth labels are disjoint from all earlier labels. A rider who leaves therefore cannot return under an old label through the birth step. [Vo, Vo and Phung, Proposition 4 and Section V](https://ba-ngu.vo-au.com/vo/VVP_GLMB_TSP14.pdf#page=4)

## 17.3 Give each feasible assignment a weight

Index the reports in this scan as $z_1,\ldots,z_m$. A map $\theta$ assigns each live label either a report index or zero for a miss. Positive indices must be unique. Several riders may be missed. Every unused report must come from clutter.

Let $p_D(x)$ be the probability of detecting a rider in cell $x$, and let $g(z_j|x)$ be its report-bin probability given detection. Define the local likelihood and its average under the predicted density.

$$
\psi_0(x)=1-p_D(x),\qquad
\psi_j(x)=p_D(x)g(z_j|x)\quad(j>0),\qquad
\eta_{\ell j}=\sum_x p_{h,\ell}^-(x)\psi_j(x).
$$

Write $U_\theta$ for the unused report indices and $\kappa(z_j)$ for the Poisson clutter mean in that bin. The unnormalized child weight combines the parent weight, the label evidences and the clutter factors. Normalize over **all** children of **all** predicted hypotheses.

$$
\widetilde w_{h,\theta}
=w_h^-\prod_{\ell\in I}\eta_{\ell,\theta(\ell)}
       \prod_{j\in U_\theta}\kappa(z_j),\qquad
w_{h,\theta}^+=\frac{\widetilde w_{h,\theta}}
{\sum_{a,\nu}\widetilde w_{a,\nu}} .
$$

Append $\theta$ to the history. In that child, label $\ell$ has the following updated state for $j=\theta(\ell)$.

$$
p_{h,\ell}^{\theta}(x)=\frac{p^-_{h,\ell}(x)\psi_j(x)}{\eta_{\ell j}}.
$$

A zero-evidence choice produces no child. The published formula divides assigned-report likelihoods by their clutter intensities. The unused-report form above gives the same normalized weights for positive intensities and also handles clutter-free bins. The code keeps individual report indices even when two lie in the same bin. For an *absolute* bin-count likelihood, it includes the common factor $\exp(-\sum_b\kappa_b)/\prod_b n_b!$, where $n_b$ is the number of reports in bin $b$. [Vo, Vo and Phung, Proposition 3, equations (13)–(16)](https://ba-ngu.vo-au.com/vo/VVP_GLMB_TSP14.pdf#page=4)

## 17.4 Work through two scans by hand

Both riders are present, detection is perfect, and there is no clutter. At the first scan their positions are independent. A starts in the left cell with probability $3/5$, and B with probability $2/5$. The sensor returns one left report and one right report, with no location error. Only two assignments survive.

| First-scan history | Weight before normalization | Probability after scan 1 |
| --- | ---: | ---: |
| A took left, B took right | $(3/5)(3/5)=9/25$ | $9/13$ |
| A took right, B took left | $(2/5)(2/5)=4/25$ | $4/13$ |

The reports establish that the riders occupy **different** cells. If we keep only the two marginal location distributions and multiply them, the product assigns $2(9/13)(4/13)=72/169$ probability to both riders occupying the same cell. The joint posterior assigns zero.

Now suppose earlier observations gave us different motion models for A and B. The table shows their probabilities of moving to the **left cell** by the second scan. The complementary probabilities lead to the right cell.

| Label | Starting left | Starting right |
| --- | ---: | ---: |
| A | $1/4$ | $3/4$ |
| B | $1$ | $1/2$ |

The second scan contains **two left reports**. The detector resolves both returns even when they fall in the same reporting cell. Given the first history, this scan has likelihood $(1/4)(1/2)=1/8$. Given the second history, it has likelihood $(3/4)(1)=3/4$. Multiply the previous probabilities by these likelihoods.

$$
P(\mathrm{A\ took\ right\ at\ scan\ 1}\mid Z_1,Z_2)
=\frac{(4/13)(3/4)}{(9/13)(1/8)+(4/13)(3/4)}
=\frac{8}{11}.
$$

Both riders are now in the left cell with probability one. Which rider supplied the **earlier** right report is still uncertain. The two left returns can exchange indices at scan 2. Summing both descendants of each first-scan history gives the probabilities above. Keeping only the leader at scan 1 would discard the history that later carries $8/11$ of the probability.

![Joint and marginal-product probabilities for four cell pairs, followed by the change in the probability of A taking each first-scan report.](../assets/ch17-label-dependence.png)

*Figure 17.1. The left panel fixes the time at scan 1. The right panel fixes the question about scan 1 and varies how much evidence is available to answer it.*

## 17.5 When can later reports distinguish identities?

In the hand example, the second scan favors the initially weaker history by a likelihood ratio of six. That information comes from the motion models. To see its effect, start both labels with the same transition matrix $T_0$, with both destination cells equally likely. Then vary $\alpha$ from zero to one using $T_\ell(\alpha)=(1-\alpha)T_0+\alpha T_\ell^{\rm hand}$.

At zero, the two histories predict the same probability of two left reports. The posterior probability of the earlier right assignment stays at $4/13$. At one, it rises to $8/11$. A filter that discarded this assignment after the first scan gives it probability zero throughout.

![Likelihood of the second scan under each first-scan assignment and posterior probability of the initially weaker assignment as motion differences increase.](../assets/ch17-delayed-evidence.png)

*Figure 17.2. The dotted line is the probability after scan 1. A label lets us ask the same question later. Distinguishing its answers requires observations that the competing histories predict differently.*

## 17.6 Measure the cost of discarding histories

We simulate 120 independent four-scan rides with private seed 2013. A may enter at scan 1 with probability $0.88$. B may enter at scan 2 with probability $0.72$. Riders can leave or go undetected. Clutter adds $0.19$ reports per scan on average. All three runs for each ride receive the same anonymous reports. We compare full enumeration with retaining the globally heaviest five children or just one after each scan.

An independent reference keeps a $3\times3$ table. Each rider's state is absent, left or right. We propagate this table directly and reuse [the Chapter 16 scan likelihood](../examples/ch16_exact_two.m). The reference sums over assignments without storing histories. On all 480 scans, the largest total variation distance between this table and the full δ-GLMB joint state law was below $10^{-13}$.

Total variation (TV) is half the sum of the absolute probability differences. We calculate it once for the count law and once for the nine labeled outcomes. The joint Brier score is $\sum_s(\hat P(s)-\mathbf 1_{\{s=s_{\rm true}\}})^2$. It compares the forecast to the simulated outcome. Smaller values indicate better scores.

| Histories kept after a scan | Mean number kept | Mean count TV | Mean labeled joint TV | Joint Brier score |
| --- | ---: | ---: | ---: | ---: |
| All histories | 289.56 | 0.000 | 0.000 | 0.558 |
| Top 5 | 4.47 | 0.052 | 0.087 | 0.561 |
| Top 1 | 1.00 | 0.266 | 0.409 | 0.806 |

These averages cover all four scans. By scan 4 the full filter retained about 974 histories per ride. On this route a five-history budget preserved more information than an early commitment to one. Comparing count TV with joint TV shows how much error a count-only comparison can hide. The code also returns the probability mass discarded at each scan, conditional on the parents retained so far. Later data can make a discarded explanation more plausible.

![Mean error in labeled state probabilities and mean number of retained histories at each of four scans.](../assets/ch17-history-budget.png)

*Figure 17.3. The right panel uses a logarithmic axis. The teaching code scores every feasible child before applying the cap. Ranked-assignment implementations can avoid enumerating most children.* [Vo, Vo and Phung, Sections III–V](https://ba-ngu.vo-au.com/vo/VVP_GLMB_TSP14.pdf#page=4)

~~~matlab
addpath('examples')
lab = ch17_glmb();
disp(lab.hand.historyMass)   % Rows: A took left or right at scan 1
disp(lab.study.summary)
~~~

<details>
<summary>Inspect the label states and reproduce the figures</summary>

~~~matlab
joint = ch17_label_pair(lab.hand.first, [1,2]);
disp(joint)                  % A in rows, B in columns: absent, left, right
ch17_glmb_figures(lab, "figures");
assertSuccess(runtests('tests/test_ch17_glmb.m'))
~~~

The examples use base MATLAB. In a history column, $-1$ denotes an absent label, zero a miss, and a positive index a report in that scan. Each hypothesis stores the current conditional state and its assignment history. Reconstructing a past continuous-state trajectory would also require past states or a smoother. The [tests](../tests/test_ch17_glmb.m) check label births and deaths, repeated report bins, report reorderings, the scan evidence and the exact two-scan probabilities.

</details>

**Next question.** How much of this joint posterior can we keep if we store only one existence probability and one state distribution per label?

[Previous · The Multi-Bernoulli Filter](16-the-multi-bernoulli-filter.md) · [Next · The Labeled Multi-Bernoulli Filter](18-the-labeled-multi-bernoulli-filter.md) · [Back to the guide](../README.md)
