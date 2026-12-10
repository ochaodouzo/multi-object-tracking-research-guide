# Chapter 11. Integrated Probabilistic Data Association

We introduce integrated probabilistic data association (IPDA) for one tentative track. The filter estimates whether a rider is present and, given presence, where the rider is. We derive both updates from the same set of reports. A hand calculation shows why their probabilities have different denominators. The MATLAB experiments examine missed detections, sensor outages and false confirmations in clutter.

[![IPDA uses the likelihood ratio of the validated reports to update track existence. The same event weights update the state conditional on presence.](../assets/diagrams/ch11-integrated-probabilistic-data-association.png)](../assets/diagrams/ch11-integrated-probabilistic-data-association.pdf)

[Diagram (PDF)](../assets/diagrams/ch11-integrated-probabilistic-data-association.pdf) · [One scan in MATLAB](../examples/ch11_ipda_step.m) · [Run the experiments](../examples/ch11_ipda.m) · [Three experiment figures (PDF)](../assets/ch11-ipda.pdf)

## 11.1 What does it mean for a track to exist?

In [Chapter 10](10-the-joint-probabilistic-data-association-filter.md) we knew that both cyclists existed. Their reports had uncertain origins. Now start with one candidate track. It might describe a cyclist, or its first few points might all be clutter. Even an accurate-looking position estimate cannot by itself settle that question.

Let $E_k$ mean that the candidate corresponds to a rider still in the scene at scan $k$. We carry two quantities from one scan to the next.

| Quantity | Question it answers |
| --- | --- |
| $r_k=P(E_k\mid Z_{1:k})$ | How probable is it that the rider is present? |
| $m_k,P_k$ | Given that the rider is present, what are the mean and covariance of the state? |

Mušicki, Evans and Stanković presented IPDA at the 1992 IEEE Conference on Decision and Control. Their 1994 paper developed the recursion for data association and track existence. We use a single candidate, a two-state existence model and a known clutter intensity. [1992 conference paper](https://doi.org/10.1109/CDC.1992.370951) · [1994 journal paper, *IEEE Transactions on Automatic Control*, 39(6), 1237–1241](https://doi.org/10.1109/9.293185)

## 11.2 Predict presence and position

Suppose a rider who was present at the last scan stays with probability $p_S$. Once absent, this candidate stays absent. A new rider would need a new candidate. The law of total probability gives the predicted existence probability

$$
r^-=p_S r_{k-1}.
$$

Given survival, use the constant-velocity model from [Chapter 8](08-the-probabilistic-data-association-filter.md). In the state $[x,y,v_x,v_y]^{\mathsf T}$, the first two entries are position. $F$ advances the state by one scan, $Q$ is the process covariance, and $H$ selects the two position entries.

$$
m^-=F m_{k-1},\qquad P^-=F P_{k-1}F^{\mathsf T}+Q,\qquad
S=H P^- H^{\mathsf T}+R.
$$

Here $S$ is the predicted covariance of a position report, including the sensor noise $R$. We assume that survival and detection do not depend on the rider's position within the scene. A likely departure changes $r^-$ even when the sensor is switched off.

## 11.3 How much evidence does one scan provide?

Keep the reports in the [Chapter 8 validation gate](08-the-probabilistic-data-association-filter.md). The gate is an ellipse around $H m^-$. If the rider is detected, the predicted probability that its report falls inside is $P_G$. Let $P_D$ be the detection probability given presence. A present rider produces at most one report. Clutter is an independent Poisson point process of known, locally uniform intensity $\lambda>0$ per square meter per scan. We use only the validated set $Z_G=\{z_1,\ldots,z_m\}$.

First suppose the rider is absent. All reports are clutter. Call the likelihood of this set $L_0$. Under presence, the same set has $m+1$ possible explanations. Divide each one's likelihood by $L_0$.

| Explanation given presence | Relative likelihood | Reason |
| --- | --- | --- |
| No validated rider report | $w_0=1-P_D P_G$ | The sensor missed the rider or its report fell outside the gate. |
| Report $j$ came from the rider | $w_j=P_D \ell_j/\lambda$ | The target density replaces the clutter intensity for this point. |

Here $\ell_j=\mathcal N(z_j;H m^-,S)$ is the full predicted Gaussian density evaluated at a validated point. The two densities in $\ell_j/\lambda$ use the same area units. If you start with the Gaussian density conditional on falling in the gate, it is $\ell_j/P_G$. Multiplying by $P_D P_G$ gives $P_D\ell_j$.

Add these mutually exclusive explanations. The sum is the likelihood ratio of the whole gate under presence versus absence. A ratio above one favors presence. A ratio below one favors absence. [Challa, Morelande, Mušicki and Evans, *Fundamentals of Object Tracking*, Chapter 5, §5.4.4](https://doi.org/10.1017/CBO9780511975837.006)

$$
\Lambda = \frac{p(Z_G\mid E_k)}{p(Z_G\mid E_k^{c})}
        = w_0+\sum_{j=1}^{m}w_j .
$$

All scan likelihoods here are also conditional on the past reports. Bayes' rule turns this one ratio into the existence update. In odds form the scan simply multiplies the predicted odds by $\Lambda$.

$$
r_k=\frac{r^-\Lambda}{1-r^-+r^-\Lambda},
\qquad
\frac{r_k}{1-r_k}=\frac{r^-}{1-r^-}\,\Lambda .
$$

The probability form also covers $r^-=0$ and $r^-=1$. A candidate initialized with zero existence stays at zero in this survival-only model. A tentative track therefore needs an initial existence probability.

## 11.4 One report, two denominators

For a hand calculation take $r^-=1/2$, $P_D=0.8$ and $P_G=0.9$. Put the predicted position at the origin. Give both the predicted position and the sensor noise covariance $0.5I_2$ m². Then $S=I_2$ m². A single validated point is at $(\sqrt{2\ln 2},0)$ m, with $\ell_1=1/(4\pi)$ m⁻². Use $\lambda=1/(8\pi)$ m⁻² per scan.

The no-hit weight is $1-0.8(0.9)=7/25$. The hit weight is $0.8\,\ell_1/\lambda=40/25$. Together they give $\Lambda=47/25$. The prior odds were one, so the posterior existence probability is $47/72$.

| Explanation | Posterior probability | Conditional on presence |
| --- | ---: | ---: |
| The rider is absent | $25/72$ | Excluded by the condition |
| The rider is present and supplies no validated hit | $7/72$ | $7/47$ |
| The rider is present and supplies report 1 | $40/72$ | $40/47$ |

Given presence, the association weights are $\beta_j=w_j/\Lambda$, including $j=0$ for no validated hit. The unconditional probability that report 1 came from the rider is $r_k\beta_1=40/72$. Recover $40/47$ by dividing this mass by the total mass $47/72$ on presence.

![Two horizontal bars show how removing the absent case changes the denominator from 72 to 47.](../assets/ch11-event-probabilities.png)

*Figure 11.1. The blue segment answers a different question in each row. The upper row includes every explanation of the scan. The lower row conditions on the rider being present.*

For the conditional state, use the PDA update. If $j=0$, carry the predicted Gaussian. For a hit, apply the Kalman update for report $j$. Write $m_j,P_j$ for the resulting branches. Their mean and covariance include the spread between branch means.

$$
m_k=\sum_{j=0}^{m}\beta_j m_j,\qquad
P_k=\sum_{j=0}^{m}\beta_j\left[P_j+(m_j-m_k)(m_j-m_k)^{\mathsf T}\right].
$$

Here the horizontal gain is $1/2$. The no-hit branch stays at zero. The hit branch moves to $z_{1,x}/2$. The conditional mean is $(40/47)z_{1,x}/2=0.5010$ m. The corresponding position variance is $0.3312$ m². As in Chapter 8, the implementation carries the predicted Gaussian for the no-hit branch and moment-matches the mixture. This is the usual gated PDA approximation to the state density. [Chapter 8 derivation](08-the-probabilistic-data-association-filter.md)

~~~matlab
addpath('examples')
h = ch11_ipda_hand();
disp([h.info.absent, h.info.jointNoHit, h.info.jointHit])
disp([h.info.beta0, h.info.beta])
disp([h.existence, h.state(1), h.P(1,1)])
~~~

## 11.5 An empty gate and a sensor outage

Start with $r_0=0.90$ and let $p_S=0.98$ per scan. The first record contains four operating scans with no point in the gate. With $P_D=0.8$ and $P_G=0.99$, each empty gate has $\Lambda=1-P_D P_G=0.208$. At the first scan, $r^-=0.882$. Applying the empty-gate likelihood reduces it to 0.6086.

In the second record the sensor is known to be offline for all four scans. Set $P_D=0$. Then $\Lambda=1$ and the only change is survival, giving $r_k=0.90(0.98)^k$.

| Scan | Operating sensor, empty gate | Known outage |
| ---: | ---: | ---: |
| 0 | 0.9000 | 0.9000 |
| 1 | 0.6086 | 0.8820 |
| 2 | 0.2351 | 0.8644 |
| 3 | 0.0586 | 0.8471 |
| 4 | 0.0125 | 0.8301 |

![Existence falls steeply over four operating scans with empty gates. During a known outage it falls slowly through survival alone.](../assets/ch11-empty-scans.png)

*Figure 11.2. Both records contain zero validated reports. Sensor availability determines how much evidence those zeros carry.*

## 11.6 Which candidates would we confirm?

Run 300 paired trials with seed 1992. Each pair starts with the same tentative state estimate and $r_0=0.5$. In one record a rider is present throughout the 12 scans. Its partner contains the same clutter with the rider's reports removed. The filter receives unlabelled positions. Set $p_S=1$ to match the fixed truth in each record. The other settings come from Chapter 8, with $P_D=0.90$, $P_G=0.99$ and $\lambda=0.02$ m⁻² per scan. The simulation checks that every gate lies inside the region where clutter was generated.

For this experiment, **confirm** at the first scan with $r_k\geq0.95$ and **reject** at the first scan with $r_k\leq0.05$. The first boundary reached determines the decision. A candidate still between the boundaries at every scan remains pending. These thresholds are choices for this experiment. Their practical values depend on the cost of confirming clutter and losing a real rider.

| Truth | First decision was confirm | First decision was reject | Still pending at scan 12 |
| --- | ---: | ---: | ---: |
| Rider present (300) | 277 | 11 | 12 |
| Rider absent (300) | 7 | 282 | 11 |

Clutter alone crossed the confirmation boundary in 7 of 300 records. In the other direction, 11 real riders reached the rejection boundary first. The 0.95 threshold applies to one candidate's posterior at one scan. The false-confirmation fraction counts a first crossing over 12 scans among 300 pre-initialized, absent candidates. To measure false tracks per hour, we would also need a rule that initiates candidates from incoming detections.

We also continue every filter through scan 12 to score its probability, including candidates that already crossed a boundary. For truth $e\in\{0,1\}$, the squared probability error is $(r_{12}-e)^2$. Its average over the 600 records is **0.0287**. Always reporting the starting probability 0.5 gives **0.2500** on the same records. These figures describe the balanced simulation and its specified sensor model.

![The mean existence curves separate over time for present and absent riders. The second panel counts decisions at the first probability threshold reached.](../assets/ch11-candidate-decisions.png)

*Figure 11.3. The left panel averages all 300 records in each class at every scan. The right panel records only the first decision for each candidate.*

~~~matlab
addpath('examples')
lab = ch11_ipda();
disp([lab.empty.scan, lab.empty.existence])
disp(lab.candidates.decisions)
disp(lab.candidates.brier)
~~~

<details>
<summary>Export the figures and check the update</summary>

~~~matlab
ch11_ipda_figures(lab, "figures");
checks = runtests('tests/test_ch11_ipda.m');
assertSuccess(checks)
~~~

The [tests](../tests/test_ch11_ipda.m) reconstruct the event probabilities from Poisson counts and Gaussian densities. They check the known-presence limit against Chapter 8, as well as empty gates, sensor outages, report order and the first-decision counts.

</details>

**Next question.** Suppose two tentative tracks compete for the same point. How can we update both existence probabilities while assigning that point to at most one rider?

[Previous · The Joint Probabilistic Data Association Filter](10-the-joint-probabilistic-data-association-filter.md) · [Next · Joint Integrated Probabilistic Data Association](12-joint-integrated-probabilistic-data-association.md) · [Back to the guide](../README.md)
