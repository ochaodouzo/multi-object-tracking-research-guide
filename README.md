# A Research Guide to Multi-Object Tracking

This guide is for readers getting started in multi-object tracking research. It introduces the fundamentals of tracking, filtering, and data association, with simple MATLAB examples you can run and modify.

## How the guide is organized

We start with the tracking problem and then study filters in historical order. For each filter, we explain why it was developed and derive its equations. We work through an update by hand and test the filter's assumptions in MATLAB.

| Chapters | Focus | What we learn |
| --- | --- | --- |
| [1](chapters/01-understanding-the-tracking-problem.md) and [2](chapters/02-fundamentals-of-tracking-and-filtering.md) | Tracking fundamentals | We distinguish detections from tracks and combine a motion prediction with a noisy measurement. |
| [3](chapters/03-the-alpha-beta-filter.md) and [4](chapters/04-the-kalman-filter.md) | Linear filtering | We compare the fixed gains of the alpha-beta filter with the Kalman gain, which adapts to uncertainty. |
| [5](chapters/05-the-extended-kalman-filter.md) and [6](chapters/06-the-iterated-extended-kalman-filter.md) | Nonlinear filtering | We derive the extended Kalman filter (EKF) and examine when the iterated EKF improves a measurement update. |
| [7](chapters/07-the-gaussian-sum-filter.md) | Gaussian sum filtering | We use the Gaussian sum filter (GSF) to track several plausible positions for one object. |
| [8](chapters/08-the-probabilistic-data-association-filter.md) | Data association | We use the probabilistic data association filter (PDAF) to estimate which report, if any, belongs to a single track in clutter. |
| [9](chapters/09-multiple-hypothesis-tracking.md) | Multiple hypothesis tracking | We keep competing association histories for two cyclists and use later reports to update their probabilities. |
| [10](chapters/10-the-joint-probabilistic-data-association-filter.md) | Joint probabilistic data association | We sum joint assignments to find the probability of each track–report link and study why nearby tracks can draw together. |
| [11](chapters/11-integrated-probabilistic-data-association.md) | Track existence | We use integrated probabilistic data association (IPDA) to estimate whether a rider is present and where the rider is, given presence. |
| [12](chapters/12-joint-integrated-probabilistic-data-association.md) | Joint track existence | We use joint integrated probabilistic data association (JIPDA) to update two tentative tracks that compete for the same report. |
| [13](chapters/13-the-probability-hypothesis-density-filter.md) | Population intensity | We use the probability hypothesis density (PHD) filter to estimate how many riders occupy each part of a route as riders enter and leave. |
| [14](chapters/14-the-gaussian-mixture-phd-filter.md) | Gaussian mixture PHD | We represent population intensity over continuous states and examine how merging components affects estimated counts and positions. |
| [15](chapters/15-the-cardinalized-phd-filter.md) | Cardinalized PHD | We update the probability of each possible count alongside the spatial intensity and test how assumptions about arriving riders affect both. |
| [16](chapters/16-the-multi-bernoulli-filter.md) | Multi-Bernoulli filtering | We give each candidate an existence probability and a location distribution. We compare the original and cardinality-balanced updates with exact Bayes. |
| [17](chapters/17-the-delta-glmb-filter.md) | Labeled sets and association histories | We track which labels are present and which reports they generated. We use a later scan to revisit an earlier assignment. |
| [18](chapters/18-the-labeled-multi-bernoulli-filter.md) | Labeled multi-Bernoulli filtering | We sum joint assignments to update each label. We examine which count and state probabilities survive the independent-label approximation. |
| [19](chapters/19-the-poisson-multi-bernoulli-mixture-filter.md) | Undetected riders and first reports | We update the undetected Poisson population and weigh a report as an old-track detection, a first detection or clutter. |
| [20](chapters/20-the-poisson-multi-bernoulli-filter.md) | Track-oriented Poisson multi-Bernoulli filtering | We keep each track marginal and measure how independence changes count and crossing probabilities. |
| [21](chapters/21-the-trajectory-poisson-multi-bernoulli-mixture-filter.md) | Sets of trajectories | We estimate complete journeys and use later reports to infer when each rider was present. |

**Looking ahead**, we will revisit a classic approach to maneuvering targets. The interacting multiple model (IMM) estimator lets a rider switch between motion models.

The [optional reading](#optional-reading) includes study resources, a data association exercise, a guided paper discussion, and a reusable reading template.

## Reading path

Select a diagram to open its PDF, or [compare the twenty recursions from Chapters 2–21 in one PDF](assets/diagrams/tracking-filter-recursions.pdf).

### [Chapter 1 · Understanding the Tracking Problem](chapters/01-understanding-the-tracking-problem.md)

We distinguish what a sensor measures from what a tracker estimates. Matching detections to objects can be ambiguous. Missed detections and false alarms can make the detection count differ from the object count.

[![Two possible paths for each target. Both explanations fit the same six position measurements.](assets/ch01-associations.png)](assets/ch01-associations.pdf)

### [Chapter 2 · Fundamentals of Tracking and Filtering](chapters/02-fundamentals-of-tracking-and-filtering.md)

We introduce motion and measurement models and use covariance to describe uncertainty. We then show how a filter predicts an object's state and corrects that prediction with a new measurement.

<p align="center">
  <a href="assets/diagrams/ch02-prediction-and-correction.pdf">
    <img src="assets/diagrams/ch02-prediction-and-correction.png" width="65%" alt="A motion model predicts position. A fixed gain sets how far the estimate moves toward the new measurement.">
  </a>
</p>

[Run the MATLAB experiment](examples/ch02_fundamentals.m) · [Seven figures in one PDF](assets/ch02-fundamentals.pdf)

### [Chapter 3 · The Alpha-Beta Filter](chapters/03-the-alpha-beta-filter.md)

We derive the alpha-beta filter and show how it estimates position and velocity from position measurements alone. We examine when initial errors decay. MATLAB experiments show how the velocity gain affects noise sensitivity and the response to changes in motion.

<p align="center">
  <a href="assets/diagrams/ch03-alpha-beta-filter.pdf">
    <img src="assets/diagrams/ch03-alpha-beta-filter.png" width="65%" alt="The alpha-beta filter uses one position innovation to correct both position and velocity with fixed gains.">
  </a>
</p>

[Run the MATLAB experiment](examples/ch03_alpha_beta.m) · [Three figures in one PDF](assets/ch03-alpha-beta.pdf)

### [Chapter 4 · The Kalman Filter](chapters/04-the-kalman-filter.md)

We derive the Kalman gain and show how the filter updates the state and its error covariance. MATLAB experiments explore missing measurements and compare the filter's uncertainty estimates with observed errors.

<p align="center">
  <a href="assets/diagrams/ch04-kalman-filter.pdf">
    <img src="assets/diagrams/ch04-kalman-filter.png" width="65%" alt="The Kalman filter computes its gain from uncertainty. If no report arrives, the predicted state and covariance pass through unchanged.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch04_kalman_filter.m) · [Three figures in one PDF](assets/ch04-kalman-filter.pdf)

### [Chapter 5 · The Extended Kalman Filter](chapters/05-the-extended-kalman-filter.md)

We derive the extended Kalman filter (EKF) and explain how Jacobians propagate uncertainty through nonlinear models. MATLAB experiments show how to handle angular measurements and check whether the filter's error ellipses match the observed errors.

<p align="center">
  <a href="assets/diagrams/ch05-extended-kalman-filter.pdf">
    <img src="assets/diagrams/ch05-extended-kalman-filter.png" width="65%" alt="The EKF predicts with nonlinear functions, propagates uncertainty with Jacobians and wraps the bearing error before correction.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch05_extended_kalman_filter.m) · [Three figures in one PDF](assets/ch05-extended-kalman-filter.pdf)

### [Chapter 6 · The Iterated Extended Kalman Filter](chapters/06-the-iterated-extended-kalman-filter.md)

We derive the iterated extended Kalman filter (IEKF) as a Gauss–Newton method. We explain how to refine a measurement update while keeping the prior fixed. MATLAB experiments compare the EKF and IEKF in terms of position error, uncertainty and runtime. We also examine why an iteration can fail to converge.

<p align="center">
  <a href="assets/diagrams/ch06-iterated-extended-kalman-filter.pdf">
    <img src="assets/diagrams/ch06-iterated-extended-kalman-filter.png" width="65%" alt="The IEKF relinearizes at each iterate using the same prior and measurement. It updates the covariance once at the end of the inner loop.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch06_iterated_ekf.m) · [Three figures in one PDF](assets/ch06-iterated-ekf.pdf)

### [Chapter 7 · The Gaussian Sum Filter](chapters/07-the-gaussian-sum-filter.md)

We derive the Gaussian sum filter (GSF) for a single object with several plausible states. We show how each measurement changes the component estimates and their probabilities. MATLAB experiments compare the GSF with the EKF and IEKF, then measure the accuracy and cost of merging components.

<p align="center">
  <a href="assets/diagrams/ch07-gaussian-sum-filter.pdf">
    <img src="assets/diagrams/ch07-gaussian-sum-filter.png" width="65%" alt="The Gaussian sum filter updates each component separately and normalizes its weight using the measurement likelihood.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch07_gaussian_sum_filter.m) · [Three figures in one PDF](assets/ch07-gaussian-sum-filter.pdf)

### [Chapter 8 · The Probabilistic Data Association Filter](chapters/08-the-probabilistic-data-association-filter.md)

We derive the probabilistic data association filter (PDAF) for a single track in clutter. We explain how to validate reports, calculate association probabilities and account for uncertainty about each report's source. MATLAB experiments compare the PDAF with nearest neighbor under clutter and missed detections.

<p align="center">
  <a href="assets/diagrams/ch08-probabilistic-data-association-filter.pdf">
    <img src="assets/diagrams/ch08-probabilistic-data-association-filter.png" width="65%" alt="The PDAF weighs each gated report and the possibility of no match, then combines the alternatives into a single track with an updated covariance.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch08_pdaf.m) · [Four figures in one PDF](assets/ch08-pdaf.pdf)

### [Chapter 9 · Multiple Hypothesis Tracking](chapters/09-multiple-hypothesis-tracking.md)

We build a two-scan hypothesis tree and calculate the probability of each association history. A paired MATLAB experiment compares GNN and MHT as two cyclists cross. We count identity exchanges and measure how many histories each tracker retains.

<p align="center">
  <a href="assets/diagrams/ch09-multiple-hypothesis-tracking.pdf">
    <img src="assets/diagrams/ch09-multiple-hypothesis-tracking.png" width="65%" alt="Two feasible assignments extend the same parent into distinct children. MHT ranks child weights across all parents and carries the surviving histories into the next scan.">
  </a>
</p>

[Run the MATLAB experiment](examples/ch09_mht.m) · [Three figures in one PDF](assets/ch09-mht.pdf)

### [Chapter 10 · The Joint Probabilistic Data Association Filter](chapters/10-the-joint-probabilistic-data-association-filter.md)

We derive the joint probabilistic data association filter and work through seven feasible assignments by hand. MATLAB experiments compare JPDAF, GNN and MHT on the same crossing. A parallel-lane example shows how uncertain assignments can draw two track estimates together.

<p align="center">
  <a href="assets/diagrams/ch10-joint-probabilistic-data-association-filter.pdf">
    <img src="assets/diagrams/ch10-joint-probabilistic-data-association-filter.png" width="65%" alt="JPDA scores feasible assignments for both tracks, sums the event probabilities for each track–report link and uses those weights to update each track’s mean and covariance.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch10_jpdaf.m) · [Three experiment figures (PDF)](assets/ch10-jpdaf.pdf)

### [Chapter 11 · Integrated Probabilistic Data Association](chapters/11-integrated-probabilistic-data-association.md)

We derive the existence and state updates for a tentative track. A hand calculation shows how conditioning on presence changes an association probability. MATLAB experiments compare four empty scans with a known sensor outage and measure how often clutter confirms a false track.

<p align="center">
  <a href="assets/diagrams/ch11-integrated-probabilistic-data-association.pdf">
    <img src="assets/diagrams/ch11-integrated-probabilistic-data-association.png" width="65%" alt="IPDA uses the likelihood ratio of the validated reports to update track existence. The same event weights update the state conditional on presence.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch11_ipda.m) · [Three experiment figures (PDF)](assets/ch11-ipda.pdf)

### [Chapter 12 · Joint Integrated Probabilistic Data Association](chapters/12-joint-integrated-probabilistic-data-association.md)

We derive the joint existence and association update for two tentative tracks. A hand calculation shows how one report changes the probability of zero, one or two riders. Paired MATLAB experiments measure how often two separate filters give high existence probabilities to both tracks when only one rider is present.

<p align="center">
  <a href="assets/diagrams/ch12-joint-integrated-probabilistic-data-association.pdf">
    <img src="assets/diagrams/ch12-joint-integrated-probabilistic-data-association.png" width="65%" alt="JIPDA scores exclusive assignments, splits each unassigned track into absent and missed cases, and updates its existence probability and conditional state.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch12_jipda.m) · [Three experiment figures (PDF)](assets/ch12-jipda.pdf)

### [Chapter 13 · The Probability Hypothesis Density Filter](chapters/13-the-probability-hypothesis-density-filter.md)

We derive the PHD filter and show how to read the expected rider count from its intensity. A two-cell calculation separates missed riders, detections and clutter. MATLAB experiments show how the count model changes the meaning of an empty scan and why an omitted entrance can lead to an undercount.

<p align="center">
  <a href="assets/diagrams/ch13-probability-hypothesis-density-filter.pdf">
    <img src="assets/diagrams/ch13-probability-hypothesis-density-filter.png" width="65%" alt="The PHD filter predicts intensity from surviving and new riders, then adds the contributions from missed riders and individual reports.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch13_phd.m) · [Three experiment figures (PDF)](assets/ch13-phd.pdf)

### [Chapter 14 · The Gaussian Mixture PHD Filter](chapters/14-the-gaussian-mixture-phd-filter.md)

We derive the GM-PHD recursion and calculate how a single report updates two Gaussian components. MATLAB experiments show which moments a merge preserves and how a wide merge can obscure two nearby riders even when the expected count barely changes.

<p align="center">
  <a href="assets/diagrams/ch14-gaussian-mixture-phd-filter.pdf">
    <img src="assets/diagrams/ch14-gaussian-mixture-phd-filter.png" width="65%" alt="GM-PHD predicts a mixture of survivors and births, creates one Kalman-updated copy per component and report, then prunes, merges and caps the mixture.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch14_gmphd.m) · [Three experiment figures (PDF)](assets/ch14-gmphd.pdf)

### [Chapter 15 · The Cardinalized PHD Filter](chapters/15-the-cardinalized-phd-filter.md)

We derive how CPHD updates the count distribution and the intensity from the same scan. A hand calculation checks that both give the same expected count. MATLAB experiments compare models of riders arriving in pairs and show which spatial relationships the filter can retain.

<p align="center">
  <a href="assets/diagrams/ch15-cardinalized-phd-filter.pdf">
    <img src="assets/diagrams/ch15-cardinalized-phd-filter.png" width="65%" alt="CPHD predicts the count distribution and spatial intensity, evaluates the scan likelihood for each possible count, and uses the same evidence to update both outputs.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch15_cphd.m) · [Three experiment figures (PDF)](assets/ch15-cphd.pdf)

### [Chapter 16 · The Multi-Bernoulli Filter](chapters/16-the-multi-bernoulli-filter.md)

We derive the MeMBer and CBMeMBer updates for riders whose presence is uncertain. A one-report calculation shows why the expected count can be correct even when the count distribution is wrong. MATLAB experiments compare both filters with exact Bayes over ten scans.

<p align="center">
  <a href="assets/diagrams/ch16-multi-bernoulli-filter.pdf">
    <img src="assets/diagrams/ch16-multi-bernoulli-filter.png" width="65%" alt="MeMBer and CBMeMBer keep one legacy component per candidate and one component per report. They use different weights to update existence and location.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch16_member.m) · [Three experiment figures (PDF)](assets/ch16-member.pdf)

### [Chapter 17 · The Delta-GLMB Filter](chapters/17-the-delta-glmb-filter.md)

We derive how the δ-GLMB filter predicts label sets and updates competing association histories. A two-scan calculation shows how a later observation can reverse an earlier assignment. MATLAB experiments measure how limiting the number of histories changes the joint probabilities of the riders' labeled states.

<p align="center">
  <a href="assets/diagrams/ch17-delta-glmb-filter.pdf">
    <img src="assets/diagrams/ch17-delta-glmb-filter.png" width="65%" alt="Delta-GLMB predicts surviving and newborn labels, scores each exclusive assignment, and updates the global history weight and each conditional label state.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch17_glmb.m) · [Three experiment figures (PDF)](assets/ch17-glmb.pdf)

### [Chapter 18 · The Labeled Multi-Bernoulli Filter](chapters/18-the-labeled-multi-bernoulli-filter.md)

We derive the LMB prediction and show how a joint measurement update becomes one Bernoulli distribution per label. A hand calculation distinguishes the expected count from its distribution. MATLAB experiments trace the effects of this approximation through an empty scan and all 1,296 observation sequences in a four-scan model.

<p align="center">
  <a href="assets/diagrams/ch18-labeled-multi-bernoulli-filter.pdf">
    <img src="assets/diagrams/ch18-labeled-multi-bernoulli-filter.png" width="65%" alt="LMB predicts labeled Bernoullis, scores exclusive assignments jointly, and sums over the resulting hypotheses to recover one marginal distribution per label.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch18_lmb.m) · [Three experiment figures (PDF)](assets/ch18-lmb.pdf)

### [Chapter 19 · The Poisson Multi-Bernoulli Mixture Filter](chapters/19-the-poisson-multi-bernoulli-mixture-filter.md)

We derive the PMBM update for undetected riders and existing tracks. We calculate the probability that a first report came from a rider, then show how an old track changes the answer. MATLAB experiments compare three report origins and check the posterior count distribution over eight scans.

<p align="center">
  <a href="assets/diagrams/ch19-poisson-multi-bernoulli-mixture-filter.pdf">
    <img src="assets/diagrams/ch19-poisson-multi-bernoulli-mixture-filter.png" width="65%" alt="The undetected Poisson intensity continues into the next scan. First detections and old tracks contribute different scores to the global association hypotheses.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch19_pmbm.m) · [Three experiment figures (PDF)](assets/ch19-pmbm.pdf)

### [Chapter 20 · The Poisson Multi-Bernoulli Filter](chapters/20-the-poisson-multi-bernoulli-filter.md)

We derive the track-oriented PMB update and show why it preserves the expected count in every road segment. A hand calculation and two crossing tracks reveal what happens to joint probabilities. MATLAB experiments compare one-step projection with six recursive updates.

<p align="center">
  <a href="assets/diagrams/ch20-poisson-multi-bernoulli-filter.pdf">
    <img src="assets/diagrams/ch20-poisson-multi-bernoulli-filter.png" width="65%" alt="The undetected Poisson population passes directly to the output. The filter averages existing and report-born track branches, then takes the product of their marginals.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch20_pmb.m) · [Three experiment figures (PDF)](assets/ch20-pmb.pdf)

### [Chapter 21 · The Trajectory Poisson Multi-Bernoulli Mixture Filter](chapters/21-the-trajectory-poisson-multi-bernoulli-mixture-filter.md)

We derive the trajectory PMBM filter for all journeys and for riders still present. We calculate how likely two riders are to have crossed and how a later report revises an earlier missed detection. MATLAB checks the full posterior against direct Bayes over 961 possible path pairs.

<p align="center">
  <a href="assets/diagrams/ch21-trajectory-poisson-multi-bernoulli-mixture-filter.pdf">
    <img src="assets/diagrams/ch21-trajectory-poisson-multi-bernoulli-mixture-filter.png" width="65%" alt="Trajectory PMBM prediction preserves ended journeys and extends surviving ones. Each report updates complete paths through their current endpoints.">
  </a>
</p>

[Run the MATLAB experiments](examples/ch21_trajectory_pmbm.m) · [Three experiment figures (PDF)](assets/ch21-trajectory-pmbm.pdf)

## Optional reading

[Study resources](resources/README.md) · [Two possible assignments](chapters/02-learning-roadmap.md) · [Reading a tracking paper](chapters/03-reading-a-tracking-paper.md) · [Paper reading template](templates/paper-reading-template.md)
