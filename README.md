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

**Planned chapters** will extend data association to multiple tracks. We will study how to maintain object identities and estimate the number of objects despite missed detections and false alarms.

The [optional reading](#optional-reading) includes study resources, a data association exercise, a guided paper discussion, and a reusable reading template.

## Reading path

### [Chapter 1 · Understanding the Tracking Problem](chapters/01-understanding-the-tracking-problem.md)

We distinguish what a sensor measures from what a tracker estimates. Matching detections to objects can be ambiguous. Missed detections and false alarms can make the detection count differ from the object count.

![Two possible paths for each target. Both explanations fit the same six position measurements.](assets/ch01-associations.png)

### [Chapter 2 · Fundamentals of Tracking and Filtering](chapters/02-fundamentals-of-tracking-and-filtering.md)

We introduce motion and measurement models and use covariance to describe uncertainty. We then show how a filter predicts an object's state and corrects that prediction with a new measurement.

[Run the MATLAB experiment](examples/ch02_fundamentals.m) · [Seven figures in one PDF](assets/ch02-fundamentals.pdf)

### [Chapter 3 · The Alpha-Beta Filter](chapters/03-the-alpha-beta-filter.md)

We derive the alpha-beta filter and show how it estimates position and velocity from position measurements alone. We examine when initial errors decay. MATLAB experiments show how the velocity gain affects noise sensitivity and the response to changes in motion.

![The first report is identical on two rides. Later reports reveal a single sensor error on one ride and a sustained speed change on the other.](assets/ch03-two-rides.png)

[Run the MATLAB experiment](examples/ch03_alpha_beta.m) · [Three figures in one PDF](assets/ch03-alpha-beta.pdf)

### [Chapter 4 · The Kalman Filter](chapters/04-the-kalman-filter.md)

We derive the Kalman gain and show how the filter updates the state and its error covariance. MATLAB experiments explore missing measurements and compare the filter's uncertainty estimates with observed errors.

[Run the MATLAB experiments](examples/ch04_kalman_filter.m) · [Three figures in one PDF](assets/ch04-kalman-filter.pdf)

### [Chapter 5 · The Extended Kalman Filter](chapters/05-the-extended-kalman-filter.md)

We derive the extended Kalman filter (EKF) and explain how Jacobians propagate uncertainty through nonlinear models. MATLAB experiments show how to handle angular measurements and check whether the filter's error ellipses match the observed errors.

[Run the MATLAB experiments](examples/ch05_extended_kalman_filter.m) · [Three figures in one PDF](assets/ch05-extended-kalman-filter.pdf)

### [Chapter 6 · The Iterated Extended Kalman Filter](chapters/06-the-iterated-extended-kalman-filter.md)

We derive the iterated extended Kalman filter (IEKF) as a Gauss–Newton method. We explain how to refine a measurement update while keeping the prior fixed. MATLAB experiments compare the EKF and IEKF in terms of position error, uncertainty and runtime. We also examine why an iteration can fail to converge.

[Run the MATLAB experiments](examples/ch06_iterated_ekf.m) · [Three figures in one PDF](assets/ch06-iterated-ekf.pdf)

### [Chapter 7 · The Gaussian Sum Filter](chapters/07-the-gaussian-sum-filter.md)

We derive the Gaussian sum filter (GSF) for a single object with several plausible states. We show how each measurement changes the component estimates and their probabilities. MATLAB experiments compare the GSF with the EKF and IEKF, then measure the accuracy and cost of merging components.

[Run the MATLAB experiments](examples/ch07_gaussian_sum_filter.m) · [Three figures in one PDF](assets/ch07-gaussian-sum-filter.pdf)

### [Chapter 8 · The Probabilistic Data Association Filter](chapters/08-the-probabilistic-data-association-filter.md)

We derive the probabilistic data association filter (PDAF) for a single track in clutter. We explain how to validate reports, calculate association probabilities and account for uncertainty about each report's source. MATLAB experiments compare the PDAF with nearest neighbor under clutter and missed detections.

[Run the MATLAB experiments](examples/ch08_pdaf.m) · [Four figures in one PDF](assets/ch08-pdaf.pdf)

## Optional reading

[Study resources](resources/README.md) · [Two possible assignments](chapters/02-learning-roadmap.md) · [Reading a tracking paper](chapters/03-reading-a-tracking-paper.md) · [Paper reading template](templates/paper-reading-template.md)
