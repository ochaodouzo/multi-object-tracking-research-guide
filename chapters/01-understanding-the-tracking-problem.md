# Chapter 1. Understanding the Tracking Problem

A sensor reports two points every second. After three scans, you can draw two paths through the six points. The sensor recorded the dots. What evidence supports the lines?

What did the sensor measure? What do we want to estimate? What assumptions do we need? Which scans can we use at the time of estimation?

## 1.1 What is target tracking?

Imagine watching two cyclists approach each other. From one photo, you can tell where each cyclist was at that instant. From a series of photos, you can also estimate how fast each one moved. Now imagine that each photo contains only two dots. How can you follow the same cyclist from one photo to the next?

**Target tracking** uses observations over time to estimate the state of a moving or stationary object. Three terms will recur throughout the guide.

| Term | Meaning in this example |
| --- | --- |
| Target | A physical object of interest, such as one of the cyclists. |
| Detection | A report from one scan. Here it gives a 2-D position. |
| Track | A state estimate maintained over time for a presumed target. |

A sensor can give us both positions and still leave their sources uncertain. Deciding which target could have produced each detection is a **data association** problem. [MathWorks introduction to multiple-target tracking](https://www.mathworks.com/help/fusion/ug/introduction-to-multiple-target-tracking.html)

## 1.2 What do we measure? What do we estimate?

Our sensor reports a time stamp and a set of positions once per second. All positions use the same Cartesian frame, in meters. Each scan starts a new list of unlabeled points. Let $Z_k$ be the set of detections in scan $k$.

$$
Z_k=\{z_{k,1},\ldots,z_{k,m_k}\},\qquad z_{k,j}=(x_{k,j},y_{k,j}).
$$

Here $m_k$ counts the detections that arrived. The index $j$ identifies a point within this scan. Reordering the points gives the tracker the same information. Other sensors can report range, bearing, or measurement uncertainty. When you read a paper, check which quantities the tracker actually receives. [MathWorks detection report fields](https://www.mathworks.com/help/fusion/ref/objectdetection.html)

| Research question | What the tracker must estimate |
| --- | --- |
| How many targets are in view? | The target count. If the count is given in advance, list it as an assumption. |
| Where are the targets, and how are they moving? | Position and velocity for each target. Here, estimating velocity requires elapsed time and a link between detections. |
| Which target came from the left? | A consistent identity across scans. A track ID is a label the tracker assigns. |
| What path did a target take? | A sequence of states and times that belong to the same target. |

In a simulation, the true source of each detection may also be available. Check when the code reads these labels. A scoring routine can use them after tracking. Sorting the inputs by true ID gives the tracker the associations in advance.

## 1.3 Connect six detections on paper

Suppose two point targets stay in view. Each produces one exact position per scan. There are no false alarms.

| Time (s) | Detected positions $(x,y)$ in meters |
| ---: | --- |
| 0 | $(-3,0)$ and $(3,0)$ |
| 1 | $(-1,1)$ and $(1,1)$ |
| 2 | $(-1,2)$ and $(1,2)$ |

Cover the last row. Suppose the target that started at $(-3,0)$ reached $(-1,1)$ at 1 s. Its average velocity over that second was $(2,1)$ m/s. Where would you expect it one second later?

- **Keep the velocity constant.** The target reaches $(1,2)$ on the right. The other target reaches $(-1,2)$ on the left. Their paths cross between scans.
- **Stop the horizontal motion at 1 s.** Each target keeps moving upward at 1 m/s. The target that started on the left reaches $(-1,2)$. The other reaches $(1,2)$.

![Side-by-side position plots. Two tracks cross in panel (a). In panel (b), each stays on its original side. The six detection locations match across panels.](../assets/ch01-associations.png)

**Fig. 1.** Two ways to link the same detections. Open circles mark sensor reports. Lines show possible tracks. Read each panel from bottom to top. The three rows correspond to 0, 1, and 2 s. [Vector figure (PDF)](../assets/ch01-associations.pdf)

Both explanations give the exact target count and positions at every scan. They disagree about which target ends up on the right. Evidence that the targets kept a steady velocity would favor panel (a). To check which path each target took, compare the inferred links with source labels or independent observations.

Reid's 1979 paper asks how a tracker can keep several associations under consideration. Start with the abstract and look for the possible sources of a new detection. [D. B. Reid, *An Algorithm for Tracking Multiple Targets*](https://doi.org/10.1109/TAC.1979.1102177)

## 1.4 One point is missing. How many targets remain?

Now suppose the last scan contains only $(1,2)$. One detection arrived. What can you infer about the target count?

1. **Both targets must still be present.** Allow missed detections but keep the other assumptions. One target was missed. The count of two comes from the assumption.
2. **A target may leave the observed area.** Perhaps both targets remain and the sensor missed one. Or one target left and the sensor detected the other. Motion and detection models help us weigh these explanations.
3. **False alarms are possible.** With two targets in view, the sensor could miss one and report a false alarm. It would still return two points. The count alone cannot tell you which point came from a target.

When a paper reports target counts, ask what the algorithm knew in advance. When a plotted track ends, check the measurements and the rule for deleting a track. [MathWorks on missed detections and false alarms](https://www.mathworks.com/help/fusion/ug/introduction-to-multiple-target-tracking.html)

## 1.5 Which scans can the estimator use?

Suppose the scan at 1 s has just arrived. The distinction between three tasks depends on the time you want to estimate.

| Task | Example |
| --- | --- |
| Filtering | Use scans at 0 and 1 s to estimate the state at 1 s. |
| Prediction | Use the same scans to estimate the state at 2 s. |
| Smoothing | After the 2 s scan arrives, revise the state estimate for 1 s. |

A full path can come from saving each estimate as the data arrive. It can also come from revising earlier states with later data. When you compare two paths, check which scans contributed to each estimate. [Särkkä and Svensson, *Bayesian Filtering and Smoothing*, 2nd ed., §12.1](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf)

## 1.6 Use MATLAB to check what “nearest” means

Open the repository root in MATLAB. This example runs in base MATLAB R2023b. It draws Figure 1 and computes the distance to each candidate at 2 s. [MATLAB source](../examples/ch01_association.m)

~~~matlab
addpath('examples')
[distances, fig] = ch01_association();
disp(distances)
~~~

| Candidate at 2 s | Distance from last position $(-1,1)$ | Distance from predicted position $(1,2)$ |
| --- | ---: | ---: |
| $(-1,2)$ | 1 m | 2 m |
| $(1,2)$ | $\sqrt{5}$ m (about 2.2361 m) | 0 m |

The left point is closer to the last position. The right point is closer to the constant-velocity prediction. Changing the reference position changes the association.

**Try one change.** Keep the detections and set the velocity to $(0,1)$ m/s for the next second. Predict which point will be closer. Then run these lines.

~~~matlab
lastPosition = [-1; 1];
velocity = [0; 1];                 % m/s
dt = 1;                            % s
candidates = [-1, 1; 2, 2];        % One position per column
vecnorm(candidates - (lastPosition + dt * velocity), 2, 1)
~~~

The distances are $[0,\ 2]$ m in column order. The left point now lies at the predicted position.

## State your first tracking problem

- **Measurements.** One sensor supplies an unlabeled set of 2-D positions each second.
- **Assumptions.** Two targets remain in view. Each gives one exact detection per scan. There is no clutter. We first try constant velocity.
- **Task.** Estimate both targets' positions and velocities using scans through the current time. Maintain their identities across scans.
- **Check.** Use known simulated trajectories to score position errors and identity continuity separately. Keep true source labels hidden during tracking.

Try writing these four lines for the next paper you read. They will help you see whether an experiment tests state estimation, association, or target counting.

[Back to the guide](../README.md) · [Next · Fundamentals of Tracking and Filtering](02-fundamentals-of-tracking-and-filtering.md)
