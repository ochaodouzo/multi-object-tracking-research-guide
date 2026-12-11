# Chapter 21. The Trajectory Poisson Multi-Bernoulli Mixture Filter

The trajectory Poisson multi-Bernoulli mixture (trajectory PMBM) filter estimates whole journeys. We derive two versions. One keeps every journey that may have taken place so far. The other keeps the paths of riders still present. We use the same reports to calculate route probabilities, infer when a journey began, and revisit a missed detection. A MATLAB experiment checks the resulting path probabilities against direct Bayes.

[![Trajectory PMBM recursion. A journey either keeps its recorded states or gains a new endpoint. Point reports update complete paths through their current endpoints.](../assets/diagrams/ch21-trajectory-poisson-multi-bernoulli-mixture-filter.png)](../assets/diagrams/ch21-trajectory-poisson-multi-bernoulli-mixture-filter.pdf)

[Diagram (PDF)](../assets/diagrams/ch21-trajectory-poisson-multi-bernoulli-mixture-filter.pdf) · [One scan in MATLAB](../examples/ch21_trajectory_pmbm_step.m) · [Run the experiments](../examples/ch21_trajectory_pmbm.m) · [Three experiment figures (PDF)](../assets/ch21-trajectory-pmbm.pdf)

## 21.1 What is a trajectory?

Let $\beta$ be a rider's first scan and $\varepsilon$ the last scan at which the rider is present within our observation window. The trajectory stores every state between them.

$$
T=(\beta,\varepsilon,x_{\beta:\varepsilon}).
$$

At scan $k$, a path with $\varepsilon=k$ reaches the present. Its eventual departure time is still unknown. A path with $\varepsilon<k$ has already ended. Two journeys can finish in the same cell and differ in their start times or earlier positions. The set-of-trajectories formulation makes these distinctions part of the state. [García-Fernández, Svensson and Morelande, IEEE TAES 56(3), 1685–1707 (2020)](https://doi.org/10.1109/TAES.2019.2921210)

The two PMBM components from Chapter 19 now live on trajectory space. A Poisson point process (PPP) with intensity $\lambda^u(T)$ describes journeys that have never produced a detection. The multi-Bernoulli mixture describes the journeys associated with reports. Global hypothesis $h$ has weight $w_h$. Within it, track $i$ has existence probability $r_{hi}$ and conditional path density $p_{hi}(T)$. Their product $D_{hi}(T)=r_{hi}p_{hi}(T)$ is the joint mass of existence and path. Granström and colleagues presented the trajectory PMBM trackers at FUSION 2018 and developed the full recursions in their journal paper. [FUSION 2018 paper](https://doi.org/10.23919/ICIF.2018.8455849) · [IEEE TAES 61(2), 5178–5194 (2025)](https://doi.org/10.1109/TAES.2024.3517576)

## 21.2 Predict by extending a journey

Take a path that reaches scan $k-1$, with last state $x_\varepsilon$. The rider survives to scan $k$ with probability $p_S(x_\varepsilon)$. Given survival, the next state $y$ has density $f(y\mid x_\varepsilon)$. Write $T\oplus y$ for the old sequence with $y$ appended. In the **all-trajectories** filter, the two outcomes have weights

$$
K(T\mid T)=1-p_S(x_\varepsilon),\qquad
K(T\oplus y\mid T)=p_S(x_\varepsilon)f(y\mid x_\varepsilon).
$$

If the path had already ended before $k-1$, the filter simply copies it with probability one. A Poisson birth starts a one-state path with $\beta=\varepsilon=k$. Let $\gamma_k$ denote its intensity on trajectory space. Applying the kernel $K$ to each mass gives

$$
\lambda^-=\gamma_k+K\lambda^u,\qquad D_{hi}^-=K D_{hi}.
$$

Here $K D$ sums or integrates all predecessor contributions to the new path. Each old path contributes its total mass across the possible outcomes. Consequently an existing journey's Bernoulli existence probability survives prediction even if the rider has certainly left. [Granström et al., Theorem 1](https://arxiv.org/pdf/1912.08718#page=5)

For the **alive-trajectories** filter, keep only surviving extensions and new births. An old Bernoulli's predicted existence becomes $\langle D,p_S\rangle$, where $p_S$ acts on the previous endpoint. The surviving path still contains its earlier states. This distinction matters if we later want to count everyone who rode through a particular cell yesterday. [Granström et al., Theorem 2](https://arxiv.org/pdf/1912.08718#page=6)

## 21.3 Update a whole path from an endpoint report

Each present rider can generate at most one report per scan. Births and clutter are independent Poisson processes. For report $z_j$, let $g(z_j\mid x_\varepsilon)$ be its likelihood at the endpoint. The following functions score a missed detection and a hit.

$$
d_k(T)=\mathbf{1}_{\{\varepsilon=k\}}p_D(x_\varepsilon),\qquad
\psi_0(T)=1-d_k(T),\qquad
\psi_j(T)=d_k(T)g(z_j\mid x_\varepsilon).
$$

For an old track, let $D_i^-$ be its mass in one parent hypothesis. Its missed-detection score includes both absence and existence without a report. Its hit score integrates the report likelihood over the predicted paths.

$$
q_{i0}=1-\langle D_i^-,d_k\rangle,\qquad q_{ij}=\langle D_i^-,\psi_j\rangle.
$$

Here $\langle u,v\rangle$ integrates their product over paths. For either choice $a$, the updated track mass is $D_i^-(T)\psi_a(T)/q_{ia}$ when the score is positive. The likelihood depends only on the endpoint, but it changes the weight of every complete path that ends there.

**A first report can reveal an earlier arrival.** The undetected intensity after the update is $\lambda^{u,+}=\lambda^-(1-d_k)$. For a report left unused by old tracks, write $e_j=\langle\lambda^-,\psi_j\rangle$ and let $\kappa_j$ be its clutter intensity. When their sum is positive, the candidate has existence probability and conditional path density

$$
r_j=\frac{e_j}{\kappa_j+e_j},\qquad
p_j(T)=\frac{\lambda^-(T)\psi_j(T)}{e_j}\quad(e_j>0).
$$

Start with one road cell and a Poisson birth mean of 1 at scan 1. Detection probability is 0.5. An empty first scan leaves undetected intensity 0.5. At scan 2, survival at 0.8 gives intensity 0.4 from earlier arrivals. New births add 0.2. A first report has target rate $0.5(0.4+0.2)=0.3$. With clutter rate 0.1, its existence probability is $0.3/0.4=0.75$. **Given that it came from a rider**, the probability of arrival at scan 1 is $0.4/0.6=2/3$. The remaining $1/3$ belongs to scan 2.

As in Chapter 19, each joint assignment uses a report at most once. Multiply the parent weight by the selected old-track scores and by $\kappa_j+e_j$ for each unused report. Normalize across all feasible assignments. This retains the dependence between journeys that compete for the same report. [Granström et al., Theorem 3](https://arxiv.org/pdf/1912.08718#page=6)

## 21.4 Two routes fit the same endpoint set

At scan 1 there is one rider in the left cell (L) and one in the right cell (R). Each independently stays in place with probability $3/4$ and changes cells with probability $1/4$. Both survive. At scan 2 a perfect sensor reports one rider in each cell. There are no births or false alarms in this example.

| Paths, ordered by starting cell | Probability before scan 2 | Probability given the reports |
| --- | ---: | ---: |
| LL and RR | $9/16$ | $9/10$ |
| LR and RL | $1/16$ | $1/10$ |

The observation has probability $10/16$. Both rows put exactly one rider in each cell at scan 2. The posterior assigns probability 0.9 to the rider who started on the left still being there. The starting cells let us refer to the two riders throughout the calculation. The sensor reports carry no identities.

![Two panels show the same occupied cells at scan 2. Both riders stay in the first panel and exchange cells in the second.](../assets/ch21-two-routes.png)

## 21.5 What can a later scan tell us about a missed rider?

One confirmed rider is present at scan 1. Survival probability is 0.8 and detection probability is 0.75. There are no births or clutter. An empty scan 2 has two explanations. The rider departed with probability 0.2, or survived and went undetected with probability $0.8(1-0.75)=0.2$. After normalization, the journey certainly existed, and the rider is still present with probability 0.5.

| Last occupied scan through scan 3 | If scan 3 is also empty | If scan 3 detects the rider |
| --- | ---: | ---: |
| 1 | $5/7$ | 0 |
| 2 | $1/7$ | 0 |
| 3 | $1/7$ | 1 |

Given the empty second scan, a third empty scan has probability $0.5+0.5(0.2)+0.5(0.8)(0.25)=0.7$. The three terms give the rows of the table before normalization. A detection at scan 3 has probability 0.3. It establishes retrospectively that the rider was present at scan 2.

![The first empty scan splits probability equally between the first two last-occupied scans. A further detection puts all mass on a path reaching scan 3.](../assets/ch21-end-time.png)

To extract states at time $t$, keep paths satisfying $\beta\le t\le\varepsilon$ and take their state $x_t$. Set $t=k$ and both filters recover the ordinary current-state PMBM. At an earlier $t$, the all-trajectories posterior includes riders who have since left. An earlier slice of the alive-trajectories posterior describes only those still riding at $k$. [Granström et al., Theorem 4 and its end-time marginal](https://arxiv.org/pdf/1912.08718#page=9) · [MATLAB time slice](../examples/ch21_trajectory_slice.m)

## 21.6 Check the full posterior in MATLAB

We start two known riders in opposite cells. Motion, survival, detection, and report noise depend on the cell. Clutter has a positive Poisson rate in both bins. Two reports can fall in the same bin, so the code keeps their multiplicities. We set later births to zero **in this comparison** so we can enumerate every possible pair of journeys. The first-report experiment in Section 21.3 uses positive births.

| Scan | Reports | Possible path pairs | Association hypotheses | Expected riders still present |
| ---: | --- | ---: | ---: | ---: |
| 2 | L, R | 9 | 7 | 1.8830 |
| 3 | Empty | 49 | 7 | 0.8548 |
| 4 | L | 225 | 21 | 0.8916 |
| 5 | R, R | 961 | 147 | 1.1846 |

The independent reference enumerates each rider's motion sequence and last occupied scan. For each pair it multiplies the path prior by the likelihood of every observed bin count, then normalizes once. The recursive filter and the reference agree to within $10^{-12}$ in total variation at every scan. At scan 5 the most likely pair has probability only 0.1034. The first rider follows L–L–L–L–R. The second follows R–R and then leaves. Even the most likely answer represents only a small fraction of the posterior.

![Expected journey and current-rider counts over four updates, with the five highest path-pair probabilities from the trajectory PMBM and direct Bayes.](../assets/ch21-path-check.png)

<details>
<summary>Run the experiment from the repository root</summary>

~~~matlab
addpath('examples')
lab = ch21_trajectory_pmbm();
disp([lab.crossing.stay, lab.crossing.swap])
disp(lab.first.startGivenPresence)
disp(lab.study.scans)
ch21_trajectory_pmbm_figures(lab,"figures");
assertSuccess(runtests('tests/test_ch21_trajectory_pmbm.m'))
~~~

The code runs in base MATLAB. Each path is a row of road cells with zeros before arrival and after departure. The explicit grid grows exponentially with the number of scans. It lets us audit short records exactly. The tests also check positive births, two reports in the same bin, and the current-state marginal against Chapter 19. [Direct path-pair reference](../examples/ch21_two_rider_reference.m) · [Tests](../tests/test_ch21_trajectory_pmbm.m)

</details>

**Next question.** How can we track a rider who alternates between cruising and turning when the motion mode itself is hidden?

[Previous · The Poisson Multi-Bernoulli Filter](20-the-poisson-multi-bernoulli-filter.md) · [Back to the guide](../README.md)
