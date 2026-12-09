# Reading notes · [Short paper title]

Copy this file for each paper. Replace the bracketed prompts with your notes. Start with sections 1, 2, and 9. Return to the other sections as you read.

- **Paper** — [Authors, title, venue, year, pages, DOI or stable link]
- **Version read** — [Published version or preprint version, date]
- **My question** — [What decision should reading this paper help me make?]
- **Code and data** — [Official links, release or commit, access date if relevant]

Use **Paper** for a reported claim, **My reading** for an inference, and **My test** for a new experiment. Add a section, equation, figure, or table number to every reported claim. Write *not reported* when a detail is missing.

## 1. Research problem

Given [observations available by time ...], estimate [quantity] under [conditions]. I would judge success by [metric and unit].

## 2. Key contributions

| Claim in my own words | What changed from earlier work? | Where is the evidence? |
| --- | --- | --- |
| [One claim] | [Specific difference] | [Section, figure or table] |

## 3. Model assumptions

| Question | Answer and source |
| --- | --- |
| What is the state? Give units and coordinates. | |
| What does each sensor measure? When? | |
| How do states evolve? What noise is assumed? | |
| How many reports can one object produce? Can it be missed? | |
| What generates false alarms? | |
| Are object count, births, deaths or identities known? | |
| Which inputs are reserved for scoring? | |

## 4. Mathematical formulation

- **Quantity of interest** — [Which distribution, estimate or decision? Conditioned on what?]
- **One equation** — [Equation number. Translate each symbol into words and units.]
- **Assumption or approximation** — [What made this step possible? What information was lost?]
- **Hand check** — [Choose an extreme or symmetric input. Predict the output and verify it.]

## 5. Algorithm workflow

| Step | Inputs available at this time | Operation | Output passed on |
| --- | --- | --- | --- |
| [First step] | | | |
| [Key update] | | | |
| [Final step] | | | |

## 6. Computational complexity

What grows with the number of tracks, reports, or hypotheses? Record any pruning or approximation. Separate a derived operation count from a measured runtime. List hardware and timing scope if reported.

## 7. Experimental settings

| Item | Paper and locator | My planned run |
| --- | --- | --- |
| Data, scenario and duration | | |
| Sensor, motion and noise parameters | | |
| Initialization and tuning data | | |
| Repetitions, random seeds and pairing | | |
| Metric, unit and aggregation over time and trials | | |
| Software version and dependencies | | |

## 8. Baselines

- **Reference method** — [What question does this comparison isolate?]
- **Shared conditions** — [Inputs, priors, tuning budget, available scans, scoring]
- **Deliberate change** — [Which component changes?]
- **Privileged information** — [Does any method see true labels or future scans?]

## 9. Limitations

**Paper.** [A qualification the authors state, with its location.]

**My reading.** [One alternative explanation or a case the reported metric cannot distinguish.]

## 10. Potential research directions

**My test.** If I change [one factor], I predict [measurable effect] because [mechanism]. I will compare [methods] with [controls]. I would revise my prediction if [observable result].

- [ ] I can trace my main claim to a source.
- [ ] I can reproduce one calculation without the authors' code.
- [ ] I have separated a reported result from my proposed experiment.

[Worked example](fortmann-1983.md) · [Paper study](../chapters/03-reading-a-tracking-paper.md)
