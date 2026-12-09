# A Research Guide to Multi-Object Tracking

We wrote this guide for researchers who are new to multi-object tracking. When we read a tracking paper, we start with two questions.

**What does the sensor measure? What are we trying to estimate?**

## How the guide is organized

1. In [**Chapters 1 and 2**](#reading-path), we follow two cyclists as their paths cross. We then focus on one cyclist to see how a filter combines a motion prediction with a noisy measurement.
2. We will study **tracking filters in historical order**, one filter at a time. For each filter, we will explain why it was developed, derive its equations, and work through a small example by hand. We will then test its assumptions in MATLAB.
3. We will return to **multi-object tracking** and ask how to maintain each cyclist's identity through a crossing. What can we infer about the number of cyclists when the sensor misses a detection?

The [optional reading](#optional-reading) includes study resources, a guided paper discussion, and a reusable reading template.

## Reading path

### [Chapter 1 · Understanding the Tracking Problem](chapters/01-understanding-the-tracking-problem.md)

Start with six detections. Two different pairs of tracks pass through all six. Sketch the paths, then use MATLAB to see how a motion assumption changes the answer.

![Two possible paths for each target. Both explanations fit the same six position measurements.](assets/ch01-associations.png)

### [Chapter 2 · Fundamentals of Tracking and Filtering](chapters/02-fundamentals-of-tracking-and-filtering.md)

The predicted position is 1 m. The sensor reports 1.6 m. Where would you put the cyclist? Work through one correction by hand, then see what happens when the cyclist speeds up.

[Run the MATLAB experiment](examples/ch02_fundamentals.m) · [Seven figures in one PDF](assets/ch02-fundamentals.pdf)

Next we will use the same position report to correct velocity with the alpha-beta filter.

## Optional reading

[Study resources](resources/README.md) · [Two possible assignments](chapters/02-learning-roadmap.md) · [Reading a tracking paper](chapters/03-reading-a-tracking-paper.md) · [Paper reading template](templates/paper-reading-template.md)
