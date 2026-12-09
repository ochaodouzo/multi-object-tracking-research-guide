# A Research Guide to Multi-Object Tracking

When I started studying multi-object tracking, I could follow the equations in a paper. I still struggled with two questions. What did the sensor measure? What was the algorithm trying to estimate?

I wrote this guide for researchers who are new to tracking. We start with a few detections, build a motion model, and check our predictions in MATLAB. As we study each filter, we will ask what problem it solved, how its equations work, and when its assumptions break down.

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
