# A Research Guide to Multi-Object Tracking

When I started studying multi-object tracking, I could follow the equations in a paper. I still struggled with two questions. What did the sensor measure? What was the algorithm trying to estimate?

I wrote this guide for researchers who are new to tracking. We start with a few detections and decide what we want to infer. We then read a paper with that question in mind and test its ideas in MATLAB. The aim is to help you design an experiment that answers your own research question.

## Reading path

Chapter 1 starts with six detections. Two different pairs of tracks pass through all six. Sketch the paths, then use MATLAB to see how a motion assumption changes the answer. [Chapter 1 · Understanding the Tracking Problem](chapters/01-understanding-the-tracking-problem.md)

![Two possible paths for each target. Both explanations fit the same six position measurements.](assets/ch01-associations.png)

Later chapters will cover how to read a paper, choose a baseline, and reproduce a result. The guide will then turn to experimental design, evaluation, and writing up the findings.
