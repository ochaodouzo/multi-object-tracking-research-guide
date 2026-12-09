# A Research Guide to Multi-Object Tracking

When I started studying multi-object tracking, I could follow the equations in a paper. I still struggled with two questions. What did the sensor measure? What was the algorithm trying to estimate?

I wrote this guide for researchers who are new to tracking. We start with a few detections and decide what we want to infer. We then read a paper with that question in mind and test its ideas in MATLAB. The aim is to help you design an experiment that answers your own research question.

## Reading path

### [Chapter 1 · Understanding the Tracking Problem](chapters/01-understanding-the-tracking-problem.md)

Start with six detections. Two different pairs of tracks pass through all six. Sketch the paths, then use MATLAB to see how a motion assumption changes the answer.

![Two possible paths for each target. Both explanations fit the same six position measurements.](assets/ch01-associations.png)

### [Chapter 2 · A Learning Roadmap for Multi-Object Tracking](chapters/02-learning-roadmap.md)

How confident should you be in a match? Revisit the six points with a noisy sensor. Work through a Kalman update, compare two assignments, and test your answer in MATLAB. Use the reading list to choose what to study next.

### [Chapter 3 · How to Read a Tracking Paper and Choose a Baseline](chapters/03-reading-a-tracking-paper.md)

What should a tracker do when two assignments are equally likely? Follow one idea from a classic paper to a MATLAB experiment. Compare crossing paths with two cyclists riding side by side.

[Paper reading template](templates/paper-reading-template.md) · [Worked example](templates/fortmann-1983.md)

Next, we will plan how to reproduce a published result. Later chapters will cover experimental design, evaluation, and writing up the findings.
