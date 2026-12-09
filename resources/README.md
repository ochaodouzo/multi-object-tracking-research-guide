# Study resources

[Return to the guide](../README.md) · [Chapter 2 · Fundamentals of Tracking and Filtering](../chapters/02-fundamentals-of-tracking-and-filtering.md)

Pick one question. Try the exercise before opening the next reference.

| Question | Where to look | What to try |
| --- | --- | --- |
| Why can a two-entry state give one reading? | [MIT OpenCourseWare on matrix multiplication](https://ocw.mit.edu/courses/18-06sc-linear-algebra-fall-2011/pages/ax-b-and-the-four-subspaces/multiplication-and-inverse-matrices/) | Write a row that selects velocity instead of position. |
| How does a model describe uncertainty? | [Särkkä and Svensson, *Bayesian Filtering and Smoothing*, 2nd ed.](https://users.aalto.fi/~ssarkka/pub/bfs_book_2023_online.pdf), Chapters 4–6 | Compare a per-interval acceleration with a continuous-time process. Note which covariance belongs in the discrete model. |
| Why does a covariance ellipse tilt? | [Penn State, Multivariate Normal Distribution](https://online.stat.psu.edu/stat505/Lesson04) | Change the sign of the off-diagonal terms in the second covariance in Section 2.6. Sketch the result first. |
| Where is the update in a real program? | [Companion MATLAB example for a moving car](https://github.com/EEA-sensors/Bayesian-Filtering-and-Smoothing/blob/main/matlab/examples/car_track.m) | Find the first line in the filter loop that uses the new reading. |
| Which lectures can I follow? | Chalmers courses on [sensor fusion](https://www.edx.org/learn/mechanical-engineering/chalmers-university-of-technology-sensor-fusion-and-non-linear-filtering-for-automotive-systems) and [multi-object tracking](https://www.edx.org/learn/autonomous-robotics/chalmers-university-of-technology-multi-object-tracking-for-automotive-systems) | Start with one object. Add the second when you can explain what the first track predicts. |

## Optional studies

- [A learning roadmap and a two-cyclist exercise](../chapters/02-learning-roadmap.md) revisits the six points with uncertain measurement origins. Try the [assignment example](../examples/ch02_assignment.m).
- [How to read a tracking paper and choose a baseline](../chapters/03-reading-a-tracking-paper.md) follows one idea from a paper to a [MATLAB comparison](../examples/ch03_association.m).
- [Copy the paper reading template](../templates/paper-reading-template.md) or [inspect a completed example](../templates/fortmann-1983.md).

The two studies retain their original section numbers and filenames so existing links and MATLAB commands still work.
