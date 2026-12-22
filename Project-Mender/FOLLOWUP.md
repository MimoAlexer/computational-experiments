# Change-point extension

The initial main sample showed a discrepancy in the exploratory halfway switch. Targeted placement increased the mean time before a path appeared, yet reduced the fraction of histories still path-free at the last scratch. This follow-up is motivated by that result and is separate from the original design.

Before generating the new sample, set aside seeds 400001–402048. Replay each 54-scratch history with the corner translated by one unit after the listed change points in configs/move.json. A change point of 0 means all scratches start opposite, and 54 means the marked corner stays in place. The full uniform background moves along with the concentrated component. As for the main run, the state and stock persist across the move.

Check the direction of both paired focus-minus-random differences at the midpoint. Show both outcomes for all change points with pointwise 95% Monte Carlo intervals. Treat other change points as exploratory. Avoid a claim of a precise continuous switching threshold.
