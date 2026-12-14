### Vector starts

`lantern::vector_sweep(g, round, emit)` builds two low-rank MaxCut relaxations
at ranks 4 and 8, reversing their order on alternate rounds. One uses the
original weights. The other varies edge magnitudes by at most 10%, 16% or 22%
depending on the round. For up to 40 passes, each unit vector moves toward
the negative weighted sum of its neighbors, with overrelaxation after two
passes. A vertex with a vanishing local field keeps its direction.

Each embedding supplies 16 planes. Some include a vertex direction. Rotating
the separating normal through a half-turn visits the cuts in crossing order.
Each flip updates the score using original integer weights. We retain the
best cut per plane and, on every fourth plane, the best alternative separated
by at least a quarter of the vertices even after global reversal. Each batch
is delivered in descending score order. Complementary and repeated cuts are
suppressed across both batches. There are at most 40 callbacks per round.
Returning true stops generation immediately.

The SplitMix64 stream starts from a constant, the vertex count and the round.
No clock, external seed, entropy source, bound or stored instance is used.
Results repeat for fixed input, round and build. Floating-point differences
between toolchains can change trajectories. These starts are heuristic.
