# Prism selection record

The method targets the full Max-Cut index and uses a public target to stop. We examined published graph sizes, degrees, weights, record values and the public leaderboard to set resource limits. The benchmark is public. This is a tuned result. Code, documentation, data handling and computation used OpenAI Codex with the entrant's authorization.

## What was known

Our earlier ParityCut covered all 28 planted cases and Lantern covered all 210 with n ≤ 156, including 12 planted. We had seen the outcomes of their 226 distinct inputs. The frozen Prism campaign reruns each one under the same 900-second wall ceiling as every large input. Every solution is derived from the graph. Public planted family labels determine the kernels. No planted secrets, other entrants' cuts or stored solutions enter the solver. The earlier [Lantern release](https://github.com/lyjlcbhtq/qvsc/tree/4e630747500a3a0c6cfa504988f271450f98a0a0/solver/lantern) describes its synthetic development tests. [ParityCut tuning](PREVIOUS_TUNING.md) includes the historical JavaScript feasibility observation on one public instance.

## Decisions for the 175 other graphs

All comparisons below used the generator in [bench.cpp](bench.cpp), which has no option to read a benchmark graph. We used 34 launches totaling 352.692 seconds inside the generated search loops on a single CPU thread. The totals exclude compilation, graph generation, protocol tests, correctness checks and development time. The nine-graph checks used data seeds 172816–172824. The first version took 5.891 s. Replacing some of the conditional tree moves with signed-subgraph optimization took 5.867 s. Five synthetic scores increased and four were unchanged. We kept this change. This small pilot does not estimate performance on the public suite.

We then compared two preselected work caps on eight new generated graphs. Each pair used the same generated edges and starts. These are nested schedules, so extra rounds retain or improve the best value by construction. The experiment measured the size of the returns and their cost. The 16 searches took 340.934 s. We selected the longer cap for every large non-planted graph. The shorter and longer values below are counts of population updates, followed by the corresponding best cuts.

| Vertices | Degree parameter | Weight range | Generator seed | Short | Long | Short score | Long score |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 275 | 128 | 2000 | 5191522 | 2500 | 10000 | 1399245 | 1399245 |
| 800 | 48 | 1 | 5191523 | 1750 | 7000 | 2050 | 2050 |
| 1200 | 1200 | 1 | 5191524 | 101 | 404 | 15690 | 15692 |
| 1800 | 13 | 0 | 5191525 | 1716 | 6864 | 8204 | 8204 |
| 2400 | 6 | 45000 | 5191526 | 833 | 3332 | 52649852 | 52660296 |
| 5600 | 16 | 1 | 5191527 | 500 | 2000 | 8698 | 8700 |
| 10000 | 3 | 0 | 5191528 | 471 | 1884 | 13823 | 13825 |
| 20000 | 4 | 1 | 5191529 | 224 | 896 | 14195 | 14206 |

To reproduce a row compile `bench.cpp` in place of `main.cpp` and supply the five arguments in this order, vertex count, degree parameter, weight range, number of updates and seed. A zero weight range selects all +1. A positive range selects signed integers of absolute value 1 through that range. Degree 3 selects a cycle and a disjoint matching. Other inputs sample each edge with probability equal to the degree parameter divided by n. These generator seeds are only used to build test graphs. The production program accepts no seed.

## Frozen algorithm

Define z = n + floor(m / 8). Above 32n edges, use 4 × clamp(floor(9300000 / z), 74, 2500) updates. Otherwise if the maximum sum of absolute incident weights is at most 160, use 4 × clamp(floor(5600000 / z), 220, 3700). In other cases use 4 × clamp(floor(2000000 / n), 160, 3000). Pilot counts in the table were based on expected edge counts. Production uses the observed m.

The population contains at most 18 dense cuts or 28 other cuts. Every twelve updates schedule four cooling phases, two circular projections, and two conditional repair phases, with extra projections at the beginning. Tree optimization and submodular repair apply to sparse inputs. Each tabu walk gets an inactivity limit of 2n to 6n flips and a total limit three times as large. For full details see [prism.hpp](prism.hpp). The construction moves and full population schedule are deterministic for a given executable and input. Only a complete assignment admitted as a new incumbent advances the recorded trajectory. Working states during optimization are internal. The reported time is measured on receipt of the full improving assignment, so transport and output time are included.
