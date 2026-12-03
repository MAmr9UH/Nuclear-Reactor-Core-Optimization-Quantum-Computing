# 193-Assembly Core with Three Fuel Types

This folder extends the 37-cell study to a full-size core: 193 assemblies, the standard layout of a pressurized-water reactor (a 15 × 15 grid with the corners removed), loaded with fresh, once-burned and twice-burned fuel.

## Model

- 193 cells, 356 neighbouring pairs, 579 binary variables x<sub>k,i</sub> (cell i holds fuel type k).
- **Objective:** minimize the number of neighbouring pairs holding the same fuel type.
- **Constraints:** one assembly per cell, and the count of each fuel type matches the inventory.
- Constraints become squared penalties with weight λ to form the QUBO, as in the 37-cell model.

## Results

| Fresh | Once-burned | Twice-burned | Simulated annealing, λ = 1.5 | Simulated annealing, λ = 5 | Proven minimum (exact solver) |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 65 | 64 | 64 | 0 (3 of 3 runs) | 29 | 0 |
| 49 | 72 | 72 | 0 (2 of 3 runs) | 28 | 0 |

Each run keeps the best of 16 reads × 10,000 sweeps. All returned layouts satisfy every constraint. The exact solver proves each minimum in under 2 seconds.

The penalty weight that worked on the 37-cell core (λ = 5) does not carry over. To fix a mismatch, annealing has to pass through layouts that briefly break a constraint, and a large penalty makes those steps too expensive. The search freezes with checkerboard patches that do not line up. With λ = 1.5, the same QUBO and the same annealing schedule reach the proven optimum. Since the optimum is 0 and every penalty term is nonnegative, a layout with energy 0 also satisfies every constraint.

![Best layouts](figures/fig_layouts_193_3type.png)

## Files

| File | What it does |
|---|---|
| `core193.py` | Builds the 193-cell core and its list of neighbouring pairs |
| `exact_check_193_3type.py` | Proves the minimum number of same-type pairs for each fuel mix (mixed-integer program, HiGHS via SciPy) |
| `qubo_sa_193_3type.py` | Builds the QUBO and solves it with simulated annealing for λ = 1.5 and λ = 5 |
| `plot_layouts_193_3type.py` | Draws `figures/fig_layouts_193_3type.png` from the saved results |
| `results_*.json` | Saved layouts and counts |

## How to run

```bash
cd core193_three_fuel
python exact_check_193_3type.py
python qubo_sa_193_3type.py              # NumPy simulated annealing sampler
python qubo_sa_193_3type.py --openjij    # same QUBO with OpenJij's SASampler
python plot_layouts_193_3type.py
```

The results above were produced with the NumPy sampler in `qubo_sa_193_3type.py` (single-variable Metropolis updates with a geometric temperature schedule). The `--openjij` option runs the same QUBO through OpenJij, as in the 37-cell notebook; its results may differ slightly.

## Limitations

The model uses only the adjacency rule. It does not compute the core's power distribution or reactivity. With three fuel types on this lattice, a layout with no same-type neighbours exists, so the rule on its own is not demanding. Practical loading patterns also restrict where each fuel type may go, for example keeping fresh fuel away from the core edge to reduce neutron leakage. Adding such rules is the natural next step.
