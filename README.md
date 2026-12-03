# QUBO Optimization for In-Core Fuel Management

Loading a nuclear reactor core with fresh and used fuel so that as few neighbouring cells as possible hold the same fuel type. The problem is formulated as a QUBO and solved with simulated annealing, and an exact solver confirms that the layouts found are optimal. The work started with a 37-cell core and two fuel types and was then scaled to a full 193-assembly core with three fuel types.

*Amr Mohamed, University of Houston.*

## Results

### 193-assembly core, three fuel types

A standard pressurized-water-reactor layout (15 × 15 grid with the corners removed) loaded with fresh, once-burned and twice-burned fuel: 193 cells, 356 neighbouring pairs, 579 binary variables.

| Fresh | Once-burned | Twice-burned | Simulated annealing, λ = 1.5 | Simulated annealing, λ = 5 | Proven minimum (exact solver) |
|:---:|:---:|:---:|:---:|:---:|:---:|
| 65 | 64 | 64 | 0 | 29 | 0 |
| 49 | 72 | 72 | 0 | 28 | 0 |

The penalty weight that worked for the 37-cell core (λ = 5) does not carry over to the full core. Annealing has to pass through layouts that briefly break a constraint to fix a mismatch, and a large penalty makes those steps too costly, so the search freezes with checkerboard patches that do not line up. With λ = 1.5, the same QUBO and annealing schedule reach the proven optimum. Details, run counts and code are in [`core193_three_fuel/`](core193_three_fuel/).

![193-assembly layouts](core193_three_fuel/figures/fig_layouts_193_3type.png)

### 37-cell core, two fuel types

*NSF Research Experience for Teachers (RET), University of Houston, Summer 2025. Mentor: Dr. Lei Fan. Program Director: Dr. Weihang Zhu.*

| Case | Burnt | Fresh | Best energy (simulated annealing) | Proven minimum (exact solver) |
|:---:|:---:|:---:|:---:|:---:|
| 1 | 15 | 22 | 3.00 | 3 |
| 2 | 16 | 21 | 0.00 | 0 |

Simulated annealing (OpenJij) reached the proven optimum in both cases. Case 2 has a perfect checkerboard layout; Case 1 cannot, and its best layout has 3 same-type pairs.

![Best layouts](figures/fig_layouts.png)

## Model in brief

- Cells sit on a square lattice; cells sharing an edge are neighbours. Binary variable x<sub>k,i</sub> = 1 if cell i holds fuel type k.
- **Objective:** minimize the number of neighbouring pairs holding the same fuel type.
- **Constraints:** one assembly per cell, and the count of each fuel type matches the inventory.
- Constraints become squared penalties with weight λ to form the QUBO. Every term is nonnegative, so a layout with energy below λ satisfies all constraints, and its energy equals its number of same-type pairs.

| | 37-cell core | 193-assembly core |
|---|:---:|:---:|
| Fuel types | 2 | 3 |
| Neighbouring pairs | 60 | 356 |
| Binary variables | 74 | 579 |

## Files

| File | What it does |
|---|---|
| `In_core.ipynb` | 37-cell model: builds it in JijModeling, converts it to a QUBO, solves it with OpenJij simulated annealing, and plots the layout |
| `exact_check.py` | Solves the 37-cell problem exactly (mixed-integer program, HiGHS via SciPy) to prove the optimal number of same-type pairs |
| `QUBO_InCore_Fuel_Management_Report.pdf` | Report on the 37-cell study: model, QUBO formulation, results, verification and next steps (`.docx` version also included) |
| `figures/` | 37-cell core numbering map and result layouts |
| `core193_three_fuel/` | 193-assembly core with three fuel types: geometry, exact check, QUBO with simulated annealing, results and figure |

## How to run

```bash
pip install -r requirements.txt

# 37-cell core
jupyter notebook In_core.ipynb   # simulated annealing with OpenJij
python exact_check.py            # exact optimum for both cases

# 193-assembly core
cd core193_three_fuel
python exact_check_193_3type.py
python qubo_sa_193_3type.py      # add --openjij to use OpenJij's SASampler
```

## Next steps

Placement rules used in practice, such as keeping fresh fuel away from the core edge, and a comparison of runtime and solution quality between simulated annealing and an exact solver as the problem grows.

## References

1. Galperin, A. (1995). *Nuclear Science and Engineering*, 119, 144–152.
2. Usmanov, S. R., Salakhov, G. V., Bozhedarov, A. A., Kiktenko, E. O., & Fedorov, A. K. (2023). *Quantum and quantum-inspired optimization for an in-core fuel management problem.* arXiv:2308.13348.
3. Jij Inc. JijModeling. https://www.jijzept.com
4. Jij Inc. OpenJij (v0.10.7). https://www.openjij.org
