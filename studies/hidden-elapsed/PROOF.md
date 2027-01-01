# Bounds and finite calculations

The [initial-count comparison](group-shuffle.md) yields the allocation bound. [Restarts](clock-restart.md) exclude equality from seven steps onward. [Quadratic forms](clock-matrix.md) exclude the three remaining cases. The [coefficient file](clock-matrices.json) contains integer witnesses for all three forms.

For weak retention use [the weight equations](clock-weights.md), [the eight-step elimination](eight-weights.md), [the prime obstruction](prime-weights.md) and [the composite construction](composite-weights.md). The [joint limit](joint-slope.md) uses a separate concentration estimate.

Run [check.py](check.py) for the restart and quadratic certificates. With SymPy installed it also runs [small systems](clock_weights.py), [the finite composite cases](composite_weights.py) and [the eight-step systems](eight_weights.py). The last three scripts can each be run directly with Python, NumPy, SciPy and SymPy.
