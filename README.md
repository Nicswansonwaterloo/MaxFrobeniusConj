This repository contains the Computational SageMath supplement for *Supersingular Curves Without Small Degree Endomorphisms*.  Run every command below from the repository root.

The computations were verified with SageMath 10.9, Python 3.13.13.

## Files

- `FixedDeficitCubics.py` enumerates the discriminant cubics for a fixed deficit and filters the Bateman--Horn families.
- `BatemanHornConstant.py` numerically evaluates the Bateman--Horn constants for the nine deficit-zero families.
- `NearMaximalCurve.py` searches for a near-maximal example for given `p` and `D`, then constructs a witnessing supersingular elliptic curve.
- `ConstructDeuringCurve.py` reproduces the 256-bit curve construction from the appendix.
- `deuring_for_people/` contains the bundled constructive Deuring
  implementation used by the curve scripts.

## Reproducing the computations
Assuming Sage 10.9 or higher is in your PATH, you can run the main computations with:

```console
python FixedDeficitCubics.py 0
python BatemanHornConstant.py 1000000
python NearMaximalCurve.py 54153111013 0
python ConstructDeuringCurve.py
```

To reproduce the finite computation establishing the sharp cutoff `n = 27`, run:

```python
from FixedDeficitCubics import (
    enumerate_cubics,
    enumerate_large_weight,
    filter_BH,
)

pairs, counts = enumerate_large_weight(0, diagnostics=True)
cubics = filter_BH(enumerate_cubics(0))

exceptions = [
    (p, n) for p, n in pairs
    if all(P(n) != p for P in cubics)
]

print(counts)
print("exceptions:", exceptions)
```

You can also regenerate the manuscripts plots (and variations) with
```console
python plot_generation/NearPerfectDomainsPlot.py
python plot_generation/REvaluationSliceGrid.py
python plot_generation/CubicFamilyPlotter.py 0
python plot_generation/CumulativeDeficitCubicPlotter.py 5
```

The generated images are written to `figures/`. The scripts print summary counts, and their internal assertions check the mathematical conditions used in the manuscript.
