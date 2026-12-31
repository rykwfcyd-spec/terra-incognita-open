"""Two commuting pairs of inverse moves require too many back steps."""
from itertools import product
from math import log, sqrt, isclose
import finite_signs
import hexagon

for colors in product(range(4), repeat=8):
    if all(colors.count(c) == 2 for c in range(4)):
        # A square with distinct initial images forces both other edges back.
        for x in colors[:4]:
            forced = 1 + sum(c != x for c in colors[4:])
            assert forced >= 4 > colors.count(x)
speed = (3-1)/4
rho = 2*sqrt(3)/4
assert isclose(speed**2 + rho**2, 1)
print("speed, entropy, radius", speed, speed*log(3), rho)
finite_signs.six()
finite_signs.five()
hexagon.main()
