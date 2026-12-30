"""Information and Fisher information of a symmetric two-state clock."""
from math import exp, log, isclose

for t in (0.25, 0.5, 1, 2):
    r = exp(-2*t)
    same, flip = (1+r)/2, (1-r)/2
    info = same*log(2*same) + flip*log(2*flip)
    fisher = r*r*(1/same + 1/flip)
    assert isclose(fisher, 4/(exp(4*t)-1))
    assert 0 < info < log(2) and 2*t*t*fisher <= log(2)
    print(t, info, fisher)
