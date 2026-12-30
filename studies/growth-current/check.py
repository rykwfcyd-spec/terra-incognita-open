"""Compare the cubic growth response with three quarters of the stationary current."""
import numpy as np
from fractions import Fraction as F
from scipy.linalg import expm

f = [1, -1, 0]
c = sum((f[i] - f[(i+1) % 3])**3 for i in range(3))*F(1, 24)
assert c == F(1, 4)
print("Unit clockwise triangle, cubic limit", c)

rng = np.random.default_rng(1)
Q = rng.random((4, 4)) + .05
np.fill_diagonal(Q, 0)
Q -= np.diag(Q.sum(1))
pi = np.linalg.lstsq(np.vstack([Q.T, np.ones(4)]), np.r_[np.zeros(4), 1], rcond=None)[0]
target = .75*(pi[0]*Q[0, 1] - pi[1]*Q[1, 0])
G = np.diag([1., -1, 0, 0])


def growth(z, w, sign, steps=1600):
    """Long-run growth rate for amplitude z*w at frequency w, by a fourth-order Magnus method."""
    period = 2*np.pi/w
    h, U = period/steps, np.eye(4)
    for k in range(steps):
        a, b = [Q + z*w*(np.cos(sign*(k+c)*h*w) + np.sin(2*sign*(k+c)*h*w))*G
                for c in (.5 - 3**.5/6, .5 + 3**.5/6)]
        U = U @ expm(h/2*(a+b) + 3**.5/12*h*h*(a@b - b@a))
    return np.log(max(abs(np.linalg.eigvals(U))))/period


def cubic(z, w):
    return (growth(z, w, 1) - growth(z, w, -1))/z**3


errors = []
for w in (10, 20, 40):
    value = (4*cubic(.1, w) - cubic(.2, w))/3
    errors.append(abs(value/target - 1))
    print("Frequency", w, "scaled cubic response", round(value, 6), "limit", round(target, 6))
assert errors[2] < errors[1] < errors[0] and errors[2] < .02
