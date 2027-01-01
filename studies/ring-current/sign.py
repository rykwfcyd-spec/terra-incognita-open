"""Fourier corrector and interval certificate. Run with n m A delta degree."""
import math
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np
from mpmath import iv
from scipy.special import iv as bessel
from scipy.sparse import bmat, csr_matrix, eye
from scipy.sparse.linalg import spsolve


def graph(n, m):
    states = list(combinations(range(n), m))
    index = {s: j for j, s in enumerate(states)}
    moves = [[] for _ in states]
    for j, state in enumerate(states):
        for i in state:
            for d in (-1, 1):
                k = (i+d) % n
                if k not in state:
                    dest = tuple(sorted((set(state)-{i}) | {k}))
                    moves[j].append((index[dest], i, d))
    return moves


def candidate(n, moves, a, delta, degree):
    # v' + L v + j = constant. Fix the constant Fourier mode of v at state 0.
    size = len(moves)
    g, j = {}, {}
    for k in range(-2*degree, 2*degree+1):
        r = delta*bessel(abs(k), a)*np.exp(-2j*np.pi*k*np.arange(n)/n)
        x = np.zeros((size, size), complex)
        j[k] = np.zeros(size, complex)
        for s, row in enumerate(moves):
            for dest, i, d in row:
                x[s, dest] += r[i]
                x[s, s] -= r[i]
                j[k][s] += d*r[i]
        g[k] = csr_matrix(x)
    modes = range(-degree, degree+1)
    mat = bmat([[g[k-l]+1j*k*eye(size) if k == l else g[k-l]
                 for l in modes] for k in modes], format='lil')
    mid = degree*size
    mat[:, mid] = 0
    mat[mid:mid+size, mid] = -1
    v = spsolve(mat.tocsc(), -np.concatenate([j[k] for k in modes]))
    v[mid] = 0
    return v.reshape(-1, size)[degree:].copy()


def certify(n, m, a, delta, degree, radius):
    if not (2 <= m < n and degree > 0 and 0 <= radius < min(a, delta)):
        raise ValueError('require 2 <= m < n, positive degree and positive parameter box')
    moves = graph(n, m)
    v = candidate(n, moves, float(a), float(delta), degree)
    iv.dps = 45
    scale = 1 << 48
    def scalar(x):
        return iv.mpf(x.numerator)/x.denominator
    def coord(x):
        return iv.mpf(round(float(x)*scale))/scale
    A, D, rho = map(scalar, (a, delta, radius))
    K = degree
    # Degree-K Taylor polynomial of exp(A cos(t-iq)), in Fourier coordinates.
    b = [sum(A**k * math.comb(k, (k-l)//2) / (2**k * math.factorial(k))
             for k in range(l, K+1, 2)) for l in range(K+1)]
    tail = D*iv.exp(A)*A**(K+1)/math.factorial(K+1)
    rate_error = tail + rho*(1+D)*iv.exp(A+rho)
    rates = {}
    for i in range(n):
        for l in range(-K, K+1):
            z = -2*l*i*iv.pi/n
            rates[i,l] = D*b[abs(l)]*iv.mpc(iv.cos(z), iv.sin(z))
    def mode(s, k):
        z = v[abs(k), s]
        return iv.mpc(coord(z.real), 0 if k == 0 else coord(z.imag if k > 0 else -z.imag))
    V = [{k: mode(s,k) for k in range(-K,K+1)} for s in range(len(moves))]
    bounds = []
    for s, row in enumerate(moves):
        p = [iv.mpc(0) for _ in range(2*K+1)]
        for k in range(1, K+1):
            p[k] = iv.mpc(0,k)*V[s][k]
        err = iv.mpf(0)
        for dest, i, d in row:
            for k in range(-K,K+1):
                w = V[dest][k] - V[s][k] + (d if k == 0 else 0)
                err += abs(w)*rate_error
                for l in range(max(-K,-k), K+1):
                    p[k+l] += rates[i,l]*w
        err += 2*sum(abs(z) for z in p[1:])
        bounds.append((p[0].real-err, p[0].real+err))
    lo = min(x.a for x, _ in bounds)
    hi = max(x.b for _, x in bounds)
    assert hi < -iv.mpf(87)/1000
    print(n, m, a, delta, degree, radius,
          'negative' if hi < 0 else 'positive' if lo > 0 else 'undecided',
          iv.nstr(lo, 10), iv.nstr(hi, 10), flush=True)


if __name__ == '__main__':
    n, m, a, delta, degree, radius = sys.argv[1:]
    for count in range(2, int(n)) if m == 'all' else [int(m)]:
        certify(int(n), count, Fraction(a), Fraction(delta), int(degree), Fraction(radius))
