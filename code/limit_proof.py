"""Unique optimum in the high-stiffness limit of the cosine pulse.

Run with Python >= 3.9 and assertions enabled. Only standard-library
arithmetic and the outward-rounded intervals of single_coincidence.py.
s = 1/lambda, D = (1+s^2)(9+s^2), h = exp(-pi*s)
B(s) = s[5 - s^2 Y(s)] = N/D - 64 s^6 (1+h)/(pi D^2)
L = pi D^3 B'(s)/s^6 = pi U/s^6 + Q/s + (Q/s+64*pi*D) h.
All polynomial coefficients below are stored in ascending order.
"""
from fractions import Fraction as R
from math import factorial
from single_coincidence import I, as_i, pi, decay, Y

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def add(*terms):
    return [sum(p[i] for p in terms if i < len(p))
            for i in range(max(map(len, terms)))]


def scale(c, p):
    return [c*a for a in p]


def mul(a, b):
    p = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return p


def diff(p):
    return [i*p[i] for i in range(1, len(p))]


def eval_poly(p, s):
    v = as_i(0)
    for c in reversed(p):
        v = v*s + c
    return v


D = [9, 0, 10, 0, 1]
N = [0, 45, 0, 41]
U = mul(D, add(mul(diff(N), D), scale(-1, mul(N, diff(D)))))
Q = add([0]+scale(128, diff(D)), scale(-384, D))
# L' = pi*P/s^7 + R0/s^2 + h*(R0/s^2 + pi*R1/s - 64*pi^2 D).
P = add([0]+diff(U), scale(-6, U))
R0 = add([0]+diff(Q), scale(-1, Q))
R1 = add([0]+scale(64, diff(D)), scale(-1, Q))
assert P == [-21870, 0, -39852, 0, -18900, 0, 0, 0, -270, 0, -164]
assert R0 == [3456, 0, -1280, 0, 384]
assert R1 == [3456, 0, 2560, 0, 128]

# The s^2 term in the h coefficient is negative. Bound the remaining
# positive terms after multiplying by s^3, using h*s^k <= k! / pi^k.
assert 384 < 640*3**2
bound = sum(R(c*factorial(i+2), 3**(i+1)) for i,c in enumerate(R1))
bound += R(3456, 3)
assert bound < 6200
# The non-exponential part contains -s*(164*pi*s^2-384*s+270*pi).
assert 384**2 < 4*164*270*3**2
# 3456/s^2 <= 1280 for s >= 2, and <= 6912/s^3 below 2.
assert 3456 < 4*1280 and 6912 + 6200 < 18900*3
# L decreases strictly, from +infinity to -infinity.


def L(s):
    q = eval_poly(Q, s)/s
    return pi*eval_poly(U, s)/(s*s*s*s*s*s) + q + decay(pi*s)*(q+64*pi*eval_poly(D,s))


def check():
    a = as_i('2.84076580154987661218')
    b = as_i('2.84076580154987661219')
    assert L(a) > 0 and L(b) < 0
    s = I(a.l, b.h)
    lam = s.inv()
    peak = s*(5-s*s*Y(s))
    assert lam > R('0.35201775502028921') and lam < R('0.35201775502028922')
    assert peak > R('6.44986629381656') and peak < R('6.44986629381657')
    print("High-stiffness profile: one non-degenerate global maximum.")
    print("Reciprocal ratio in (2.84076580154987661218, 2.84076580154987661219)")
    print("d/epsilon limit in (0.35201775502028921, 0.35201775502028922)")
    print("epsilon*w_peak/log(epsilon) limit in (6.44986629381656, 6.44986629381657)")


if __name__ == '__main__':
    check()
