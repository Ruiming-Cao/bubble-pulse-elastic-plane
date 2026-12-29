"""Work, neutral resistance and observation windows for a single closed pulse.

Run with Python 3, NumPy and SciPy. All results go to stdout. The checks
below test numerical convergence. They do not certify global optimality.
The model is incompressible, prescribed back pressure, and the dissipated
energy is integrated over the entire plane. A finite observation interval
starts with the pulse; reported extra times start at its end, pi*T.
"""
import numpy as np
from numpy import pi
from scipy.optimize import brentq, root
from scipy.special import roots_legendre


T, R, H, RHO, SOUND = 1e-4, 5e-4, 5e-3, 1e3, 1500.
D0 = 2*RHO*H/T
K0 = D0/T
Q0 = pi*R**3/T                 # R is based on the maximum volume increment
IR = RHO*Q0**2*T/(16*H**2)
W0 = 4*H*IR/T
DX, EX, EC = 0.7157417940, 1.5513330913, 1.790762575
LEVELS = (0.90, 0.95, 0.99)


def drive(z):
    """Laplace transform of q' on [0, pi]; q'(pi-t) = q'(t)."""
    return 8*z*z*(1+np.exp(-pi*z))/((1+z*z)*(9+z*z))


def spectral(z):
    """Closed form of the prescribed pulse average of Omega^2/(Omega^2+z^2)."""
    z2 = z*z
    return (0.5/(1+z2) + 4.5/(9+z2)
            + 64*z**3*(1+np.exp(-pi*z))/(pi*((1+z2)*(9+z2))**2))


class Plane:
    def __init__(self, order, mu, step):
        # Panels [0, 2^-12], [2^j, 2^(j+1)] up to 64.
        nodes, weights = roots_legendre(order)
        edges = np.r_[0., 2.**np.arange(-12, 7)]
        half = np.diff(edges)[:, None]/2
        x = (edges[:-1, None]+half*(1+nodes)).ravel()
        self.b = np.exp(-x)*(half*weights).ravel()
        self.r = 1/(1+mu*x)
        self.y = x*self.r
        self.step = step
        np.testing.assert_allclose(self.b.sum(), 1., atol=2e-14, rtol=0.)

    def poles(self, d, eps):
        p = d*self.y/2
        g = np.sqrt(p*p-eps*self.y+0j)
        # The chosen fixed nodes miss any repeated poles and the removable
        # singularities at + or - i and + or - 3i. Check before evaluation.
        a, c = p+g, p-g
        if min(np.min(abs(a-c)), np.min(abs(1+a*a)), np.min(abs(9+a*a))) < 1e-10:
            raise ArithmeticError("Change quadrature order to avoid a removable singularity")
        return a, c

    def observables(self, d, eps):
        # Transfer U = r p^2/(p^2+d y p+eps y), r = (1+mu x)^-1.
        # Cancel d y = a+c before evaluating w. At d=0 this gives w(0+).
        a, c = self.poles(d, eps)
        f, g = a*spectral(a), c*spectral(c)
        j = 2*self.b @ (self.y*((f-g)/(a-c)).real)-1
        w = self.b @ (self.r*((a*f-c*g)/(a-c)).real)
        return j, w

    def slope(self, d, eps):
        h = self.step
        def w(k):
            return self.observables(d+k*h, eps)[1]
        # At zero, the finite-time work formula extends analytically through
        # d = 0. Negative arguments only differentiate this continuation.
        return (w(-2)-8*w(-1)+8*w(1)-w(2))/(12*h)

    def retune(self):
        def equations(pair):
            d, eps = pair
            return self.observables(d, eps)[0], self.slope(d, eps)
        sol = root(equations, [0.60, 2.1], tol=1e-9)
        d, eps = sol.x
        if not sol.success or np.linalg.norm(sol.fun, np.inf) > 2e-9:
            raise ArithmeticError("Joint root failed")
        assert self.slope(d-0.001, eps) > 0 > self.slope(d+0.001, eps)
        return d, eps

    def residual(self, t, d, eps):
        # t is extra time divided by T. V and Z omit the common factor r.
        a, c = self.poles(d, eps)
        f = drive(a)*np.exp(-a*t)
        g = drive(c)*np.exp(-c*t)
        v = ((a*f-c*g)/(a-c)).real
        z = ((g-f)/(a-c)).real
        return self.b @ (self.r*(v*v + eps*self.y*z*z))/(2*pi)

    def weak(self, u, eps):
        # u=d*t stays fixed as d -> 0+. Use modal energy, not a fit.
        h2 = abs(drive(1j*np.sqrt(eps*self.y)))**2
        return self.b @ (self.r*np.exp(-u*self.y)*h2)/(2*pi)

    def windows(self, d, eps):
        j, w = self.observables(d, eps)
        if d:
            def rem(u):
                return self.residual(u/d, d, eps)/w
        else:
            def rem(u):
                return self.weak(u, eps)/w
            np.testing.assert_allclose(rem(0), 1., atol=2e-9, rtol=0.)
            np.testing.assert_allclose(self.residual(0, 0, eps), w, atol=2e-9, rtol=0.)
        def gate(level):
            return (brentq(lambda u: rem(u)-(1-level), 0., 40.)
                    if rem(0) > 1-level else 0.)
        # Entries after the remaining fraction are extra times in ms for
        # d>0, and dimensionless u thresholds in the weak-damping limit.
        scale = T*1e3/d if d else 1.
        return [d, eps, j, w, W0*w*1e6, rem(0), *(scale*gate(q) for q in LEVELS)]


def calculate(order, late_order, step):
    zero = Plane(order, 0., step)
    mass = Plane(order, 0.1, step)
    # For d=0.01 the residual contains rapid phase oscillations at late times.
    late_zero = Plane(late_order, 0., step)
    late_mass = Plane(late_order, 0.1, step)
    d, eps = mass.retune()
    rows = {
        "original mu=0": zero.windows(DX, EX),
        "same D,K mu=.1": mass.windows(DX, EX),
        "retuned mu=.1": mass.windows(d, eps),
        "near end mu=0": late_zero.windows(0.01, EC),
        "same D,K mu=.1*": late_mass.windows(0.01, EC),
        "limit mu=0": zero.windows(0., EC),
        "limit mu=.1": mass.windows(0., EC),
    }
    scan = []
    for e in (EX, EC):
        dn = brentq(lambda s: mass.observables(s, e)[0], 0.1, 2.)
        ds = brentq(lambda s: mass.slope(s, e), 0.1, 3.)
        wn = mass.observables(dn, e)[1]
        js, ws = mass.observables(ds, e)
        assert mass.slope(ds-0.001, e) > 0 > mass.slope(ds+0.001, e)
        scan.append([e, dn, ds, wn, ws, js, wn/ws])
    end = brentq(lambda e: mass.slope(0., e), 2.2, 2.6)
    scan.append([end, *mass.observables(0., end)])
    return rows, scan


def main():
    previous = None
    for order, late, step in [(16, 240, 4e-4), (32, 360, 2e-4), (54, 480, 1e-4)]:
        rows, scan = calculate(order, late, step)
        values = np.concatenate([*rows.values(), *scan])
        if previous is not None:
            np.testing.assert_allclose(values, previous, atol=2e-8, rtol=2e-9)
            print("orders %d/%d, step %.1e, maximum absolute change %.3g" %
                  (order, late, step, max(abs(values-previous))))
        previous = values
    print("D0=%.9g Pa s/m, K0=%.9g Pa/m, ell=%.9g, pulse=%.9g ms"
          % (D0, K0, 2*H/(SOUND*T), 1e3*pi*T))
    print("Q0=%.9g m^3/s, I_R=%.9g N s, W0=%.9g J" % (Q0, IR, W0))
    print("Additional times in ms after shut-off. Limit rows give u=d*time/T.")
    print("The * row uses the same D,K as the preceding near-end row.")
    print("%-17s" % "case", *(f"{v:>13}" for v in
          ["d", "epsilon", "J", "w", "W (microJ)", "after/W", "90%", "95%", "99%"]))
    for label, data in rows.items():
        print(f"{label:17s}", *(f"{v:13.9f}" for v in data))
    print("mu=0.1, numerical neutral points and local maxima")
    print("    epsilon          dn          ds          wn          ws          Js       wn/ws")
    for data in scan[:2]:
        print(*(f"{v:11.8f}" for v in data))
    print("mu=0.1, w_d(0+)=0 at epsilon=%.8f, J(0+)=%.8f, w(0+)=%.8f" % tuple(scan[-1]))


if __name__ == "__main__":
    main()