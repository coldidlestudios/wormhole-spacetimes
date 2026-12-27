"""Small independent controls for Papers I and III.

Written for this archive. No submitted code is imported. The two signs in the
delay example use conjugate conventions. The power comparison distinguishes
use of a common parity formula from an independent boundary readout.
"""
from math import cosh, exp, hypot, log, pi, sqrt
from fractions import Fraction
import numpy as np
from scipy.integrate import solve_ivp
from broad import shooting


def train(phi, sign):
    delay = .5 * np.exp(sign * 1j * phi)
    j = np.arange(3)
    a = .5 * np.tril(delay ** (j[:, None] - j))
    return a


def energy(a, f):
    g = a @ f
    return np.vdot(g, g).real


def signal():
    # Check both signs. Paper I uses the positive sign.
    minus, plus = (train(pi / 2, s) for s in (-1, 1))
    np.testing.assert_allclose(minus.conj(), plus)
    f = np.array([1, -1j, 0]) / sqrt(2)
    for a, exact in ((minus, 61/128), (plus, 21/128)):
        assert abs(energy(a, f) - exact) < 1e-14
    _, s, vh = np.linalg.svd(minus)
    v = vh[0].conj()
    v *= np.exp(-1j * np.angle(v[0]))
    b = np.linalg.inv(minus)
    inp, out = b @ b.conj().T, b.conj().T @ b
    np.testing.assert_allclose(np.diag(inp), [4, 5, 5])
    np.testing.assert_allclose(np.diag(out), [5, 5, 4])
    np.testing.assert_allclose(inp @ v, v / s[0]**2, atol=2e-14)
    assert abs(energy(minus, v) - .5380208915) < 1e-10
    assert abs(energy(minus, v.conj()) - .1419706826) < 1e-10
    print("I. Fixed input, signs - and + at pi/2:", energy(minus, f), energy(plus, f))
    print("Negative sign, optimal input", v)
    print("Energy for this input and its conjugate", energy(minus, v), energy(minus, v.conj()))
    # The three cube roots of unity annihilate each nonconstant harmonic here.
    phases = [train(2*pi*j/3, -1) for j in range(3)]
    gram = sum(a.conj().T @ a for a in phases) / 3
    weights = [sum(Fraction(1, 4**m) for m in range(1, 4-j)) for j in range(3)]
    assert weights == [Fraction(21,64), Fraction(5,16), Fraction(1,4)]
    np.testing.assert_allclose(gram, np.diag(list(map(float, weights))), atol=1e-14)
    assert all(abs(energy(a, np.eye(3)[0]) - 21/64) < 1e-14 for a in phases)
    print("Phase-average diagonal", *(str(x) for x in weights))
    print("A unit input in the first interval gives 21/64 for every phase by inspection.")


def riccati(k, xcut, potential):
    # Outgoing data at +X. Real part of log(u(-X)/u(X)) is the last entry.
    def fun(x, y):
        p, q, _ = y
        return potential(x)-k*k-p*p+q*q, -2*p*q, p
    sol = solve_ivp(fun, (xcut, -xcut), [0., k, 0.], method="DOP853",
                    rtol=3e-13, atol=1e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    p, q, change = sol.y[:, -1]
    return 2 * (log(2*k / hypot(p, k+q)) - change)


def stepped(k, xcut, potential, count):
    # Propagate (u,u'/k) from both unit columns. Renormalize every step.
    def norm_log(a, b):
        h = xcut / count
        change = 0.
        for i in range(count):
            x = i * h
            l, m, r = ((potential(t)-k*k)/k for t in (x, x+h/2, x+h))
            a1, b1 = k*b, l*a
            a2, b2 = k*(b+h*b1/2), m*(a+h*a1/2)
            a3, b3 = k*(b+h*b2/2), m*(a+h*a2/2)
            a4, b4 = k*(b+h*b3), r*(a+h*a3)
            a += h*(a1+2*a2+2*a3+a4)/6
            b += h*(b1+2*b2+2*b3+b4)/6
            mag = hypot(a, b)
            change += log(mag)
            a, b = a/mag, b/mag
        return change
    return -2*(norm_log(1., 0.)+norm_log(0., 1.))


def scattering():
    print("IV. Controls on transmitted power")
    k = .7
    for x, v, target in ((pi/(6*k), 0., 1.), (.5/k, 2*k*k, cosh(1.)**-2)):
        lr = riccati(k, x, lambda t: v)
        ls = stepped(k, x, lambda t: v, 1000)
        assert max(abs(exp(y)-target) for y in (lr, ls)) < 2e-12
        print("Constant potential, predicted and backward readout", v, target, exp(lr))
    k = .3
    def potential(x):
        return 2*(1+x*x)**(-.25)
    for x, decimal, _ in shooting(k, 4, [50, 280], 2e-13):
        reference = decimal * log(10.)
        backward = riccati(k, x, potential)
        coarse, fine = (stepped(k, x, potential, n) for n in (16000, 32000))
        assert abs(reference-backward) < 1e-9
        assert abs(fine-backward) < 1e-8
        assert abs(fine-backward) < abs(coarse-backward)
        print(f"X={x:g} backward power {exp(backward):.10e}")
        print("Differences in ln T, phase method and RK4 (16k,32k) minus backward",
              *(f"{u-backward:.4e}" for u in (reference, coarse, fine)))
        if x == 280:
            assert exp(backward) > 1.17e-162
    print("No tail inference uses these two cuts alone. See broad_certificate.py.")


if __name__ == "__main__":
    signal()
    scattering()
