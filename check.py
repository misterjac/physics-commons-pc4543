"""Exact checks for the one-mode extremizer, the time windows and (1)."""
from fractions import Fraction as Q
from math import isqrt


def root(value):
    top, bottom = isqrt(value.numerator), isqrt(value.denominator)
    assert Q(top * top, bottom * bottom) == value
    return Q(top, bottom)


def main():
    low, high, size = Q(1, 4), Q(7, 2), 13
    amplitudes = [low] * 12 + [high]  # in units 1/sqrt(size)
    assert sum(a*a for a in amplitudes) == size
    eta = (sum(amplitudes) / size) ** 2
    theta = low ** 2
    fraction = (root(eta) - root(theta))**2 / (1 + theta - 2*root(eta*theta))
    assert fraction == Q(sum(a*a > theta for a in amplitudes), size) == Q(1,13)
    doubled = amplitudes + [-a for a in amplitudes]
    assert sum(doubled) == 0
    assert sum(a*a for a in doubled) == 2*size
    assert (sum(abs(a) for a in doubled)/(2*size))**2 == eta
    count = 0
    for i in range(1, 21):
        for j in range(i):
            t, e = Q(j,20), Q(i,20)  # t=sqrt(theta), e=sqrt(eta)
            rho = (e-t)**2/(1+t*t-2*e*t)
            assert 0 < rho <= 1
            assert e > (1-rho)*t
            assert (e-(1-rho)*t)**2 == rho*(1-(1-rho)*t*t)
            count += 1
    early_mass = (Q(1,2)-Q(1,4))/(1-Q(1,4))
    central_mass = Q(1,16)/Q(23,24)**2
    assert early_mass == Q(1,3) and central_mass == Q(36,529)
    assert early_mass-central_mass > Q(1,4)
    print("Sharp fraction at eta=1/4, theta=1/16:", fraction)
    print("Charge-null doubled extremizer: 2 of 26 sites")
    print("Exact inverse-overlap identities:", count)
    print("Two-window guaranteed annular fraction:", early_mass-central_mass)


if __name__ == "__main__":
    main()
