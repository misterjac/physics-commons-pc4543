"""Finite-volume check in a disordered XXZ ring in the half-filled sector."""
import numpy as np


def ring(length):
    basis = [s for s in range(1 << length) if s.bit_count() == length // 2]
    index = {s: i for i, s in enumerate(basis)}
    density = np.array([[(s >> x & 1) - 0.5 for x in range(length)] for s in basis])
    fields = np.array([0.75, -0.21, 0.13, -0.83, 0.47, 0.24, -0.58, 0.39])
    h = np.diag(density @ fields + 1.13 * (density*np.roll(density, 1, axis=1)).sum(axis=1))
    for i, s in enumerate(basis):
        for x in range(length):
            y = (x + 1) % length
            if (s >> x ^ s >> y) & 1:
                h[index[s ^ (1 << x) ^ (1 << y)], i] += 0.5
    return h, density


def check():
    length = 8
    h, density = ring(length)
    e, vec = np.linalg.eigh(h)
    assert np.min(np.diff(e)) > 1e-8
    shell = np.arange(len(e)//4, 3*len(e)//4)
    gap = e[:, None] - e[shell]
    transition = np.array([vec.T @ (col[:, None]*vec[:, shell]) for col in density.T])
    transition[:, shell, np.arange(len(shell))] = 0
    transition /= np.sqrt(len(shell))
    def gram(mask):
        columns = transition[:, mask]
        return columns.conj() @ columns.T
    static = gram(np.ones_like(gap, dtype=bool))
    chi = np.linalg.eigvalsh(static)[-1]
    assert np.linalg.norm(static @ np.ones(length)) < 1e-12
    v = np.exp(2j*np.pi*np.arange(length)/length)/np.sqrt(length)
    weights = abs(np.einsum("x,xab->ab", v, transition))**2
    s = np.sum(weights)
    def average(t):
        return np.sum(weights*np.sinc(gap*t/(2*np.pi))**2)
    t = 3.0
    late_t = 128*t
    assert average(t) >= 0.5*s and average(late_t) <= s/16
    annulus = (abs(gap) > 1/late_t) & (abs(gap) <= 4/t)
    g = gram(annulus)
    m = np.real(v.conj() @ g @ v)
    assert abs(m-weights[annulus].sum()) < 1e-12
    assert m >= s*(1/3-36/529)
    theta = (m/chi)/4
    predicted = (np.sqrt(m/chi)-np.sqrt(theta))**2/(1+theta-2*np.sqrt(theta*m/chi))
    observed = np.mean(np.diag(g) > theta*chi/length)
    assert observed >= predicted
    modes = np.column_stack((v, v.conj()))
    m2 = np.trace(modes.conj().T @ g @ modes).real / 2
    observed_two = np.mean(np.diag(g) > 0.25*m2*2/length)
    assert observed_two >= 0.25*m2/chi
    # Propagate the observable in the site basis, remove the static elastic term,
    # then integrate its real autocorrelation independently of the gap histogram.
    d = density @ v
    initial = vec[:,shell]
    initial_after_density = d[:,None]*initial
    elastic = np.mean(abs((initial.conj()*initial_after_density).sum(axis=0))**2)
    quad_nodes, quad_weights = np.polynomial.legendre.leggauss(40)
    direct = 0.0
    for node, weight in zip(quad_nodes, quad_weights):
        time = t*(1+node)/2
        prop = (vec*np.exp(-1j*e*time)) @ vec.T
        left = d[:,None]*(prop @ initial)
        right = prop @ initial_after_density
        corr = np.vdot(left, right).real/len(shell) - elastic
        direct += weight*(1-time/t)*corr
    assert abs(direct-average(t)) < 1e-12
    print(f"Sites {length}, charge-sector states {len(e)}, initial shell {len(shell)}")
    print(f"Inelastic s {s:.6f}, static bound {chi:.6f}")
    print(f"Triangular averages over T and 128T relative to s: {direct/s:.6f}, {average(late_t)/s:.6f}")
    print(f"Annular weight relative to s: {m/s:.6f}")
    print(f"Single mode: required site fraction {predicted:.6f}, observed {observed:.6f}")
    print(f"Two modes: required site fraction {0.25*m2/chi:.6f}, observed {observed_two:.6f}")


if __name__ == "__main__":
    check()
