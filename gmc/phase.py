"""Scattering matrices and direction sampling for the Rayleigh + two-aerosol mixture, Stokes components (I, Q, U).

Circular polarisation is left out: the source is unpolarised, Rayleigh has P34 = 0 and the aerosol tables hold P11 only
(scattering by them depolarises), so V stays zero. Phase functions are normalised to mean 1 over the sphere.

A Stokes vector of light travelling along u refers to the frame r(u) = normalise(z x u), l(u) = u x r(u); Q = I_l - I_r.
Any fixed rule u -> r(u) gives the same intensity, as long as the same rule is used at both ends of every flight.
"""
import numpy as np

FOUR_PI = 4.0 * np.pi


def _unit(v, fallback):
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.where(n > 1e-12, v / np.where(n > 1e-12, n, 1.0), fallback)


def frame(u):
    r = _unit(np.cross(np.array([0.0, 0.0, 1.0]), u), np.array([1.0, 0.0, 0.0]))
    return np.cross(u, r), r


def rayleigh_delta(depol):
    return (1.0 - depol) / (1.0 + depol / 2.0)


def rayleigh_p11(mu, depol):
    d = rayleigh_delta(depol)
    return d * 0.75 * (1.0 + mu * mu) + (1.0 - d)


def aerosol_p11(opt, k, mu):
    return np.interp(mu, opt.mu, opt.p11[k])


def aerosol_density(opt, k, mu):
    """Density per unit mu of the table sampler below (piecewise constant, integrates to 1)."""
    i = np.clip(np.searchsorted(opt.mu, mu, side='right') - 1, 0, len(opt.mu) - 2)
    return (opt.cdf[k][i + 1] - opt.cdf[k][i]) / (opt.mu[i + 1] - opt.mu[i])


def p11(opt, frac, mu):
    """Mixture phase function at cos(scattering angle) mu; frac (..., 3) are the scattering fractions."""
    return (frac[..., 0] * rayleigh_p11(mu, opt.depol) + frac[..., 1] * aerosol_p11(opt, 0, mu)
            + frac[..., 2] * aerosol_p11(opt, 1, mu))


def sampling_pdf(opt, frac, mu):
    """Density per steradian of sample() at cos(scattering angle) mu."""
    return (frac[..., 0] * rayleigh_p11(mu, opt.depol) / FOUR_PI
            + (frac[..., 1] * aerosol_density(opt, 0, mu) + frac[..., 2] * aerosol_density(opt, 1, mu)) / (2.0 * np.pi))


def sample_mu(opt, frac, rng):
    m = len(frac)
    pick = rng.random(m) * frac.sum(-1)
    u = rng.random(m)
    # Rayleigh with depolarisation = isotropic with probability 1 - delta, else 0.75 (1 + mu^2)
    z = 2.0 * (2.0 * u - 1.0)
    a = np.cbrt(z + np.sqrt(z * z + 1.0))
    mu = np.where(rng.random(m) < rayleigh_delta(opt.depol), a - 1.0 / a, 2.0 * u - 1.0)
    for k, sel in enumerate(((pick >= frac[:, 0]) & (pick < frac[:, 0] + frac[:, 1]), pick >= frac[:, 0] + frac[:, 1])):
        if sel.any():
            mu[sel] = np.interp(u[sel], opt.cdf[k], opt.mu)
    return np.clip(mu, -1.0, 1.0)


def rotate_about(axis, mu, phi):
    """Unit vectors at angle acos(mu) from axis (m,3), azimuth phi."""
    e1 = _unit(np.cross(axis, np.array([0.0, 0.0, 1.0])), np.array([1.0, 0.0, 0.0]))
    e2 = np.cross(axis, e1)
    s = np.sqrt(np.maximum(1.0 - mu * mu, 0.0))
    return mu[:, None] * axis + s[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)


def sample(opt, frac, axis, rng):
    """Directions around axis drawn from the mixture; returns them and their density per steradian."""
    mu = sample_mu(opt, frac, rng)
    d = rotate_about(axis, mu, rng.random(len(mu)) * 2.0 * np.pi)
    return d, sampling_pdf(opt, frac, mu)


def _rotation(l_from, r_from, l_to):
    c = np.einsum('...j,...j->...', l_to, l_from)
    s = np.einsum('...j,...j->...', l_to, r_from)
    return c * c - s * s, 2.0 * s * c


def row_times_mueller(a, opt, frac, u_in, u_out):
    """a (..., 3) times the mixture matrix for light scattered from travel direction u_in into u_out (mean-1 normalisation).

    a refers to the frame of u_out; the result refers to the frame of u_in.
    """
    mu = np.clip(np.einsum('...j,...j->...', u_in, u_out), -1.0, 1.0)
    n = np.cross(u_in, u_out)
    nn = np.linalg.norm(n, axis=-1, keepdims=True)
    # forward and backward scattering: any plane through the common line will do
    alt = np.cross(u_in, np.where(abs(u_in[..., 2:3]) < 0.9, np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])))
    n = np.where(nn > 1e-10, n, alt)
    n /= np.linalg.norm(n, axis=-1, keepdims=True)
    l_in, r_in = frame(u_in)
    l_out, _ = frame(u_out)
    c1, s1 = _rotation(l_in, r_in, np.cross(u_in, n))  # frame of u_in -> scattering plane
    c2, s2 = _rotation(np.cross(u_out, n), n, l_out)  # scattering plane -> frame of u_out
    d = rayleigh_delta(opt.depol)
    fr = frac[..., 0]
    aer = frac[..., 1] * aerosol_p11(opt, 0, mu) + frac[..., 2] * aerosol_p11(opt, 1, mu)
    f11 = fr * (d * 0.75 * (1.0 + mu * mu) + (1.0 - d)) + aer
    f12 = fr * d * 0.75 * (mu * mu - 1.0)
    f22 = fr * d * 0.75 * (1.0 + mu * mu)
    f33 = fr * d * 1.5 * mu
    # b = a . L(sc -> out)
    b0 = a[..., 0]
    b1 = a[..., 1] * c2 - a[..., 2] * s2
    b2 = a[..., 1] * s2 + a[..., 2] * c2
    # e = b . F
    e0 = b0 * f11 + b1 * f12
    e1 = b0 * f12 + b1 * f22
    e2 = b2 * f33
    # result = e . L(in -> sc)
    return np.stack([e0, e1 * c1 - e2 * s1, e1 * s1 + e2 * c1], -1)
