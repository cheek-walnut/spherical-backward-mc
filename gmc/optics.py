"""Layer optics of one wavelength, read from the MYSTIC input tree of Figure 1 (the same files uvspec reads).

Layers are homogeneous spherical shells between consecutive levels. Index 0 is the lowest layer. All coefficients are
per km. Scatterer order everywhere: 0 Rayleigh, 1 tropospheric aerosol, 2 stratospheric aerosol.
"""
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Optics:
    z: np.ndarray  # level heights, ascending, km (n+1)
    ext: np.ndarray  # extinction per layer, 1/km (n)
    sca: np.ndarray  # scattering per layer and scatterer, 1/km (n, 3)
    mu: np.ndarray  # aerosol phase table abscissa cos(theta), ascending (m)
    p11: np.ndarray  # aerosol phase functions normalised to mean 1 over the sphere (2, m)
    cdf: np.ndarray  # their cumulative distributions in mu (2, m)
    albedo: float
    depol: float
    radius: float
    wavelength_nm: float

    def __post_init__(self):
        validate_coefficients(self)

    @property
    def sca_total(self):
        return self.sca.sum(1)


def _nonnegative(values, source):
    if not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError(f'E_OPTICS: {source} must be finite and nonnegative')


def validate_coefficients(opt):
    _nonnegative(opt.ext, 'layer extinction')
    _nonnegative(opt.sca, 'layer scattering')
    if not (0 <= opt.albedo <= 1 and 0 <= opt.depol <= 1):
        raise ValueError(f'E_OPTICS: albedo {opt.albedo} and depolarisation {opt.depol} must lie in [0, 1]')
    # relative slack for round-off in ext = scattering + absorption
    if np.any(opt.sca.sum(1) > opt.ext * (1 + 1e-9)):
        raise ValueError('E_OPTICS: layer scattering exceeds extinction (single-scattering albedo above one)')


def _column(path, col=1):
    rows = [line.split() for line in Path(path).read_text().splitlines() if line.strip() and not line.startswith('#')]
    a = np.array(rows, float)
    order = np.argsort(a[:, 0])
    return a[order, 0], a[order][:, 1:] if col is None else a[order, col]


def _cdl(path, name):
    m = re.search(rf'^\s*{name}\s*=\s*([^;]*);', Path(path).read_text(), re.MULTILINE)
    if not m:
        raise ValueError(f'E_CDL_FIELD: {name} not in {path}')
    return np.array([float(x) for x in m.group(1).replace('_', 'nan').split(',')])


def _species(path, wavelength_nm):
    """ext (1/km per unit profile density), single-scattering albedo and the phase table of one species at one wavelength."""
    wl = _cdl(path, 'wavelen') * 1000.0
    i = int(np.argmin(abs(wl - wavelength_nm)))
    if abs(wl[i] - wavelength_nm) > 1e-3:
        raise ValueError(f'E_SPECIES_WAVELENGTH: {wavelength_nm} nm is not on the grid of {path}')
    n = len(wl)
    theta = _cdl(path, 'theta').reshape(n, -1)[i]
    phase = _cdl(path, 'phase').reshape(n, -1)[i]
    mu = np.cos(np.deg2rad(theta))
    order = np.argsort(mu)
    return _cdl(path, 'ext')[i], _cdl(path, 'ssa')[i], mu[order], phase[order]


def load(tree, wl_index, albedo, variant='11', depol=0.03, radius=6371.0):
    tree = Path(tree)
    w = tree / f'wl_{wl_index:02d}'
    wavelength = float((w / 'solar.dat').read_text().split('\n')[1].split()[0])
    z, tau_sca = _column(w / 'tau_sca.dat')
    # Absorption optical depth: the Figure 1 tree keeps one file per absorber variant, the multi-state trees keep
    # the summed absorbers beside the scattering file.
    abs_file = tree / f'abs_{variant}' / f'wl_{wl_index:02d}.dat'
    if not abs_file.is_file():
        abs_file = w / 'tau_abs.dat'
    if not abs_file.is_file():
        raise ValueError(f'E_ABS_FILE: neither abs_{variant}/wl_{wl_index:02d}.dat nor wl_{wl_index:02d}/tau_abs.dat in {tree}')
    z2, tau_abs = _column(abs_file)
    _nonnegative(tau_sca, w / 'tau_sca.dat')
    _nonnegative(tau_abs, abs_file)
    z3, dens = _column(tree / 'species_profile.dat', None)
    _nonnegative(dens, tree / 'species_profile.dat')
    if not (np.array_equal(z, z2) and np.array_equal(z, z3)):
        raise ValueError('E_LEVEL_GRIDS: the optical-depth and species files use different levels')
    dz = np.diff(z)
    # A row at level z holds the layer above it; the top row is empty.
    if tau_sca[-1] or tau_abs[-1] or dens[-1].any():
        raise ValueError('E_TOP_ROW: the top level row should be empty')
    sca = np.zeros((len(dz), 3))
    sca[:, 0] = tau_sca[:-1] / dz
    ext = sca[:, 0] + tau_abs[:-1] / dz
    mus, p11 = None, []
    for k, name in enumerate(('tropo', 'strato')):
        e, ssa, mu, ph = _species(tree / 'speclib' / f'{name}.cdl', wavelength)
        _nonnegative(e, f'{name} extinction')
        if mus is not None and not np.array_equal(mu, mus):
            raise ValueError('E_PHASE_GRIDS: the two species use different angle grids')
        if (len(mu) < 2 or mu[0] != -1 or mu[-1] != 1 or not np.all(np.diff(mu) > 0)
                or not np.isfinite(ph).all() or np.any(ph < 0) or not np.any(ph > 0)):
            raise ValueError(f'E_PHASE_SUPPORT: {name} needs a full cosine grid and a nonnegative phase function')
        mus = mu
        ph = ph / (np.trapezoid(ph, mu) / 2.0)
        p11.append(ph)
        ext += dens[:-1, k] * e
        sca[:, 1 + k] = dens[:-1, k] * e * ssa
    p11 = np.array(p11)
    cdf = np.concatenate([np.zeros((2, 1)), np.cumsum(0.5 * (p11[:, 1:] + p11[:, :-1]) * np.diff(mus), axis=1)], axis=1)
    cdf /= cdf[:, -1:]
    positive = (p11[:, :-1] > 0) | (p11[:, 1:] > 0)
    if not np.isfinite(cdf).all() or np.any(positive & (np.diff(cdf, axis=1) <= 0)):
        raise ValueError('E_PHASE_SUPPORT: positive phase mass lost in the tabulated CDF')
    return Optics(z=z, ext=ext, sca=sca, mu=mus, p11=p11, cdf=cdf, albedo=float(albedo), depol=float(depol),
                  radius=float(radius), wavelength_nm=wavelength)


def rayleigh(tau_file, albedo=0.0, depol=0.03, radius=6371.0, wavelength_nm=float('nan')):
    """Pure Rayleigh atmosphere from a two-column file: level height in km, scattering optical thickness of the layer above
    it (the layout of the IPRT phase E files). No absorption, no aerosol."""
    z, tau = _column(tau_file)
    _nonnegative(tau, tau_file)
    if tau[-1]:
        raise ValueError('E_TOP_ROW: the top level row should be empty')
    sca = np.zeros((len(z) - 1, 3))
    sca[:, 0] = tau[:-1] / np.diff(z)
    flat = np.array([-1.0, 1.0])  # placeholder aerosol tables; their scattering fractions are zero
    return Optics(z=z, ext=sca[:, 0].copy(), sca=sca, mu=flat, p11=np.ones((2, 2)), cdf=np.tile([0.0, 1.0], (2, 1)),
                  albedo=float(albedo), depol=float(depol), radius=float(radius), wavelength_nm=float(wavelength_nm))
