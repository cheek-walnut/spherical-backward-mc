"""Shared probability checks and optical-depth sampling for spherical transport."""
from math import isfinite

import numpy as np

_THIN_DEPTH = np.sqrt(np.finfo(float).eps)


def roulette_reference(guide, position, direction, sun):
    """Use the unguided scale when the starting view has zero guide radiance."""
    if guide is None:
        return 0.25
    value = float(guide.radiance(position[None], direction[None], sun)[0])
    return 0.25 if value == 0 else value


def validate_sampling(config):
    """Ensure the event, direction and roulette laws used in the weights have support."""
    if config.guide is not None and not (0 <= 1 - config.alpha_s < 1 and 0 <= 1 - config.alpha_d < 1):
        raise ValueError('E_MIXTURE: alpha_s and alpha_d must lie in (0, 1] with representable complements below one')
    if not (0 < config.r_min <= 1 and isfinite(config.ref) and config.ref > 0 and isfinite(config.floor)):
        raise ValueError('E_ROULETTE: r_min must lie in (0, 1] with positive finite ref and finite floor')
    if config.mode not in ('segment', 'point'):
        raise ValueError(f'E_SCORE_MODE: expected segment or point, got {config.mode!r}')
    if config.nodes < 2 or config.nodes % 2:
        raise ValueError('E_STRATA: nodes must be a positive even count')


def collision_masses(tau_edges):
    """Transmission lost across each interval and transmission through the endpoint."""
    trans = np.exp(-tau_edges)
    mass = trans[:, :-1] - trans[:, 1:]
    # Avoid cancellation when two close optical depths have nearly equal transmission.
    delta = np.diff(tau_edges, axis=1)
    unresolved = (delta > 0) & (delta < _THIN_DEPTH)
    if unresolved.any():
        width = delta[unresolved]
        mass[unresolved] = trans[:, :-1][unresolved] * -np.expm1(-width)
    return mass, trans[:, -1]


def collision_depth(lower, upper, mass, uniform):
    """Conditional optical depth given the selected interval and a uniform draw."""
    start = np.exp(-lower)
    sampled = start - uniform * mass
    target = -np.log(np.maximum(sampled, 1e-300))
    # Preserve the archived arithmetic on resolved intervals. At a rounded
    # endpoint, invert the conditional CDF in optical depth relative to lower.
    delta = upper - lower
    unresolved = ((delta > 0) & (delta < _THIN_DEPTH)) | (sampled < 1e-300)
    if unresolved.any():
        width = delta[unresolved]
        target[unresolved] = lower[unresolved] - np.log1p(uniform[unresolved] * np.expm1(-width))
    return np.clip(target, lower, upper)
