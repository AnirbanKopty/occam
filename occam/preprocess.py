"""Preprocessing: CBC parameters -> the core's template inputs tau_minus, tau_plus and |h(f)|^2.

All masses are detector-frame, in solar masses. Spins are aligned (z components only).

- ``tau_minus``: Newtonian chirp time from ``f_lower`` (paper Eq. 19; spins not included).
- ``tau_plus``: ``qnm_factor`` times the quasi-normal-mode damping time, ``0.05537 (m1 + m2) 1e-3`` s (Berti et al.
  2009, Eq. 85, with the final mass approximated by ``m1 + m2``; paper Eq. 20).
- ``template_power``: ``|h_+(f)|^2`` of the time-domain template (inclination 0, phase 0, 1000 Mpc) zero-padded to the
  segment length. Only the shape matters: the core rescales it to the measured SNR. The merger is not moved to index
  0, since a cyclic time shift only changes the phase of ``h(f)``.
"""
from functools import lru_cache
from typing import NamedTuple

from pycbc.conversions import tau0_from_mass1_mass2
from pycbc.types import FrequencySeries
from pycbc.waveform import get_td_waveform

__all__ = ["TemplateInputs", "tau_minus", "tau_plus", "template_power", "preprocess"]

QNM_DAMPING_COEFF = 0.05537e-3    # s per solar mass of final mass
TEMPLATE_DISTANCE = 1000.0        # Mpc; arbitrary, the core rescales the template


class TemplateInputs(NamedTuple):
    """Template inputs of one event for the core."""
    tau_minus: float              # s, window before the merger
    tau_plus: float               # s, window after the merger
    h_power: FrequencySeries      # |h(f)|^2 on the segment's frequency grid (arbitrary normalization)


def _check_masses(mass1: float, mass2: float) -> None:
    """Raise unless both masses are positive."""
    if not (mass1 > 0 and mass2 > 0):
        raise ValueError(f"masses must be positive, got mass1={mass1}, mass2={mass2}")


def tau_minus(mass1: float, mass2: float, f_lower: float) -> float:
    """Chirp time in seconds: ``pycbc.conversions.tau0_from_mass1_mass2(mass1, mass2, f_lower)``."""
    _check_masses(mass1, mass2)
    if not f_lower > 0:
        raise ValueError(f"f_lower must be positive, got {f_lower}")
    return float(tau0_from_mass1_mass2(mass1, mass2, f_lower))


def tau_plus(mass1: float, mass2: float, qnm_factor: float = 10) -> float:
    """Window after the merger in seconds: ``qnm_factor * 0.05537e-3 * (mass1 + mass2)``.

    ``0.05537e-3 * M`` s is the damping time of the fundamental quasi-normal mode of the remnant black hole
    (about ``11.24 G M / c^3``), with the final mass ``M`` approximated by ``mass1 + mass2`` (paper Eq. 20).

    Reference: E. Berti, V. Cardoso and A. O. Starinets, "Quasinormal modes of black holes and black branes",
    Class. Quantum Grav. 26, 163001 (2009), Eq. 85, https://doi.org/10.1088/0264-9381/26/16/163001.
    """
    _check_masses(mass1, mass2)
    if not qnm_factor >= 0:
        raise ValueError(f"qnm_factor must be non-negative, got {qnm_factor}")
    return qnm_factor * QNM_DAMPING_COEFF * (mass1 + mass2)


def _n_samples(delta_t: float, duration: float) -> int:
    """Number of samples of a ``duration`` s segment at ``delta_t``; it must be a whole, even number (so the
    one-sided spectrum has ``N/2 + 1`` bins)."""
    if not (delta_t > 0 and duration > 0):
        raise ValueError(f"delta_t and duration must be positive, got delta_t={delta_t}, duration={duration}")
    n = round(duration / delta_t)
    if abs(n * delta_t - duration) > 1e-9 * duration or n % 2:
        raise ValueError(f"duration={duration} s must be an even number of samples of delta_t={delta_t} s")
    return n


@lru_cache(maxsize=256)
def _template_power_cached(mass1: float, mass2: float, spin1z: float, spin2z: float, approximant: str,
                           f_lower: float, delta_t: float, duration: float) -> FrequencySeries:
    """Generate the template, zero-pad it to the segment and return ``|h(f)|^2``. Cached on all arguments, so the
    caller (``template_power``) must pass hashable values and hand out copies."""
    n = _n_samples(delta_t, duration)
    try:
        hp, _ = get_td_waveform(approximant=approximant, mass1=mass1, mass2=mass2, spin1z=spin1z, spin2z=spin2z,
                                distance=TEMPLATE_DISTANCE, inclination=0, coa_phase=0, delta_t=delta_t,
                                f_lower=f_lower)
    except Exception as err:
        raise ValueError(f"cannot generate the {approximant} template for mass1={mass1}, mass2={mass2}, "
                         f"spin1z={spin1z}, spin2z={spin2z}, f_lower={f_lower}: {err}") from err
    if len(hp) > n:
        raise ValueError(f"the template for mass1={mass1}, mass2={mass2} is longer ({hp.duration:.1f} s) than the "
                         f"segment ({duration} s)")
    hp.resize(n)
    return abs(hp.to_frequencyseries()) ** 2


def template_power(mass1: float, mass2: float, *, spin1z: float = 0.0, spin2z: float = 0.0,
                   approximant: str = "IMRPhenomD", f_lower: float, delta_t: float,
                   duration: float) -> FrequencySeries:
    """``|h_+(f)|^2`` of the template on the frequency grid of a segment of ``duration`` s sampled at ``delta_t``.

    Returns a real ``FrequencySeries`` with ``duration / (2 delta_t) + 1`` bins and ``delta_f = 1 / duration``.
    Results are cached; each call returns its own copy.
    """
    _check_masses(mass1, mass2)
    power = _template_power_cached(float(mass1), float(mass2), float(spin1z), float(spin2z), str(approximant),
                                   float(f_lower), float(delta_t), float(duration))
    return power.copy()


def preprocess(mass1: float, mass2: float, *, spin1z: float = 0.0, spin2z: float = 0.0,
               approximant: str = "IMRPhenomD", f_lower: float, delta_t: float, duration: float,
               qnm_factor: float = 10) -> TemplateInputs:
    """Template inputs of one event: ``TemplateInputs(tau_minus, tau_plus, h_power)``.

    Parameters
    ----------
    mass1, mass2 : float
        Detector-frame component masses in solar masses (e.g. the trigger template's).
    spin1z, spin2z : float
        Aligned spin components (used by the waveform only; ``tau_minus`` ignores spins).
    approximant : str
        Time-domain approximant for ``pycbc.waveform.get_td_waveform``.
    f_lower : float
        Lower frequency in Hz, for the waveform and the chirp time.
    delta_t, duration : float
        Sample spacing and length of the strain segments, in seconds.
    qnm_factor : float
        Number of quasi-normal-mode damping times kept after the merger.
    """
    return TemplateInputs(
        tau_minus=tau_minus(mass1, mass2, f_lower),
        tau_plus=tau_plus(mass1, mass2, qnm_factor),
        h_power=template_power(mass1, mass2, spin1z=spin1z, spin2z=spin2z, approximant=approximant,
                               f_lower=f_lower, delta_t=delta_t, duration=duration),
    )
