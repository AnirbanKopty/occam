"""Synthetic strains for the tests: aLIGO design PSD, Gaussian noise and IMRPhenomD signals (test-only code)."""
import numpy as np
from pycbc.conversions import tau0_from_mass1_mass2
from pycbc.filter import sigma
from pycbc.noise import noise_from_psd
from pycbc.psd import AdvVirgo, aLIGOZeroDetHighPower
from pycbc.types import TimeSeries
from pycbc.waveform import get_td_waveform

SAMPLE_RATE = 1024
DELTA_T = 1.0 / SAMPLE_RATE
F_LOWER = 20.0


def design_psd(duration):
    """aLIGO zero-detuned high-power PSD on the grid of a ``duration`` s segment, positive from 19 Hz."""
    n_freq = int(duration * SAMPLE_RATE) // 2 + 1
    return aLIGOZeroDetHighPower(n_freq, 1.0 / duration, F_LOWER - 1.0)


def virgo_psd(duration):
    """Advanced Virgo PSD on the grid of a ``duration`` s segment, positive from 19 Hz."""
    n_freq = int(duration * SAMPLE_RATE) // 2 + 1
    return AdvVirgo(n_freq, 1.0 / duration, F_LOWER - 1.0)


def signal(m1, m2, *, start, t_coa, duration, psd, snr, coa_phase=0.0):
    """Plus polarization (inclination 0) with its merger at ``t_coa`` in a ``duration`` s segment from ``start``,
    scaled to the optimal SNR ``snr`` with ``psd``."""
    hp, _ = get_td_waveform(approximant="IMRPhenomD", mass1=m1, mass2=m2, distance=1000, inclination=0,
                            coa_phase=coa_phase, delta_t=DELTA_T, f_lower=F_LOWER)
    n = int(duration * SAMPLE_RATE)
    merger_offset = -float(hp.start_time)              # s from the first sample to the merger
    # PyCBC pads the waveform with (near) zeros before f_lower; only the chirp itself (about tau0) must fit, the
    # padding may wrap around the segment.
    if not tau0_from_mass1_mass2(m1, m2, F_LOWER) + 1.0 < t_coa - start < duration - 1.0 or len(hp) > n:
        raise ValueError("the signal does not fit inside the segment")
    hp.resize(n)
    hp = hp.cyclic_time_shift(t_coa - start - merger_offset)
    hp = TimeSeries(hp.numpy().copy(), delta_t=DELTA_T, epoch=start)
    return hp * (snr / sigma(hp, psd, low_frequency_cutoff=F_LOWER))


def noise(*, start, duration, psd, seed):
    n = int(duration * SAMPLE_RATE)
    return TimeSeries(noise_from_psd(n, DELTA_T, psd, seed=seed).numpy(), delta_t=DELTA_T, epoch=start)


def zeros(*, start, duration):
    return TimeSeries(np.zeros(int(duration * SAMPLE_RATE)), delta_t=DELTA_T, epoch=start)
