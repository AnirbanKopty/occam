"""Simulated data for the example notebooks: binary-black-hole events in H1, L1 and V1, lensed or not.

Each event is Gaussian noise with design PSDs (aLIGO zero-detuned high power for H1 and L1, Advanced Virgo for V1)
plus an IMRPhenomD signal projected onto each detector. A strongly lensed image is the signal times
sqrt|mu| exp(-i nu pi) (arXiv:2601.22138, Eq. 1); its time delay only sets the arrival time.

``simulate_event`` returns plain PyCBC objects and numbers, as a real analysis would have them: the strain of each
detector (as read from frames) and a trigger per detector (merger time and SNR, as a matched-filter search reports
them). Here the injected values stand in for the trigger: the injected merger time, and the optimal SNR in place of
the matched-filter SNR. The PSDs are given by the caller, who uses the same ones for occam.
"""
from collections.abc import Mapping

import numpy as np
from pycbc.detector import Detector
from pycbc.filter import sigma
from pycbc.noise import noise_from_psd
from pycbc.types import FrequencySeries, TimeSeries
from pycbc.waveform import get_td_waveform

SAMPLE_RATE = 1024                     # Hz
DELTA_T = 1.0 / SAMPLE_RATE
DURATION = 32                          # s, length of every segment
N = DURATION * SAMPLE_RATE
F_LOWER = 20.0                         # Hz
IFOS = ("H1", "L1", "V1")


def _polarizations(src: Mapping[str, float]) -> tuple[TimeSeries, TimeSeries]:
    """h_+ and h_x of a source; the merger is at t = 0 of the waveform's time axis."""
    return get_td_waveform(approximant="IMRPhenomD", mass1=src["mass1"], mass2=src["mass2"],
                           distance=src["distance"], inclination=src["inclination"],
                           coa_phase=src["coa_phase"], delta_t=DELTA_T, f_lower=F_LOWER)


def _lens(h: TimeSeries, mu: float, nu: float) -> TimeSeries:
    """Lensed image of h (Eq. 1 without the time delay): sqrt|mu| exp(-i nu pi) h(f) for f > 0."""
    hf = h.to_frequencyseries()
    return (hf * (np.sqrt(abs(mu)) * np.exp(-1j * np.pi * nu))).to_timeseries()


def _detector_signal(hp: TimeSeries, hc: TimeSeries, ifo: str, src: Mapping[str, float], t_geo: float,
                     start: float) -> tuple[TimeSeries, float]:
    """The signal seen by ``ifo`` in the segment from ``start``, and its merger time there (GPS)."""
    det = Detector(ifo)
    fp, fc = det.antenna_pattern(src["ra"], src["dec"], src["polarization"], t_geo)
    t_coa = t_geo + det.time_delay_from_earth_center(src["ra"], src["dec"], t_geo)
    h = fp * hp + fc * hc
    merger_offset = -float(h.start_time)          # s from the first sample to the merger
    h.resize(N)
    h = h.cyclic_time_shift(t_coa - start - merger_offset)
    return TimeSeries(h.numpy(), delta_t=DELTA_T, epoch=start), t_coa


def simulate_event(source: Mapping[str, float], t_geo: float, seed: int, psds: Mapping[str, FrequencySeries],
                   mu: float | None = None, nu: float = 0.0
                   ) -> tuple[dict[str, TimeSeries], dict[str, dict[str, float]], dict[str, TimeSeries]]:
    """One event in the detectors of ``psds``, in 32 s segments with the merger about 24 s in.

    Parameters
    ----------
    source : dict
        ``mass1``, ``mass2`` (detector frame, solar masses), ``distance`` (Mpc), ``inclination``, ``coa_phase``,
        ``ra``, ``dec``, ``polarization`` (rad).
    t_geo : float
        GPS merger time at the Earth's centre.
    seed : int
        Noise seed; the ``k``-th detector of ``psds`` uses ``seed + k``.
    psds : dict of FrequencySeries
        One-sided PSD of each detector (``N // 2 + 1`` bins of ``1 / DURATION`` Hz): the noise is drawn from it.
    mu, nu : float
        Magnification and Morse factor (0, 1/2 or 1) of a lensed image; ``mu=None`` for an unlensed event.

    Returns
    -------
    strains : dict of TimeSeries
        Signal plus noise in each detector.
    triggers : dict of dict
        ``{"t_coa": merger time (GPS), "snr": optimal SNR}`` in each detector.
    injections : dict of TimeSeries
        The injected signal in the noise in each detector (for plots).
    """
    start = np.floor(t_geo) - 24
    hp, hc = _polarizations(source)
    if mu is not None:
        hp, hc = _lens(hp, mu, nu), _lens(hc, mu, nu)
    strains, triggers, injections = {}, {}, {}
    for k, (ifo, psd) in enumerate(psds.items()):
        signal, t_coa = _detector_signal(hp, hc, ifo, source, t_geo, start)
        noise = noise_from_psd(N, DELTA_T, psd, seed=seed + k)
        strains[ifo] = TimeSeries(noise.numpy(), delta_t=DELTA_T, epoch=start) + signal
        triggers[ifo] = {"t_coa": t_coa, "snr": float(sigma(signal, psd, low_frequency_cutoff=F_LOWER))}
        injections[ifo] = signal
    return strains, triggers, injections
