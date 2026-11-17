"""OCCAM core: rho_CC of two strains in one detector pair (paper Eq. 16).

Steps of ``occam_term`` (stream 1 is the louder one, rho_1 >= rho_2):

1. Chop: keep ``t - t_coa in [-tau_minus, tau_plus]`` of each stream (clipped to its segment, with a warning) and
   zero the rest; the slice stays at its place in a full-length segment. ``chop=False`` keeps the whole segments.
2. Align: shift stream 1 cyclically by ``Delta = (t_coa2 - start2) - (t_coa1 - start1)`` so that both mergers sit at
   the same sample position.
3. Overlap duration ``T`` of the two windows after the shift.
4. Scale the template power to rho_1 with S_n1, and estimate ``mu_eff = rho_2^2 / sigma^2[P_1; S_n2]``, the effective
   relative magnification (the lens magnification times the two streams' antenna-power ratio).
5. Kernel: ``C`` and ``C_bar`` (``occam.kernel.cross_correlate``), and ``rho_hat = C / C_bar``.
"""
import warnings
from typing import NamedTuple, TypeVar

import numpy as np
from pycbc.types import FrequencySeries, TimeSeries

from .kernel import band_indices, cross_correlate

__all__ = ["Tau", "TermResult", "order_by_snr", "segment_edges", "chop_window", "chop_strain", "alignment_shift",
           "half_widths", "overlap_duration", "optimal_snr_sq", "occam_term"]

Tau = tuple[float, float]     # (tau_minus, tau_plus): time kept before and after the merger, s
_S = TypeVar("_S")            # whatever order_by_snr is given for one stream


class TermResult(NamedTuple):
    """Result of one OCCAM term."""
    C: float          # raw phase-maximized cross-correlation
    C_bar: float      # its expectation for a lensed pair, rho_bar_CC^2
    rho_hat: float    # C / C_bar
    mu_eff: float     # effective relative magnification of stream 2 w.r.t. stream 1
    T: float          # overlap duration of the two chopped streams, s


def order_by_snr(a: _S, b: _S, rho_a: float, rho_b: float) -> tuple[_S, _S, bool]:
    """Order two streams so that the louder comes first: ``(louder, quieter, swapped)``.

    ``a`` and ``b`` can be anything (e.g. tuples of a stream's inputs). A tie keeps ``a`` first.
    """
    if rho_b > rho_a:
        return b, a, True
    return a, b, False


def segment_edges(strain: TimeSeries) -> tuple[float, float]:
    """GPS start and end of a segment: ``(start, start + N delta_t)``."""
    start = float(strain.start_time)
    return start, start + len(strain) * strain.delta_t


def chop_window(strain: TimeSeries, t_coa: float, tau_minus: float, tau_plus: float,
                name: str = "strain") -> tuple[float, float]:
    """Window ``[t_coa - tau_minus, t_coa + tau_plus]`` in GPS, clipped to the segment (with a warning)."""
    start, end = segment_edges(strain)
    w_minus, w_plus = t_coa - tau_minus, t_coa + tau_plus
    if w_minus < start or w_plus > end:
        warnings.warn(f"the chop window of {name} [{w_minus:.6f}, {w_plus:.6f}] runs past its segment "
                      f"[{start:.6f}, {end:.6f}]; it is clipped to the segment", stacklevel=3)
    return max(w_minus, start), min(w_plus, end)


def chop_strain(strain: TimeSeries, w_minus: float, w_plus: float) -> TimeSeries:
    """The strain inside ``[w_minus, w_plus]`` (GPS; edges snap down to samples), zero elsewhere, full length.
    """
    piece = strain.time_slice(w_minus, w_plus)
    # the slice's start time is stored to the nearest ns, so round its offset to a whole sample
    first = int(round(float(piece.start_time - strain.start_time) / strain.delta_t))
    data = np.zeros(len(strain), dtype=strain.dtype)
    data[first : first+len(piece)] = piece.numpy()
    return TimeSeries(data, delta_t=strain.delta_t, epoch=strain.start_time)


def alignment_shift(s1: TimeSeries, s2: TimeSeries, t_coa1: float, t_coa2: float) -> float:
    """``Delta`` (s) by which stream 1 is shifted so its merger sits at the sample position of stream 2's merger."""
    return (t_coa2 - float(s2.start_time)) - (t_coa1 - float(s1.start_time))


def half_widths(strain: TimeSeries, t_coa: float, tau_minus: float | None = None,
                tau_plus: float | None = None) -> Tau:
    """Window half-widths ``(tau_minus, tau_plus)`` around ``t_coa`` after clipping to the segment, in s.

    ``None`` means the whole segment on that side. Computed from ``t_coa - start`` (exact in floating point), not
    from GPS window edges, which carry rounding errors of ~1e-7 s.
    """
    offset = t_coa - float(strain.start_time)
    duration = len(strain) * strain.delta_t
    before = offset if tau_minus is None else min(tau_minus, offset)
    after = duration - offset if tau_plus is None else min(tau_plus, duration - offset)
    return before, after


def overlap_duration(widths1: Tau, widths2: Tau) -> float:
    """Overlap ``T`` of two windows once their mergers are aligned: ``min(tau_+) + min(tau_-)``.

    ``widths`` are the clipped half-widths ``(tau_minus, tau_plus)`` (see ``half_widths``). This equals
    ``min(a_+, b_+) - max(a_-, b_-)`` of the two windows in segment coordinates after the shift.
    """
    return min(widths1[1], widths2[1]) + min(widths1[0], widths2[0])


def optimal_snr_sq(power: np.ndarray, psd: np.ndarray, delta_f: float, kmin: int, kmax: int) -> float:
    """``sigma^2[P; S] = 4 delta_f sum_k P_k / S_k`` over ``kmin <= k < kmax`` (PyCBC ``sigmasq`` of a template with
    ``|h(f)|^2 = P``)."""
    return 4.0 * delta_f * float(np.sum(power[kmin:kmax] / psd[kmin:kmax]))


def _check_inputs(s1: TimeSeries, s2: TimeSeries, h1_power: FrequencySeries, psd1: FrequencySeries,
                  psd2: FrequencySeries, rho1: float, rho2: float, t_coa1: float, t_coa2: float,
                  f_lower: float) -> tuple[int, float]:
    """Check types, matching grids, SNR order, merger times and ``f_lower`` of ``occam_term``'s inputs; raise on the
    first problem. Returns the number of frequency bins and ``delta_f`` of the segments."""
    for name, x in (("s1", s1), ("s2", s2)):
        if not isinstance(x, TimeSeries):
            raise TypeError(f"{name} must be a pycbc TimeSeries, got {type(x).__name__}")
    if s1.delta_t != s2.delta_t:
        raise ValueError(f"s1 and s2 have different delta_t: {s1.delta_t} and {s2.delta_t}")
    n = len(s1)
    if len(s2) != n:
        raise ValueError(f"s1 and s2 have different lengths: {n} and {len(s2)}")
    if n % 2:
        raise ValueError(f"the segments need an even number of samples, got {n}")

    n_freq, delta_f = n // 2 + 1, 1.0 / (n * s1.delta_t)
    for name, x in (("h1_power", h1_power), ("psd1", psd1), ("psd2", psd2)):
        if not isinstance(x, FrequencySeries):
            raise TypeError(f"{name} must be a pycbc FrequencySeries, got {type(x).__name__}")
        if len(x) != n_freq or not np.isclose(x.delta_f, delta_f, rtol=1e-9, atol=0):
            raise ValueError(f"{name} has {len(x)} bins with delta_f={x.delta_f}; the segments need {n_freq} bins "
                             f"with delta_f={delta_f}")

    if not rho2 > 0:
        raise ValueError(f"rho2 must be positive, got {rho2}")
    if rho1 < rho2:
        raise ValueError(f"stream 1 must be the louder one (rho1={rho1} < rho2={rho2}); order the streams with "
                         "order_by_snr")
    for name, s, t in (("t_coa1", s1, t_coa1), ("t_coa2", s2, t_coa2)):
        start, end = segment_edges(s)
        if not start <= t <= end:
            raise ValueError(f"{name}={t} is outside its segment [{start}, {end}]")
    if not f_lower > 0:
        raise ValueError(f"f_lower must be positive, got {f_lower}")
    return n_freq, delta_f


def _check_tau(name: str, tau: Tau | None) -> Tau:
    """Check a chop window ``(tau_minus, tau_plus)``: given, non-negative, with a positive sum. Returns it as
    floats."""
    if tau is None:
        raise ValueError(f"{name} is needed with chop=True, as (tau_minus, tau_plus)")
    tau_minus, tau_plus = tau
    if not (tau_minus >= 0 and tau_plus >= 0 and tau_minus + tau_plus > 0):
        raise ValueError(f"{name} must be non-negative with a positive sum, got {tau}")
    return float(tau_minus), float(tau_plus)


def occam_term(s1: TimeSeries, s2: TimeSeries, t_coa1: float, t_coa2: float, tau1: Tau | None, tau2: Tau | None,
               h1_power: FrequencySeries, psd1: FrequencySeries, psd2: FrequencySeries, rho1: float, rho2: float, *,
               f_lower: float, f_upper: float | None = None, chop: bool = True) -> TermResult:
    """One OCCAM term: ``C``, ``C_bar`` and ``rho_hat_CC = C / C_bar`` of two strains.

    Parameters
    ----------
    s1, s2 : TimeSeries
        Strains with the same ``delta_t`` and length; start times may differ. Stream 1 is the louder one.
    t_coa1, t_coa2 : float
        Merger times (GPS) in each strain.
    tau1, tau2 : (float, float) or None
        Chop windows ``(tau_minus, tau_plus)`` of each stream, in s; ignored (may be None) with ``chop=False``.
    h1_power : FrequencySeries
        Expected signal power profile ``|h_1(f)|^2`` of stream 1 on the strains' frequency grid; any normalization.
    psd1, psd2 : FrequencySeries
        PSDs of the two streams on the same grid.
    rho1, rho2 : float
        Matched-filter SNRs, ``rho1 >= rho2 > 0``.
    f_lower, f_upper : float
        Frequency band in Hz (``f_upper=None``: up to the Nyquist bin, excluded).
    chop : bool
        ``False`` keeps the whole segments.

    Returns
    -------
    TermResult
    """
    n_freq, delta_f = _check_inputs(s1, s2, h1_power, psd1, psd2, rho1, rho2, t_coa1, t_coa2, f_lower)
    t_coa1, t_coa2 = float(t_coa1), float(t_coa2)
    kmin, kmax = band_indices(f_lower, f_upper, delta_f, n_freq)
    psd1_band, psd2_band = psd1.numpy()[kmin:kmax], psd2.numpy()[kmin:kmax]
    for name, band in (("psd1", psd1_band), ("psd2", psd2_band)):
        if not (np.all(np.isfinite(band)) and np.all(band > 0)):
            raise ValueError(f"{name} must be finite and positive in the band [{f_lower}, {f_upper}] Hz")

    # 1. chop
    if chop:
        tau1, tau2 = _check_tau("tau1", tau1), _check_tau("tau2", tau2)
        chunk1 = chop_strain(s1, *chop_window(s1, t_coa1, *tau1, name="s1"))
        chunk2 = chop_strain(s2, *chop_window(s2, t_coa2, *tau2, name="s2"))
        widths1, widths2 = half_widths(s1, t_coa1, *tau1), half_widths(s2, t_coa2, *tau2)
    else:
        chunk1, chunk2 = s1, s2
        widths1, widths2 = half_widths(s1, t_coa1), half_widths(s2, t_coa2)

    # 2. align; 3. overlap
    delta = alignment_shift(s1, s2, t_coa1, t_coa2)
    if delta != 0:
        chunk1 = chunk1.cyclic_time_shift(delta)
    T = overlap_duration(widths1, widths2)
    if T <= 0:
        raise ValueError(f"the two chopped streams do not overlap after alignment (T={T} s)")
    if chop:
        merger = t_coa2 - float(s2.start_time)             # both mergers sit here after the shift
        if merger - widths1[0] < 0 or merger + widths1[1] > len(s1) * s1.delta_t:
            warnings.warn("after alignment the window of s1 wraps around its segment; the wrapped part stays in "
                          "the correlation but outside T", stacklevel=2)

    # 4. template scaled to rho1 with psd1; mu_eff with psd2
    power = h1_power.numpy()
    power1 = power * (rho1 ** 2 / optimal_snr_sq(power, psd1.numpy(), delta_f, kmin, kmax))
    mu_eff = rho2 ** 2 / optimal_snr_sq(power1, psd2.numpy(), delta_f, kmin, kmax)

    # 5. kernel
    c, c_bar = cross_correlate(chunk1.to_frequencyseries(), chunk2.to_frequencyseries(), power1, psd1, psd2,
                               mu_eff, T, delta_f, kmin, kmax)
    return TermResult(C=c, C_bar=c_bar, rho_hat=c / c_bar, mu_eff=mu_eff, T=T)
