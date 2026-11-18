"""OCCAM core: rho_CC of two strains in one detector pair (paper Eq. 16).

Steps of ``occam_term`` (stream 1 is the louder one, rho_1 >= rho_2). Step 1 depends on one stream only
(``chop_spectrum``), so a stream's spectrum can serve every term it takes part in; steps 2-5 combine two streams
(``term_from_spectra``).

1. Chop and transform: keep ``t - t_coa in [-tau_minus, tau_plus]`` of each stream (clipped to its segment, with a
   warning) and zero the rest; the slice stays at its place in a full-length segment. Then the FFT of the chopped
   stream. ``chop=False`` keeps the whole segment.
2. Align: shift stream 1 cyclically by ``Delta = (t_coa2 - start2) - (t_coa1 - start1)`` so that both mergers sit at
   the same sample position. The shift is applied in step 5, as the phase factor ``exp(-2 pi i f Delta)`` on stream 1's
   spectrum: sub-sample, and no extra FFT.
3. Overlap duration ``T`` of the two windows after the shift.
4. Scale the template power to rho_1 with S_n1, and estimate ``mu_eff = rho_2^2 / sigma^2[P_1; S_n2]``, the effective
   relative magnification (the lens magnification times the two streams' antenna-power ratio).
5. Kernel: ``C`` and ``C_bar`` from the two spectra (stream 1 shifted by ``Delta``; ``occam.kernel.cross_correlate``),
   and ``rho_hat = C / C_bar``.
"""
import warnings
from typing import NamedTuple, TypeVar

import numpy as np
from pycbc.types import FrequencySeries, TimeSeries

from .kernel import band_indices, cross_correlate

__all__ = ["Tau", "TermResult", "StreamSpectrum", "order_by_snr", "segment_edges", "chop_window", "chop_strain",
           "half_widths", "overlap_duration", "optimal_snr_sq", "chop_spectrum",
           "term_from_spectra", "occam_term"]

Tau = tuple[float, float]     # (tau_minus, tau_plus): time kept before and after the merger, s
_S = TypeVar("_S")            # whatever order_by_snr is given for one stream


class TermResult(NamedTuple):
    """Result of one OCCAM term."""
    C: float          # raw phase-maximized cross-correlation
    C_bar: float      # its expectation for a lensed pair, rho_bar_CC^2
    rho_hat: float    # C / C_bar
    mu_eff: float     # effective relative magnification of stream 2 w.r.t. stream 1
    T: float          # overlap duration of the two chopped streams, s


class StreamSpectrum(NamedTuple):
    """One stream, chopped and in the frequency domain (``chop_spectrum``): what a term needs from it.

    It depends only on the stream (its strain, merger time and chop window), not on the stream it is correlated with,
    so one ``StreamSpectrum`` serves every term the stream takes part in.
    """
    spectrum: FrequencySeries   # FFT of the chopped strain (of the whole strain with chop=False)
    widths: Tau                 # half-widths (tau_minus, tau_plus) around the merger after clipping, s
    merger: float               # t_coa - start: where the merger sits in the segment, s
    delta_t: float              # sample spacing of the strain, s
    n: int                      # number of samples of the strain
    chopped: bool               # False with chop=False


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


def _check_stream(strain: TimeSeries, t_coa: float, names: tuple[str, str, str]) -> None:
    """Check one stream: a TimeSeries with an even number of samples, and its merger time inside it. ``names`` are
    the stream's, merger time's and chop window's names in the error messages."""
    if not isinstance(strain, TimeSeries):
        raise TypeError(f"{names[0]} must be a pycbc TimeSeries, got {type(strain).__name__}")
    if len(strain) % 2:
        raise ValueError(f"the segments need an even number of samples, got {len(strain)} in {names[0]}")
    start, end = segment_edges(strain)
    if not start <= t_coa <= end:
        raise ValueError(f"{names[1]}={t_coa} is outside its segment [{start}, {end}]")


def _check_term(sp1: StreamSpectrum, sp2: StreamSpectrum, h1_power: FrequencySeries, psd1: FrequencySeries,
                psd2: FrequencySeries, rho1: float, rho2: float, f_lower: float,
                f_upper: float | None) -> tuple[float, int, int]:
    """Check what a term combines: the two streams' grids, the template power and PSD grids, the SNR order, the band
    and the PSDs in it; raise on the first problem. Returns ``delta_f`` and the band ``[kmin, kmax)``."""
    if sp1.delta_t != sp2.delta_t:
        raise ValueError(f"s1 and s2 have different delta_t: {sp1.delta_t} and {sp2.delta_t}")
    if sp2.n != sp1.n:
        raise ValueError(f"s1 and s2 have different lengths: {sp1.n} and {sp2.n}")

    n_freq, delta_f = sp1.n // 2 + 1, 1.0 / (sp1.n * sp1.delta_t)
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
    if not f_lower > 0:
        raise ValueError(f"f_lower must be positive, got {f_lower}")
    kmin, kmax = band_indices(f_lower, f_upper, delta_f, n_freq)
    for name, psd in (("psd1", psd1), ("psd2", psd2)):
        band = psd.numpy()[kmin:kmax]
        if not (np.all(np.isfinite(band)) and np.all(band > 0)):
            raise ValueError(f"{name} must be finite and positive in the band [{f_lower}, {f_upper}] Hz")
    return delta_f, kmin, kmax


def _check_tau(name: str, tau: Tau | None) -> Tau:
    """Check a chop window ``(tau_minus, tau_plus)``: given, non-negative, with a positive sum. Returns it as
    floats."""
    if tau is None:
        raise ValueError(f"{name} is needed with chop=True, as (tau_minus, tau_plus)")
    tau_minus, tau_plus = tau
    if not (tau_minus >= 0 and tau_plus >= 0 and tau_minus + tau_plus > 0):
        raise ValueError(f"{name} must be non-negative with a positive sum, got {tau}")
    return float(tau_minus), float(tau_plus)


def _chop_spectrum(strain: TimeSeries, t_coa: float, tau: Tau | None, chop: bool,
                   names: tuple[str, str, str]) -> StreamSpectrum:
    """``chop_spectrum``, with the names that its error messages use for the stream, merger time and window."""
    _check_stream(strain, t_coa, names)
    t_coa = float(t_coa)
    if chop:
        tau = _check_tau(names[2], tau)
        chunk = chop_strain(strain, *chop_window(strain, t_coa, *tau, name=names[0]))
        widths = half_widths(strain, t_coa, *tau)
    else:
        chunk, widths = strain, half_widths(strain, t_coa)
    return StreamSpectrum(spectrum=chunk.to_frequencyseries(), widths=widths, merger=t_coa - float(strain.start_time),
                          delta_t=strain.delta_t, n=len(strain), chopped=chop)


def chop_spectrum(strain: TimeSeries, t_coa: float, tau: Tau | None = None, *, chop: bool = True) -> StreamSpectrum:
    """One stream chopped around its merger and transformed to the frequency domain: step 1 of ``occam_term``.

    Parameters
    ----------
    strain : TimeSeries
        Strain with an even number of samples.
    t_coa : float
        Merger time (GPS) in the strain.
    tau : (float, float) or None
        Chop window ``(tau_minus, tau_plus)``, in s; ignored (may be None) with ``chop=False``.
    chop : bool
        ``False`` keeps the whole segment.

    Returns
    -------
    StreamSpectrum
        For ``term_from_spectra``, in every term the stream takes part in.
    """
    return _chop_spectrum(strain, t_coa, tau, chop, ("strain", "t_coa", "tau"))


def term_from_spectra(sp1: StreamSpectrum, sp2: StreamSpectrum, h1_power: FrequencySeries, psd1: FrequencySeries,
                      psd2: FrequencySeries, rho1: float, rho2: float, *, f_lower: float,
                      f_upper: float | None = None) -> TermResult:
    """One OCCAM term from two streams' spectra (``chop_spectrum``): steps 2-5 of ``occam_term``.

    Parameters
    ----------
    sp1, sp2 : StreamSpectrum
        The two streams, on the same grid; stream 1 is the louder one.
    h1_power, psd1, psd2, rho1, rho2, f_lower, f_upper
        As for ``occam_term``.

    Returns
    -------
    TermResult
    """
    delta_f, kmin, kmax = _check_term(sp1, sp2, h1_power, psd1, psd2, rho1, rho2, f_lower, f_upper)

    # 2. alignment shift (applied in step 5); 3. overlap
    delta = sp2.merger - sp1.merger
    T = overlap_duration(sp1.widths, sp2.widths)
    if T <= 0:
        raise ValueError(f"the two chopped streams do not overlap after alignment (T={T} s)")
    if sp1.chopped:
        # both mergers sit at sp2.merger after the shift
        if sp2.merger - sp1.widths[0] < 0 or sp2.merger + sp1.widths[1] > sp1.n * sp1.delta_t:
            warnings.warn("after alignment the window of s1 wraps around its segment; the wrapped part stays in "
                          "the correlation but outside T", stacklevel=3)

    # 4. template scaled to rho1 with psd1; mu_eff with psd2
    power = h1_power.numpy()
    power1 = power * (rho1 ** 2 / optimal_snr_sq(power, psd1.numpy(), delta_f, kmin, kmax))
    mu_eff = rho2 ** 2 / optimal_snr_sq(power1, psd2.numpy(), delta_f, kmin, kmax)

    # 5. kernel; stream 1 is shifted by delta as a phase factor on its spectrum (a new series: sp1 stays as it is)
    fs1 = sp1.spectrum.cyclic_time_shift(delta) if delta != 0 else sp1.spectrum
    c, c_bar = cross_correlate(fs1, sp2.spectrum, power1, psd1, psd2, mu_eff, T, delta_f, kmin, kmax)
    return TermResult(C=c, C_bar=c_bar, rho_hat=c / c_bar, mu_eff=mu_eff, T=T)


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
    sp1 = _chop_spectrum(s1, t_coa1, tau1, chop, ("s1", "t_coa1", "tau1"))
    sp2 = _chop_spectrum(s2, t_coa2, tau2, chop, ("s2", "t_coa2", "tau2"))
    return term_from_spectra(sp1, sp2, h1_power, psd1, psd2, rho1, rho2, f_lower=f_lower, f_upper=f_upper)
