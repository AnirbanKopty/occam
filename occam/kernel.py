"""OCCAM kernel: the raw cross-correlation C and its normalization C_bar for one pair of strains.

The kernel works on the template's power profile ``P = |h_1(f)|^2`` instead of the template itself, since it
never uses the template's phase.

With ``P`` already scaled to rho_1, ``q = conj(stilde1) * stilde2`` and ``V = 4 xi`` (paper Eq. 12)::

    V     = 2 P (mu_eff S1 + S2) + T S1 S2
    C     = sqrt(mu_eff) |sum_k P_k q_k / V_k| 8 df
    C_bar = mu_eff sum_k P_k^2 / V_k 8 df

summed over the bins ``kmin <= k < kmax``. These are the paper's C and C_bar = rho_bar_CC^2 (Eqs. 15-17),
so rho_hat_CC = C / C_bar.
"""
import numpy as np
from numpy.typing import ArrayLike
from pycbc.filter.matchedfilter import get_cutoff_indices
from pycbc.types import TimeSeries

__all__ = ["band_indices", "variance_term", "cross_correlate"]


def band_indices(f_lower: float, f_upper: float | None, delta_f: float, n_freq: int) -> tuple[int, int]:
    """Frequency-bin range ``[kmin, kmax)`` of the band, as PyCBC's ``sigma`` and ``matched_filter`` use.

    Parameters
    ----------
    f_lower, f_upper : float or None
        Band edges in Hz. ``f_upper=None`` means up to, but not including, the Nyquist bin.
    delta_f : float
        Frequency resolution in Hz.
    n_freq : int
        Number of one-sided frequency bins (``N/2 + 1`` for ``N`` time samples).

    Returns
    -------
    (int, int)
        ``kmin = floor(f_lower / delta_f)`` and ``kmax`` (exclusive).
    """
    n_time = 2 * (n_freq - 1)
    return get_cutoff_indices(f_lower, f_upper, delta_f, n_time)


def variance_term(h1_power: np.ndarray, psd1: np.ndarray, psd2: np.ndarray, mu_eff: float, T: float) -> np.ndarray:
    """``V = 4 xi = 2 P (mu_eff S1 + S2) + T S1 S2`` (paper Eq. 12 times 4)."""
    return 2 * h1_power * (mu_eff * psd1 + psd2) + T * psd1 * psd2


def _as_array(x: ArrayLike) -> np.ndarray:
    """The data of a PyCBC series (without copying) or any array-like, as a NumPy array."""
    return x.numpy() if hasattr(x, "numpy") else np.asarray(x)


def cross_correlate(stilde1: ArrayLike, stilde2: ArrayLike, h1_power: ArrayLike, psd1: ArrayLike, psd2: ArrayLike,
                    mu_eff: float, T: float, delta_f: float, kmin: int, kmax: int) -> tuple[float, float]:
    """Raw cross-correlation ``C`` and its normalization ``C_bar`` of two frequency-domain strains.

    Parameters
    ----------
    stilde1, stilde2 : array-like or FrequencySeries, complex
        Frequency-domain strains, already chopped and aligned. ``stilde1`` is the template side.
    h1_power : array-like or FrequencySeries, real
        Power profile ``|h_1(f)|^2`` of the template, already scaled to rho_1.
    psd1, psd2 : array-like or FrequencySeries, real
        PSDs of the two strains.
    mu_eff : float
        Effective relative magnification of strain 2 with respect to strain 1 (> 0).
    T : float
        Overlap duration of the two chopped strains, in seconds (> 0).
    delta_f : float
        Frequency resolution in Hz.
    kmin, kmax : int
        Bin range of the band (see ``band_indices``).

    All five arrays must have the same length.

    Returns
    -------
    (float, float)
        ``(C, C_bar)``, with ``rho_hat_CC = C / C_bar``.

    Raises
    ------
    TypeError
        If an input is a ``TimeSeries``: the kernel works in the frequency domain only.
    ValueError
        For non-positive ``mu_eff``, ``T`` or ``delta_f``, unequal lengths, or a bad bin range.
    """
    if not mu_eff > 0:
        raise ValueError(f"mu_eff must be positive, got {mu_eff}")
    if not T > 0:
        raise ValueError(f"T must be positive, got {T}")
    if not delta_f > 0:
        raise ValueError(f"delta_f must be positive, got {delta_f}")

    names = ("stilde1", "stilde2", "h1_power", "psd1", "psd2")
    inputs = (stilde1, stilde2, h1_power, psd1, psd2)
    for name, x in zip(names, inputs):
        if isinstance(x, TimeSeries):
            raise TypeError(f"{name} is a TimeSeries; the kernel works in the frequency domain, "
                            f"pass {name}.to_frequencyseries()")
    arrays = [_as_array(x) for x in inputs]
    n = len(arrays[0])
    for name, a in zip(names, arrays):
        if len(a) != n:
            raise ValueError(f"{name} has {len(a)} bins, stilde1 has {n}")
    if not 0 <= kmin < kmax <= n:
        raise ValueError(f"need 0 <= kmin < kmax <= {n}, got kmin={kmin}, kmax={kmax}")

    stilde1, stilde2, power, psd1, psd2 = (a[kmin:kmax] for a in arrays)
    v = variance_term(power, psd1, psd2, mu_eff, T)
    q = np.conj(stilde1) * stilde2
    norm = 8.0 * delta_f

    c = np.sqrt(mu_eff) * np.abs(np.sum(power * q / v, dtype=np.complex128)) * norm
    c_bar = mu_eff * np.sum(power * power / v, dtype=np.float64) * norm
    return float(c), float(c_bar)
