import numpy as np
import pytest
from pycbc.filter.matchedfilter import get_cutoff_indices
from pycbc.types import FrequencySeries, TimeSeries

from occam.kernel import band_indices, cross_correlate, variance_term

DELTA_F = 0.25            # 4 s segment
N_FREQ = 2049             # 1024 Hz sample rate
F_LOWER = 20.0


def random_inputs(seed, same_psd=False):
    """Random frequency-domain streams, template and PSDs at strain-like scales."""
    rng = np.random.default_rng(seed)

    def cplx(scale):
        return scale * (rng.standard_normal(N_FREQ) + 1j * rng.standard_normal(N_FREQ))

    psd1 = 1e-46 * np.exp(rng.standard_normal(N_FREQ))
    psd2 = psd1.copy() if same_psd else 1e-46 * np.exp(rng.standard_normal(N_FREQ))
    template = cplx(1e-23)
    return dict(s1=cplx(1e-23), s2=cplx(1e-23), template=template, psd1=psd1, psd2=psd2)


def test_band_indices_match_pycbc():
    assert band_indices(F_LOWER, None, DELTA_F, N_FREQ) == (80, 2048)
    assert band_indices(F_LOWER, 300.0, DELTA_F, N_FREQ) == (80, 1200)
    assert band_indices(F_LOWER, None, DELTA_F, N_FREQ) == get_cutoff_indices(F_LOWER, None, DELTA_F, 2 * (N_FREQ - 1))


def test_variance_term():
    assert variance_term(3.0, 2.0, 5.0, 0.5, 4.0) == 2 * 3.0 * (0.5 * 2.0 + 5.0) + 4.0 * 2.0 * 5.0


@pytest.mark.parametrize("mu_eff, T, phase", [(1.0, 1.0, 0.0), (0.37, 2.6, 0.7), (2.4, 30.0, -2.1)])
def test_zero_noise_gives_one(mu_eff, T, phase):
    """s2 = sqrt(mu_eff) e^{i phase} s1 and P = |s1|^2: C = C_bar, so rho_hat = 1, for any PSDs and T."""
    x = random_inputs(1)
    s1 = x["template"]
    s2 = np.sqrt(mu_eff) * np.exp(1j * phase) * s1
    kmin, kmax = band_indices(F_LOWER, None, DELTA_F, N_FREQ)
    c, c_bar = cross_correlate(s1, s2, np.abs(s1) ** 2, x["psd1"], x["psd2"], mu_eff, T, DELTA_F, kmin, kmax)
    assert c / c_bar == pytest.approx(1.0, rel=1e-12)


@pytest.mark.parametrize("same_psd", [True, False])
@pytest.mark.parametrize("mu_eff, T, f_upper", [(1.0, 4.0, None), (0.21, 0.83, None), (3.7, 2.2, 300.0)])
def test_matches_patched_fork(twodet, same_psd, mu_eff, T, f_upper):
    """C and C_bar equal the fork's |matched_filter_twodet_noslide_core| * 8 df and sigmasq_twodet."""
    x = random_inputs(2 + same_psd, same_psd=same_psd)
    fs = {k: FrequencySeries(v, delta_f=DELTA_F) for k, v in x.items()}

    out, _ = twodet.matched_filter_twodet_noslide_core(
        fs["s1"], fs["s2"], psd1=fs["psd1"], psd2=fs["psd2"], template1=fs["template"],
        relative_amplification=mu_eff, duration=T, low_frequency_cutoff=F_LOWER, high_frequency_cutoff=f_upper)
    c_ref = float(np.abs(out)) * 8.0 * DELTA_F
    c_bar_ref = twodet.sigmasq_twodet(
        fs["template"], psd1=fs["psd1"], psd2=fs["psd2"], relative_amplification=mu_eff, duration=T,
        low_frequency_cutoff=F_LOWER, high_frequency_cutoff=f_upper)

    kmin, kmax = band_indices(F_LOWER, f_upper, DELTA_F, N_FREQ)
    power = FrequencySeries(np.abs(x["template"]) ** 2, delta_f=DELTA_F)
    c, c_bar = cross_correlate(fs["s1"], fs["s2"], power, fs["psd1"], fs["psd2"], mu_eff, T, DELTA_F, kmin, kmax)

    assert c == pytest.approx(c_ref, rel=1e-12)
    assert c_bar == pytest.approx(c_bar_ref, rel=1e-12)


def test_input_errors():
    x = random_inputs(4)
    p = np.abs(x["template"]) ** 2
    args = (x["s1"], x["s2"], p, x["psd1"], x["psd2"])
    with pytest.raises(ValueError, match="mu_eff"):
        cross_correlate(*args, 0.0, 1.0, DELTA_F, 80, 2048)
    with pytest.raises(ValueError, match="T must"):
        cross_correlate(*args, 1.0, -1.0, DELTA_F, 80, 2048)
    with pytest.raises(ValueError, match="kmin"):
        cross_correlate(*args, 1.0, 1.0, DELTA_F, 2048, 80)
    with pytest.raises(ValueError, match="psd2 has"):
        cross_correlate(x["s1"], x["s2"], p, x["psd1"], x["psd2"][:-1], 1.0, 1.0, DELTA_F, 80, 2048)


def test_rejects_time_series():
    """A TimeSeries (N samples) is not silently taken for a frequency series (N/2 + 1 bins)."""
    x = random_inputs(5)
    p = np.abs(x["template"]) ** 2
    ts = TimeSeries(np.zeros(2 * (N_FREQ - 1)), delta_t=1 / 1024)
    with pytest.raises(TypeError, match=r"s1 is a TimeSeries.*s1\.to_frequencyseries\(\)"):
        cross_correlate(ts, x["s2"], p, x["psd1"], x["psd2"], 1.0, 1.0, DELTA_F, 80, 2048)
    with pytest.raises(TypeError, match="s2 is a TimeSeries"):
        cross_correlate(x["s1"], ts, p, x["psd1"], x["psd2"], 1.0, 1.0, DELTA_F, 80, 2048)
