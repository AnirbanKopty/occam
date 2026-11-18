import warnings

import numpy as np
import pytest
from pycbc.types import FrequencySeries, TimeSeries

from occam.core import (TermResult, chop_spectrum, chop_strain, half_widths, occam_term, optimal_snr_sq, order_by_snr,
                        overlap_duration, term_from_spectra)
from occam.kernel import band_indices
from occam.preprocess import preprocess
from synthetic import DELTA_T, F_LOWER, SAMPLE_RATE, design_psd, noise, signal, zeros

DURATION = 32
START_A, T_COA_A = 1_000_000_000.0, 1_000_000_024.3        # merger 24.3 s into segment A
START_B, T_COA_B = 1_000_086_000.0, 1_000_086_019.71       # merger 19.71 s into segment B
MASSES = (36.2, 29.1)
MU = 0.45
RHO1 = 20.0
RHO2 = RHO1 * np.sqrt(MU)


@pytest.fixture(scope="module")
def setup():
    psd = design_psd(DURATION)
    tmpl = preprocess(*MASSES, f_lower=F_LOWER, delta_t=DELTA_T, duration=DURATION)
    h1 = signal(*MASSES, start=START_A, t_coa=T_COA_A, duration=DURATION, psd=psd, snr=RHO1)
    h2 = signal(*MASSES, start=START_B, t_coa=T_COA_B, duration=DURATION, psd=psd, snr=RHO2, coa_phase=1.1)
    return dict(psd=psd, tmpl=tmpl, tau=(tmpl.tau_minus, tmpl.tau_plus), h1=h1, h2=h2)


def run(s, setup, **kw):
    """occam_term on the pair (A, B) with the default inputs, overridden by ``kw``."""
    args = dict(s1=s[0], s2=s[1], t_coa1=T_COA_A, t_coa2=T_COA_B, tau1=setup["tau"], tau2=setup["tau"],
                h1_power=setup["tmpl"].h_power, psd1=setup["psd"], psd2=setup["psd"], rho1=RHO1, rho2=RHO2,
                f_lower=F_LOWER)
    args.update(kw)
    return occam_term(**args)


def noisy(setup, seed):
    n1 = noise(start=START_A, duration=DURATION, psd=setup["psd"], seed=seed)
    n2 = noise(start=START_B, duration=DURATION, psd=setup["psd"], seed=seed + 1000)
    return setup["h1"] + n1, setup["h2"] + n2


def assert_same_term(a, b):
    """Two TermResults agree up to FFT rounding: PyCBC's FFT of the same data can differ in the last bit between
    calls (about 4e-16), so two computations of one term are not always bit-identical."""
    for field, x, y in zip(a._fields, a, b):
        assert x == pytest.approx(y, rel=1e-12), field


# --------------------------------------------------------------------------------------------- zero noise
def test_zero_noise_same_strain_without_chop(setup):
    """s1 = s2 = the signal itself: rho_hat = 1 and mu_eff = 1."""
    h = setup["h1"]
    r = run((h, h), setup, t_coa2=T_COA_A, rho2=RHO1, chop=False, tau1=None, tau2=None)
    assert isinstance(r, TermResult)
    assert r.rho_hat == pytest.approx(1.0, rel=1e-10)
    assert r.mu_eff == pytest.approx(1.0, rel=1e-12)


def test_zero_noise_lensed_pair(setup):
    """Different segments, merger positions and phases: rho_hat = 1 without chop, close to 1 with chop."""
    pair = (setup["h1"], setup["h2"])
    full = run(pair, setup, chop=False)
    assert full.rho_hat == pytest.approx(1.0, rel=1e-10)
    chopped = run(pair, setup)
    assert chopped.rho_hat == pytest.approx(1.0, abs=0.01)
    assert chopped.mu_eff == pytest.approx(MU, rel=1e-12)


# --------------------------------------------------------------------------------------------- with noise
@pytest.mark.parametrize("seed", [11, 12, 13])
def test_noisy_lensed_and_unlensed(setup, seed):
    s1, s2 = noisy(setup, seed)
    assert 0.6 < run((s1, s2), setup).rho_hat < 1.4

    other = (12.0, 8.0)
    tmpl_b = preprocess(*other, f_lower=F_LOWER, delta_t=DELTA_T, duration=DURATION)
    u2 = signal(*other, start=START_B, t_coa=T_COA_B, duration=DURATION, psd=setup["psd"], snr=14.0)
    u2 = u2 + (s2 - setup["h2"])                       # same noise as the lensed s2
    unlensed = run((s1, u2), setup, rho2=14.0, tau2=(tmpl_b.tau_minus, tmpl_b.tau_plus))
    assert unlensed.rho_hat < 0.4


def test_profile_normalization_does_not_matter(setup):
    s = noisy(setup, 21)
    r = run(s, setup)
    r7 = run(s, setup, h1_power=setup["tmpl"].h_power * 7.0)
    for a, b in zip(r, r7):
        assert a == pytest.approx(b, rel=1e-12)


def test_mu_eff(setup):
    s = noisy(setup, 22)
    assert run(s, setup).mu_eff == pytest.approx((RHO2 / RHO1) ** 2, rel=1e-12)

    psd2 = setup["psd"] * np.linspace(0.5, 2.0, len(setup["psd"]))        # a different detector
    r = run(s, setup, psd2=FrequencySeries(psd2.numpy(), delta_f=setup["psd"].delta_f))
    p, df = setup["tmpl"].h_power.numpy(), setup["psd"].delta_f
    kmin, kmax = band_indices(F_LOWER, None, df, len(p))
    expected = (RHO2 / RHO1) ** 2 * optimal_snr_sq(p, setup["psd"].numpy(), df, kmin, kmax) \
        / optimal_snr_sq(p, psd2.numpy(), df, kmin, kmax)
    assert r.mu_eff == pytest.approx(expected, rel=1e-12)


# --------------------------------------------------------------------------------------------- windows and T
def test_overlap_formula(setup):
    s = noisy(setup, 23)
    tau1, tau2 = (0.84, 0.036), (0.5, 0.2)
    r = run(s, setup, tau1=tau1, tau2=tau2)
    assert r.T == pytest.approx(min(0.036, 0.2) + min(0.84, 0.5), rel=1e-12)


def test_overlap_duration_equals_the_window_overlap():
    """min(tau_+) + min(tau_-) equals min(a_+, b_+) - max(a_-, b_-) of the aligned windows (merger at c)."""
    rng = np.random.default_rng(0)
    for _ in range(100):
        c = rng.uniform(5, 25)
        w1, w2 = rng.uniform(0, 3, 2), rng.uniform(0, 3, 2)
        a, b = (c - w1[0], c + w1[1]), (c - w2[0], c + w2[1])
        assert overlap_duration(w1, w2) == pytest.approx(min(a[1], b[1]) - max(a[0], b[0]), abs=1e-12)


def test_half_widths():
    s = TimeSeries(np.zeros(32), delta_t=0.25, epoch=100.0)        # segment [100, 108]
    assert half_widths(s, 101.0, 2.0, 0.5) == (1.0, 0.5)             # clipped before the merger
    assert half_widths(s, 101.0) == (1.0, 7.0)                       # whole segment


def test_clipping_warns_and_uses_the_clipped_window(setup):
    psd = setup["psd"]
    s1 = noise(start=START_A, duration=DURATION, psd=psd, seed=31)
    s2 = noise(start=START_B, duration=DURATION, psd=psd, seed=32)
    t_coa1 = START_A + 1.0                                # only 1 s of data before the merger
    with pytest.warns(UserWarning, match="clipped"):
        r = run((s1, s2), setup, t_coa1=t_coa1, tau1=(2.0, 0.1), tau2=(1.5, 0.1))
    assert r.T == pytest.approx(0.1 + 1.0, rel=1e-12)


def test_wrap_warning(setup):
    psd = setup["psd"]
    s1 = noise(start=START_A, duration=DURATION, psd=psd, seed=33)
    s2 = noise(start=START_B, duration=DURATION, psd=psd, seed=34)
    # s2's merger is 2 s into its segment; s1's 3 s pre-merger window, aligned onto it, starts before 0
    with pytest.warns(UserWarning, match="wraps"):
        run((s1, s2), setup, t_coa1=START_A + 20.0, t_coa2=START_B + 2.0, tau1=(3.0, 0.1), tau2=(1.5, 0.1))


def test_no_overlap_raises(setup):
    s = noisy(setup, 24)
    with pytest.raises(ValueError, match="do not overlap"):
        run(s, setup, tau1=(1.0, 0.0), tau2=(0.0, 1.0))


def test_chop_false_ignores_tau_and_equals_whole_windows(setup):
    s = noisy(setup, 25)
    no_chop = run(s, setup, chop=False, tau1=None, tau2=None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                  # clipping and wrap warnings are expected here
        whole = run(s, setup, tau1=(100.0, 100.0), tau2=(100.0, 100.0))
    for a, b in zip(no_chop, whole):
        assert a == pytest.approx(b, rel=1e-12)
    assert no_chop.T == pytest.approx(DURATION - abs((T_COA_B - START_B) - (T_COA_A - START_A)), rel=1e-12)


def test_chop_strain_keeps_only_the_window():
    s = TimeSeries(np.arange(1.0, 33.0), delta_t=0.25, epoch=100.0)       # 8 s, values 1..32
    c = chop_strain(s, 101.1, 103.6)        # edges snap down: samples from 101.0 up to (not incl.) 103.5
    assert float(c.start_time) == 100.0 and len(c) == len(s)
    kept = np.nonzero(np.abs(c.numpy()) > 1e-9)[0]
    assert kept[0] == 4 and kept[-1] == 13
    assert np.allclose(c.numpy()[4:14], s.numpy()[4:14], rtol=1e-12, atol=1e-12)


# --------------------------------------------------------------------------------------------- alignment
def test_relabelled_start_time_changes_nothing(setup):
    s1, s2 = noisy(setup, 26)
    r = run((s1, s2), setup)
    s1_late = TimeSeries(s1.numpy().copy(), delta_t=DELTA_T, epoch=START_A + 3.0)
    r_late = run((s1_late, s2), setup, t_coa1=T_COA_A + 3.0)
    for a, b in zip(r, r_late):
        assert a == pytest.approx(b, rel=1e-12)


def test_merger_position_in_the_segment_changes_nothing(setup):
    """Rolling stream 1 by k samples, with its merger time, leaves the result unchanged."""
    s1, s2 = noisy(setup, 27)
    k = -3 * SAMPLE_RATE + 17
    s1_rolled = TimeSeries(np.roll(s1.numpy(), k), delta_t=DELTA_T, epoch=START_A)
    r = run((s1, s2), setup)
    r_rolled = run((s1_rolled, s2), setup, t_coa1=T_COA_A + k * DELTA_T)
    for a, b in zip(r, r_rolled):
        assert a == pytest.approx(b, rel=1e-12)


# --------------------------------------------------------------------------------------------- ordering
def test_order_by_snr():
    assert order_by_snr("a", "b", 10.0, 12.0) == ("b", "a", True)
    assert order_by_snr("a", "b", 12.0, 10.0) == ("a", "b", False)
    assert order_by_snr("a", "b", 11.0, 11.0) == ("a", "b", False)


def test_quieter_first_raises(setup):
    with pytest.raises(ValueError, match="order_by_snr"):
        run((setup["h1"], setup["h2"]), setup, rho1=RHO2, rho2=RHO1)


# --------------------------------------------------------------------------------------------- input checks
def bad_inputs(setup):
    psd, h = setup["psd"], setup["h1"]
    short = TimeSeries(h.numpy()[:-2], delta_t=DELTA_T, epoch=START_B)
    other_rate = TimeSeries(h.numpy()[::2].copy(), delta_t=2 * DELTA_T, epoch=START_B)
    zero_psd = FrequencySeries(np.where(np.arange(len(psd)) == 2000, 0.0, psd.numpy()), delta_f=psd.delta_f)
    wrong_df = FrequencySeries(psd.numpy(), delta_f=psd.delta_f * 2)
    return [
        (dict(s1=h.numpy()), TypeError, "s1 must be a pycbc TimeSeries"),
        (dict(s2=short), ValueError, "different lengths"),
        (dict(s2=other_rate), ValueError, "different delta_t"),
        (dict(psd2=FrequencySeries(psd.numpy()[:-1], delta_f=psd.delta_f)), ValueError, "psd2 has"),
        (dict(h1_power=wrong_df), ValueError, "h1_power has"),
        (dict(psd1=psd.numpy()), TypeError, "psd1 must be a pycbc FrequencySeries"),
        (dict(t_coa1=START_A - 1.0), ValueError, "t_coa1"),
        (dict(tau2=None), ValueError, "tau2 is needed"),
        (dict(tau1=(-0.1, 0.1)), ValueError, "tau1 must be non-negative"),
        (dict(psd2=zero_psd), ValueError, "psd2 must be finite and positive"),
        (dict(f_lower=0.0), ValueError, "f_lower"),
        (dict(rho2=0.0), ValueError, "rho2 must be positive"),
    ]


@pytest.mark.parametrize("case", range(12))
def test_input_checks(setup, case):
    kw, err, match = bad_inputs(setup)[case]
    with pytest.raises(err, match=match):
        run((setup["h1"], setup["h2"]), setup, **kw)


# --------------------------------------------------------------------------------------------- per-stream and per-term parts
@pytest.mark.parametrize("chop", [True, False])
def test_occam_term_is_chop_spectrum_then_term_from_spectra(setup, chop):
    s = noisy(setup, 40)
    tau = setup["tau"] if chop else None
    sp1, sp2 = chop_spectrum(s[0], T_COA_A, tau, chop=chop), chop_spectrum(s[1], T_COA_B, tau, chop=chop)
    split = term_from_spectra(sp1, sp2, setup["tmpl"].h_power, setup["psd"], setup["psd"], RHO1, RHO2,
                              f_lower=F_LOWER)
    assert_same_term(split, run(s, setup, chop=chop))                 # the same operations in the same order


def test_one_spectrum_serves_several_terms(setup):
    """A term leaves its StreamSpectrum unchanged, so one spectrum can be reused: each term equals occam_term."""
    s1, s2 = noisy(setup, 41)
    s3 = setup["h2"] + noise(start=START_B, duration=DURATION, psd=setup["psd"], seed=42)
    sp1 = chop_spectrum(s1, T_COA_A, setup["tau"])
    before = sp1.spectrum.numpy().copy()
    for s in (s2, s3, s2):
        sp = chop_spectrum(s, T_COA_B, setup["tau"])
        r = term_from_spectra(sp1, sp, setup["tmpl"].h_power, setup["psd"], setup["psd"], RHO1, RHO2,
                              f_lower=F_LOWER)
        assert_same_term(r, run((s1, s), setup))
    assert np.array_equal(sp1.spectrum.numpy(), before)


def test_stream_spectrum(setup):
    h = setup["h1"]
    sp = chop_spectrum(h, T_COA_A, setup["tau"])
    assert sp.merger == T_COA_A - START_A
    assert sp.widths == half_widths(h, T_COA_A, *setup["tau"])
    assert (sp.n, sp.delta_t, sp.chopped, len(sp.spectrum)) == (len(h), h.delta_t, True, len(h) // 2 + 1)
    whole = chop_spectrum(h, T_COA_A, chop=False)                     # tau is not needed without chop
    assert whole.widths == half_widths(h, T_COA_A) and not whole.chopped
    fft = h.to_frequencyseries().numpy()                               # equal up to FFT rounding (see assert_same_term)
    np.testing.assert_allclose(whole.spectrum.numpy(), fft, rtol=0, atol=1e-12 * np.max(np.abs(fft)))


def test_split_checks(setup):
    h1, h2, psd = setup["h1"], setup["h2"], setup["psd"]
    with pytest.raises(TypeError, match="strain must be a pycbc TimeSeries"):
        chop_spectrum(h1.numpy(), T_COA_A, setup["tau"])
    with pytest.raises(ValueError, match="t_coa="):
        chop_spectrum(h1, START_A - 1.0, setup["tau"])
    with pytest.raises(ValueError, match="tau is needed"):
        chop_spectrum(h1, T_COA_A)
    sp1, sp2 = chop_spectrum(h1, T_COA_A, setup["tau"]), chop_spectrum(h2, T_COA_B, setup["tau"])
    short = chop_spectrum(TimeSeries(h2.numpy()[:-2], delta_t=DELTA_T, epoch=START_B), T_COA_B, setup["tau"])
    common = (setup["tmpl"].h_power, psd, psd)
    with pytest.raises(ValueError, match="different lengths"):
        term_from_spectra(sp1, short, *common, RHO1, RHO2, f_lower=F_LOWER)
    with pytest.raises(ValueError, match="order_by_snr"):
        term_from_spectra(sp1, sp2, *common, RHO2, RHO1, f_lower=F_LOWER)
