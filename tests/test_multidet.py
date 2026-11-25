import warnings

import numpy as np
import pytest

from occam import multidet
from occam.core import _chop_strain_fd, occam_term, order_by_snr
from occam.multidet import DetectorStrain, Event, OccamResult, correlate, detector_pairs
from occam.preprocess import preprocess
from synthetic import DELTA_T, F_LOWER, design_psd, noise, signal, virgo_psd

DURATION = 32
IFOS = ("H1", "L1", "V1")
PSD = {"H1": design_psd(DURATION), "L1": design_psd(DURATION), "V1": virgo_psd(DURATION)}
OFFSET = {"H1": 0.0, "L1": 0.0071, "V1": -0.0123}            # arrival-time offsets between detectors, s
MASSES = (36.2, 29.1)
A = dict(start=1_000_000_000.0, t_coa=1_000_000_024.3, snrs={"H1": 14.0, "L1": 11.0, "V1": 5.0},
         phases={"H1": 0.3, "L1": 1.9, "V1": -0.8})
B = dict(start=1_000_259_200.0, t_coa=1_000_259_219.71, snrs={"H1": 9.0, "L1": 12.0, "V1": 7.0},
         phases={"H1": 2.2, "L1": -1.0, "V1": 0.4})                       # louder than A in L1 and V1 only


def make_event(spec, masses=MASSES, ifos=IFOS, seed=None, snrs=None):
    snrs = snrs or spec["snrs"]
    strains = {}
    for k, ifo in enumerate(ifos):
        t = spec["t_coa"] + OFFSET[ifo]
        s = signal(*masses, start=spec["start"], t_coa=t, duration=DURATION, psd=PSD[ifo], snr=snrs[ifo],
                   coa_phase=spec["phases"][ifo])
        if seed is not None:
            s = s + noise(start=spec["start"], duration=DURATION, psd=PSD[ifo], seed=seed + k)
        strains[ifo] = DetectorStrain(strain=s, t_coa=t, psd=PSD[ifo], snr=snrs[ifo])
    return Event.from_template(strains, *masses, f_lower=F_LOWER)


def assert_same_term(a, b):
    """Two TermResults agree up to FFT rounding: PyCBC's FFT of the same data can differ in the last bit between
    calls (about 4e-16), so two computations of one term are not always bit-identical."""
    for field, x, y in zip(a._fields, a, b):
        assert x == pytest.approx(y, rel=1e-12), field


@pytest.fixture(scope="module")
def zero_noise():
    return make_event(A), make_event(B)


@pytest.fixture(scope="module")
def noisy():
    return make_event(A, seed=100), make_event(B, seed=500)


# --------------------------------------------------------------------------------------------- reduces to one term
def test_one_detector_equals_the_core(noisy):
    ea, eb = noisy
    a = Event(strains={"H1": ea.strains["H1"]}, h_power=ea.h_power, tau_minus=ea.tau_minus, tau_plus=ea.tau_plus)
    b = Event(strains={"H1": eb.strains["H1"]}, h_power=eb.h_power, tau_minus=eb.tau_minus, tau_plus=eb.tau_plus)
    r = correlate(a, b, f_lower=F_LOWER)
    ds_a, ds_b = a.strains["H1"], b.strains["H1"]                         # A is louder in H1
    core = occam_term(ds_a.strain, ds_b.strain, ds_a.t_coa, ds_b.t_coa, a.tau, b.tau, a.h_power, ds_a.psd, ds_b.psd,
                      ds_a.snr, ds_b.snr, f_lower=F_LOWER)
    assert len(r.terms) == 1 and not r.terms[0].swapped
    assert_same_term(r.terms[0].result, core)
    assert r.rho_multidet == r.terms[0].result.rho_hat


def test_repeated_detector_equals_one_term(noisy):
    """The same strain under three names: 9 equal terms, so sum C / sum C_bar is the single term's rho_hat."""
    ea, eb = noisy
    a = Event(strains={k: ea.strains["H1"] for k in ("X1", "X2", "X3")}, h_power=ea.h_power,
              tau_minus=ea.tau_minus, tau_plus=ea.tau_plus)
    b = Event(strains={k: eb.strains["H1"] for k in ("X1", "X2", "X3")}, h_power=eb.h_power,
              tau_minus=eb.tau_minus, tau_plus=eb.tau_plus)
    one = correlate(a, b, pairs=["X1:X1"], f_lower=F_LOWER).rho_multidet
    r = correlate(a, b, f_lower=F_LOWER)
    assert len(r.terms) == 9
    assert r.rho_multidet == pytest.approx(one, rel=1e-12)


# --------------------------------------------------------------------------------------------- properties
def test_symmetric_in_the_two_events(noisy):
    ea, eb = noisy
    ab, ba = correlate(ea, eb, f_lower=F_LOWER), correlate(eb, ea, f_lower=F_LOWER)
    assert ab.rho_multidet == pytest.approx(ba.rho_multidet, rel=1e-12)
    for t in ab.terms:
        u = ba.term(f"{t.ifo_b}:{t.ifo_a}")
        assert u.swapped != t.swapped
        assert u.result.rho_hat == pytest.approx(t.result.rho_hat, rel=1e-12)


def test_the_louder_event_can_change_between_terms(zero_noise):
    r = correlate(*zero_noise, f_lower=F_LOWER)
    assert any(t.swapped for t in r.terms) and not all(t.swapped for t in r.terms)
    assert r.term("H1:H1").swapped is False                          # A louder in H1 (14 vs 9)
    assert r.term("L1:L1").swapped is True                           # B louder in L1 (12 vs 11)


def test_sums_and_lookup(noisy):
    r = correlate(*noisy, f_lower=F_LOWER)
    assert r.C_sum == pytest.approx(sum(t.result.C for t in r.terms), rel=1e-15)
    assert r.C_bar_sum == pytest.approx(sum(t.result.C_bar for t in r.terms), rel=1e-15)
    assert r.rho_multidet == r.C_sum / r.C_bar_sum
    assert r.term("H1:L1") is r.terms[1]
    with pytest.raises(KeyError):
        r.term("H1:K1")
    with pytest.raises(ValueError, match="IFO_A:IFO_B"):
        r.term("H1")


def test_sky_overlap(noisy):
    r = correlate(*noisy, o_sky=0.3, f_lower=F_LOWER)
    assert r.rho_multidet_sky == pytest.approx(0.3 * r.rho_multidet, rel=1e-15)
    assert isinstance(r, OccamResult) and correlate(*noisy, f_lower=F_LOWER).rho_multidet_sky is None


# --------------------------------------------------------------------------------------------- detector pairs
def test_different_detector_sets():
    a, b = make_event(A, ifos=("H1", "L1"), seed=100), make_event(B, seed=500)
    r = correlate(a, b, f_lower=F_LOWER)
    assert [(t.ifo_a, t.ifo_b) for t in r.terms] == [(x, y) for x in ("H1", "L1") for y in IFOS]


def test_detector_pairs_options():
    assert detector_pairs(["H1", "L1"], ["H1", "L1", "V1"], "same") == [("H1", "H1"), ("L1", "L1")]
    assert detector_pairs(["H1", "L1"], ["V1"], ["H1:V1", "L1:V1"]) == [("H1", "V1"), ("L1", "V1")]
    assert len(detector_pairs(IFOS, IFOS)) == 9
    for bad in (["V1:H1"], ["H1-L1"], "some"):
        with pytest.raises(ValueError):
            detector_pairs(["H1", "L1"], ["H1", "L1"], bad)
    with pytest.raises(ValueError, match="no detector pairs"):
        detector_pairs(["H1"], ["V1"], "same")


# --------------------------------------------------------------------------------------------- lensed / unlensed
def test_zero_noise_lensed_pair(zero_noise):
    full = correlate(*zero_noise, f_lower=F_LOWER, chop=False)
    assert full.rho_multidet == pytest.approx(1.0, rel=1e-10)
    assert all(t.result.rho_hat == pytest.approx(1.0, rel=1e-10) for t in full.terms)
    assert correlate(*zero_noise, f_lower=F_LOWER).rho_multidet == pytest.approx(1.0, abs=0.01)


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_noisy_lensed_and_unlensed(seed):
    a = make_event(A, seed=100 + 10 * seed)
    lensed = make_event(B, seed=500 + 10 * seed)
    unlensed = make_event(B, masses=(12.0, 8.0), seed=500 + 10 * seed, snrs={"H1": 10.0, "L1": 8.0, "V1": 6.0})
    assert 0.75 < correlate(a, lensed, f_lower=F_LOWER).rho_multidet < 1.25
    assert correlate(a, unlensed, f_lower=F_LOWER).rho_multidet < 0.5


# --------------------------------------------------------------------------------------------- events
def test_event_from_template():
    e = make_event(A, ifos=("H1",))
    t = preprocess(*MASSES, f_lower=F_LOWER, delta_t=DELTA_T, duration=DURATION)
    assert (e.tau_minus, e.tau_plus) == (t.tau_minus, t.tau_plus) == e.tau
    assert np.array_equal(e.h_power.numpy(), t.h_power.numpy())
    with pytest.raises(ValueError, match="at least one strain"):
        Event.from_template({}, *MASSES, f_lower=F_LOWER)


def test_chop_needs_tau(noisy):
    ea, eb = noisy
    a = Event(strains=ea.strains, h_power=ea.h_power)                 # no tau
    with pytest.raises(ValueError, match="event_a has no tau"):
        correlate(a, eb, f_lower=F_LOWER)
    assert correlate(a, eb, f_lower=F_LOWER, chop=False).rho_multidet > 0


# --------------------------------------------------------------------------------------------- one FFT per strain
@pytest.mark.parametrize("chop", [True, False])
def test_every_term_equals_occam_term(noisy, chop):
    ea, eb = noisy
    r = correlate(ea, eb, f_lower=F_LOWER, chop=chop)
    for t in r.terms:
        ds_a, ds_b = ea.strains[t.ifo_a], eb.strains[t.ifo_b]
        (e1, ds1), (e2, ds2), swapped = order_by_snr((ea, ds_a), (eb, ds_b), ds_a.snr, ds_b.snr)
        assert swapped == t.swapped
        assert_same_term(t.result, occam_term(ds1.strain, ds2.strain, ds1.t_coa, ds2.t_coa, e1.tau, e2.tau, e1.h_power,
                                              ds1.psd, ds2.psd, ds1.snr, ds2.snr, f_lower=F_LOWER, chop=chop))


@pytest.mark.parametrize("pairs, n_strains", [("all", 6), ("same", 6), (["H1:L1", "L1:L1"], 3)])
def test_each_strain_is_transformed_once(noisy, monkeypatch, pairs, n_strains):
    strains = []

    def counting(strain, t_coa, tau, chop, names):
        strains.append(names[0])
        return _chop_strain_fd(strain, t_coa, tau, chop, names)

    monkeypatch.setattr(multidet, "_chop_strain_fd", counting)
    correlate(*noisy, pairs=pairs, f_lower=F_LOWER)
    assert len(strains) == n_strains == len(set(strains))


def test_clipped_strain_warns_once_with_its_event_and_detector(noisy):
    ea, eb = noisy
    a = Event(strains=ea.strains, h_power=ea.h_power, tau_minus=30.0, tau_plus=ea.tau_plus)   # longer than the data
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        correlate(a, eb, f_lower=F_LOWER)
    clipped = sorted(str(w.message).split(" [")[0] for w in caught if "clipped" in str(w.message))
    assert clipped == [f"the chop window of event_a in {ifo}" for ifo in sorted(IFOS)]           # once per strain
