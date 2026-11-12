import numpy as np
import pytest
from pycbc.conversions import tau0_from_mass1_mass2
from pycbc.waveform import get_td_waveform

from occam.preprocess import TemplateInputs, preprocess, tau_minus, tau_plus, template_power

SAMPLE_RATE = 1024
DELTA_T = 1 / SAMPLE_RATE
F_LOWER = 20.0
MASSES = [(36.2, 29.1), (10.0, 8.0), (76.05, 40.75)]


def max_rel_diff(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


@pytest.mark.parametrize("m1, m2", MASSES)
def test_tau_minus_is_pycbc_tau0(m1, m2):
    assert tau_minus(m1, m2, F_LOWER) == tau0_from_mass1_mass2(m1, m2, F_LOWER)


def test_tau_plus():
    assert tau_plus(36.2, 29.1) == pytest.approx(10 * 0.05537e-3 * 65.3, rel=1e-15)
    assert tau_plus(36.2, 29.1, qnm_factor=4) == pytest.approx(4 * 0.05537e-3 * 65.3, rel=1e-15)
    assert tau_plus(36.2, 29.1, qnm_factor=0) == 0.0


@pytest.mark.parametrize("duration", [32, 146])
def test_template_power_grid(duration):
    p = template_power(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T, duration=duration)
    assert len(p) == duration * SAMPLE_RATE // 2 + 1
    assert p.delta_f == pytest.approx(1 / duration, rel=1e-12)
    assert p.dtype == np.float64
    assert np.all(p.numpy() >= 0) and np.max(p.numpy()) > 0


@pytest.mark.parametrize("duration", [32, 146])
@pytest.mark.parametrize("m1, m2", MASSES)
def test_merger_position_does_not_matter(m1, m2, duration):
    """Moving the merger to index 0 (a cyclic time shift) only changes the phase of h(f), not |h(f)|^2."""
    hp, _ = get_td_waveform(approximant="IMRPhenomD", mass1=m1, mass2=m2, distance=1000, inclination=0,
                            coa_phase=0, delta_t=DELTA_T, f_lower=F_LOWER)
    hp.resize(duration * SAMPLE_RATE)
    shifted = hp.cyclic_time_shift(hp.start_time)
    p = template_power(m1, m2, f_lower=F_LOWER, delta_t=DELTA_T, duration=duration)
    assert max_rel_diff(p, abs(shifted.to_frequencyseries()) ** 2) < 1e-12


def test_template_power_cache_returns_copies():
    a = template_power(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T, duration=32)
    reference = a.numpy().copy()
    a *= 0
    b = template_power(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T, duration=32)
    assert np.array_equal(b.numpy(), reference)


def test_spins_change_the_template():
    kw = dict(f_lower=F_LOWER, delta_t=DELTA_T, duration=32)
    p0 = template_power(36.2, 29.1, **kw)
    assert np.array_equal(template_power(36.2, 29.1, spin1z=0, spin2z=0, **kw).numpy(), p0.numpy())
    assert max_rel_diff(template_power(36.2, 29.1, spin1z=0.6, spin2z=-0.3, **kw), p0) > 1e-3


def test_preprocess_bundles_the_three_inputs():
    out = preprocess(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T, duration=32, qnm_factor=7)
    assert isinstance(out, TemplateInputs)
    tm, tp, power = out
    assert tm == tau_minus(36.2, 29.1, F_LOWER)
    assert tp == tau_plus(36.2, 29.1, 7)
    assert np.array_equal(power.numpy(), template_power(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T,
                                                        duration=32).numpy())


def test_errors():
    with pytest.raises(ValueError, match="longer"):            # (3, 3) from 20 Hz lasts ~44 s
        template_power(3.0, 3.0, f_lower=F_LOWER, delta_t=DELTA_T, duration=32)
    with pytest.raises(ValueError, match="cannot generate"):
        template_power(36.2, 29.1, approximant="NoSuchApproximant", f_lower=F_LOWER, delta_t=DELTA_T, duration=32)
    with pytest.raises(ValueError, match="even number of samples"):
        template_power(36.2, 29.1, f_lower=F_LOWER, delta_t=DELTA_T, duration=32.0001)
    with pytest.raises(ValueError, match="masses"):
        tau_minus(-1.0, 29.1, F_LOWER)
    with pytest.raises(ValueError, match="f_lower"):
        tau_minus(36.2, 29.1, 0.0)
