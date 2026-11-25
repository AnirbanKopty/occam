# occam

**Optimal Cross-Correlation Analysis for Multiplets (OCCAM)**: a fast, mildly model-dependent statistic that tells
whether two gravitational-wave events from compact binary coalescences could be strongly lensed images of the same
source. Method paper: [arXiv:2601.22138](https://arxiv.org/abs/2601.22138).

For two events, occam cross-correlates the strain data around each merger. The correlation is weighted by the
best-fit template's power $\lvert\tilde h(f)\rvert^2$ and the noise PSDs, and normalized by its expectation for a
lensed pair:
- $\hat\rho_\mathrm{CC}$ for one pair of detector strains (paper Eq. 16);
- $\hat\rho_\text{multi-det}$ for a network of detectors (paper Eq. 18).

Both are near 1 for a lensed pair and near 0 for an unrelated one (with noise fluctuations). A detection threshold is
set from a background of unlensed pairs.

## Install

Requires Python 3.10 or later and [PyCBC](https://pycbc.org) 2.7 or later.

```bash
git clone https://github.com/AnirbanKopty/occam.git
cd occam
pip install .
```

To run the tests: `pip install -e ".[dev]"`, then `pytest`.

## Quickstart

Each event needs, per detector:
- a strain segment around the merger;
- the merger time $t_\mathrm{coa}$;
- the noise PSD;
- the matched-filter SNR.

It also needs the masses of its best-fit template. All of these usually come from the search trigger.

```python
from occam.multidet import DetectorStrain, Event, correlate

# Event A: one DetectorStrain per detector
strains_a = {
    "H1": DetectorStrain(strain=strain_a_h1, t_coa=1400000024.312, psd=psd_h1, snr=14.2),
    "L1": DetectorStrain(strain=strain_a_l1, t_coa=1400000024.319, psd=psd_l1, snr=17.9),
}
event_a = Event.from_template(strains_a, mass1=36.0, mass2=29.0, f_lower=20.0)   # template masses

# Event B, the same way (its own template, segments, merger times and SNRs)
event_b = Event.from_template(strains_b, mass1=35.2, mass2=30.1, f_lower=20.0)

result = correlate(event_a, event_b, f_lower=20.0)
print(result.rho_multidet)                     # Eq. 18
for term in result.terms:                      # one term per detector pair (H1:H1, H1:L1, ...)
    print(term.ifo_a, term.ifo_b, term.result.rho_hat, term.result.mu_eff)
```

For a single detector, give each event one strain, and `result.rho_multidet` is that term's $\hat\rho_\mathrm{CC}$.
The core function can also be called directly, with the louder strain first:

```python
from occam.core import occam_term
from occam.preprocess import preprocess

grid = dict(f_lower=20.0, delta_t=s1.delta_t, duration=s1.duration)
t1 = preprocess(36.0, 29.0, **grid)        # template of strain 1, the louder one (rho1 >= rho2)
t2 = preprocess(35.2, 30.1, **grid)        # template of strain 2: only its chop window is used

r = occam_term(s1, s2, t_coa1, t_coa2,
               (t1.tau_minus, t1.tau_plus), (t2.tau_minus, t2.tau_plus), t1.h_power,
               psd1, psd2, rho1, rho2, f_lower=20.0)
print(r.rho_hat, r.C, r.C_bar, r.mu_eff, r.T)
```

### Inputs

| Input | Type | What it is |
|---|---|---|
| `strain` | `pycbc.types.TimeSeries` | Data segment containing the event. All segments must share `delta_t` and an even length $N$; their start times may differ. |
| `t_coa` | float | Merger time (GPS) in that segment. |
| `psd` | `pycbc.types.FrequencySeries` | One-sided PSD on the segment's frequency grid ($N/2+1$ bins, $\delta f = 1/(N\delta t)$), finite and positive in the band. |
| `snr` | float | Matched-filter SNR in that detector. |
| `mass1`, `mass2` | float | Detector-frame masses of the best-fit template ($M_\odot$). They give the time-slicing windows (Eqs. 19, 20) and $\lvert\tilde h\rvert^2$. Optional: `spin1z`, `spin2z`, `approximant` (default `IMRPhenomD`), `qnm_factor` (default 10). |

### Options

- `f_lower`, `f_upper`: frequency band in Hz. `f_upper=None` goes up to the Nyquist bin, which is excluded.
- `chop=False`: use the whole segments, without time slicing. Lower sensitivity; mainly for checks.
- `pairs` (`correlate`): `"all"` (default; every detector of A with every detector of B), `"same"` (only
  $k = l$), or a list such as `["H1:L1", "L1:H1"]`.
- `o_sky` (`correlate`): a sky-map overlap $\mathcal O_\mathrm{sky}$ computed elsewhere.
  `result.rho_multidet_sky` is then $\hat\rho_\text{multi-det}\times\mathcal O_\mathrm{sky}$.

occam warns in two cases:
- a time-slicing window runs past its segment (the window is clipped);
- after alignment, a window wraps around its segment.

Give each event enough data around its merger to avoid both.

## Documentation

- [docs/method.md](docs/method.md): the paper's equations, the functions that compute them, and the conventions
  (band, normalization, $T$, $\mu_\mathrm{eff}$).
- [examples/quickstart.ipynb](examples/quickstart.ipynb): a short example. A simulated lensed pair and an unlensed
  pair in the HLV network, with $\hat\rho_\text{multi-det}$ and $\hat\rho_\mathrm{CC}$ per detector.
- [examples/lensed_vs_unlensed.ipynb](examples/lensed_vs_unlensed.ipynb): the same example in detail:
  - calling the core by hand;
  - every detector-pair term;
  - the options;
  - the spread over noise realizations.

## Citation

If you use occam, please cite the method paper:

```bibtex
@article{Kopty:2026occam,
    author        = {Kopty, Anirban and Mitra, Sanjit and More, Anupreeta},
    title         = {Optimal cross-correlation technique to search for strongly lensed gravitational waves},
    year          = {2026},
    eprint        = {2601.22138},
    archivePrefix = {arXiv},
}
```
