# A simpler example notebook (plan; decided and built)

**Decided (2026-11-12):**
- D1a: data from a helper module, `examples/simulate.py`.
- D2a: occam is called only through `Event.from_template` and `rho_multidet`.
- D3a, D3b: keep the time-slicing plot and the per-detector table; drop D3c–f.
- D4 as proposed: `examples/quickstart.ipynb`; the detailed notebook keeps its name.

Built on 2026-11-12: `examples/quickstart.ipynb` (13 cells, 39 lines of code) and `examples/simulate.py`.
`simulate_event` returns the strains and, for the plot, the noise-free signals (`.strains`, `.signals`). The
notebook's results equal the detailed notebook's.

2026-11-17: the detailed notebook now takes its data from `simulate.py` too, and its inline helpers were removed
(code: 140 lines down to 82; outputs unchanged).

2026-11-25: the helper module is now `examples/utils.py` (`simulate.py` removed). `simulate_event(source, t_geo,
seed, psds, mu, nu)` returns plain PyCBC objects and numbers, as from real data: `strains` (`{ifo: TimeSeries}`),
`triggers` (`{ifo: {"t_coa", "snr"}}`) and `injections` (`{ifo: TimeSeries}`, the noise-free signals, for the plot); it no longer builds occam
objects. Both notebooks make the PSDs with `pycbc.psd` and build `DetectorStrain` and `Event` themselves; the
quickstart shows one `DetectorStrain` by hand, then a `make_event` helper (D2a no longer holds for the quickstart).
Outputs unchanged. Later the same day `rho_multidet(...)` was renamed `occam.correlate(...)` and `MultiDetResult`
`OccamResult`; the code above keeps the old names.

**Goal:** add a short, user-friendly notebook that shows how to call occam and what comes out, and nothing more.

The current [examples/lensed_vs_unlensed.ipynb](../examples/lensed_vs_unlensed.ipynb) stays unchanged as the
detailed walkthrough.

## What the current notebook does

19 cells: 140 lines of code and 77 of text.

| Section | Cells | Code lines | Content |
|---|---|---|---|
| Intro | 1 md | – | what is simulated; the injected values stand in for the search's |
| Setup | 1 code | 28 | imports; sample rate, duration, $f_\mathrm{lower}$; HLV design PSDs |
| Simulated data | 1 md, 2 code | 41 + 12 | lensing (Eq. 1), antenna patterns, time delays, placing the signal in a segment, noise. Events A and B (lensed, types I and II, 3 days apart) and C (unrelated); SNR printout |
| One detector | 2 md, 2 code | 6 + 13 | `preprocess`, `order_by_snr`, `occam_term` by hand; per-detector table of $\hat\rho_\mathrm{CC}$, $\mu_\mathrm{eff}$, $T$; comments on $\mu_\mathrm{eff}$ vs $\mu_\mathrm{rel}$ and on $T$ |
| Time-slicing plot | 1 code | 10 | H1 signals of A, B, C with their windows |
| Several detectors | 1 md, 2 code | 6 + 5 | `Event.from_template`, `rho_multidet`; table of all 9 terms |
| Options | 2 md, 1 code | 7 | `pairs="same"`, `chop=False`, `o_sky` |
| Noise realizations | 2 md, 1 code | 12 | 10 noise seeds: mean and range |

**What makes it heavy:**
- About 60% of the code only makes the data (lensing, antenna patterns, time delays, signal placement); it is not
  about occam.
- It calls occam in two ways: `occam_term` by hand, and `rho_multidet`.
- Several parts check the method rather than show how to use it: $\mu_\mathrm{eff}$ vs $\mu_\mathrm{rel}$, $T$, all
  nine terms, `chop=False`, the noise loop.

## Decisions for you

**D1. Where the data-making code goes**
- (a) *Recommended.* A small helper module, `examples/simulate.py`, with the current functions behind one call
  per event. The notebook then has a single `from simulate import ...` line and one line per event; the data stay
  realistic. Cost: the notebook needs the file beside it.
- (b) Inline, but simplified: the same waveform injected with a chosen SNR per detector, with no sky position,
  antenna patterns, time delays or Morse phase. About 15 lines.
- (c) Inline, as now (about 50 lines).

**D2. How occam is called**
- (a) *Recommended.* Only `Event.from_template` and `rho_multidet`. Read the single-detector $\hat\rho_\mathrm{CC}$
  as `result.term("H1:H1").result.rho_hat`. The README keeps the `occam_term` example.
- (b) Both ways, as now.

**D3. What to keep** (pick any)
- (a) Time-slicing plot (1 cell). *Recommended:* keep; one look explains $\tau_\pm$.
- (b) Short table of $\hat\rho_\mathrm{CC}$ per detector (H1:H1, L1:L1, V1:V1), for both pairs. *Recommended:* keep
  (3 lines).
- (c) Table of all nine terms. *Recommended:* drop.
- (d) Options (`pairs`, `chop=False`, `o_sky`). *Recommended:* drop; the README lists them.
- (e) Comments on $\mu_\mathrm{eff}$ and $T$. *Recommended:* drop; `docs/method.md` covers them.
- (f) Noise-realization loop. *Recommended:* drop, or keep as an optional last cell.

**D4. Names**
- The new notebook: `examples/quickstart.ipynb`.
- The current one keeps its name, `examples/lensed_vs_unlensed.ipynb`.
- The README lists both: quickstart first, then the detailed one.

## Lean outline (as decided)

About 8 cells and 30–35 lines of code, without the helper:

1. md: what the notebook shows, in 3–4 lines; with real data, the inputs come from a search.
2. code: imports and settings.
3. code: make events A, B (lensed images) and C (unrelated) with the helper.
4. code: one `Event` per event, from its template masses.
5. code: $\hat\rho_\text{multi-det}$ for A–B and A–C.
6. code: $\hat\rho_\mathrm{CC}$ per detector, for both pairs.
7. code: the time-slicing plot.
8. md: where to go next: the README (inputs, options), `docs/method.md`, the detailed notebook.

Core cells (sketch):

```python
from simulate import F_LOWER, simulate_event          # makes the example data

A = simulate_event(source, t_geo=1_400_000_024.3, seed=0, mu=2.0)            # image 1
B = simulate_event(source, t_geo=1_400_263_457.8, seed=1000, mu=-1.2, nu=0.5)  # image 2
C = simulate_event(other, t_geo=1_400_512_301.6, seed=2000)                   # unrelated

event_A = Event.from_template(A, 36.0, 29.0, f_lower=F_LOWER)
event_B = Event.from_template(B, 36.0, 29.0, f_lower=F_LOWER)
event_C = Event.from_template(C, 14.0, 9.5, f_lower=F_LOWER)

lensed = rho_multidet(event_A, event_B, f_lower=F_LOWER)
unlensed = rho_multidet(event_A, event_C, f_lower=F_LOWER)
print(lensed.rho_multidet, unlensed.rho_multidet)
for ifo in ("H1", "L1", "V1"):
    print(ifo, lensed.term(f"{ifo}:{ifo}").result.rho_hat, unlensed.term(f"{ifo}:{ifo}").result.rho_hat)
```

## After you decide

1. Write the new notebook (and `examples/simulate.py` if D1a). Execute it and keep its outputs.
2. README "Documentation": list both notebooks.
3. `implementation-steps.md`: add this as a follow-up to step 7; step 7 stays as it is.
4. These edits stay unstaged, so you can see them in the diff.
