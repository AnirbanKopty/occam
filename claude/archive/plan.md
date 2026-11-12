# OCCAM package — plan (overview)

Details for each point: [plan-details.md](plan-details.md).

## Goal
An installable `occam` package that, **given the details of two events**, computes
- $\hat\rho_\mathrm{CC}$ (Eq. 16) for a single detector, and
- $\hat\rho_\text{multi-det}$ (Eq. 18) for several detectors.

It follows the method as implemented in the study. The reference is the search-based HLV run,
`cross-correlation-study/multi-detector/framefile_based/OCCAM_mfsearch/` (`mfsearch_utils.py`). Every OCCAM input
there comes from matched-filter triggers, which is the realistic setting this package targets.

Out of scope: populations, injections/waveform simulation, ROC/thresholds, sky-map generation, Condor.
`using_claude/` is ignored. Runs in conda env `py311` (stock PyCBC 2.7.3).

## Inputs per event
- For the event: the best-fit (trigger) template masses $m_1, m_2$. They are shared by all detectors.
- For each detector $D$: strain $s_D(t)$ (frame or file), PSD $S_D(f)$, trigger time $t_\mathrm{coa}^D$ (GPS),
  MF SNR $\rho^D$.

## Decisions
| Topic | Choice |
|---|---|
| Architecture | One `Event` model + one `correlate_pair()` → per-term results → $\hat\rho_\mathrm{CC}$ / $\hat\rho_\text{multi-det}$ |
| Template | trigger template $u$ (plus, $\iota = 0$, merger at index 0), scaled $\hat t = u\,\rho_t/\sigma_t(u)$ with the template side's own PSD |
| $\mu_\mathrm{eff}$ (code `mu_eff`) | effective relative magnification = lens $\lvert\mu_\mathrm{rel}\rvert$ × the two streams' antenna-power ratio; it is not the true $\mu_\mathrm{rel}$. One rule: $\mu_\mathrm{eff} = \big(\rho_o/\sigma_o(\hat t)\big)^2$. For one detector it is the paper's $(\rho_2/\rho_1)^2$ |
| Swap | decided first on the two streams' MF SNRs; then the template and $\mu_\mathrm{eff}$ are built |
| Extra stage | optional **coincident MF search** helper (port of `coincident_search`: one rule, all pairwise light-travel limits at once) to get an event's details |
| Sky overlap | optional: a given $\mathcal{O}_\mathrm{sky}$ value is multiplied into $\hat\rho_\text{multi-det}$ |
| Config | INI: one analysis config + one INI per event |
| Tooling | `pyproject.toml`, pytest, `occam` CLI, README + docs + example notebook, `git init` |
| Kernel | twodet maths (with $T$) moved from the patched PyCBC fork into `occam/kernel.py`; old `occam/crosscorrelator.py` removed |

## Pipeline (one pair of events A, B)
1. Chop each stream to $[\,t_\mathrm{coa} - \tau_\mathrm{chirp},\ t_\mathrm{coa} + 10\,\tau_\mathrm{QNM}\,]$.
2. Align the two $t_\mathrm{coa}$; compute $T_\mathrm{overlap}$.
3. Swap: the louder stream is the template side $t$, the other is $o$.
4. Build $\hat t$ and $\mu_\mathrm{eff}$.
5. For each detector pair $(i, j)$: $C_{ij}$, $\bar C_{ij} = \sigma_{ij}^2$, $\hat\rho_{ij} = C_{ij}/\bar C_{ij}$.
6. Combine:

$$
\hat\rho_\mathrm{CC} = \frac{C}{\bar C}\quad\text{(one detector)},\qquad
\hat\rho_\text{multi-det} = \frac{\sum_{i,j} C_{ij}}{\sum_{i,j} \bar C_{ij}},\qquad
\text{optionally}\ \times\,\mathcal{O}_\mathrm{sky}.
$$

## Layout
```
occam/
  kernel.py    ξ, inner product, sigmasq_twodet, twodet correlation
  chop.py      tau_chirp, tau_QNM, chop_and_place, align_and_overlap
  template.py  trigger template u, scaling to SNR, mu_eff
  psd.py       PSD from analytic name, ASD/PSD file, or estimated from data
  event.py     DetectorStream, Event; load from an event INI
  pair.py      correlate_pair → TermResult per detector pair
  network.py   rho_CC, rho_multidet (Eq. 18), × O_sky
  search.py    optional coincident MF search helper
  config.py  io.py  cli.py
tests/  docs/  examples/  pyproject.toml  README.md
```

## CLI
```
occam rho    -c analysis.ini --event a.ini --event b.ini -o result.json   [--sky-overlap 0.3]
occam search -c analysis.ini --event a.ini --bank tbank.xml -o a_with_trigger.ini      (optional helper)
```
Python: `occam.rho_cc(ev_a, ev_b, ...)`, `occam.rho_multidet(ev_a, ev_b, ...)`, `occam.correlate_pair(...)`.

## Steps
1. `git init` + `.gitignore`; scaffold `pyproject.toml` and the package; remove `crosscorrelator.py`.
2. `kernel.py` → `chop.py` → `template.py`/`psd.py` → `event.py` → `pair.py` → `network.py`, unit tests as I go.
3. `config.py`, `io.py`, `cli.py`.
4. Optional `search.py` + tests.
5. Checks against the study's `OCCAM_mfsearch` code on rebuilt frames.
6. README, `docs/`, example notebook.

## Done when
- Unit tests pass in `py311`; a zero-noise lensed pair gives $\hat\rho \approx 1$ (single and multi-detector).
- On frames rebuilt with the study's `checks/make_check_frames.py`, the per-term $C$, $\sigma$, $\hat\rho$,
  $\mu_\mathrm{eff}$, $T_\mathrm{overlap}$ and $\hat\rho_\text{multi-det}$ match `mfsearch_utils.run_term` + Eq. 18;
  the search helper matches `coincident_search`.
- `occam rho` runs end-to-end on two synthetic events.
