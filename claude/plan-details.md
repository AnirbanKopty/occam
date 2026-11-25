# OCCAM — plan details (reference)

The plans are [plan-singledet.md](plan-singledet.md) and [plan-multidet.md](plan-multidet.md). This file only adds what
is needed to implement and check them: where each piece comes from in the study, exact conventions, input checks and the
study-comparison tests. Study repo = `~/Codes/Python/GW/Projects/cross-correlation-study`; `OCCAM_mfsearch/` below means
`multi-detector/framefile_based/OCCAM_mfsearch/`.

## D1. Study code → new functions
| Study | New | Change |
|---|---|---|
| `OCCAM_mfsearch/mfsearch_utils.py: chop_and_place` | `core.chop` | window from the $\tau_\pm$ inputs; clipped at the segment edge instead of the whole-frame fallback; `chop=False` |
| `mfsearch_utils.py: align_and_overlap` | `core.align`, `core.overlap` | same $\Delta$; $T$ also in closed form |
| `src/waveform.py: gen_ul_waveform`, `qnm_damping_time`; the generation, length check and resize of `mfsearch_utils.py: prepare_template` | `preprocess.preprocess` | returns $\lvert\tilde h\rvert^2$ and $\tau_\pm$; aligned spins added; no merger-to-index-0 shift, so `prepare_template` / `trigger_template_fd` are not ported (D4) |
| `mfsearch_utils.py: occam_term` | `core.occam_term` | takes the power profile $\lvert\tilde h_1\rvert^2$; `mu_rel` → `mu_eff` |
| `mfsearch_utils.py: run_term` (swap: `swapped = rho[0] < rho[1]`) | `core.order_by_snr` + `multidet` | ordering happens before the chop (no effect on the result, D3.2) |
| `OCCAM_mfsearch/gen_results.py`, lines 66–77 | `multidet.rho_multidet` | same sums |
| `~/Codes/Python/GW/pkgs/pycbc/pycbc/filter/matchedfilter_twodet.py: variance_term`, `inner_product_AB`, `sigmasq_twodet`, `matched_filter_twodet_noslide_core` | `kernel.py` | port; works on the power profile |

## D2. Input checks (core)
Each failed check raises `ValueError` naming the input.
- `s1`, `s2`: PyCBC `TimeSeries` with the same `delta_t` and length $N$. Start times may differ.
- `psd1`, `psd2`, `h1_power`: `FrequencySeries` with `delta_f` $= 1/(N\,\delta t)$ and length $N/2+1$.
- $\rho_1 \ge \rho_2 > 0$.
- $t_{\mathrm{coa},i}$ inside its own segment.
- `chop=True`: $\tau_-^i, \tau_+^i \ge 0$ and $\tau_-^i + \tau_+^i > 0$.
- $f_\mathrm{low} > 0$; both PSDs finite and $> 0$ inside the band.

## D3. Core step details
Notation: subscript $i \in \{1, 2\}$ is the strain; superscript $\pm$ is the window edge after ($+$) or before ($-$)
the merger, as in $\tau_\pm^i$. Each segment spans $[t^\mathrm{start}_i, t^\mathrm{end}_i]$ with
$t^\mathrm{end}_i = t^\mathrm{start}_i + N\,\delta t$.

**Per strain and per term.** A strain's chop window comes from its own event ($t_\mathrm{coa}$ and its template's
$\tau_\pm$), never from its partner. So the steps split in two:
- once per strain, `chop_strain_fd(strain, t_coa, tau, chop=...)` → `FDStrain`: the per-strain checks, the chop
  (D3.1), the clipped half-widths, and the one forward FFT ($\tilde s$, field `stilde`), plus the merger offset
  $t_\mathrm{coa} - t^\mathrm{start}$;
- once per term, `_occam_term(sfd1, sfd2, h1_power, psd1, psd2, rho1, rho2, ...)`: the per-pair checks, the
  alignment as a phase factor on `sfd1.stilde` (D3.2), $T$ (D3.3), the band (D3.4), the scaling and
  $\mu_\mathrm{eff}$ (D3.5), and the kernel (D3.6).

`occam_term` keeps its signature and runs both: `_occam_term(chop_strain_fd(s1, ...), chop_strain_fd(s2, ...), ...)`.

**D3.1 Chop** (as `chop_and_place`).
- Window $W_i = [w_i^-, w_i^+]$ in GPS, clipped to the segment (with a warning if clipped):

  $$
  w_i^- = \max\big(t_{\mathrm{coa},i} - \tau_-^i,\ t^\mathrm{start}_i\big),\qquad
  w_i^+ = \min\big(t_{\mathrm{coa},i} + \tau_+^i,\ t^\mathrm{end}_i\big).
  $$

  `chop=False`: $w_i^- = t^\mathrm{start}_i$, $w_i^+ = t^\mathrm{end}_i$.
- `strain.time_slice(w_minus, w_plus)` (snaps to samples), then the slice is copied by index into a zero segment of
  full length, at its own sample positions. No FFT shift: the study's `cyclic_time_shift(slice.start_time -
  strain.start_time)` is off by up to 0.5 ns, because `LIGOTimeGPS` keeps nanoseconds and $1/1024$ s is not a whole
  number of them (about $10^{-6}$ relative in the data).
- $T$ uses the unsnapped edges $w_i^\pm$, as the study does.

**D3.2 Align** (as `align_and_overlap`).
- $\Delta = (t_{\mathrm{coa},2} - t^\mathrm{start}_2) - (t_{\mathrm{coa},1} - t^\mathrm{start}_1)$, applied as the
  phase factor $e^{-2\pi i f\Delta}$ on $\tilde s_1$ (PyCBC `FrequencySeries.cyclic_time_shift`), the frequency-domain
  strain the kernel needs anyway: sub-sample, and no extra FFTs. Shifting in time first (`TimeSeries.cyclic_time_shift`,
  as the core did until 2026-11-18) gives the same $\tilde s_1$ to about $10^{-15}$, but costs an FFT and an inverse
  FFT more: about 10 ms of a 24 ms term on 146 s segments.
- The study shifts the first event's strain; the core shifts the louder one. The result is the same: shifting $s_1$ by
  $+\Delta$ or $s_2$ by $-\Delta$ multiplies $\tilde s_1^*\tilde s_2$ by the same phase. Only rounding differs.
- The shift is cyclic. With `chop=True`, if the shifted window $[a^-, a^+]$ (D3.3) stays inside $[0, N\,\delta t]$,
  the wrapped part is zeros. Otherwise, and always with `chop=False`, the wrapped end of $s_1$ stays inside the
  correlation but outside $T$, as in the study's whole-frame fallback. With `chop=True` the core warns when this
  happens.

**D3.3 Overlap.** In segment coordinates (seconds from each segment's start), with $s_1$ shifted by $\Delta$:

$$
a^\pm = w_1^\pm - t^\mathrm{start}_1 + \Delta,\qquad b^\pm = w_2^\pm - t^\mathrm{start}_2,\qquad
T = \min(a^+, b^+) - \max(a^-, b^-).
$$

Both mergers sit at $c = t_{\mathrm{coa},2} - t^\mathrm{start}_2$ after the shift, so with the effective half-widths
$\tau_-^i = t_{\mathrm{coa},i} - w_i^-$ and $\tau_+^i = w_i^+ - t_{\mathrm{coa},i}$ (equal to the inputs when nothing
is clipped):

$$
T = \min(\tau_+^1, \tau_+^2) + \min(\tau_-^1, \tau_-^2).
$$

The code uses this closed form, with the clipped half-widths computed from $t_{\mathrm{coa},i} - t^\mathrm{start}_i$
(exact in floating point). The GPS-edge form loses about $10^{-7}$ s, since GPS times near $10^9$ s carry that
rounding in float64.

**D3.4 Band.** `kmin, kmax = pycbc.filter.matchedfilter.get_cutoff_indices(f_lower, f_upper, delta_f, N)`, the same as
PyCBC `sigma` and the patched kernel: $k_\mathrm{min} = \lfloor f_\mathrm{low}/\delta f\rfloor$, and $k_\mathrm{max} = N/2$
by default (exclusive), so the Nyquist bin is not used. All sums below run over $k_\mathrm{min} \le k < k_\mathrm{max}$.

**D3.5 Scaling and $\mu_\mathrm{eff}$.** With $\sigma^2[P; S] = 4\,\delta f\sum_k P_k/S_k$ (equal to
`pycbc.filter.sigmasq` of a template with $|\tilde h|^2 = P$):

$$
P_1 = P\,\frac{\rho_1^2}{\sigma^2[P; S_{n,1}]},\qquad \mu_\mathrm{eff} = \frac{\rho_2^2}{\sigma^2[P_1; S_{n,2}]}.
$$

**D3.6 Kernel** (port of the patched fork). With $q_k = \tilde s^{\,*}_{1,k}\,\tilde s_{2,k}$ (PyCBC `correlate`) and
$V_k = 4\xi_k$ (`variance_term`):

$$
V_k = 2P_{1,k}\big(\mu_\mathrm{eff}S_{n,1,k} + S_{n,2,k}\big) + T\,S_{n,1,k}S_{n,2,k},\qquad
C = \sqrt{\mu_\mathrm{eff}}\,\Big|\sum_k \frac{P_{1,k}\,q_k}{V_k}\Big|\,8\,\delta f,\qquad
\bar C = \mu_\mathrm{eff}\sum_k \frac{P_{1,k}^2}{V_k}\,8\,\delta f .
$$

- The kernel uses only $|\tilde h_1|^2$, never its phase. That is why the core can take a power profile.
- The time-lag variant (`matched_filter_twodet_core`, App. B) is not ported.

**Output names vs the study**
| `TermResult` | Study (`occam_term` / `run_term`) |
|---|---|
| `C` | `cc_peak` |
| `C_bar` | `sigma_twodet**2` |
| `rho_hat` | `CC_hat` |
| `mu_eff` | `mu_rel` |
| `T` | `T_overlap` |
| `swapped` (multi-detector layer) | `swapped` |

## D4. Preprocessing details
- `get_td_waveform(approximant, mass1, mass2, spin1z, spin2z, distance=1000, inclination=0, coa_phase=0, delta_t, f_lower)`;
  only $h_+$ is used. A generation error (e.g. $f_\mathrm{ISCO} < f_\mathrm{low}$) is re-raised with the masses.
- Error if `hp.duration` > segment duration. Then `hp.resize(N)` (zero-pad to the segment length) →
  `to_frequencyseries()` → `abs()**2`.
- The study's `prepare_template` is not ported. Beyond the steps above, it only moves the merger to index 0
  (`cyclic_time_shift(hp.start_time)`), and returns `None` instead of raising on a generation error.
  - That shift matters only for the study's MF search (`coincident_search`), where the peak index of the SNR time
    series gives the merger time. The search is dropped (D8).
  - In OCCAM (`trigger_template_fd` → `occam_term`) only $|\tilde h|^2$ is used. A cyclic shift multiplies $\tilde h$
    by $e^{-2\pi i f\Delta t}$, which drops out. Checked in `py311` (IMRPhenomD, 146 s at 1024 Hz): both profiles
    agree to $\lesssim 10^{-13}$ relative.
- $\tau_- =$ `pycbc.conversions.tau0_from_mass1_mass2(m1, m2, f_lower)`;
  $\tau_+ =$ `qnm_factor` $\times\,0.05537\,(m_1+m_2)\times10^{-3}$ s (Berti et al. 2009, Eq. 85, as `qnm_damping_time`).
- Masses are detector-frame. Results are cached on all arguments.
- Only $|\tilde h|^2$ is kept, so the phase, polarization angle and plus/cross choice do not matter for 22-mode,
  non-precessing templates. Precession and higher modes would make the shape depend on orientation; they are out of
  scope.

## D5. Multi-detector details
- Implemented in `occam/multidet.py`: `DetectorStrain(strain, t_coa, psd, snr)`; `Event(strains, h_power,
  tau_minus=None, tau_plus=None, name="")` with `Event.from_template(strains, mass1, mass2, ..., f_lower)` (runs
  `preprocess` once per event); `correlate(event_a, event_b, pairs="all", o_sky=None, *, f_lower, f_upper=None,
  chop=True)` → `OccamResult(terms, o_sky)` with `rho_multidet`, `rho_multidet_sky`, `C_sum`, `C_bar_sum`,
  `term("IFO_A:IFO_B")`.
- `order_by_snr(a, b, rho_a, rho_b)` → `(louder, quieter, swapped)`; a tie keeps A first (study:
  `swapped = rho_A < rho_B`).
- Per term the core gets the louder side's event profile and $\tau_\pm$, and the quieter side's $\tau_\pm$.
- Each (event, detector) strain is chopped and transformed once per `correlate` call, on first use
  (`_chop_strain_fd`, kept in a local dict `strains_fd` filled by `strain_fd()`); each detector pair then runs
  `_occam_term` on the two `FDStrain`s. With $n_A$ and $n_B$ detectors a pair does $n_A + n_B$ FFTs instead of
  $2\,n_A n_B$. Messages about a strain name its event and detector (`event_a in H1`).
- `pairs`:
  - `"all"`: $\mathcal D_A \times \mathcal D_B$, in the order the detectors were given;
  - `"same"`: $\mathcal D_A \cap \mathcal D_B$ with $k = l$;
  - a list of `"H1:L1"` strings.
- Both events' profiles must be on the same grid as all strains (D2).
- Combine as `gen_results.py`: `numerator += C`, `denominator += C_bar`, $\hat\rho_\text{multi-det}$ = numerator /
  denominator; then $\times\,\mathcal O_\mathrm{sky}$ if given.
- Each reported term holds `ifo_a`, `ifo_b`, `swapped` and its `TermResult`.

## D6. Study checks (test details)
- These tests live in `tests/study/` (private, not for the public repo), all marked `study`. They are skipped when
  the study repo (`OCCAM_STUDY_DIR`) or the patched fork (`OCCAM_TWODET_PATH`) is not found.
- Only inputs that exist in the study are used. Nothing missing is regenerated; ask the user for it instead.

### D6.1 Multi-detector (HLV frames, `OCCAM_mfsearch`)
- **Frames** (provided; no new frames are generated). They are in `multi-detector/framefile_based/frames/`:
  - `lensed/inj_strain_{i:04d}_pair_{1,2}_{H1,L1,V1}.gwf`, for $i = 0..9$;
  - `unlensed/inj_strain_{i:04d}_{H1,L1,V1}.gwf`, for $i = 0..9$;
  - each `metadata.csv` gives per event $t_\mathrm{gps}$, `{det}_time` and `{det}_snr`; row $i$ is event $i$.
  - Every frame is 146 s at 1024 Hz ($N = 149504$) and has two channels:
    - `{det}:STRAIN` (noise + signal), for the noisy checks;
    - `{det}:INJECTION` (signal only), for the zero-noise checks.
  - Unlensed pairs are $(i, j)$ with $i < j$, as in `unlens_cc_raw.py`, which gives 45 pairs from 10 events.
- **Running the study code in `py311`:**
  - add the study root to `sys.path`, for `src`;
  - a shim registers the patched `matchedfilter_twodet.py` as `pycbc.filter.matchedfilter_twodet`.
- **Inputs (trigger rows)** (provided) in `OCCAM_mfsearch/triggers/`:
  - `lensed/l{i:04d}.csv` has two rows, one per image (`image` = 1, 2);
  - `unlensed/ul{i:04d}.csv` has one row;
  - columns: `mass1`, `mass2` (detector frame), `frame_start`, and per detector `{det}_time`, `{det}_snr`, `{det}_idx`,
    `{det}_phase`;
  - checked: each row's `frame_start` equals its frames' start time, and each `{det}_time` lies inside its frame.

  As in `term_inputs`: $t_\mathrm{coa}$ = `row[f"{det}_time"]`, $\rho$ = `row[f"{det}_snr"]`, and the masses
  `row["mass1"]`, `row["mass2"]` go to `preprocess`. The same rows go to `run_term` (the study's own trigger path, as
  `lens_cc_raw.py` / `unlens_cc_raw.py`).
- **Compare:**
  - `C`, `C_bar`, `rho_hat`, `mu_eff`, `T` and $\hat\rho_\text{multi-det}$ against `run_term` + `gen_results.py`
    sums. Measured over all 495 HLV terms (10 lensed, 45 unlensed pairs): $C$ and $\hat\rho$ up to
    $2.3\times10^{-6}$ relative (median $1.5\times10^{-8}$), $\bar C$ up to $1.9\times10^{-8}$, $\mu_\mathrm{eff}$
    $10^{-15}$, $T$ up to $9\times10^{-9}$ s. The $C$ deviation comes from the study's slice placement, off by up to
    0.5 ns (D3.1): about $2\pi f \cdot 0.5\ \mathrm{ns} \sim 10^{-6}$ in the data. Test tolerances: $C$, $\hat\rho$
    $10^{-5}$; $\bar C$ $10^{-7}$; $\mu_\mathrm{eff}$ $10^{-12}$; $T$ $10^{-7}$ s (`tests/study/test_study_terms.py`);
  - all 10 lensed pairs and the 45 unlensed pairs, with 9 HLV terms each, on `STRAIN`;
  - pick events whose windows fit inside the frame, since clipping differs from the study's whole-frame fallback.
- **Zero noise:** on the `INJECTION` channel, lensed pairs give $\hat\rho \approx 1$ on all 9 HLV terms.
  - Here the times and SNRs come from `metadata.csv` (the injection's `{det}_time` and optimal `{det}_snr`), and the
    masses from the trigger rows. This is the study's `--mod` variant (`term_inputs` with `meta1`, `meta2`).
  - The noisy triggers' SNRs would bias $\mu_\mathrm{eff}$ and the template scale away from the noise-free signal.
  - The study's `checks/check_zero_noise.py` saw $\hat\rho \in [0.991, 1.027]$ over 27 terms; with all 10 lensed pairs
    the trigger-template values spread over 0.93–1.035 with chop (0.89–1.06 without). The cause is the trigger
    templates (match with the injection 0.973–0.998), not occam.
  - Tests (`tests/study/test_study_multidet.py`): (i) true injected masses as template, `chop=False`: $\hat\rho = 1$
    per term and in the network to $10^{-8}$ (measured $\le 6.4\times10^{-10}$); (ii) trigger templates with chop:
    equal to the study's `run_term(meta=...)` sums to $10^{-5}$ (measured $\le 4\times10^{-10}$). No fixed range on
    the trigger-template values.
- **Network (Eq. 18):** `rho_multidet` vs the `gen_results.py` sums of `run_term` over the 9 terms, all 10 lensed and
  45 unlensed pairs on `STRAIN`, to $10^{-5}$ (as $C$).

### D6.2 Single detector (Fig. 3 runs, `full_run/NEW_method/flowtau_fixed/`)
**Reference results** (only these two are compared). Each pickle is a dict `{"chop": src.roc.ROC, "nochop": None}`.
- `SNRge10/SNRge10_paper.pkl`: no search.
- `SNRge10_wSearch/SNRge10_wSearch.pkl`: with search.
- These are the cluster's chop-aware runs (copied over on 2026-11-12). The earlier local copies (1 May 2026) predate
  the chop-aware $\xi$ (no `duration=T_overlap` in the study's kernel calls) and do not match.
- In both:
  - `.lens_statistic` holds 1146 rows of `(lID, cc_peak)`;
  - `.unlens_statistic` holds 1449253 rows of `(pair1_idx, pair2_idx, cc_peak)`, i.e. all pairs $(i<j)$ of 1703
    events, the first 10 being $(0, 1)$ to $(0, 10)$;
  - despite its name, `cc_peak` there is $\hat\rho_\mathrm{CC} = C/\bar C$;
  - the values went through text files written with `%g`, so they carry 6 significant digits. Compare to rtol
    $\sim 10^{-5}$.
- Loading needs the study root on `sys.path`, for `src.roc`.
- `lens_statistic` row $i$ is lensed event $i$ of `flowtau_fixed/data/lens_params.pkl`. `lID` is the lens ID, not
  the row.

**How these runs differ from the HLV runs** (from `SNRge10/lens_cc_chop.py`, `SNRge10_wSearch/lens_cc_chop.py` and the
`unlens_cc_chop.py` scripts):
- **Injection:** one detector (H1) with PSD `O4_design` (= `aLIGOZeroDetHighPower`); 32 s segments at 1024 Hz;
  $f_\mathrm{low} = 20$ Hz.
  - Every segment starts at $t^\mathrm{start} = 0$, and the signal is injected at `injection_time` $= 0.8\times32 =
    25.6$ s.
  - Noise and signal were generated on the fly (`src.bak.interferometer.InterferometerStrain`, seeds
    `536733 + i` / `536733 + 1146 + i` for lensed, `865367 + i` for unlensed). No strains were saved.
- **No search** (`SNRge10`):
  - $t_\mathrm{coa}$ = `injection_time` for both strains, so $\Delta = 0$;
  - $\tau_\pm$ from the injected detector-frame masses $m(1+z_\mathrm{src})$;
  - $\rho$ = optimal SNRs;
  - template = the louder strain's own injection (`ifo_strain.injection`, projected and lensed), not a trigger
    template. In occam terms, `h1_power` = $|\tilde h_\mathrm{inj}|^2$, and the scaling to $\rho_1$ is then the
    identity.
- **With search** (`SNRge10_wSearch`):
  - triggers are in `SNRge10_wSearch/triggers/{lensed/l,unlensed/ul}{i:04d}.csv` (1146 / 1703 files). Columns are
    `snr_peak`, `peak_idx`, `trigger_idx`, `match_injection`; lensed files have one row per image;
  - $t_\mathrm{coa}$ = `peak_idx / 1024` s;
  - $\rho$ = `snr_peak`;
  - masses = `tbank[trigger_idx]` from `data/template_bank/generate/fitting_factor/GeomTBankNonSpinM8-100-fl20-eta-O4d/tbank.xml`;
  - the template is the louder trigger's plus template ($\iota = 0$), scaled to its MF SNR, so it matches
    `preprocess`;
  - the study aligns by shifting strain 2 by $-\Delta$ instead of strain 1 by $+\Delta$ (same result, D3.2);
  - its `resize_waveform` truncates a template longer than the segment, where `preprocess` raises an error.
- **Both:** $\mu = (\rho_2/\rho_1)^2$ with one PSD, which equals $\mu_\mathrm{eff}$; whole-segment fallback if a
  window does not fit.

**Resolved TODOs:**
- [x] Strains: regenerated in memory inside the test (your choice), with the study's own `src.bak` code (the version
      these runs used; the current `src` injects at `t_gps`), parameters and seeds. Both runs share the same strains.
      Each test first checks that the study's recipe on the regenerated strains reproduces the pickle value.
- [x] Injection convention (from `src.bak.waveform.resize_waveform`): $t^\mathrm{start} = 0$ and the merger at exactly
      `injection_time` = 25.6 s in both strains; only the antenna pattern is applied, no detector time offset.
- [x] Rows: the first 10 lensed rows and the first 10 unlensed rows of each run (your choice). A row whose window hits
      the whole-segment fallback is skipped (occam clips instead); none of these do.

**The check** (`tests/study/test_study_singledet.py`), per row and run:
- the study's recipe (its scripts' chop, alignment, ordering, template and the fork's `matched_filter_twodet_noslide`
  / `sigmasq_twodet` with `duration=T_overlap`) on the regenerated strains equals the pickle's `cc_peak` to $10^{-5}$;
- `occam_term` on the same strains equals that recipe: $\hat\rho$ to $10^{-5}$ (the recipe's FFT slice placement, as
  in D6.1), $\mu_\mathrm{eff}$ to $10^{-12}$, $T$ to $10^{-7}$ s. No search: `h1_power` = the louder strain's
  $|\tilde h_\mathrm{inj}|^2$, $\tau_\pm$ from `occam.preprocess.tau_minus` / `tau_plus` with the injected masses.
  With search: `occam.preprocess.preprocess` with the trigger masses.

## D7. Packaging
- `pyproject.toml` (setuptools):
  - Python ≥ 3.10
  - deps `numpy`, `scipy`, `pycbc>=2.7`
  - extras `dev = [pytest]`
- `pip install -e .[dev]` in `py311`; run `pytest`.
- Remove `occam/crosscorrelator.py`, the old twodet kernel without `duration`.
- `README.md` (install, quickstart, arXiv:2601.22138); `docs/method.md` (paper equations ↔ functions); an example
  notebook (lensed vs unlensed pair, $\hat\rho_\mathrm{CC}$ and $\hat\rho_\text{multi-det}$).
- `git init` + `.gitignore`; no commits unless asked.

## D8. Dropped from the first design
The first design is in [archive/](archive/).
- INI configs, CLI flags and overrides. The CLI is decided after the Python API.
- The coincident MF search helper (`coincident_search`).
- Event config objects and the `result.json` format.
