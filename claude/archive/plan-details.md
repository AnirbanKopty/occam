# OCCAM package — plan details (reference)

Overview: [plan.md](plan.md). Study repo = `~/Codes/Python/GW/Projects/cross-correlation-study`.

## D1. What the pipeline computes, and where it comes from

For two events A and B, and a detector set $\mathcal{D}$ with $N = |\mathcal{D}|$:
- For each ordered detector pair $(i, j) \in \mathcal{D}\times\mathcal{D}$ ($i = j$ included), compute $C_{ij}$
  (`cc_peak`) and $\sigma_{ij}$ (`sigma_twodet`). Then

$$
\bar C_{ij} = \sigma_{ij}^2, \qquad \hat\rho_{ij} = \frac{C_{ij}}{\bar C_{ij}} \quad (\texttt{CC\_hat}).
$$

- Single detector (Eq. 16): $\hat\rho_\mathrm{CC} = \hat\rho_{ii}$.
- Multiple detectors (Eq. 18, as in `gen_results.py`), over all $N^2$ terms:

$$
\hat\rho_\text{multi-det} = \frac{\sum_{i,j} C_{ij}}{\sum_{i,j} \sigma_{ij}^2}.
$$

- Optional: $\hat\rho_\text{multi-det}\times\max(\mathcal{O}_\mathrm{sky},\,10^{-15})$.

Reference code (per-pair logic only, without the population loops):
- **Primary:** `multi-detector/framefile_based/OCCAM_mfsearch/mfsearch_utils.py`, functions `chop_and_place`,
  `align_and_overlap`, `prepare_template` / `trigger_template_fd`, `occam_term`, `run_term`, `coincident_search`. Run
  description: `OCCAM_mfsearch/readme.md`, `PLAN.md`.
- Eq. 18: `OCCAM_mfsearch/gen_results.py`.
- Kernel: `~/Codes/Python/GW/pkgs/pycbc/pycbc/filter/matchedfilter_twodet.py` (patched fork, has `duration` $= T$).
- The single-detector Fig. 3 script (`SNRge10_wSearch_diffseeds/lens_cc_chop.py`) uses the same template and scaling.
  Its $(\rho_2/\rho_1)^2$ (called $\mu_\mathrm{rel}$ there) is the $i = j$ case of $\mu_\mathrm{eff}$ below.

Notation: $\sigma_D(x)^2 = 4\int_{f_\mathrm{low}}^{f_\mathrm{high}} \frac{|\tilde x(f)|^2}{S_D(f)}\,df$ is the
optimal SNR² of $x$ with detector $D$'s PSD (PyCBC `sigma`).

Steps for one term $(i, j)$, as in `run_term`:
1. **Chop** each stream around its $t_\mathrm{coa}$, with the event's trigger masses (detector frame):

   $$
   \big[\,t_\mathrm{coa} - \tau_\mathrm{chirp},\ t_\mathrm{coa} + 10\,\tau_\mathrm{QNM}\,\big],\qquad
   \tau_\mathrm{QNM} = 0.05537\,\frac{m_1+m_2}{M_\odot}\times 10^{-3}\ \mathrm{s}.
   $$

   - $\tau_\mathrm{chirp}$ = `tau0_from_mass1_mass2(m1, m2, f_lower)` (paper Eq. 19).
   - If the window does not fit, use the whole segment (window = segment in GPS).
2. **Place** each slice back at its position inside a zero segment of full length (`resize`, then
   `cyclic_time_shift(slice.start − strain.start)`).
3. **Align**: shift stream A by $\Delta = (t_B - t^\mathrm{start}_B) - (t_A - t^\mathrm{start}_A)$. Then
   $T_\mathrm{overlap} = \min(a_2, b_2) - \max(a_1, b_1)$, where $[a_1, a_2]$ is A's window shifted by $\Delta$ and
   $[b_1, b_2]$ is B's window. Both are measured from their own segment start. Error if $T_\mathrm{overlap} \le 0$.
4. **Swap**: the stream with the larger MF SNR is the template side $t$; the other is $o$.
5. **Template**: $u$ is the template side's trigger template, scaled with the template side's own PSD:

   $$
   \hat t = u\,\frac{\rho_t}{\sigma_t(u)} \quad\Rightarrow\quad \sigma_t(\hat t) = \rho_t.
   $$

6. **Effective relative magnification** $\mu_\mathrm{eff}$ (code `mu_eff`), with $\sigma_o$ using the other stream's
   PSD:

   $$
   \mu_\mathrm{eff} = \left(\frac{\rho_o}{\sigma_o(\hat t)}\right)^2
   = \left(\frac{\rho_o}{\rho_t}\right)^2 \frac{\sigma_t(u)^2}{\sigma_o(u)^2}.
   $$

   - It estimates the power ratio of the two recorded signals:

     $$
     \mu_\mathrm{eff} \simeq \frac{|\tilde h_o|^2}{|\tilde h_t|^2}
     = |\mu_\mathrm{rel}|\,\frac{|\mathcal F_o|^2}{|\mathcal F_t|^2},\qquad
     \mathcal F = F_+\,\tfrac{1+\cos^2\iota}{2} + i\,F_\times\cos\iota .
     $$

     That is the lens's relative magnification times the antenna-power ratio of the two streams. Each
     $\mathcal F$ is taken at its own image's sky position, arrival time and detector.
   - So $\mu_\mathrm{eff}$ is not the true $|\mu_\mathrm{rel}|$, even for $i = j$, because the Earth rotates
     between the two images.
   - The kernel needs exactly $\mu_\mathrm{eff}$, because it correlates the recorded strains.

7. **Kernel** (patched-fork maths). Over the frequency bins $k$ in $[f_\mathrm{low}, f_\mathrm{high}]$:

   $$
   \xi_k = 2\,|\tilde{\hat t}_k|^2\,\big(\mu_\mathrm{eff}\,S_{t,k} + S_{o,k}\big) + T_\mathrm{overlap}\,S_{t,k}\,S_{o,k},
   $$

   $$
   C = \sqrt{\mu_\mathrm{eff}}\;\left|\sum_k \frac{|\tilde{\hat t}_k|^2\,\tilde s^{\,*}_{t,k}\,\tilde s_{o,k}}{\xi_k}\right|\;8\,\delta f,
   \qquad
   \sigma^2 = \mu_\mathrm{eff}\,\sum_k \frac{|\tilde{\hat t}_k|^4}{\xi_k}\;8\,\delta f .
   $$

   This is the paper's Eqs. (12), (15)–(17) up to a constant factor, which cancels in $\hat\rho = C/\sigma^2$.

## D2. Inputs

**Event INI** (one per event):
```ini
[event]
name = S250101a
mass1 = 36.2                      ; trigger (best-fit) template, detector frame
mass2 = 29.1

[H1]
strain = H-H1_STRAIN-....gwf      ; gwf (with channel) or hdf/npy/txt time series
channel = H1:STRAIN
psd = aLIGOZeroDetHighPower       ; analytic name | asd:file | psd:file | welch
t_coa = 1419724818.123            ; trigger time in this detector (GPS)
snr = 12.4                        ; MF SNR in this detector

[L1]
...
```

**Analysis INI**:
```ini
[occam]
ifos = H1 L1 V1                   ; detectors to use; one ifo → rho_CC
f-lower = 20
approximant = IMRPhenomD          ; trigger template (plus, inclination 0, non-spinning as in the bank)
; sample-rate = 1024              ; optional: resample strains to this rate
; segment-duration = 146          ; optional: crop a common length around t_coa; default = use the strain as given

[chop]
qnm-factor = 10                   ; window end = t_coa + qnm-factor * tau_QNM

[correlate]
detector-pairs = all              ; all ordered pairs | same | H1:L1 ...
```

- All streams of both events must share sample rate and length (the study's frames: 146 s at 1024 Hz). The reader
  checks this and raises an error otherwise.
- A segment does not have to start at the same time across events or detectors.
- The study used the whole frames; cropping and resampling are options for real data, off by default.

## D3. Module contents
- **kernel.py**: verbatim port of the patched `matchedfilter_twodet.py`:
  - `variance_term`: $\xi_k$ of D1, step 7.
  - `inner_product_AB`, `sigmasq_twodet`, `matched_filter_twodet_noslide_core`.
  - `matched_filter_twodet_core` (time-lag variant, App. B; kept, not used by default).
  - Wrapper `correlate_term(chunk_t, chunk_o, psd_t, psd_o, t_hat, mu, T, f_lower) → (C, sigma)`.
- **chop.py**: `tau_chirp`, `qnm_damping_time`, `chop_and_place`, `align_and_overlap`. Ports of `mfsearch_utils`,
  with `qnm-factor` as a parameter.
- **template.py**:
  - `trigger_template(m1, m2, approximant, f_lower, sample_rate, duration)`: port of `prepare_template`. Plus
    polarization, $\iota = \phi = 0$, 1000 Mpc, merger at index 0; error if longer than the segment. FD result cached.
  - `scale_to_snr(u, psd, snr)` → $\hat t$.
  - `mu_eff(t_hat, psd_o, rho_o, f_lower)`.
- **psd.py**: `get_psd(spec, strain, f_lower)`. `spec` is an analytic name (`pycbc.psd.analytical`), `asd:`/`psd:`
  file (`pycbc.psd.read.from_txt`), or `welch`. The PSD is built on the strain's frequency grid and cached.
- **event.py**: `DetectorStream(strain, psd, t_coa, snr)`, `Event(name, mass1, mass2, streams)`.
  - `Event.from_ini(path, analysis_config)` reads strain with `pycbc.frame.read_frame` or
    `pycbc.types.load_timeseries`, with optional crop/resample.
  - `Event` can also be built directly in Python from TimeSeries / FrequencySeries objects.
- **pair.py**: `correlate_term(ev_a, ev_b, ifo_a, ifo_b, ...)` (= `run_term`) and
  `correlate_pair(ev_a, ev_b, ifo_pairs, ...)` → `PairResult` holding
  `TermResult(ifo_a, ifo_b, C, sigma, rho_hat, mu_eff, T_overlap, swapped)`. Templates are cached per event.
- **network.py**: `rho_cc(pair_result, ifo)`, `rho_multidet(pair_result)`, `with_sky_overlap(rho, o_sky)`.
- **search.py** (optional helper): port of `coincident_search` / `coincident_max` / `pair_windows`.
  - **Bank:** `pycbc.waveform.TemplateBank`. Each detector's data is FFT'd once, and each template is FFT'd once for all
    detectors.
  - **Coincidence:** one rule. With $z_D(t)$ the complex MF SNR in detector $D$, it maximizes over detector times

    $$
    \max_{\{t_D\}} \sum_{D} |z_D(t_D)|^2 \quad\text{subject to}\quad
    |t_a - t_b| \le \tau^\mathrm{LT}_{ab} + 5\ \mathrm{ms}\ \ \text{for every pair } (a, b),
    $$

    where $\tau^\mathrm{LT}_{ab}$ is the light-travel time between detectors $a$ and $b$ (`pycbc.detector.Detector`).
    The network SNR is $\rho_\mathrm{net} = \sqrt{\sum_D |z_D|^2}$ at the maximum. There is no rule option: the study
    dropped the maximum over centrings on 2026-11-11.
    - The study's `coincident_max` assumes exactly 3 detectors. The port generalizes it to 1, 2 or 3.
  - **Span:** the network peak time is searched over a span of 32 s, around a user-given approximate time
    $t_\mathrm{approx}$: $[\,t_\mathrm{approx} - 0.8\cdot 32\ \mathrm{s},\ t_\mathrm{approx} + 0.2\cdot 32\ \mathrm{s}\,]$.
    This replaces the study's layout constant `APPROX_INJECTION_TIME`.
  - **Output:** fills the event's $m_1, m_2$ and, per detector, $t_\mathrm{coa}^D$ and $\rho^D$. Also `idx`, `phase`
    $= \arg z_D$, `netwsnr`, `template_index`.

## D4. Output
`result.json`:
- the two event names
- per term: ifo pair, `cc_peak` ($C$), `sigma_twodet` ($\sigma$), `CC_hat` ($\hat\rho$), `mu_eff`, `T_overlap`,
  `swapped`
- `rho_cc` (single ifo) or `rho_multidet`
- optional `o_sky` and the product

Also a one-line CSV option, for collecting many runs.

## D5. Tests
- Synthetic fixtures in `tests/conftest.py`: Gaussian noise from a PSD + IMRPhenomD signals. This is **test-only**
  code, not part of the package.
- Unit tests:
  - kernel: zero noise, no chop, $\hat\rho = 1$ to $10^{-10}$.
  - chop: windows, fallback, $T_\mathrm{overlap}$.
  - template/$\mu_\mathrm{eff}$: $\sigma_t(\hat t) = \rho_t$; for $i = j$ with one PSD, $\mu_\mathrm{eff} = (\rho_o/\rho_t)^2$.
  - pair: swap symmetry $(A, B, i, j) \equiv (B, A, j, i)$; a zero-noise lensed pair gives $\hat\rho \approx 1$ for one
    and three detectors; an unlensed pair gives a low $\hat\rho$.
  - network: one term reduces to $\hat\rho_\mathrm{CC}$.
  - search: coincidence maximizer on planted peaks (limits respected; detector order does not matter); recovers the
    injected masses and $t_\mathrm{coa}$.
  - CLI smoke test.
- Study checks (marker `study`, skipped unless `OCCAM_STUDY_DIR` is set):
  - The local frames are gone (`frames/*/` hold only `metadata.csv`). Rebuild a few with
    `OCCAM_mfsearch/checks/make_check_frames.py`, which uses the same seeds and so gives the same frames; this works
    with and without noise.
  - A shim loads the patched `matchedfilter_twodet.py` as `pycbc.filter.matchedfilter_twodet`, so `mfsearch_utils`
    runs in `py311`.
  - **Terms:** for 3 lensed pairs and a few unlensed pairs, compare occam's per-term values and
    $\hat\rho_\text{multi-det}$ against `run_term` + Eq. 18 on the same trigger rows, to rtol $\sim 10^{-10}$.
  - **Search:** for one image, with a subset of templates, compare against `coincident_search`.
  - **Zero noise:** expect the study's own results: $\hat\rho \in [0.991, 1.027]$ on all 27 terms, triggers within
    1.5 samples (`checks/check_zero_noise.py`).

## D6. Packaging and docs
- `pyproject.toml` (setuptools):
  - deps: `numpy, scipy, pandas, pycbc>=2.7`
  - extras: `dev = [pytest]`
  - `[project.scripts] occam = "occam.cli:main"`
  - Python ≥ 3.10
- Install: `conda activate py311 && pip install -e .[dev]`; run `pytest`.
- Docs (equations in LaTeX, see `CLAUDE.md`):
  - `README.md`: install, quickstart, paper link arXiv:2601.22138.
  - `docs/usage.md`: event INI, analysis INI, CLI, Python API.
  - `docs/method.md`: paper equations ↔ functions; template scaling and $\mu_\mathrm{eff}$, and how it differs from the lens $\mu_\mathrm{rel}$ (summarizing
    `OCCAM_mfsearch/PLAN.md`: why $\sigma_t$ uses the template side's PSD, and why plus at $\iota = 0$ is only a
    convention for 22-mode, non-precessing templates).
  - `examples/quickstart.ipynb`: two events (lensed vs unlensed), $\hat\rho_\mathrm{CC}$ and
    $\hat\rho_\text{multi-det}$.
- `git init` with `.gitignore`; no commit unless asked.
