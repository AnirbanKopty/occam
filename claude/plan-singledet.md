# OCCAM single-detector core — plan

The core computes $\hat\rho_\mathrm{CC}$ (Eq. 16) for two strains in one detector. A separate preprocessing step turns CBC
parameters into the core's template inputs. The multi-detector layer ([plan-multidet.md](plan-multidet.md)) calls this
core once per detector pair.

## Core inputs
| Input | Code name | Meaning |
|---|---|---|
| $s_1$, $s_2$ | `s1`, `s2` | strains (PyCBC `TimeSeries`, with GPS start time); same sample rate and length |
| $t_{\mathrm{coa},1}$, $t_{\mathrm{coa},2}$ | `t_coa1`, `t_coa2` | merger times (GPS) |
| $\tau_-^{1}, \tau_+^{1}$; $\tau_-^{2}, \tau_+^{2}$ | `tau1 = (tau_minus, tau_plus)`, `tau2` | chop window of each strain: keep $t - t_\mathrm{coa} \in [-\tau_-, \tau_+]$ |
| $\lvert\tilde h_1\rvert^2$ | `h1_power` | expected signal power profile on the strain's frequency grid; any overall normalization (only the shape is used) |
| $S_{n,1}$, $S_{n,2}$ | `psd1`, `psd2` | PSDs on the same grid (equal in one detector, different for cross-detector terms) |
| $\rho_1$, $\rho_2$ | `rho1`, `rho2` | MF SNRs |
| $f_\mathrm{low}$ (, $f_\mathrm{high}$) | `f_lower`, `f_upper=None` | integration band (default upper = Nyquist) |
| — | `chop=True` | `False`: no chop, use the whole segments; `tau1`, `tau2` are ignored (may be `None`) |

Convention, as in the paper: strain 1 is the louder one ($\rho_1 \ge \rho_2$), and $\lvert\tilde h_1\rvert^2$ is its
profile. The core raises an error otherwise. Ordering two events is done by the caller (`order_by_snr` helper, also
used by the multi-detector layer).

## Core steps
1. **Chop.** Keep $t - t_{\mathrm{coa},i} \in [-\tau_-^i, \tau_+^i]$ of each strain and set the rest to zero; the
   slice stays at its place in a full-length segment.
   - If a window runs past the segment edge, it is clipped to the edge and a warning is given.
     (The study used the whole segment instead; this only matters for events near an edge.)
   - With `chop=False` this step is skipped: each strain keeps its whole segment, and its window is the segment itself,
     i.e. $\tau_-^i = t_{\mathrm{coa},i} - t^\mathrm{start}_i$ and $\tau_+^i = t^\mathrm{end}_i - t_{\mathrm{coa},i}$.
2. **Align.** Shift $s_1$ (cyclic, sub-sample, in the frequency domain) so that its merger lands on the merger of
   $s_2$:

   $$
   \Delta = \big(t_{\mathrm{coa},2} - t^\mathrm{start}_2\big) - \big(t_{\mathrm{coa},1} - t^\mathrm{start}_1\big).
   $$

3. **Overlap duration** $T$ of the two windows, measured from the common merger:

   $$
   T = \min(\tau_+^1, \tau_+^2) + \min(\tau_-^1, \tau_-^2)
   $$

   (with clipped windows if step 1 clipped; with the segment windows if `chop=False`, which is the overlap of the two
   aligned segments, as in the study's whole-segment fallback). Error if $T \le 0$.
4. **Scale the template** to $\rho_1$ with $S_{n,1}$, then estimate $\mu_\mathrm{eff}$ with $S_{n,2}$:

   $$
   |\tilde h_1|^2 \to |\tilde h_1|^2\,\frac{\rho_1^2}{4\int |\tilde h_1|^2/S_{n,1}\,df},\qquad
   \mu_\mathrm{eff} = \frac{\rho_2^2}{4\int |\tilde h_1|^2/S_{n,2}\,df}.
   $$

   $\mu_\mathrm{eff}$ is the lens's $|\mu_\mathrm{rel}|$ times the two strains' antenna-power ratio (see
   `CLAUDE.md`). For $S_{n,1} = S_{n,2}$ it is $(\rho_2/\rho_1)^2$.
5. **Kernel** (Eq. 12, 15–17), over the bins $k$ in $[f_\mathrm{low}, f_\mathrm{high}]$:

   $$
   4\xi_k = 2\,|\tilde h_{1,k}|^2\big(\mu_\mathrm{eff}\,S_{n,1,k} + S_{n,2,k}\big) + T\,S_{n,1,k}\,S_{n,2,k},
   $$

   $$
   C = \sqrt{\mu_\mathrm{eff}}\,\left|\sum_k \frac{|\tilde h_{1,k}|^2\,\tilde s^{\,*}_{1,k}\,\tilde s_{2,k}}{4\xi_k}\right| 8\,\delta f,
   \qquad
   \bar C = \mu_\mathrm{eff}\sum_k \frac{|\tilde h_{1,k}|^4}{4\xi_k}\, 8\,\delta f,
   \qquad
   \hat\rho_\mathrm{CC} = \frac{C}{\bar C}.
   $$

   These are the patched-fork formulas (`matchedfilter_twodet.py`, with `duration` $= T$); they give $C$ and
   $\bar C = \bar\rho_\mathrm{CC}^2$ themselves, not only their ratio.

**Output** `TermResult(C, C_bar, rho_hat, mu_eff, T)`. $C$ and $\bar C$ are kept separate for Eq. 18.

## Preprocessing (CBC parameters → template inputs)
`preprocess(mass1, mass2, spin1z=0, spin2z=0, approximant="IMRPhenomD", f_lower, delta_t, duration, qnm_factor=10)`
returns $\tau_-$, $\tau_+$ and $|\tilde h|^2$, all detector-frame:
- $\tau_- = \tau_\mathrm{chirp}$: `pycbc.pnutils.tau0_from_mass1_mass2(m1, m2, f_lower)` (paper Eq. 19; the
  Newtonian chirp time, spins not included).
- $\tau_+ = 10\,\tau_\mathrm{QNM}$, with $\tau_\mathrm{QNM} = 0.05537\,\frac{m_1+m_2}{M_\odot}\times10^{-3}$ s
  (paper Eq. 20); the factor 10 is `qnm_factor`.
- $|\tilde h|^2$: time-domain template (plus polarization, $\iota = 0$, 1000 Mpc), merger moved to index 0, resized to
  the segment length, FFT, $|\cdot|^2$. This is the study's `prepare_template`. Error if the template is longer than
  the segment.

For a single-detector pair, run it for the louder event's trigger parameters (one profile); $\tau_\pm$ for each event.

## Python API
```python
tau_a, tau_b = (tm_a, tp_a), (tm_b, tp_b)               # from preprocess(...) of each event
_, _, h_power = preprocess(m1_louder, m2_louder, ...)    # louder event's profile
res = occam_term(s1, s2, t_coa1, t_coa2, tau1, tau2, h_power, psd1, psd2, rho1, rho2, f_lower=20)
res = occam_term(s1, s2, t_coa1, t_coa2, None, None, h_power, psd1, psd2, rho1, rho2, f_lower=20, chop=False)
res.rho_hat, res.C, res.C_bar, res.mu_eff, res.T
```
A CLI is decided after this API and the multi-detector API are fixed.

## Layout
```
occam/
  kernel.py      xi, inner product, C and C_bar (ported from the patched PyCBC fork)
  core.py        chop, align, overlap T, template scaling, mu_eff, occam_term, order_by_snr
  preprocess.py  tau_minus, tau_plus, h_power from CBC parameters
  multidet.py    (multi-detector plan)
```
The old `occam/crosscorrelator.py` is removed. Packaging: `pyproject.toml`, pytest, env `py311`.

## Tests
- Zero noise, $s_1 = s_2$ = signal, `chop=False`: $\hat\rho_\mathrm{CC} = 1$ to $10^{-10}$.
- `chop=False` ignores `tau1`, `tau2` (`None` accepted); its $T$ is the overlap of the aligned segments, and it equals
  `chop=True` with windows that cover the whole segments.
- Profile normalization: $|\tilde h_1|^2 \times 7$ gives the same result.
- $\mu_\mathrm{eff} = (\rho_2/\rho_1)^2$ when $S_{n,1} = S_{n,2}$.
- $T$: formula above; clipping at a segment edge; $T \le 0$ → error.
- Alignment: shifting $s_1$ in time together with $t_{\mathrm{coa},1}$ leaves the result unchanged.
- $\rho_1 < \rho_2$ → error; `order_by_snr` fixes it.
- Zero-noise lensed pair: $\hat\rho \approx 1$; unlensed pair: low.
- Study check (marker `study`): on frames rebuilt with `OCCAM_mfsearch/checks/make_check_frames.py`, with
  `preprocess` giving the study's chop window and template, match `mfsearch_utils.run_term` for same-detector terms to
  rtol $\sim 10^{-10}$.

## Done when
The tests above pass in `py311`.
