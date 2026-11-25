# Method: the paper's equations in occam

occam implements OCCAM (Optimal Cross-Correlation Analysis for Multiplets) from
[arXiv:2601.22138](https://arxiv.org/abs/2601.22138). This page lists which function computes each equation, and the
conventions that the paper leaves open. Equation numbers refer to the paper.

## Equations and functions

| Paper | Quantity | occam |
|---|---|---|
| Eqs. 5, 12 | inner product $(\cdot,\cdot)_t$ with $\xi$ | `occam.kernel.cross_correlate`; `occam.kernel.variance_term` returns $V = 4\xi$ |
| Eqs. 15, 17 | raw correlation $C$ | `TermResult.C` |
| Eq. 13 | $\bar C = \langle C\rangle = \bar\rho_\mathrm{CC}^2$ | `TermResult.C_bar` |
| Eq. 16 | $\hat\rho_\mathrm{CC} = C/\bar C$ | `occam.core.occam_term(...).rho_hat`, `occam.correlate(...).rho_cc(pair)` |
| Eq. 18 | $\hat\rho_\text{multi-det}$ | `occam.correlate(...).rho_multidet` |
| Eq. 19 | $\tau_\mathrm{chirp}$ (window before the merger) | `occam.preprocess.tau_minus` |
| Eq. 20 | $\tau_\mathrm{QNM}$ (window after the merger: 10 of them) | `occam.preprocess.tau_plus` |
| Figs. 1, 2 | time slicing and alignment | `occam.core.chop_window`, `chop_strain`; the alignment inside `occam_term` |
| below Eq. 15 | $\lvert\tilde h_1\rvert^2$ of the best-fit template | `occam.preprocess.template_power` |
| below Eq. 15 | relative magnification from the SNRs | `TermResult.mu_eff` ($\mu_\mathrm{eff}$, see below) |
| Fig. 4 | $\hat\rho_\text{multi-det}\times\mathcal O_\mathrm{sky}$ | `OccamResult.rho_multidet_sky` |

## The statistic

The inner product is (Eq. 5) $(\tilde A, \tilde B)_t = \int_{-\infty}^{\infty} df\, \tilde A^*\tilde B/\xi$. For a lensed
pair, $\xi$ is (Eq. 12)

$$\xi = \frac14\Big[2\lvert\tilde h_1\rvert^2\big(\lvert\mu_\mathrm{rel}\rvert S_{n,1} + S_{n,2}\big) + T\, S_{n,1} S_{n,2}\Big],$$

with $S_{n,i}$ the one-sided PSDs and $T$ the duration of the analysed data. The phase-maximized correlation (Eq. 17)
and its expectation for a lensed pair (Eq. 13) are

$$C = \sqrt{\lvert\mu_\mathrm{rel}\rvert}\,\Big\lvert\big(\lvert\tilde h_1\rvert^2, \tilde s_1^*\tilde s_2\big)_t\Big\rvert,
\qquad \bar C = \bar\rho_\mathrm{CC}^2 = \lvert\mu_\mathrm{rel}\rvert\,\big(\lvert\tilde h_1\rvert^2, \lvert\tilde h_1\rvert^2\big)_t ,$$

and $\hat\rho_\mathrm{CC} = C/\bar C$ (Eq. 16). For real time series, the integrand at $-f$ is the complex conjugate
of the one at $f$. Maximizing over an overall phase therefore gives the modulus of twice the one-sided integral.
On the discrete one-sided grid $f_k = k\,\delta f$, with $P_k = \lvert\tilde h_1(f_k)\rvert^2$ and
$V_k = 4\xi(f_k)$, this gives

$$V_k = 2P_k\big(\mu_\mathrm{eff} S_{n,1} + S_{n,2}\big) + T\, S_{n,1} S_{n,2},$$

$$C = \sqrt{\mu_\mathrm{eff}}\;\Big\lvert \sum_{k=k_\mathrm{min}}^{k_\mathrm{max}-1}
\frac{P_k\, \tilde s_1^*(f_k)\, \tilde s_2(f_k)}{V_k} \Big\rvert\; 8\,\delta f,
\qquad
\bar C = \mu_\mathrm{eff} \sum_{k=k_\mathrm{min}}^{k_\mathrm{max}-1} \frac{P_k^2}{V_k}\; 8\,\delta f .$$

The factor 8 is 2 (two-sided to one-sided) times 4 ($1/\xi = 4/V$). The band is that of PyCBC's `sigma` and
`matched_filter` (`get_cutoff_indices`): $k_\mathrm{min} = \lfloor f_\mathrm{lower}/\delta f\rfloor$, and $k_\mathrm{max}$
is exclusive. With `f_upper=None`, the band runs up to, but not including, the Nyquist bin.

Only $P = \lvert\tilde h_1\rvert^2$ enters, never the template's phase. So the template's merger position, its
coalescence phase and the Morse phase difference between the images (Eq. 11) do not matter.

## The inputs of one term (`occam_term`)

`occam_term(s1, s2, t_coa1, t_coa2, tau1, tau2, h1_power, psd1, psd2, rho1, rho2, f_lower=...)` runs these steps:

1. **Order.** Strain 1 is the louder one, $\rho_1 \ge \rho_2$; its best-fit template gives $\lvert\tilde h_1\rvert^2$.
   `order_by_snr` puts the louder strain first (a tie keeps the given order); `occam_term` raises if
   $\rho_1 < \rho_2$.
2. **Time slicing.** Each strain keeps $t - t_\mathrm{coa} \in [-\tau_-, \tau_+]$, with its own $\tau_\pm$. The rest is
   set to zero, and the slice stays at its place in a full-length segment (`chop_window`, `chop_strain`). A window
   that runs past its segment is clipped to the segment, with a warning. With `chop=False`, the whole segments are
   used and $\tau_\pm$ are ignored.
3. **Alignment.** Strain 1 is shifted cyclically by
   $\Delta = (t_\mathrm{coa}^{(2)} - t_\mathrm{start}^{(2)}) - (t_\mathrm{coa}^{(1)} - t_\mathrm{start}^{(1)})$, so
   both mergers sit at the same sample position. The shift is applied to $\tilde s_1$ as the phase factor
   $e^{-2\pi i f\Delta}$: sub-sample, and with no extra FFT. The two segments may start at different GPS times. If
   the shifted window of strain 1 wraps around its segment, a warning is issued.
4. **Overlap duration.** $T$ is the overlap of the two windows after the shift (`half_widths`, `overlap_duration`):
   $$T = \min\big(\tau_+^{(1)}, \tau_+^{(2)}\big) + \min\big(\tau_-^{(1)}, \tau_-^{(2)}\big),$$
   using the half-widths after clipping. This is "the duration of the time slice" that enters $\xi$ (paper, below
   Eq. 20).
5. **Template scaling and $\mu_\mathrm{eff}$.** With $\sigma^2[P; S] = 4\,\delta f \sum_k P_k/S_k$ (PyCBC's `sigmasq`
   of a template with $\lvert\tilde h\rvert^2 = P$), the template power is scaled to the measured SNR of strain 1,
   and the relative magnification is estimated from the SNR of strain 2:
   $$P_1 = P\,\frac{\rho_1^2}{\sigma^2[P; S_{n,1}]},\qquad
   \mu_\mathrm{eff} = \frac{\rho_2^2}{\sigma^2[P_1; S_{n,2}]}.$$
6. **Kernel.** $C$, $\bar C$ and $\hat\rho_\mathrm{CC} = C/\bar C$ from the sums above (`cross_correlate`).

**Why $\mu_\mathrm{eff}$ and not $\mu_\mathrm{rel}$.** The paper estimates $\lvert\mu_\mathrm{rel}\rvert =
(\rho_\mathrm{MF}^{(2)}/\rho_\mathrm{MF}^{(1)})^2$. occam's $\mu_\mathrm{eff}$ is the factor for which
$\sqrt{\mu_\mathrm{eff}}\,h_1$ has SNR $\rho_2$ with $S_{n,2}$. With one PSD it equals $(\rho_2/\rho_1)^2$, as in the
paper. The images arrive at different times, so the antenna patterns differ, and for a detector pair the PSDs differ
too. The ratio of SNRs therefore measures the lens's relative magnification times the ratio of the two strains'
antenna powers (and PSD sensitivities). That is the amplitude ratio the statistic needs, so occam calls it
$\mu_\mathrm{eff}$ and keeps $\mu_\mathrm{rel}$ for the lens's true relative magnification.

**Inputs.**
- `s1`, `s2`: PyCBC `TimeSeries` with the same $\delta t$ and the same even length $N$.
- `h1_power`, `psd1`, `psd2`: `FrequencySeries` on the segments' one-sided grid, with $N/2+1$ bins and
  $\delta f = 1/(N\,\delta t)$. The PSDs must be finite and positive in the band. `h1_power` may have any
  normalization, since step 5 rescales it.
- `t_coa1`, `t_coa2`: GPS times inside their segments.

## Template inputs from CBC parameters (`occam.preprocess`)

`preprocess(mass1, mass2, f_lower=..., delta_t=..., duration=...)` returns $\tau_-$, $\tau_+$ and $P$ for one event,
from detector-frame masses (and optional aligned spins):

- $\tau_-$: the chirp time from $f_\mathrm{lower}$ (Eq. 19),
  $\tau_\mathrm{chirp} = \frac{5}{256\pi\eta f_\mathrm{low}}(\pi M_\mathrm{tot} f_\mathrm{low})^{-5/3}$ in geometric
  units (PyCBC `tau0_from_mass1_mass2`; spins are not included).
- $\tau_+$: `qnm_factor` (default 10) times the damping time of the fundamental quasi-normal mode (Eq. 20),
  $\tau_\mathrm{QNM} = 0.5537\,(M/10\,M_\odot)$ ms, with the remnant mass $M$ approximated by $M_\mathrm{tot}$
  (Berti, Cardoso and Starinets 2009, Eq. 85).
- $P$: $\lvert\tilde h_+\rvert^2$ of the time-domain template (`get_td_waveform`, default `IMRPhenomD`, inclination 0),
  zero-padded to the segment length. Templates are cached.

For a non-precessing binary dominated by the $(2,2)$ mode, $h_+$ and $h_\times$ have the same $\lvert\tilde h\rvert^2$
up to a constant. So any detector's projection has the same power shape, and only the normalization changes, which
step 5 removes.

## Several detectors (`occam.multidet`)

Each event is an `Event`: one `DetectorStrain` per detector (strain, $t_\mathrm{coa}$, PSD, SNR), plus the event's template
inputs ($\tau_\pm$ and $P$, shared by its detectors). `Event.from_template` computes them with `preprocess`.

`correlate(event_a, event_b)` runs one `occam_term` per detector pair $(D_k, D_l)$, with $D_k$ from event A and
$D_l$ from event B ($k = l$ included). In each term, $S_{n,1}$ and $S_{n,2}$ are the PSDs of those two detectors, and
the louder of the two strains supplies the template. Which event is louder can differ from term to term
(`DetectorTerm.swapped`). A strain's window comes from its own event only, so each strain is chopped and Fourier
transformed once per call and reused in all its terms; each term then applies its own alignment, $T$, scaling and
kernel. The terms are combined as in Eq. 18:

$$\hat\rho_\text{multi-det} = \frac{\sum_{k,l} C(s_1^{(D_k)}, s_2^{(D_l)})}{\sum_{k,l} \bar C(D_k, D_l)} .$$

Each term is thus weighted by its $\bar C = \bar\rho_\mathrm{CC}^2$, so quiet terms count little. Strains of the same
event are never correlated with each other. The option `pairs` selects the terms:
- `"all"` (default): $N_A \times N_B$ terms;
- `"same"`: only $k = l$;
- a list such as `["H1:L1", "L1:H1"]`.

`o_sky` multiplies the result by a sky-map overlap $\mathcal O_\mathrm{sky}$, which occam does not compute
(`OccamResult.rho_multidet_sky`).
