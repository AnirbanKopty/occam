# OCCAM multi-detector layer — plan

Builds on the single-detector core (separate plan). The multi-detector layer adds no new maths. Each term is one call of
the core, and the terms are combined with Eq. 18.

## Goal
Two events A and B. Each is seen in a set of detectors: $\mathcal D_A$ and $\mathcal D_B$. Compute

$$
\hat\rho_\text{multi-det}
= \frac{\sum_{k\in\mathcal D_A}\sum_{l\in\mathcal D_B} C\big(s_A^{(k)}, s_B^{(l)}\big)}
       {\sum_{k\in\mathcal D_A}\sum_{l\in\mathcal D_B} \bar C\big(s_A^{(k)}, s_B^{(l)}\big)}
$$

- The sum runs over all ordered detector pairs, $k = l$ included, as in the study's `gen_results.py`.
- When $\mathcal D_A = \mathcal D_B$ this is the paper's Eq. 18, with $N^2$ terms. Different sets (e.g. A in HL, B in
  HLV) work the same way, with $N_A N_B$ terms.
- Each term is weighted by $\bar C = \bar\rho_\mathrm{CC}^2$, so pairs with louder signals dominate.
- Optional: $\hat\rho_\text{multi-det}\times\mathcal O_\mathrm{sky}$, for a given $\mathcal O_\mathrm{sky}$.

## Inputs
For each event $E \in \{A, B\}$:
- **Once per event** (from preprocessing). These do not depend on the detector, since the template is the same in every
  detector:
  - $\tau_{-,E}$, $\tau_{+,E}$
  - $|\tilde h_E|^2$
- **Per detector** $D \in \mathcal D_E$:
  - strain $s_E^{(D)}$
  - merger time $t_{\mathrm{coa},E}^{(D)}$
  - PSD $S_{n,E}^{(D)}$. It belongs to that event's segment, because the two events can be months apart.
  - SNR $\rho_E^{(D)}$

Options:
- `pairs`: `all` by default ($\mathcal D_A\times\mathcal D_B$); `same` for $k = l$ only; or an explicit list such as
  `H1:L1`.
- `o_sky`: a given $\mathcal O_\mathrm{sky}$ value.
- `chop`: passed to every core call; with `chop=False` the events' $\tau_\pm$ are not needed.

## What this layer needs from the single-detector core
1. **Return $C$ and $\bar C$ separately**, not only $\hat\rho_\mathrm{CC} = C/\bar C$, because Eq. 18 sums them.
   Also return $\mu_\mathrm{eff}$, $T$ and whether the two strains were swapped, for the output.
2. **Allow $S_{n,1}\neq S_{n,2}$.** A cross-detector term has two different PSDs. $\xi$ already takes both.
3. **Swap and template, per term.**
   - The louder strain, by $\rho$, is side 1.
   - Side 1's own event profile is scaled with side 1's PSD:

     $$
     |\tilde h_1|^2 = |\tilde h_E|^2\,\frac{\rho_1^2}{4\int |\tilde h_E|^2/S_{n,1}\,df},\qquad
     \mu_\mathrm{eff} = \frac{\rho_2^2}{4\int |\tilde h_1|^2/S_{n,2}\,df}.
     $$

   - The swap can differ between terms: A may be louder in H1 while B is louder in L1. Both events' $|\tilde h_E|^2$ and
     $\tau_{\pm,E}$ are therefore passed down.
   - If the core expects $s_1$ to already be the louder strain, this layer orders the strains before each call.
4. **Same grid for every strain:** the same sample rate and length, so that $|\tilde h_E|^2$, $S_n$ and $\tilde s$
   share one frequency grid. The core checks this.

## Pipeline
1. For each pair $(k, l)$: call the core on $\big(s_A^{(k)}, s_B^{(l)}\big)$ with the inputs above. The result is a
   `TermResult` with $C$, $\bar C$, $\hat\rho$, $\mu_\mathrm{eff}$, $T$ and `swapped`.
2. Combine: $\hat\rho_\text{multi-det} = \sum C/\sum\bar C$, then optionally $\times\,\mathcal O_\mathrm{sky}$.
3. Report every term. The same-detector terms are each detector's own $\hat\rho_\mathrm{CC}$, at no extra cost.

## Preprocessing
It is the same step as for one detector, run **once per event**, not once per detector. Masses, spins and approximant
are detector-frame and shared by all detectors. The detectors differ only through $S_n$, $\rho$ and $t_\mathrm{coa}$.

## Python API
```python
DetectorStrain(strain, t_coa, psd, snr)               # one detector's data for one event
Event(strains={"H1": DetectorStrain(...), ...}, tau_minus, tau_plus, h_power)
rho_multidet(event_a, event_b, pairs="all", o_sky=None) -> MultiDetResult
MultiDetResult(rho_multidet, terms: list[TermResult], o_sky)
```
The CLI uses the single-detector input format, with one entry per detector. It is decided once that format is fixed.

## Layout
`occam/multidet.py`: `DetectorStrain`, `Event`, `rho_multidet`, `MultiDetResult`. It depends only on the core function.

## Tests
- One detector per event: the result equals the single-detector $\hat\rho_\mathrm{CC}$ exactly.
- The same detector's data repeated $N$ times: the result equals the single-detector $\hat\rho_\mathrm{CC}$.
- Symmetry: `rho_multidet(A, B) == rho_multidet(B, A)`.
- Different detector sets (A in HL, B in HLV): 6 terms.
- Zero-noise lensed pair in HLV: $\hat\rho_\text{multi-det}\approx 1$. Unlensed pair: low.
- Study check (marker `study`):
  - rebuild frames with `OCCAM_mfsearch/checks/make_check_frames.py`;
  - compute $\tau_\pm$ and $|\tilde h|^2$ with the preprocessing step;
  - compare per-term values and $\hat\rho_\text{multi-det}$ against `mfsearch_utils.run_term` + Eq. 18, to rtol
    $\sim 10^{-10}$.

## Done when
The tests above pass in `py311`, on top of the finished single-detector core.
