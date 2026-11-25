# One FFT per strain in `rho_multidet` (plan; done)

Written 2026-11-18, after the alignment became a phase factor on the frequency-domain strain (in `occam/core.py`, not
committed yet). Progress: the checklist under "Order of work"; all steps done (2026-11-25).

2026-11-25: `rho_multidet(...)` is now `occam.correlate(...)`, and `MultiDetResult` is `OccamResult`. This plan keeps
the names it was written with.

## Where the time goes now

Benchmarks of 2026-11-18 (`tests/study/benchmarks/`; 146 s segments at 1024 Hz, one process on one core), next to the
previous run (`tests/study/benchmarks/old/`, alignment by a cyclic shift in time):

| | one detector (H1) | three detectors (H1, L1, V1) |
|---|---|---|
| `rho_multidet` per unlensed pair | 17.3 ms (was 24.5 ms) | 162 ms (was 220 ms) |
| per term | 17.3 ms | 18.0 ms |
| the two forward FFTs of a term | 14.0 ms (80.5 %) | 14.2 ms (78.5 %) |
| chopping both strains | 0.7 ms | 0.95 ms |

## The idea

A strain's chop window comes from its own event, never from its partner: its $t_\mathrm{coa}$ and its template's
$\tau_\pm$. So within one `rho_multidet` call, a chopped strain in the frequency domain,
$\tilde s = \mathrm{FFT}(\text{chop}(s))$, is the same in every term the strain takes part in. With `chop=False` the
same holds for the whole segment. Today each term chops and transforms both of its strains again: in a pair of
three-detector events each strain is in 3 of the 9 terms, so a pair does 18 chops and 18 FFTs where 6 would do.

The change: `rho_multidet` chops and transforms each (event, detector) strain once per call, and each term starts from
those frequency-domain strains. What stays per term is the phase factor $e^{-2\pi i f\Delta}$ on the louder strain's
$\tilde s$, $T$, the template scaling and $\mu_\mathrm{eff}$, and the kernel. The results do not change: the same
operations run in the same order (up to FFT rounding, see step 1 below). The API does not change either.

## Estimate

Per pair, with $n_A$ and $n_B$ detectors: $(n_A + n_B)$ chops and FFTs, plus $n_A n_B$ times the rest of a term
(per term minus its FFTs and chops; about 2.85 ms with three detectors).

| | now | with one FFT per strain |
|---|---|---|
| per pair, one detector | 17.3 ms | 17.3 ms (each strain is in one term already) |
| per pair, three detectors | 162 ms | about 71 ms |
| the paper's sample on one core, three detectors | about 65 h | about 29 h |

An estimate from the measured step times, not a measurement. The paper's sample is 1146 lensed pairs and 1703
unlensed events, 1,450,399 pairs. Memory: a call holds its $n_A + n_B$ frequency-domain strains, about 1.2 MB each at
146 s and 1024 Hz.

## Changes, file by file

1. **`occam/core.py`**: split `occam_term` into a per-strain and a per-term part.
   - New `FDStrain` (NamedTuple): `stilde` (FrequencySeries of the chopped strain), `widths` (`Tau`: the clipped
     half-widths), `merger_offset` ($t_\mathrm{coa} - t^\mathrm{start}$, s), and the grid (`delta_t`, `n_samples`).
   - New `chop_strain_fd(strain, t_coa, tau=None, *, chop=True) -> FDStrain`: the per-strain checks (a TimeSeries,
     an even length, $t_\mathrm{coa}$ inside the segment, a valid `tau` with `chop=True`), `chop_window`,
     `chop_strain`, `half_widths` and the one FFT. `_chop_strain_fd` does the work, with the names its error
     messages use.
   - New `_occam_term(sfd1, sfd2, h1_power, psd1, psd2, rho1, rho2, *, f_lower, f_upper=None) -> TermResult`: the
     per-pair checks (the same grid, $\rho_1 \ge \rho_2 > 0$, the PSD and power grids, $f_\mathrm{lower}$, the PSDs in
     the band), $\Delta$ = `sfd2.merger_offset - sfd1.merger_offset`, $T$ from the widths, the wrap warning, the
     scaling and $\mu_\mathrm{eff}$, the phase factor on `sfd1.stilde` (`stilde1_shifted`), and the kernel.
   - `occam_term` keeps its signature and its results:
     `_occam_term(chop_strain_fd(s1, t_coa1, tau1, chop=chop), chop_strain_fd(s2, ...), ...)`.
   - `_check_inputs` splits into a per-strain part and a per-pair part, with the same checks and messages.
   - `__all__` and the module docstring: the new names, and which steps run per strain and which per term.
2. **`occam/multidet.py`**: `rho_multidet` makes each (event, detector) `FDStrain` once per call with
   `_chop_strain_fd`, in a local dict (`strains_fd`, filled by `strain_fd()`), then calls `_occam_term` for each
   detector pair. The rest (pairs, ordering by SNR, `DetectorTerm`, `MultiDetResult`) stays as it is.
3. **`tests/test_core.py`**: `occam_term` equals `_occam_term(chop_strain_fd(...), chop_strain_fd(...))` exactly,
   with and without chop; the moved checks still raise (strains on different grids, the quieter strain first, a
   missing `tau`).
4. **`tests/test_multidet.py`**: `rho_multidet` equals the sum over terms of `occam_term` exactly, and transforms each
   strain once per call (a counter on `_chop_strain_fd`).
5. **`tests/study/`** (private repo)
   - `test_study_multidet.py`: unchanged; its Eq. 18 checks cover the new path.
   - `benchmark_pipeline.py`: the step grouping follows the split (the FFT and the chop move from `occam_term` into
     `_chop_strain_fd`, called once per strain by `rho_multidet`).
   - `benchmark.py`: retire it (`benchmark_pipeline.py` covers both measurements), or make its timed copy follow the
     split.
6. **Plans and docs**
   - `claude/plan-details.md`: D3 (which steps run per strain and which per term) and D5 (`rho_multidet` transforms each
     strain once per call).
   - `claude/implementation-steps.md`: a follow-up entry.
   - In `stash@{0}`: `docs/method.md` (the steps of `occam_term`, the multi-detector section).
7. **Benchmark page**: the new timings, next to the earlier runs.

## Decisions for you

- Decided (2026-11-18): `_occam_term`, private (was `term_from_spectra`); "strain" for "stream" throughout, with
  `DetectorStrain` and `Event.strains` (were `Stream`, `Event.streams`); `FDStrain` (was `StreamSpectrum`) with
  fields `stilde`, `merger_offset`, `n_samples` (were `spectrum`, `merger`, `n`); `chop_strain_fd` (was
  `chop_spectrum`). Values: `sfd`, `sfd1`, `sfd2` for an `FDStrain`, `ds`, `ds1`, `ds2` for a `DetectorStrain`,
  `stilde1`, `stilde2` for `cross_correlate`'s inputs (were `s1`, `s2`). Kept: `widths`, `half_widths`,
  `overlap_duration`, `optimal_snr_sq`, and both `rho` (in a term) and `snr` (on `DetectorStrain`).
- Open: whether `chop_strain_fd` and `FDStrain` stay public (in `__all__`, documented) now that `_occam_term` is
  private. Only `rho_multidet` needs them.
- `occam_term` keeps its signature (recommended: existing code and tests stay as they are).
- `benchmark.py`: kept in step for now; retire it later if you prefer.

## Order of work

Each step ends with a checkpoint for you, as in `implementation-steps.md`; the next starts on your go. A finished
step is ticked; its files are neither staged nor committed (you stage them, so each step shows as its own diff).

- [x] 1. `core.py` split and its tests; full public tests. Names as above and public, for now (your decision is open).
  `occam_term` gives the same results as before the split, with and without chop, up to FFT rounding: PyCBC's FFT of
  the same data can differ in the last bit between calls (up to about $4\times10^{-16}$ relative, in about half of the
  calls), so tests compare two computations of a term to $10^{-12}$, not exactly. `alignment_shift` removed (unused).
- [x] 2. `rho_multidet` and its tests. Each (event, detector) strain is chopped and transformed on first use and kept
  for its other terms; messages about a strain name its event and detector (`event_a in H1`).
- [x] 3. The study checks, a quick benchmark subset; you run the full benchmarks.
  - [x] `benchmark.py` kept and updated (its timed copies follow `_chop_strain_fd` and `_occam_term`, per strain
    and per term); `benchmark_pipeline.py` groups `rho_multidet`'s time into per-strain parts (fft, chop), per-term
    parts (checks, overlap, scale_mu, align, kernel) and the rest. Quick subsets of both and of the study checks pass:
    a three-detector pair now takes about 55–69 ms (was 162 ms).
  - [x] Your full runs: the study checks (185 passed) and both benchmarks (`tests/study/benchmarks/fft-once/`). A
    three-detector pair takes 51.2 ms (162 ms with the phase factor, 220 ms with the shift in time); one detector
    19.9 ms, the same work as before.
- [x] 4. `plan-details.md`, the docs from the stash, the benchmark page. The stash is popped and its docs and
  examples use the current names (`DetectorStrain`, `.strains`, "strain"; `docs/method.md` describes the alignment
  as the phase factor, not `alignment_shift`). 2026-11-25: `plan-details.md` D3 and D5 say which steps run once
  per strain and which per term; `docs/method.md` says each strain is transformed once per `correlate` call;
  `implementation-steps.md` has a follow-up entry. The benchmark page already compared all three runs; its text
  now says "strain" and `correlate`.

## Side note: the forward FFTs in the new run

In the new run the two forward FFTs of a term took 12.9–13.9 ms, against 8.9–11.1 ms for the same two FFTs in the
previous run. A direct test gives about 5.5 ms per FFT, whether the chopped array comes from `np.zeros` (as now) or from
PyCBC's own allocation, with identical outputs. So it is most likely run-to-run variation of the machine; the next run
will show.
