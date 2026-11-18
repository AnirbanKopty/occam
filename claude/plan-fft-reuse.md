# One FFT per stream in `rho_multidet` (plan; in progress)

Written 2026-11-18, after the alignment became a phase factor on the spectrum (in `occam/core.py`, not committed
yet). Progress: the checklist under "Order of work".

## Where the time goes now

Benchmarks of 2026-11-18 (`tests/study/benchmarks/`; 146 s segments at 1024 Hz, one process on one core), next to the
previous run (`tests/study/benchmarks/old/`, alignment by a cyclic shift in time):

| | one detector (H1) | three detectors (H1, L1, V1) |
|---|---|---|
| `rho_multidet` per unlensed pair | 17.3 ms (was 24.5 ms) | 162 ms (was 220 ms) |
| per term | 17.3 ms | 18.0 ms |
| the two forward FFTs of a term | 14.0 ms (80.5 %) | 14.2 ms (78.5 %) |
| chopping both streams | 0.7 ms | 0.95 ms |

## The idea

A stream's chop window comes from its own event, never from its partner: its $t_\mathrm{coa}$ and its template's
$\tau_\pm$. So within one `rho_multidet` call, the spectrum of a chopped stream,
$\tilde s = \mathrm{FFT}(\text{chop}(s))$, is the same in every term the stream takes part in. With `chop=False` the
same holds for the whole segment. Today each term chops and transforms both of its streams again: in a pair of
three-detector events each stream is in 3 of the 9 terms, so a pair does 18 chops and 18 FFTs where 6 would do.

The change: `rho_multidet` chops and transforms each (event, detector) stream once per call, and each term starts from
those spectra. What stays per term is the phase factor $e^{-2\pi i f\Delta}$ on the louder stream's spectrum, $T$, the
template scaling and $\mu_\mathrm{eff}$, and the kernel. The results do not change: the same operations run in the same
order (up to FFT rounding, see step 1 below). The API does not change either.

## Estimate

Per pair, with $n_A$ and $n_B$ detectors: $(n_A + n_B)$ chops and FFTs, plus $n_A n_B$ times the rest of a term
(per term minus its FFTs and chops; about 2.85 ms with three detectors).

| | now | with one FFT per stream |
|---|---|---|
| per pair, one detector | 17.3 ms | 17.3 ms (each stream is in one term already) |
| per pair, three detectors | 162 ms | about 71 ms |
| the paper's sample on one core, three detectors | about 65 h | about 29 h |

An estimate from the measured step times, not a measurement. The paper's sample is 1146 lensed pairs and 1703
unlensed events, 1,450,399 pairs. Memory: a call holds its $n_A + n_B$ spectra, about 1.2 MB each at 146 s and
1024 Hz.

## Changes, file by file

1. **`occam/core.py`**: split `occam_term` into a per-stream and a per-term part.
   - New `StreamSpectrum` (NamedTuple): `spectrum` (FrequencySeries of the chopped stream), `widths` (`Tau`: the clipped
     half-widths), `merger` ($t_\mathrm{coa} - t^\mathrm{start}$, s), and the grid (`delta_t`, `n`).
   - New `chop_spectrum(strain, t_coa, tau=None, *, chop=True) -> StreamSpectrum`: the per-stream checks (a TimeSeries,
     an even length, $t_\mathrm{coa}$ inside the segment, a valid `tau` with `chop=True`), `chop_window`,
     `chop_strain`, `half_widths` and the one FFT.
   - New `term_from_spectra(sp1, sp2, h1_power, psd1, psd2, rho1, rho2, *, f_lower, f_upper=None) -> TermResult`: the
     per-pair checks (the same grid, $\rho_1 \ge \rho_2 > 0$, the PSD and power grids, $f_\mathrm{lower}$, the PSDs in
     the band), $\Delta$ = `sp2.merger - sp1.merger`, $T$ from the widths, the wrap warning, the scaling and
     $\mu_\mathrm{eff}$, the phase factor on `sp1.spectrum`, and the kernel.
   - `occam_term` keeps its signature and its results:
     `term_from_spectra(chop_spectrum(s1, t_coa1, tau1, chop=chop), chop_spectrum(s2, ...), ...)`.
   - `_check_inputs` splits into a per-stream part and a per-pair part, with the same checks and messages.
   - `__all__` and the module docstring: the new names, and which steps run per stream and which per term.
2. **`occam/multidet.py`**: `rho_multidet` makes each (event, detector) spectrum once per call with `chop_spectrum`,
   in a local dict, then calls `term_from_spectra` for each detector pair. The rest (pairs, ordering by SNR,
   `DetectorTerm`, `MultiDetResult`) stays as it is.
3. **`tests/test_core.py`**: `occam_term` equals `term_from_spectra(chop_spectrum(...), chop_spectrum(...))` exactly,
   with and without chop; the moved checks still raise (spectra on different grids, the quieter stream first, a
   missing `tau`).
4. **`tests/test_multidet.py`**: `rho_multidet` equals the sum over terms of `occam_term` exactly, and transforms each
   stream once per call (a counter on `chop_spectrum`).
5. **`tests/study/`** (private repo)
   - `test_study_multidet.py`: unchanged; its Eq. 18 checks cover the new path.
   - `benchmark_pipeline.py`: the step grouping follows the split (the FFT and the chop move from `occam_term` into
     `chop_spectrum`, called once per stream by `rho_multidet`).
   - `benchmark.py`: retire it (`benchmark_pipeline.py` covers both measurements), or make its timed copy follow the
     split.
6. **Plans and docs**
   - `claude/plan-details.md`: D3 (which steps run per stream and which per term) and D5 (`rho_multidet` transforms each
     stream once per call).
   - `claude/implementation-steps.md`: a follow-up entry.
   - In `stash@{0}`: `docs/method.md` (the steps of `occam_term`, the multi-detector section).
7. **Benchmark page**: the new timings, next to the earlier runs.

## Decisions for you

- The names: `chop_spectrum`, `term_from_spectra`, `StreamSpectrum`.
- Public (in `__all__`, documented) or private (`_chop_spectrum`, ...): only `rho_multidet` needs them.
- `occam_term` keeps its signature (recommended: existing code and tests stay as they are).
- `benchmark.py`: retire it, or keep it in step.

## Order of work

Each step ends with a checkpoint for you, as in `implementation-steps.md`; the next starts on your go. A finished
step is ticked; its files are neither staged nor committed (you stage them, so each step shows as its own diff).

- [x] 1. `core.py` split and its tests; full public tests. Names as above and public, for now (your decision is open).
  `occam_term` gives the same results as before the split, with and without chop, up to FFT rounding: PyCBC's FFT of
  the same data can differ in the last bit between calls (up to about $4\times10^{-16}$ relative, in about half of the
  calls), so tests compare two computations of a term to $10^{-12}$, not exactly. `alignment_shift` removed (unused).
- [x] 2. `rho_multidet` and its tests. Each (event, detector) stream is chopped and transformed on first use and kept
  for its other terms; messages about a stream name its event and detector (`event_a in H1`).
- [x] 3. The study checks, a quick benchmark subset; you run the full benchmarks.
  - [x] `benchmark.py` kept and updated (its timed copies follow `chop_spectrum` and `term_from_spectra`, per stream
    and per term); `benchmark_pipeline.py` groups `rho_multidet`'s time into per-stream parts (fft, chop), per-term
    parts (checks, overlap, scale_mu, align, kernel) and the rest. Quick subsets of both and of the study checks pass:
    a three-detector pair now takes about 55–69 ms (was 162 ms).
  - [x] Your full runs: the study checks (185 passed) and both benchmarks (`tests/study/benchmarks/fft-once/`). A
    three-detector pair takes 51.2 ms (162 ms with the phase factor, 220 ms with the shift in time); one detector
    19.9 ms, the same work as before.
- [ ] 4. `plan-details.md`, the docs in the stash, the benchmark page.

## Side note: the forward FFTs in the new run

In the new run the two forward FFTs of a term took 12.9–13.9 ms, against 8.9–11.1 ms for the same two FFTs in the
previous run. A direct test gives about 5.5 ms per FFT, whether the chopped array comes from `np.zeros` (as now) or from
PyCBC's own allocation, with identical spectra. So it is most likely run-to-run variation of the machine; the next run
will show.
