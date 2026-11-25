# Implementation steps

One step at a time. After each step I run its tests in `py311`, report back and **wait for your go** before the next.
References: [plan-singledet.md](plan-singledet.md), [plan-multidet.md](plan-multidet.md), [plan-details.md](plan-details.md).

```
0 scaffold ─▶ 1 kernel ─▶ 2 preprocess ─▶ 3 core ─▶ 4 core vs study (HLV terms)
                                                          │
            7 docs ◀─ 6 single-det study check ◀─ 5 multidet + Eq. 18 vs study
```

| Done | # | Step | Files | Checkpoint (what I show you) |
|---|---|---|---|---|
| ✅ | 0 | Scaffold: `git init`, `.gitignore`, `pyproject.toml`, remove `occam/crosscorrelator.py`, `pip install -e .[dev]` | `pyproject.toml`, `occam/__init__.py`, `tests/` | `import occam` and an empty `pytest` run work |
| ✅ | 1 | Kernel on the power profile: band indices, $V_k = 4\xi_k$, $C$, $\bar C$ (D3.4, D3.6) | `occam/kernel.py`, `tests/test_kernel.py` | zero-noise $\hat\rho = 1$; equal to the patched fork's `matched_filter_twodet_noslide_core` / `sigmasq_twodet` on random inputs, rtol $10^{-12}$ |
| ✅ | 2 | Preprocessing: $\tau_-$, $\tau_+$, $\lvert\tilde h\rvert^2$ (D4) | `occam/preprocess.py`, `tests/test_preprocess.py` | $\tau_\pm$ match `tau0_from_mass1_mass2` / `qnm_damping_time`; $\lvert\tilde h\rvert^2$ matches the study's $\lvert\tilde u\rvert^2$; too-long template raises |
| ✅ | 3 | Core: input checks, chop (and `chop=False`), align, $T$, scaling, $\mu_\mathrm{eff}$, `occam_term`, `order_by_snr` (D2, D3) | `occam/core.py`, `tests/test_core.py` | the unit tests of plan-singledet (normalization, $T$, alignment, ordering, zero-noise lensed pair) |
| ✅ | 4 | Core vs study, per term, on the HLV frames + triggers: all 9 detector pairs of a few lensed / unlensed pairs (D6.1) | `tests/study/test_study_terms.py` | `C`, `C_bar`, `rho_hat`, `mu_eff`, `T` equal to `run_term`: $C$, $\hat\rho$ to $10^{-5}$ (measured max $2.3\times10^{-6}$, from the study's 0.5 ns slice placement), $\bar C$ $10^{-7}$, $\mu_\mathrm{eff}$ $10^{-12}$, $T$ $10^{-7}$ s (D6.1) |
| ✅ | 5 | Multi-detector layer: `DetectorStrain`, `Event`, `correlate` (was `rho_multidet`), `pairs`, $\mathcal O_\mathrm{sky}$ (D5); then Eq. 18 vs `gen_results.py` sums and zero-noise on `INJECTION` (D6.1) | `occam/multidet.py`, `tests/test_multidet.py`, `tests/study/test_study_multidet.py` | plan-multidet tests; $\hat\rho_\text{multi-det}$ matches the study |
| ✅ | 6 | Single-detector study check against `SNRge10_paper.pkl` / `SNRge10_wSearch.pkl` (D6.2): strains regenerated in memory with the study's code and seeds; first 10 lensed and 10 unlensed rows of each run | `tests/study/test_study_singledet.py` | the study's recipe on the regenerated strains reproduces the pickles ($10^{-5}$, `%g`); `occam_term` equals that recipe ($\hat\rho$ $10^{-5}$, $\mu_\mathrm{eff}$ $10^{-12}$, $T$ $10^{-7}$ s) |
| ✅ | 7 | `README.md`, `docs/method.md`, example notebook (D7) | `README.md`, `docs/method.md`, `examples/lensed_vs_unlensed.ipynb` | rendered docs, notebook runs |

Follow-up to step 7 ([plan-notebook.md](plan-notebook.md)): a short `examples/quickstart.ipynb`, with its data from
`examples/utils.py`, beside the detailed notebook; the README lists both. The detailed notebook uses `utils.py` too.
Both start from plain PyCBC objects (strains, PSDs) and trigger values, and build occam's `DetectorStrain` and
`Event` in the notebook.

Follow-up to step 5 ([plan-fft-reuse.md](plan-fft-reuse.md), done): `correlate` chops and transforms each strain once
per call (`chop_strain_fd` → `FDStrain`, then `_occam_term` per detector pair), and the alignment is a phase factor
on the louder strain's $\tilde s$. Results unchanged up to FFT rounding; a three-detector pair takes 51.2 ms (was
220 ms).

Checked in step 5: the template cache in `occam/preprocess.py` holds 18 entries (12 hits) for all 30 HLV events,
about 11 MB at 146 s and 1024 Hz (0.6 MB per entry); `maxsize=256` (up to about 150 MB) is fine.

Not in these steps: the CLI (decided after the Python API, step 5). After each finished step its files are neither staged nor committed: you stage them, so each step shows as its own
diff; commits only when you say so.

Two kinds of tests:
- `tests/`: public, self-contained; no reference to the study or the fork.
- `tests/study/`: private checks against the study and the patched fork, in their own git repo (ignored by the main
  repo, so never in its history). Its
  `conftest.py` marks every test `study` and provides a shim that loads the fork's `matchedfilter_twodet.py`
  (default `~/Codes/Python/GW/pkgs/pycbc`, override `OCCAM_TWODET_PATH`) and the study root on `sys.path`
  (`OCCAM_STUDY_DIR`). Tests that need either are skipped when it is not found.
- `pytest` runs both; `pytest -m "not study"` runs only the public tests.
