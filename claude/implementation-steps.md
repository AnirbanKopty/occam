# Implementation steps

One step at a time. After each step I run its tests in `py311`, report back and **wait for your go** before the next.
References: [plan-singledet.md](plan-singledet.md), [plan-multidet.md](plan-multidet.md), [plan-details.md](plan-details.md).

```
0 scaffold ─▶ 1 kernel ─▶ 2 preprocess ─▶ 3 core ─▶ 4 core vs study (HLV terms)
                                                          │
            7 docs ◀─ 6 single-det study check ◀─ 5 multidet + Eq. 18 vs study
                       (blocked on D6.2 TODOs)
```

| Done | # | Step | Files | Checkpoint (what I show you) |
|---|---|---|---|---|
| ✅ | 0 | Scaffold: `git init`, `.gitignore`, `pyproject.toml`, remove `occam/crosscorrelator.py`, `pip install -e .[dev]` | `pyproject.toml`, `occam/__init__.py`, `tests/` | `import occam` and an empty `pytest` run work |
| ✅ | 1 | Kernel on the power profile: band indices, $V_k = 4\xi_k$, $C$, $\bar C$ (D3.4, D3.6) | `occam/kernel.py`, `tests/test_kernel.py` | zero-noise $\hat\rho = 1$; equal to the patched fork's `matched_filter_twodet_noslide_core` / `sigmasq_twodet` on random inputs, rtol $10^{-12}$ |
| ⬜ | 2 | Preprocessing: $\tau_-$, $\tau_+$, $\lvert\tilde h\rvert^2$ (D4) | `occam/preprocess.py`, `tests/test_preprocess.py` | $\tau_\pm$ match `tau0_from_mass1_mass2` / `qnm_damping_time`; $\lvert\tilde h\rvert^2$ matches the study's $\lvert\tilde u\rvert^2$; too-long template raises |
| ⬜ | 3 | Core: input checks, chop (and `chop=False`), align, $T$, scaling, $\mu_\mathrm{eff}$, `occam_term`, `order_by_snr` (D2, D3) | `occam/core.py`, `tests/test_core.py` | the unit tests of plan-singledet (normalization, $T$, alignment, ordering, zero-noise lensed pair) |
| ⬜ | 4 | Core vs study, per term, on the HLV frames + triggers: all 9 detector pairs of a few lensed / unlensed pairs (D6.1) | `tests/test_study_terms.py` (marker `study`) | `C`, `C_bar`, `rho_hat`, `mu_eff`, `T` equal to `run_term`, rtol $\sim 10^{-10}$ |
| ⬜ | 5 | Multi-detector layer: `Stream`, `Event`, `rho_multidet`, `pairs`, $\mathcal O_\mathrm{sky}$ (D5); then Eq. 18 vs `gen_results.py` sums and zero-noise on `INJECTION` (D6.1) | `occam/multidet.py`, `tests/test_multidet.py`, `tests/test_study_multidet.py` | plan-multidet tests; $\hat\rho_\text{multi-det}$ matches the study |
| ⬜ | 6 | Single-detector study check against `SNRge10_paper.pkl` / `SNRge10_wSearch.pkl` (D6.2) | `tests/test_study_singledet.py` | **blocked** until you answer the D6.2 TODOs (strains, $t_\mathrm{coa}$ convention, rows) |
| ⬜ | 7 | `README.md`, `docs/method.md`, example notebook (D7) | | rendered docs, notebook runs |

Not in these steps: the CLI (decided after the Python API, step 5). After each finished step its files are staged, not committed; commits only when you say so.

Test helpers (built in step 1, reused later): a shim that loads the patched fork's `matchedfilter_twodet.py` (default
path `~/Codes/Python/GW/pkgs/pycbc`, override with `OCCAM_TWODET_PATH`) and, for steps 4–6, the study root on
`sys.path` (`OCCAM_STUDY_DIR`). Tests that need either are skipped when it is not found.
