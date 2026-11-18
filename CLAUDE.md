# CLAUDE.md

## Writing conventions
- Write every equation in Markdown files in LaTeX: `$...$` inline, `$$...$$` for display equations, e.g.
  $\hat\rho_\mathrm{CC} = C/\bar C$. Do not write maths as Unicode (`ρ̂`, `μ_rel`, `Σ`) outside code blocks.
- Inside code blocks and INI/CLI examples, use plain ASCII names (`rho_hat`, `mu_eff`, `T_overlap`).
- The relative magnification estimated from MF SNRs is $\mu_\mathrm{eff}$ (code `mu_eff`), never $\mu_\mathrm{rel}$: it
  includes the antenna-power ratio of the two strains. Keep $\mu_\mathrm{rel}$ for the lens's true relative
  magnification.

## Plans
- Plans live in `claude/` as Markdown; `claude/readme.md` lists them. Current: `claude/plan-singledet.md` (core +
  preprocessing), `claude/plan-multidet.md`, and `claude/plan-details.md` (reference for both). The superseded first
  design is in `claude/archive/`.
- Long runs (about a minute or more, e.g. full study checks): do not run them; run a quick subset to check the code
  works and give the user the command for the full run.
- Implementation follows `claude/implementation-steps.md`: one step at a time, report the checkpoint, and wait for the
  user's go before the next step. Tick a step (⬜ → ✅ in the Done column) as soon as it is finished, then stage
  that step's files (`git add`). Do not commit unless the user says so. Later edits (follow-up changes after a step
  is staged) stay unstaged, so the user can see them in the diff.
- Do not start executing a plan until the user says so.

## Project
- Package: `occam`, which computes $\hat\rho_\mathrm{CC}$ (one detector) and $\hat\rho_\text{multi-det}$ (several
  detectors) for two given events. Method paper: `reference/main.pdf`, `reference/supplemental.pdf`.
- Python env: conda `py311` (`/home/kopty/.miniconda3/envs/py311/bin/python`), stock PyCBC 2.7.3.
- Reference implementation: `~/Codes/Python/GW/Projects/cross-correlation-study/multi-detector/framefile_based/OCCAM_mfsearch/mfsearch_utils.py`.
  Ignore that study's `using_claude/` directory.
- The package will be public; the study and the patched PyCBC fork are private. Package code (`occam/`), including
  comments and docstrings, must not mention them (no study paths, functions or file names, no fork). Cite only the
  paper and published references.
- Tests: `tests/` is public and self-contained (same rule as `occam/`). Checks against the study or the fork go in
  `tests/study/` (private, marked `study`). `tests/study/` is its own git repo, ignored by the main one; stage and
  commit there separately, under the same rules. When a study check covers a property that can be stated without the
  study, add a self-contained version to `tests/` too.
