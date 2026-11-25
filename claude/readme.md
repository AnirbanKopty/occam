# Plans in this folder

| File | What it is |
|---|---|
| [plan-singledet.md](plan-singledet.md) | Single-detector core: $\hat\rho_\mathrm{CC}$ from $s_{1,2}$, $t_{\mathrm{coa},1,2}$, $\tau_\pm^{1,2}$ (or `chop=False`), $\lvert\tilde h_1\rvert^2$, $S_{n,1,2}$, $\rho_{1,2}$; plus preprocessing ($\tau_\pm$, $\lvert\tilde h\rvert^2$ from CBC parameters). |
| [plan-multidet.md](plan-multidet.md) | Multi-detector layer: $\hat\rho_\text{multi-det}$ (Eq. 18) from single-detector terms; inputs, what it needs from the core, API and tests. |
| [plan-details.md](plan-details.md) | Reference for both: study code → new functions, input checks, exact step conventions (chop, align, band, kernel), preprocessing, multi-detector details, study-comparison tests, packaging, what was dropped. |
| [plan-fft-reuse.md](plan-fft-reuse.md) | Speed-up: `correlate` chops and transforms each strain once per call instead of once per term; estimate, files to change, decisions, progress checklist (done). |
| [implementation-steps.md](implementation-steps.md) | Step-by-step implementation order (steps 0–7), with the checkpoint shown to you after each step. |
| [plan-notebook.md](plan-notebook.md) | A simpler quickstart notebook next to the detailed example: what the current one does, and the choices for simplifying (decided and built). |
| [archive/](archive/) | The first, larger design (`plan.md`, `plan-details.md`: event INIs, CLI, MF search helper). Superseded. |

Reading order: [plan-singledet.md](plan-singledet.md) → [plan-multidet.md](plan-multidet.md) →
[plan-details.md](plan-details.md) when implementing.
