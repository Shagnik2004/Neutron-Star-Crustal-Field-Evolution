# 2D crustal field evolution: Ohmic and Hall + Ohmic

Two programs share this folder. Both read the star model through the shared modules in `Diffusion/common/src`.

| Program | Source | Physics |
|---|---|---|
| `ohmic_2d` | `src/pasta_2d_repeated_injection.f90` | Ohmic only: stream function ψ(x, θ) = g(x, t) sin²θ, repeated 1-yr flux injection, output from 0.1 yr to 1e9 yr, Q = 0 to 0.4 |
| `ns2d_hall` | `src/ns2d_hall.f90` | Hall + Ohmic: poloidal potential P and toroidal potential T, 100 × 100 grid, OpenMP |

Both are built from the shared modules without duplicate copies. See [`../../../CODE_MAP.md`](../../../CODE_MAP.md) for the module map.

## Build and run
From this folder (the relative data paths depend on it):
```bash
make hall   && RUN_IDX=2 ./ns2d_hall      # one Hall case; unset RUN_IDX to run all 8 in sequence
make ohmic  && ./ohmic_2d                 # writes output/pasta_2d_1yr_Q1.dat ... Q5.dat (Q = 0.0 ... 0.4)
```
`ns2d_hall` cases are numbered `RUN_IDX = 2*(iQ-1) + iinit` with `iQ = 1..4` for Q = 0, 0.1, 0.2, 0.3 and `iinit = 1` for no pre-existing field, `2` for the
crustal field, so 2, 4, 6, 8 are the crustal-field runs. Results go to `output/` (or `$OUTDIR`).

On a PBS cluster, submit from this folder: `qsub -v PERIOD=100,UPW=2 run_crustal.pbs` (PERIOD = 1, 10 or 100 yr). Output goes to `results/<tag>/`, logs to `logs/<tag>/`.

Environment variables for `ns2d_hall` (all optional): RUN_IDX (0 = all 8 runs), LOGT_MAX (6), INJ_PERIOD (10), AMP_LOG (0.8), DT_SAFETY (1.6),
UPW_ORDER (1), RHO_CUT (10; log10 density below which Hall is off, no effect on this grid), OUTDIR.

Plot: `python3 tools/plot_runs.py <data_dir> <tag>` writes log(Bs/B0) vs log t to a `Plots/` folder next to the script.

## What the Hall code contains (and nothing else)

- 2D axisymmetric (x = r/R, theta), 100 x 100. Domain x = 0.923897 (pasta inner edge) to 1.0. P = T = 0 at the inner edge and at the poles, T = 0 at the surface, P surface Robin condition dP/dx = -P/x.
- Ohmic terms: implicit ADI, theta = 0.55 (Crank-Nicolson-type, theta-weighted Peaceman-Rachford). P with `adi_step_2d_hall_omp`, T with the conservative `adi_step_2d_T_flux_omp`.
- Hall terms: explicit variable-step Adams-Bashforth 3, restarted after every injection. Upwind advective derivatives (UPW_ORDER 1, or 2 = minmod).
- Equations from Skiathas & Gourgouliatos 2024, expanded exactly (see header of `src/ns2d_hall.f90`).
- Crust model: AkmalPR, 1.4 Msun, BPS + HP94 outer crust, SLy4 inner crust. Conductivity with impurity Q = 0, 0.1, 0.2, 0.3. Pasta band (x = 0.923897 to 0.929071) conductivity divided by 1000.
- Repeated flux injection at the pasta midpoint x0 = 0.926484 every INJ_PERIOD yr until 1e4 yr, log g_max = 0.8. Optional pre-existing crustal field at x = 0.934 (width 0.006).
- Time step: whistler (Hall) estimate DT_SAFETY * 0.5 dx^2 / (H_max max|field|), 2% (0.2% before surface g > 1e-3) growth limit, 5% surface-temperature limit, never steps over an injection or an output time. A step-reject net (NaN, > 1e30, field more than doubling) halves the step.

No filters, no coarse-graining, no switches for the pasta resistivity. 

## Variants (`src/variants/`)
Earlier or experimental versions of the Hall program. They are not built by default; try one with `make hall HALL_MAIN=src/variants/<file>`.
| File | Difference from `src/ns2d_hall.f90` |
|---|---|
| `ns2d_hall_multi_init.f90` (was `ns2d_hall.f90` in the old flat repo) | 5 Q values (0 to 0.4) and 4 initial states: none, crustal field, Datta expelled-flux profile, Ch. 7 expelled-flux profile. Pasta resistivity is switched off for the last two. |
| `ns2d_hall_200x200.f90` | The same code on a 200 × 200 grid, with extra progress printing. The old repo also had `ns2d_hall_200g.f90`, byte-identical to this, which was dropped. |
| `ns2d_hall_pasta_boost.f90` | Adds a `pasta_boost` environment variable that multiplies the pasta-band conductivity. |

## Notes
- `src/ns2d_hall.f90` is `ns2d_hall_v3.f90` (V2 physics fixes + inner-edge domain). To use the older x = 0.90 domain, set `x_c = 0.90_dp` in `run_one`.
- The Ohmic program uses x from 0.90 to 1.0 (300 × 40 points); the Hall program uses x from 0.923897 to 1.0 (100 × 100 points).
