# 1D expelled-flux and injection runs

Every program in `src/` has a `make` target of the same name: `make <name> && ./<name>`. Run from this folder. All programs read the 1.4 M☉ density profile
(`../../../TOV_Solver/output/density_profile_1p4Msun.dat`) and the cooling curve (`../crust_conductivity/FP_SF_B0.sparse`) and write `output/*.dat`.
Plot scripts are in `plots/` (run as `python3 plots/<script>.py` from this folder); helper and patch scripts are in `tools/`.
The shared modules are in `../../common/src`. See the main [`CODE_MAP.md`](../../../CODE_MAP.md) for how they fit together.

Common settings: N = 2000 radial points (1000 in `ch7_pasta_anchored_*`), θ = 0.55 time stepping, Ts from the cooling curve, Q usually 0 to 0.4,
injection bump = asymmetric Gaussian of FWHM 0.006 at x0 (0.925, 0.926484 or 0.936484 depending on the program).
The pasta band is 0.923897 ≤ x ≤ 0.929071.

## Expelled-flux g-profile and its evolution (Konar Ch. 7)
| Program | What it does |
|---|---|
| `ch7_gprofile_analytic` | Analytic J_φ predicted from the Ch. 7 g-profile |
| `ch7_gprofile_v2` | The same profile with width 0.025, for log g_max = 1, 1.5, 2 |
| `ch7_gprofile_evolve_baseline` | Evolves the g-profile with `gcn_step`, writes nine snapshots |
| `ch7_jphi_evolve_baseline` | J_φ(x) from those nine snapshots |
| `ch7_field_evolve_baseline`, `ch7_field_evolve_fig75`, `ch7_field_evolve_prof` | Surface field `g_s(t)/g_s(0)` via `evolve_surface_field` (baseline; the Fig. 7.5 set over Q; profile variant) |
| `ch7_fig75_gmax_sweep`, `ch7_fig75_gmax_sweep_v2` | The Fig. 7.5 set over several g_max |

## Repeated injection
| Program | What it does |
|---|---|
| `ch7_repeated_injection`, `_v2`, `_adaptive` | Repeated flux-expulsion scenario, with the third using adaptive stepping |
| `ch7_flux_conserving_injection`, `_100yr` | Re-injects a flux-conservation-derived fraction (1e-4) per injection |
| `ch7_full_injection_10yr`, `ch7_full_injection_100yr` | Re-injects the full amplitude every 10 or 100 yr until 1e4 yr (Q = 0 to 0.4) |
| `ch7_increased_injection` | Fraction 1e-2 per injection, x0 = 0.936484, run to 1e5 yr |
| `ch7_freq_1yr`, `ch7_freq_5yr`, `ch7_freq_10yr` | Full-amplitude injection every 1, 5 or 10 yr |

## Reduced conductivity
The same injection run as `ch7_full_injection_10yr` with the conductivity divided by a factor. The name gives the factor and, for the `pasta_*_monthly/halfyr/1yr` ones, the injection cadence.
| Program | Conductivity change |
|---|---|
| `ch7_sigma_reduced_10x`, `_100x`, `_1000x` | Whole crust divided by 10, 100 or 1000 |
| `ch7_sigma_reduced_pasta_10x`, `_100x`, `_1000x` | Pasta band only divided by 10, 100 or 1000 |
| `ch7_sigma_pasta_1000x_1yr`, `_halfyr`, `_monthly` | Pasta band divided by 1000, injection every 1 yr, half a year or a month |
| `ch7_sigma_pasta_1e6x_monthly` | Pasta band divided by 10⁶, injection monthly |

## Pasta-anchored runs
| Program | What it does |
|---|---|
| `ch7_pasta_anchored_evolution`, `_1000` | Flux anchored at the middle of the pasta layer: N = 1000, width 0.00517, log g_max = 1 |
| `ch7_pasta_anchored_adaptive` | The same with adaptive time stepping |
| `ch7_pasta_anchored_log_injections` | The same with logarithmically spaced injections |
| `pasta_1d_final` | 1D counterpart of the 2D pasta runs: x0 = 0.926484, pasta conductivity divided by 1000, 1-yr injection until 1e5 yr, evolved to 1e9 yr, Q = 0, 0.01, 0.02, 0.1 |
| `pasta_1d_final_par`, `pasta_1d_par2` | Command-line versions (Q; Q and x0) |
| `pasta_1d_inj1e3`, `pasta_1d_injweek`, `pasta_1d_x096` | Shorter injection phase (1e3 yr), weekly injection, and x0 = 0.96 |

## Command-line drivers
| Program | What it does |
|---|---|
| `crust_normal_inject` | g = 1 + Gaussian bump in the pasta phase, no crustal step |
| `crust_ch7_inject` | Konar Ch. 7 profile (xm1 = 0), or a crustal step at xm1 plus the bump |
| `crust_bd_inject` | Konar's `stokes_bd` crustal step centred at 0.94, 0.96 or 0.98, plus the bump |

Arguments (all optional, with defaults in the code):
- `./crust_normal_inject period pasta_div log_gmax` (defaults 10 1000 2)
- `./crust_ch7_inject period pasta_div log_gmax_inj xm1 log_gmax_pre` (defaults 10 1000 2 0 0)
- `./crust_bd_inject xm1 period log_gmax_inj log_gmax_pre`; the pasta band is divided by 1000

## `ns1d_*` sweep drivers
`ns1d_nested` is the template: five nested loops over Q, injection on/off, injection period, injection amplitude and initial field, with the file name encoding every setting.
Usage: `./ns1d_nested [Q|all] [sigma 0|1] [list]`. The other `ns1d_*` programs are copies with different value lists, so open the parameter block at the top of each to see what it runs.
What the parameter blocks show: `D940`, `D960` and `D980` use a pre-existing field at x = 0.94, 0.96 and 0.98 with one Q; `bd925` has a pre-existing field at x = 0.925;
`fig75` and `fig75b` run to 1e7 and 1e8 yr with three Q; `figs`, `figs_ch7` and `figs_wbd` use four Q, three periods and three amplitudes; `figA2` uses x = 0.934;
`check98` uses x = 0.98; `scan` scans the centre of the step profile (8 cases); `rho_x` prints density at eight radii. I did not work out `sweep2` to `sweep11` individually.

## Checks and diagnostics
Names are the guide here, plus the header comments where there are any: `check_convergence` and `check_spatial_convergence`; `check_amplitude_scaling` and `check_magnetized_scaling` (magnetised-conductivity scaling, calibrated to a baseline peak);
`check_bump_arrival`, `_v2`, `_v3` (arrival of the injected bump at the surface; `_v3` goes from baseline to ×10⁷), `check_depth_scan` (scans x0 for the arrival time) and `check_local_early`;
`check_gmax_refined` (log g_max = 1, 1.5, 2) and `check_gprofile_amplified`; `check_required_sigma` (the conductivity needed for a given time scale), `check_anchor_sigma`, `check_pasta_width`, `check_surface_Q_sensitivity`, `check_Q_crossover`, `check_Q0_freeze`;
`check_early_Ts` and `check_S_range`; `check_energy_conservation` (poloidal energy against time) and `check_magnetized_evolution`.
`instability_scan` looks for late-time numerical instability over log g_max = 1 to 9, and `regression_check` is a single Q = 0.1 regression run.

The descriptions above come from each program's header comments and parameters; where a header comment and the code disagree (for example `pasta_1d_injweek`, whose header says 1 yr but whose code injects weekly), the code is what is described.
