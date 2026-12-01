# Code map

This page answers three questions: what is each folder for, how do the shared modules depend on each other, and what does each program do.

## 1. What each folder builds
| Folder | Build | Purpose |
|---|---|---|
| `Interpolation_Project` | `make` → `interp` | Compares four interpolators on the crust–core transition of the EOS table and counts monotonicity violations. |
| `TOV_Solver` | `make` → `tov`; `make profile` → `profile`; `make stellar_structure_demo` | `tov_solver` holds the RK45 integrator (`integrate_star`, `integrate_star_profile`); `stellar_structure.solve_star` wraps it with bisection to a target mass and writes the profile. |
| `Diffusion/1d/src` | `make`, `make cn`, `make spherical`, `make movie`, … | Method tests on an analytic Gaussian (table below). |
| `Diffusion/1d/crust_conductivity` | `make` | `plot_gprofile` writes the g-profile. Older checks are in `src/archive/`. |
| `Diffusion/1d/expelled_flux` | `make <program>` | The thesis runs (table below). |
| `Diffusion/2d/expelled_flux` | `make hall`, `make ohmic` | 2D Ohmic and Hall codes. See its own README. |

## 2. Shared modules
Arrows read "A uses B". `utilities` is used by everything and is left out of the picture.

```mermaid
graph TD
    conductivity --> bps_conductivity_data
    conductivity --> cubic_spline
    cooling_curve --> cubic_spline
    crust_model --> conductivity
    crust_model --> density_profile_reader
    crust_model --> pchip
    crust_model --> t_of_rho
    crust_model --> tov_constants
    cubic_spline --> binary_search
    field_evolution --> cooling_curve
    field_evolution --> crust_model
    field_evolution --> g_diffusion_solver
    field_evolution --> t_of_rho
    field_evolution --> tov_constants
    g_diffusion_solver --> tridiagonal_solver
    g_diffusion_solver_be --> tridiagonal_solver
    g_field_isothermal --> conductivity
    g_field_isothermal --> crust_model
    g_field_isothermal --> tov_constants
    magnetized_conductivity --> bps_conductivity_data
    magnetized_conductivity --> conductivity
    magnetized_conductivity --> cubic_spline
    pchip --> binary_search
```

The three layers: **numerical toolbox** (`binary_search`, `cubic_spline`, `pchip`, `tridiagonal_solver`) at the bottom; **physics inputs**
(`density_profile_reader`, `t_of_rho`, `conductivity`, `cooling_curve`, `crust_model`) in the middle; **solvers and profiles**
(`g_diffusion_solver`, `field_evolution`, `g_profile_library`) on top, called by the programs.

| Module | Routines | What it does |
|---|---|---|
| `utilities` | `dp` | Double-precision kind used everywhere. Also in `Interpolation_Project/src`. |
| `tov_constants` (`TOV_Solver/src/constants.f90`) | `G_grav`, `c_light`, `Msun`, `pi` | Physical constants in cgs. |
| `binary_search`, `cubic_spline`, `pchip` (`Interpolation_Project/src`) | `find_interval`, `spline_coeffs/eval`, `pchip_coeffs/eval` | The interpolation toolbox. The crust model, cooling curve and TOV solver all use it. |
| `tridiagonal_solver` | `thomas_solve` | Thomas algorithm. Every implicit step in 1D and 2D ends here. |
| `density_profile_reader` | `read_density_profile` | Reads the TOV density profile. |
| `t_of_rho` | `surface_gravity`, `T_interior`, `temperature_of_rho` | GR-corrected surface gravity, interior temperature from the surface temperature, and temperature at a given density. |
| `bps_conductivity_data` | table arrays | Tabulated crust composition and conductivity integrals (BPS). Data only. |
| `conductivity` | `init_conductivity`, `sigma_ns`, `get_electron_density`, `get_v` | Electrical conductivity with impurity parameter `Q`; electron density; blending fraction between the two plasma regimes. |
| `cooling_curve` | `init_cooling_curve`, `Ts_at_age` | Loads the surface-temperature table and returns `Ts` at a given age. |
| `crust_model` | `init_crust_model`, `get_rho_at_r`, `get_T_at_rho`, `get_sigma_given_T`, `get_sigma_at_rho`, `get_sigma_at_r`, `get_electron_density_at_r`, `get_crust_core_radius`, `get_x_crust_core`, `get_x_at_density` | The star object. Call `init_crust_model` once; afterwards ask it for density, temperature, conductivity and electron density at any radius. Time-evolving runs use `get_sigma_given_T`. |
| `g_profile_library` | `g_profile_crustal`, `g_profile_expelled_datta`, `g_profile_expelled_ch7` | Initial flux profiles g(x): Konar Ch. 5 accreted-current profile, Bhattacharya & Datta (1996) expelled flux, and the Konar Ch. 7 asymmetric bump. `g_profile_crustal` builds the pre-existing crustal field in the Hall code and `plot_gprofile`; `g_profile_expelled_datta` is not called by any live program, and `g_profile_expelled_ch7` only by the older Hall variant. |
| `g_diffusion_solver` | `gcn_step` | One theta-method step of dg/dt = S(x)(g_xx − 2g/x²). θ = 0.5 is Crank–Nicolson; the thesis uses θ = 0.55 for extra damping. |
| `g_diffusion_solver_be` | `be_step` | Fully implicit (backward Euler) step of the same equation. Only archived programs call it directly. |
| `field_evolution` | `evolve_surface_field` | Master driver: given any initial g(x), evolves g at the surface over a log-spaced time range with the cooling curve, and returns g(x_s,t)/g(x_s,0). |
| `g_field_isothermal` | `compute_S_isothermal` | S(x) for an isothermal crust (Bhattacharya & Datta 1996, eq. 9). Only archived programs use it. |
| `magnetized_conductivity` | `sigma_perpendicular` | Conductivity across a strong field, σ₀/(1+(ω_Bτ)²). Not called by any program yet. |

**Reading order that makes it easiest:** `utilities` and `constants`; then the toolbox; then the physics inputs ending at `crust_model`; then a solver; then a program.

## 3. 1D programs

### `Diffusion/1d/src`: method tests on an analytic problem
| Program | What it does |
|---|---|
| `main.f90` → `diffuse` | Explicit FTCS solver (`diffusion_solver`) against the analytic Gaussian (`analytic_solution`); checks the stability limit r ≤ 0.5. |
| `main_cn.f90` → `diffuse_cn` | The same test with Crank–Nicolson (`cn_solver`), which has no stability limit. |
| `main_movie.f90` → `diffuse_movie` | Crank–Nicolson run that writes movie frames to `output/movie_frames/`. `plots/movie.py` assembles them. |
| `main_spherical.f90` → `diffuse_spherical` | Spherical-shell version of the test (shell [5, 15], Gaussian in v = r·u). `main_movie_spherical.f90` writes its movie frames. |
Supporting modules: `grid` (`build_grid_fixed_dx`), `analytic_solution` (`u_exact`, `sigma_of_t`), `diffusion_solver` (`ftcs_step`, `check_stability`, `total_mass`, `second_moment`), `cn_solver` (`cn_step`).

### `Diffusion/1d/expelled_flux/src`: the thesis runs
All of these start with `init_crust_model(...)` and `init_cooling_curve(...)`, use 2000 radial points, and write to `output/`.

| Program | What it does |
|---|---|
| `ch7_gprofile_analytic` | Writes the analytic J_φ predicted from the Ch. 7 g-profile (`output/predicted_jphi.dat`). |
| `ch7_gprofile_v2` | The same profile with width 0.025 instead of 0.006, for log g_max = 1, 1.5, 2. |
| `ch7_gprofile_evolve_baseline` | Evolves the g-profile with `gcn_step` and writes nine snapshots. |
| `ch7_jphi_evolve_baseline` | Computes J_φ(x) at those nine snapshot times from the files above (no re-evolution). |
| `ch7_field_evolve_baseline`, `ch7_field_evolve_fig75` | Surface-field evolution `g_s(t)/g_s(0)` via `evolve_surface_field`: one baseline case, and the Fig. 7.5 set over Q. |
| `ch7_full_injection_10yr`, `ch7_full_injection_100yr` | Repeated injection with a fixed log g_max = 1 for Q = 0 to 0.4, every 10 or 100 yr until 1e4 yr (the program's `injection_fraction` is 1.0, the full amplitude). Same program apart from the period. |
| `ch7_increased_injection` | The same program with `injection_fraction = 1e-2` per injection, injection point x0 = 0.936484, run to 1e5 yr. |
| `instability_scan` | Scans log g_max from 1 to 9 out to 1e9 yr, to find where late-time numerical instability appears. |
| `regression_check` | A single Q = 0.1 run of `evolve_surface_field`, kept as a regression test. |

`src/archive/` holds 22 earlier programs: the Konar Chapter 7 reproductions (`ch7_evolve_fig73`, `ch7_evolve_fig75`, `ch7_evolve_QQ`, `konar_ch7_*`), the offset sweeps (`offset_sweep*`),
the J_φ predictors (`predict_jphi*`, `solve_g_from_jphi`, `xc_sweep_jphi`) and the `check_*` diagnostics. `Diffusion/1d/crust_conductivity/src/archive/` and `Diffusion/common/src/archive/` follow the same convention.

## 4. 2D programs
See [`Diffusion/2d/expelled_flux/README.md`](Diffusion/2d/expelled_flux/README.md) for the program flow, the solver modules and the variants.

## 5. Things to check
- **Stale Makefile targets.** `Diffusion/1d/expelled_flux/Makefile` lists 31 targets whose Fortran source is not in the repo (for example `ch7_repeated_injection*`, `ch7_pasta_anchored_*`, `ch7_flux_conserving_injection*`, and many `check_*`).
  Their plotting scripts are in `plots/` (for example `plot_pasta_anchored*.py`, `plot_repeated_injection*.py`). The 11 targets that match the programs above build as listed.
  `Diffusion/1d/crust_conductivity/Makefile` also lists `check_conductivity`, whose source `src/check_conductivity.f90` is missing, so plain `make` fails there. Use `make plot_gprofile`.
- **Unused routines.** `g_profile_expelled_datta` and `sigma_perpendicular` are not called by any program. `be_step` and `compute_S_isothermal` are called only from archived programs.
- **Stale comment.** In `crust_model.f90` the comment above `rho_crust_core` says the value was revised to 3.0e14 g/cm³, but the code sets 1.290e14, which matches the crust–core density quoted in the thesis (1.29 × 10¹⁴ g/cm³).
