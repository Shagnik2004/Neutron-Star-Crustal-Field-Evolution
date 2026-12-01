# Neutron Star Crustal Field Evolution

Fortran (and Python plotting) code for the capstone thesis **"Crustal Field Evolution in Highly Magnetised Neutron Stars"**
(Shagnik Dasgupta, Ashoka University, 2026; supervised by Dipankar Bhattacharya and Sushan Konar).

**The question.** A magnetar may hold magnetic flux hidden in its superconducting core. Spin-down expels that flux into the crust, where it
can dissipate or diffuse out to the surface. This code follows the expelled flux through the crust of a 1.4 M☉ neutron star
(APR equation of state, R ≈ 11.34 km) by solving the induction equation with realistic density, temperature and conductivity profiles,
including impurity-dependent conductivity and a highly resistive nuclear-pasta layer. The thesis finds that Ohmic diffusion alone
brings the field to the surface only after ~10⁵ yr; the 2D calculation with Hall drift is the work in progress.

## What is in the repo
```
Interpolation_Project/   interpolation library (linear, cubic spline, PCHIP, log-linear) + EOS table reader
TOV_Solver/              TOV integration → mass–radius curve and the 1.4 Msun density profile
Diffusion/
├── common/src/          shared modules: crust model, conductivity, cooling curve, solvers, g-profiles
├── 1d/                  1D Ohmic diffusion of the dipole function g(x,t)
│   ├── src/             method tests on an analytic Gaussian (explicit, Crank–Nicolson, spherical)
│   ├── crust_conductivity/   conductivity, g-profile and cooling-curve checks
│   └── expelled_flux/        expelled-flux and repeated-injection runs (thesis Chapters 4–5)
└── 2d/expelled_flux/    2D Ohmic and 2D Hall + Ohmic codes (OpenMP)
```
The 1D thesis runs are listed in [`Diffusion/1d/expelled_flux/README.md`](Diffusion/1d/expelled_flux/README.md). Every program folder has `src/` (Fortran), a `Makefile`, `plots/` (Python) and, where used, `tools/`. Superseded or scratch programs sit in `src/archive/`.

**New to the code?** [`CODE_MAP.md`](CODE_MAP.md) explains how the pieces connect, what every shared module and program does, and which routines are unused.

## How the pieces connect
```mermaid
flowchart LR
    EOS["EOS table<br/>Interpolation_Project/data"] --> TOV["TOV_Solver"]
    TOV --> DEN["density profile<br/>TOV_Solver/output"]
    DEN --> CM["crust_model<br/>rho, T, sigma, n_e at any radius"]
    COOL["cooling curve table<br/>Diffusion/1d/crust_conductivity"] --> CM
    CM --> D1["1D solvers<br/>Diffusion/1d"]
    CM --> D2["2D Ohmic and Hall<br/>Diffusion/2d"]
    D1 --> OUT["output/*.dat"]
    D2 --> OUT
    OUT --> PL["plots/*.py"]
```
The 1.4 M☉ density profile and the cooling curve are already in the repo, so you can run the diffusion codes without re-running the TOV solver.

## Building and running
You need `gfortran` (the Hall code also needs OpenMP) and `make`. **Run each program from its own folder**, because the codes find their input
files by relative path (for example `../../../TOV_Solver/output/density_profile_1p4Msun.dat`).

```bash
# EOS interpolation test
cd Interpolation_Project && make && ./interp

# Neutron-star structure: mass–radius curve (add `make profile && ./profile` for a profile)
cd TOV_Solver && make && ./tov

# 1D diffusion validation against the analytic solution
cd Diffusion/1d && make && ./diffuse        # also: make cn / spherical / movie / movie_spherical

# 1D expelled-flux runs: each target is a program of the same name
cd Diffusion/1d/expelled_flux
make ch7_full_injection_10yr && ./ch7_full_injection_10yr

# 2D codes
cd Diffusion/2d/expelled_flux
make hall  && RUN_IDX=2 ./ns2d_hall         # Hall + Ohmic, one case (see its README)
make ohmic && ./ohmic_2d                    # Ohmic only
```
Plots: `pip install -r requirements.txt`, then from the same folder as the Makefile, for example
`python3 plots/plot_ch7_fig73.py`. The scripts read `output/...` relative to where you run them.

## Key interfaces
```fortran
! TOV_Solver/src/stellar_structure.f90
call solve_star(eos_file, M_target_Msun, output_profile_file, &
                R_star_km, M_achieved_Msun, rho_c_used)      ! writes the full density profile

! Diffusion/common/src/crust_model.f90  (call init_crust_model once, then ask for anything)
call init_crust_model(density_profile_file, Ts_K, M_star_Msun)
rho   = get_rho_at_r(r_km)
T     = get_T_at_rho(rho)
sigma = get_sigma_at_rho(rho, Q)
sigma = get_sigma_given_T(rho, T, Q)        ! explicit T, for time-evolving runs
n_e   = get_electron_density_at_r(rho)      ! used for the Hall coefficient
x_cc  = get_x_crust_core()                  ! fractional radius of the crust-core boundary
x_at  = get_x_at_density(target_rho)        ! bisect for x where rho(x) = target_rho

! Diffusion/common/src/g_diffusion_solver.f90
call gcn_step(g, x, N, dx, x_s, S, dt [, theta_in])   ! theta-method step; theta = 0.5 is Crank–Nicolson
                                                      ! for dg/dt = S(x) (g_xx - 2g/x^2), Robin outer BC, Dirichlet inner BC

! Diffusion/common/src/cooling_curve.f90
call init_cooling_curve(sparse_file)
Ts = Ts_at_age(t_yr)
```

**Regenerating the stellar profile.** Running `make stellar_structure_demo && ./stellar_structure_demo` in `TOV_Solver` (or anything that calls `solve_star`)
overwrites `output/density_profile_*.dat`. RK45's adaptive stepping shifts the row count and tail values slightly between runs, but downstream results
agree to 4–5 decimal places.

## Data files
| File | What it is |
|---|---|
| `Interpolation_Project/data/eos_akmalpr.dat` | APR equation of state with BPS + HP94 outer crust and SLy4 inner crust |
| `TOV_Solver/output/density_profile_1p4Msun.dat` | Density profile of the 1.4 M☉ star (r in km, ρ, log₁₀ρ) |
| `Diffusion/1d/crust_conductivity/FP_SF_B0.sparse` | Surface-temperature cooling curve read by the code: log₁₀ t (yr) vs log₁₀ Ts (K) |
| `Diffusion/1d/crust_conductivity/Cooling_Curve_Data.csv` | A separate 187-point (x, y) cooling-curve table. No program reads it. It runs lower than `FP_SF_B0.sparse` between log t ≈ 1 and 5 |
