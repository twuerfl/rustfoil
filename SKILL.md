---
name: rustfoil
description: Compute 2D airfoil polars (Cl, Cd, Cdp, Cdf, Cm, Ch, transition, separation), Cp(x) distributions, boundary layers, and control-surface / flap deflections using the clean-room RustFoil library and CLI (hybrid Eppler/XFOIL solver). Use whenever the user asks for airfoil aerodynamics, XFOIL/Eppler polar analysis, Reynolds/Mach sweeps, NACA or .dat airfoil generation, or elevator/aileron/flap hinge moments in `/home/twuerfl/km-stand`.
---

# RustFoil Skill (`SKILL.md`)

Use this skill when working with 2D airfoil aerodynamics, polar calculations, control-surface / flap deflections, or boundary-layer analysis in `/home/twuerfl/km-stand`.

## Quick Reference: CLI Commands

Run commands from `/home/twuerfl/km-stand`:

1. **12-Airfoil Validation & Correlation Table**:
   ```bash
   cargo run --release -- benchmark
   ```

2. **Compute Airfoil Polar (`XFOIL` table, `csv`, or `json`)**:
   ```bash
   cargo run --release -- polar \
     --naca <CODE_OR_NAME> \
     --re <REYNOLDS> \
     --mach <MACH> \
     --ncrit <NCRIT> \
     --polar-type <1|2|3> \
     --mode <hybrid|eppler|inviscid> \
     --alpha-start -4 --alpha-end 12 --alpha-step 1 \
     [--flap-deg <DEG> --hinge-x 0.75 --hinge-y 0.5] \
     [--format <xfoil|csv|json>] \
     [--output <PATH>]
   ```
   - `--naca` accepts any 4- or 5-digit NACA code (`0009`, `0012`, `0015`, `2412`, `4412`, `4415`, `23012`, ...) OR built-in benchmark names (`E387`, `SD7037`, `CLARKY`, `FX63-137`, `S809`, `RAE2822`, `AG24`).
   - Use `--dat <file.dat>` instead of `--naca` to load any Selig or Lednicer coordinate file.
   - `--polar-type`:
     - `1`: Constant $Re$ and $M$
     - `2`: Fixed $Re\sqrt{|C_L|}$ (steady gliding / sailplane polar)
     - `3`: Fixed $Re\cdot|C_L|$

3. **Single Operating Point with Station-by-Station Boundary Layer & $C_p(x)$**:
   ```bash
   cargo run --release -- point \
     --naca 2412 --alpha 2.0 --re 1000000 --flap-deg 5.0 \
     --output point_detail.json
   ```

4. **Generate Repaneled / Flapped Selig `.dat` Coordinates**:
   ```bash
   cargo run --release -- geometry \
     --naca 0012 --panels 160 --flap-deg 10.0 --hinge-x 0.75 \
     --output flapped.dat
   ```

## Library API Overview (`rustfoil` crate)

- `Airfoil`:
  - `Airfoil::from_naca("2412", 160)`
  - `Airfoil::from_dat_file(path)` / `Airfoil::from_dat_str(content, name)`
  - `airfoil.repanel(160)` — curvature-clustered cosine repaneling (`PANE`).
  - `airfoil.with_flap(FlapSpec { hinge_x, hinge_y_frac, deflection_deg, seal_arc_ext }, 160)` — deflects a trailing-edge control surface with smooth $C^1$ Hermite seal fairing and hinge panel clustering.
- `builtin_airfoil(name, n_panels)` & `twelve_benchmark_airfoils(n_panels)` in `rustfoil::catalog`.
- `PanelSolver`:
  - `PanelSolver::new(airfoil)` — builds and factorizes the linear-vortex streamfunction influence matrix (with TE gap panel) via `faer::linalg::solvers::PartialPivLu`.
  - `solver.solve_alpha(alpha_deg, mach)` — pure inviscid solution with Karman-Tsien correction.
  - `solver.solve_viscous(alpha_deg, &cond)` — Eppler-style boundary layer + displacement-body viscous-inviscid coupling returning `AeroPointResult` (`cl`, `cd`, `cdf`, `cdp`, `cm`, `ch`, `xtr_top`, `xtr_bot`, `xsep_top`, `xsep_bot`, `upper_bl`, `lower_bl`, `cp`, `info`, `mach_check`). `info` (`SolutionInfo`) names the mode and cascade stage that produced the values and the status; check `converged` and `info.is_fallback()` before trusting a point. `cond.forbid_fallback`, `cond.max_newton_iterations` and `cond.max_total_iterations` restrict the cascade; `solve_viscous_cancellable` takes an `&AtomicBool`.
  - `solver.solve_viscous_cl(target_cl, &cond)` — target-$C_L$ viscous solver; `target_reached` tells whether the target was met.
- `Polar`:
  - `Polar::sweep_alpha(&airfoil, &cond, start, end, step)` — parallelized via `rayon`.
  - `Polar::sweep_cl(&airfoil, &cond, cl_start, cl_end, cl_step)` — parallelized via `rayon`.
  - `polar.to_xfoil_table()`, `polar.to_csv()`, or `serde_json::to_string_pretty(&polar)`.

## Verification

Always run the full test suite after modifying aerodynamic or boundary-layer routines
(release mode is much faster):
```bash
cargo test --release
```
- `tests/xfoil_comparison.rs` — clean polars of NACA 0012/2412/4412/23012 vs. XFOIL (Re 1e6,
  reference CSVs in `tests/data/`).
- `tests/wide_alpha_verification.rs` — -12..16 deg plausibility (lift slope, drag rise,
  transition / separation movement, Cl_max) at Re 3e6.
- `tests/flap_verification.rs` — Glauert flap theory and NACA Rep. 661 flap data.
- `tests/correlation_12_airfoils.rs` — 12 reference airfoils.

Accuracy notes for answering users: in `HybridCoupled` mode the separated region is solved
with a semi-inverse boundary layer (Drela-Giles turbulent closure, Carter delta* update), so
Cl agrees with XFOIL to a few hundredths up to about 16 deg at Re 1e6. Deep stall
(alpha >~ 20 deg) usually does not converge (`converged = false`): do not report those values
as reliable. Stall Cd is ~20-30 % below XFOIL. Flapped polars (delta -10..20 deg) mostly
converge; where transition crosses the hinge the lift curve can show a kink/drop of
0.05-0.15, and single points at 15-20 deg may be flagged non-converged.

## Python tools (`tools/`)

- `python3 tools/fetch_xfoil_reference.py` — download XFOIL reference polars into `tests/data/`.
- `python3 tools/compare_xfoil.py` — table + RMS deviations rustfoil vs. XFOIL.
- `uv run tools/plot_example.py` — example figure `docs/example.png` (matplotlib via uv).

Put new Python helper scripts into `tools/` as well.
