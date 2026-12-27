// SPDX-License-Identifier: MIT OR Apache-2.0

//! Command-line interface for `rustfoil`.

use clap::{Args, Parser, Subcommand, ValueEnum};
use rustfoil::{
    Airfoil, FlapSpec, MachCheck, MultiAirfoil, MultiPanelSolver, OperatingConditions, PanelSolver,
    Polar, PolarType, Result, SolverMode, TurbulentClosure, builtin_airfoil, check_mach,
    twelve_benchmark_airfoils,
};
use std::fs;
use std::path::PathBuf;

#[derive(Parser, Debug)]
#[command(
    name = "rustfoil",
    version,
    about = "Clean-room airfoil polar & control-surface calculator (Eppler/XFOIL hybrid in Rust)"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliSolverMode {
    /// Displacement-body viscous-inviscid interaction (much faster, less accurate)
    Hybrid,
    /// Fast one-way Eppler integral boundary layer
    Eppler,
    /// Pure inviscid linear-vortex panel method
    Inviscid,
    /// Simultaneous (Newton) boundary-layer coupling as in XFOIL (default)
    Newton,
}

impl From<CliSolverMode> for SolverMode {
    fn from(v: CliSolverMode) -> Self {
        match v {
            CliSolverMode::Hybrid => SolverMode::HybridCoupled,
            CliSolverMode::Eppler => SolverMode::EpplerDirect,
            CliSolverMode::Inviscid => SolverMode::Inviscid,
            CliSolverMode::Newton => SolverMode::NewtonCoupled,
        }
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum CliFormat {
    Xfoil,
    Csv,
    Json,
}

/// Limits of the viscous solution of every operating point
#[derive(Args, Clone, Copy, Debug)]
struct SolutionLimits {
    /// Accept Newton solutions of the actual equations only: no displacement-body result and
    /// no modified discretization or closure for points that do not converge (their
    /// coefficients are NaN)
    #[arg(long)]
    no_fallback: bool,

    /// Largest number of Newton iterations per attempt [default: 60 to 90, multi-element 120 to 150]
    #[arg(long)]
    max_newton_iterations: Option<usize>,

    /// Largest number of iterations of all attempts at one point together [default: none]
    #[arg(long)]
    max_total_iterations: Option<usize>,

    /// Empirical turbulent closure for the maximum lift of single sections at Re of several
    /// million (not for low Reynolds numbers; default: the published constants)
    #[arg(long)]
    max_lift_closure: bool,

    /// Turbulent closure with the published constants, for comparison with XFOIL (default:
    /// constants aligned to wind-tunnel measurements)
    #[arg(long, conflicts_with = "max_lift_closure")]
    published_closure: bool,
}

impl SolutionLimits {
    /// Default operating conditions with these limits.
    fn conditions(self) -> OperatingConditions {
        OperatingConditions {
            forbid_fallback: self.no_fallback,
            max_newton_iterations: self.max_newton_iterations,
            max_total_iterations: self.max_total_iterations,
            turbulent_closure: if self.max_lift_closure {
                TurbulentClosure::MaxLiftHighRe
            } else if self.published_closure {
                TurbulentClosure::Published
            } else {
                TurbulentClosure::default()
            },
            ..Default::default()
        }
    }
}

/// Lowest pressure against the critical one, as one line of text.
fn mach_check_text(check: &MachCheck) -> String {
    let critical = check
        .cp_critical
        .map_or("-".to_string(), |c| format!("{c:.4}"));
    format!(
        "Cp min {:.4}, critical {critical}, largest local Mach {:.3}: {}",
        check.cp_min, check.mach_local_max, check.status
    )
}

#[derive(Subcommand, Debug)]
enum Commands {
    /// Compute an angle-of-attack (alpha) or lift-coefficient (Cl) polar
    Polar {
        /// NACA 4/5-digit code (e.g. "2412", "0012", "23012")
        #[arg(long, conflicts_with = "dat")]
        naca: Option<String>,

        /// Path to a Selig or Lednicer .dat coordinate file
        #[arg(long)]
        dat: Option<PathBuf>,

        /// Number of surface panels for cosine repaneling
        #[arg(long, default_value_t = 160)]
        panels: usize,

        /// Reynolds number (Re for Type 1, Re*sqrt(Cl) for Type 2, Re*Cl for Type 3)
        #[arg(short, long, default_value_t = 1_000_000.0)]
        re: f64,

        /// Freestream Mach number (Karman-Tsien correction)
        #[arg(short, long, default_value_t = 0.0)]
        mach: f64,

        /// Critical e^N amplification factor Ncrit
        #[arg(long, default_value_t = 9.0)]
        ncrit: f64,

        /// Forced transition x/c on upper surface (1.0 = free)
        #[arg(long, default_value_t = 1.0)]
        xtr_top: f64,

        /// Forced transition x/c on lower surface (1.0 = free)
        #[arg(long, default_value_t = 1.0)]
        xtr_bot: f64,

        /// Polar type: 1 (Re const), 2 (Re*sqrt(Cl) const), 3 (Re*Cl const)
        #[arg(long, default_value_t = 1)]
        polar_type: u8,

        /// Solver coupling mode
        #[arg(long, value_enum, default_value_t = CliSolverMode::Newton)]
        mode: CliSolverMode,

        /// Start angle of attack [deg]
        #[arg(long, default_value_t = -4.0, allow_hyphen_values = true)]
        alpha_start: f64,

        /// End angle of attack [deg]
        #[arg(long, default_value_t = 12.0, allow_hyphen_values = true)]
        alpha_end: f64,

        /// Angle of attack step [deg]
        #[arg(long, default_value_t = 1.0)]
        alpha_step: f64,

        /// Trailing-edge flap deflection angle [deg] (positive = downward)
        #[arg(long, allow_hyphen_values = true)]
        flap_deg: Option<f64>,

        /// Flap hinge chordwise position x/c
        #[arg(long, default_value_t = 0.75)]
        hinge_x: f64,

        /// Flap hinge vertical relative position y/t (0=bottom, 0.5=mid, 1=top)
        #[arg(long, default_value_t = 0.5)]
        hinge_y: f64,

        #[command(flatten)]
        limits: SolutionLimits,

        /// Output format (xfoil, csv, json)
        #[arg(short, long, value_enum, default_value_t = CliFormat::Xfoil)]
        format: CliFormat,

        /// Optional file path to save the polar output
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Analyze a single operating point (alpha or Cl) and optionally export Cp(x) & boundary layer data
    Point {
        /// NACA 4/5-digit code
        #[arg(long, conflicts_with = "dat")]
        naca: Option<String>,

        /// Path to a .dat airfoil file
        #[arg(long)]
        dat: Option<PathBuf>,

        /// Number of panels
        #[arg(long, default_value_t = 160)]
        panels: usize,

        /// Angle of attack [deg]
        #[arg(short, long, default_value_t = 2.0, allow_hyphen_values = true)]
        alpha: f64,

        /// Reynolds number
        #[arg(short, long, default_value_t = 1_000_000.0)]
        re: f64,

        /// Mach number
        #[arg(short, long, default_value_t = 0.0)]
        mach: f64,

        /// Critical amplification factor Ncrit
        #[arg(long, default_value_t = 9.0)]
        ncrit: f64,

        /// Flap deflection [deg] (positive = downward)
        #[arg(long, allow_hyphen_values = true)]
        flap_deg: Option<f64>,

        /// Flap hinge x/c
        #[arg(long, default_value_t = 0.75)]
        hinge_x: f64,

        #[command(flatten)]
        limits: SolutionLimits,

        /// Export full station-by-station Cp & boundary layer JSON to file
        #[arg(short, long)]
        output: Option<PathBuf>,

        /// Write the pressure distribution as text (columns x/c, y/c, Cp) to file
        #[arg(long)]
        cp: Option<PathBuf>,

        /// Solver coupling mode
        #[arg(long, value_enum, default_value_t = CliSolverMode::Newton)]
        mode: CliSolverMode,
    },

    /// Generate a NACA airfoil or deflect a flap and export coordinates as a Selig .dat file
    Geometry {
        /// NACA 4/5-digit code
        #[arg(long, conflicts_with = "dat")]
        naca: Option<String>,

        /// Input .dat file
        #[arg(long)]
        dat: Option<PathBuf>,

        /// Number of panels for cosine repaneling
        #[arg(long, default_value_t = 160)]
        panels: usize,

        /// Flap deflection angle [deg]
        #[arg(long, allow_hyphen_values = true)]
        flap_deg: Option<f64>,

        /// Flap hinge x/c
        #[arg(long, default_value_t = 0.75)]
        hinge_x: f64,

        /// Flap hinge y/t fraction
        #[arg(long, default_value_t = 0.5)]
        hinge_y: f64,

        /// Output .dat file path (prints to stdout if omitted)
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Analysis of a multi-element airfoil (slat, main element, slotted flaps); inviscid, or
    /// with boundary layers and wakes of every element if `--re` is given (experimental).
    /// The coordinate file holds one contour per element, separated by `999 999` lines
    Multi {
        /// Multi-element coordinate file
        #[arg(long)]
        dat: PathBuf,

        /// Panels per reference chord (each element at least 40); 0 keeps the input points
        #[arg(long, default_value_t = 240)]
        panels: usize,

        /// Angles of attack [deg], comma-separated
        #[arg(short, long, value_delimiter = ',', default_values_t = [0.0], allow_hyphen_values = true)]
        alpha: Vec<f64>,

        /// Mach number (Karman-Tsien correction)
        #[arg(short, long, default_value_t = 0.0)]
        mach: f64,

        /// Reference chord (default: overall x extent of all elements)
        #[arg(long)]
        chord: Option<f64>,

        /// Reynolds number (based on the reference chord); viscous analysis if given
        #[arg(short, long)]
        re: Option<f64>,

        /// Critical amplification factor Ncrit
        #[arg(long, default_value_t = 9.0)]
        ncrit: f64,

        /// Forced transition x on the upper surfaces (1.0 = free; applied to every element)
        #[arg(long, default_value_t = 1.0)]
        xtr_top: f64,

        /// Forced transition x on the lower surfaces
        #[arg(long, default_value_t = 1.0)]
        xtr_bot: f64,

        #[command(flatten)]
        limits: SolutionLimits,

        /// Write the pressure distribution (columns element, x, y, Cp) of the last angle
        #[arg(long)]
        cp: Option<PathBuf>,

        /// Write the full result of the last angle as JSON (viscous analysis)
        #[arg(short, long)]
        output: Option<PathBuf>,
    },

    /// Run validation & correlation benchmark across 12 standard reference airfoils
    Benchmark {
        /// Number of panels per airfoil
        #[arg(long, default_value_t = 140)]
        panels: usize,
    },
}

fn load_and_prepare_airfoil(
    naca: Option<&str>,
    dat: Option<&PathBuf>,
    panels: usize,
    flap_deg: Option<f64>,
    hinge_x: f64,
    hinge_y: f64,
) -> Result<Airfoil> {
    let base = if let Some(code) = naca {
        builtin_airfoil(code, panels)?
    } else if let Some(path) = dat {
        Airfoil::from_dat_file(path)?.repanel(panels)?
    } else {
        builtin_airfoil("2412", panels)?
    };

    if let Some(deg) = flap_deg {
        base.with_flap(
            FlapSpec {
                hinge_x,
                hinge_y_frac: hinge_y,
                deflection_deg: deg,
                seal_arc_ext: 0.03,
            },
            panels,
        )
    } else {
        Ok(base)
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Commands::Polar {
            naca,
            dat,
            panels,
            re,
            mach,
            ncrit,
            xtr_top,
            xtr_bot,
            polar_type,
            mode,
            alpha_start,
            alpha_end,
            alpha_step,
            flap_deg,
            hinge_x,
            hinge_y,
            limits,
            format,
            output,
        } => {
            let foil = load_and_prepare_airfoil(
                naca.as_deref(),
                dat.as_ref(),
                panels,
                flap_deg,
                hinge_x,
                hinge_y,
            )?;

            let ptype = match polar_type {
                2 => PolarType::Type2,
                3 => PolarType::Type3,
                _ => PolarType::Type1,
            };

            let cond = OperatingConditions {
                reynolds: re,
                mach,
                n_crit: ncrit,
                xtr_upper: xtr_top,
                xtr_lower: xtr_bot,
                polar_type: ptype,
                mode: mode.into(),
                ..limits.conditions()
            };

            let polar = Polar::sweep_alpha(&foil, &cond, alpha_start, alpha_end, alpha_step)?;

            let text = match format {
                CliFormat::Xfoil => polar.to_xfoil_table(),
                CliFormat::Csv => polar.to_csv(),
                CliFormat::Json => serde_json::to_string_pretty(&polar).unwrap(),
            };

            if let Some(path) = output {
                fs::write(&path, &text)?;
                println!("Polar written to {}", path.display());
            } else {
                print!("{text}");
            }
        }

        Commands::Point {
            naca,
            dat,
            panels,
            alpha,
            re,
            mach,
            ncrit,
            flap_deg,
            hinge_x,
            limits,
            output,
            cp,
            mode,
        } => {
            let foil = load_and_prepare_airfoil(
                naca.as_deref(),
                dat.as_ref(),
                panels,
                flap_deg,
                hinge_x,
                0.5,
            )?;
            let solver = PanelSolver::new(foil.clone())?;
            let cond = OperatingConditions {
                reynolds: re,
                mach,
                n_crit: ncrit,
                mode: mode.into(),
                ..limits.conditions()
            };

            let res = solver.solve_viscous(alpha, &cond)?;
            println!("Airfoil   : {}", foil.name);
            println!("Alpha     : {:8.3} deg", res.alpha_deg);
            println!("Re (eff)  : {:8.0}", res.reynolds_eff);
            println!("Mach (eff): {:8.3}", res.mach_eff);
            println!(
                "CL (visc) : {:8.4}  (inviscid: {:8.4})",
                res.cl, res.cl_inviscid
            );
            println!(
                "CD (total): {:8.5}  (CDf: {:8.5}, CDp: {:8.5})",
                res.cd, res.cdf, res.cdp
            );
            println!("CM (c/4)  : {:8.4}", res.cm);
            if let Some(ch) = res.ch {
                println!("Ch (flap) : {:8.5}", ch);
            }
            println!("L/D       : {:8.2}", res.l_over_d);
            println!(
                "Top Xtr   : {:8.4}  (Xsep: {:8.4})",
                res.xtr_top, res.xsep_top
            );
            println!(
                "Bot Xtr   : {:8.4}  (Xsep: {:8.4})",
                res.xtr_bot, res.xsep_bot
            );
            println!(
                "Status    : {} ({} iterations, last step {:.1e}, {} iterations in all attempts)",
                res.info, res.iterations, res.info.last_step, res.info.total_iterations
            );
            println!("Mach      : {}", mach_check_text(&res.mach_check));

            if let Some(path) = output {
                // Coordinates of the Cp nodes (the solver's panelling, which in the Newton
                // mode differs from the input airfoil) also at the top level, for plotting
                let json = serde_json::to_string_pretty(&serde_json::json!({
                    "airfoil": foil.name,
                    "x": res.cp_x,
                    "y": res.cp_y,
                    "result": res,
                }))
                .unwrap();
                fs::write(&path, json)?;
                println!("Detailed station data written to {}", path.display());
            }
            if let Some(path) = cp {
                let mut text = format!(
                    "# {}  alpha = {:.3} deg  Re = {:.0}  Mach = {:.3}\n#    x/c          y/c          Cp\n",
                    foil.name, res.alpha_deg, res.reynolds_eff, res.mach_eff
                );
                for ((x, y), c) in res.cp_x.iter().zip(&res.cp_y).zip(&res.cp) {
                    text.push_str(&format!("{x:12.7} {y:12.7} {c:12.6}\n"));
                }
                fs::write(&path, text)?;
                println!("Pressure distribution written to {}", path.display());
            }
        }

        Commands::Geometry {
            naca,
            dat,
            panels,
            flap_deg,
            hinge_x,
            hinge_y,
            output,
        } => {
            let foil = load_and_prepare_airfoil(
                naca.as_deref(),
                dat.as_ref(),
                panels,
                flap_deg,
                hinge_x,
                hinge_y,
            )?;
            let dat_str = foil.to_dat_string();
            if let Some(path) = output {
                fs::write(&path, dat_str)?;
                println!("Airfoil geometry written to {}", path.display());
            } else {
                print!("{dat_str}");
            }
        }

        Commands::Benchmark { panels } => {
            let foils = twelve_benchmark_airfoils(panels)?;
            println!(
                "========================================================================================================="
            );
            println!(
                " RustFoil 12-Airfoil Correlation Benchmark (Re = 1.0e6, M = 0.0, Ncrit = 9.0, Hybrid Eppler/XFOIL VII)"
            );
            println!(
                "========================================================================================================="
            );
            println!(
                " {:<18} {:>6} {:>7} {:>8} {:>8} {:>9} {:>8} {:>8} {:>8} {:>8}",
                "Airfoil",
                "t/c%",
                "cam%",
                "a_0L[°]",
                "CL(0°)",
                "CD(0°)",
                "CM(0°)",
                "CL(4°)",
                "L/D(4°)",
                "Xtr_top"
            );
            println!(
                " --------------------------------------------------------------------------------------------------------"
            );

            let cond = OperatingConditions {
                reynolds: 1_000_000.0,
                ..Default::default()
            };

            for foil in foils {
                let (t, _xt, c) = foil.thickness_and_camber();
                let solver = PanelSolver::new(foil.clone())?;
                let r0 = solver.solve_viscous(0.0, &cond)?;
                let r4 = solver.solve_viscous(4.0, &cond)?;
                let a0l = solver.alpha_for_target_cl(0.0, 0.0);

                println!(
                    " {:<18} {:6.2} {:7.2} {:8.2} {:8.4} {:9.5} {:8.4} {:8.4} {:8.1} {:8.3}",
                    foil.name,
                    t * 100.0,
                    c * 100.0,
                    a0l,
                    r0.cl,
                    r0.cd,
                    r0.cm,
                    r4.cl,
                    r4.l_over_d,
                    r4.xtr_top
                );
            }
            println!(
                "========================================================================================================="
            );
        }

        Commands::Multi {
            dat,
            panels,
            alpha,
            mach,
            chord,
            re,
            ncrit,
            xtr_top,
            xtr_bot,
            limits,
            cp,
            output,
        } => {
            check_mach(mach)?;
            let mut geo = MultiAirfoil::from_file(&dat)?;
            if let Some(c) = chord {
                geo.ref_chord = c;
            }
            if panels > 0 {
                geo = if re.is_some() {
                    geo.repanel_for_coupling(panels)?
                } else {
                    geo.repanel(panels)?
                };
            }
            let n_el = geo.elements.len();
            let solver = MultiPanelSolver::new(geo)?;
            println!(
                "{}: {} elements, {} nodes, c_ref {:.4}",
                solver.geometry.name,
                n_el,
                solver.n_nodes(),
                solver.geometry.ref_chord
            );
            if let Some(re) = re {
                let cond = OperatingConditions {
                    reynolds: re,
                    mach,
                    n_crit: ncrit,
                    xtr_upper: xtr_top,
                    xtr_lower: xtr_bot,
                    ..limits.conditions()
                };
                let results = solver.sweep_viscous(&alpha, &cond)?;
                let header: String = (0..n_el)
                    .map(|k| {
                        format!(
                            "  {:>7} {:>8} {:>6} {:>6}",
                            format!("CL{k}"),
                            format!("CD{k}"),
                            "xtrU",
                            "xtrL"
                        )
                    })
                    .collect();
                println!(
                    "{:>7} {:>8} {:>8} {:>8} {:>4}{header}  status",
                    "alpha", "CL", "CD", "CM", "conv"
                );
                for r in &results {
                    let per: String = r
                        .elements
                        .iter()
                        .map(|e| {
                            format!(
                                "  {:7.4} {:8.5} {:6.3} {:6.3}",
                                e.cl, e.cd, e.xtr_top, e.xtr_bot
                            )
                        })
                        .collect();
                    println!(
                        "{:7.2} {:8.4} {:8.5} {:8.4} {:>4}{per}  {}",
                        r.alpha_deg,
                        r.cl,
                        r.cd,
                        r.cm,
                        if r.converged { "y" } else { "n" },
                        r.info
                    );
                }
                if mach > 0.0 {
                    for r in &results {
                        println!(
                            "alpha {:.2}: {}",
                            r.alpha_deg,
                            mach_check_text(&r.mach_check)
                        );
                    }
                }
                if let Some(last) = results.last() {
                    if let Some(path) = cp {
                        let mut out = String::from("# element x y Cp\n");
                        for (k, e) in last.elements.iter().enumerate() {
                            for i in 0..e.cp.len() {
                                out.push_str(&format!(
                                    "{k} {:.6} {:.6} {:.6}\n",
                                    e.x[i], e.y[i], e.cp[i]
                                ));
                            }
                        }
                        fs::write(path, out)?;
                    }
                    if let Some(path) = output {
                        fs::write(path, serde_json::to_string_pretty(last).unwrap_or_default())?;
                    }
                }
                return Ok(());
            }
            let header: String = (0..n_el)
                .map(|k| format!("  {:>8}", format!("CL{k}")))
                .collect();
            println!("{:>7} {:>8} {:>8}{header}", "alpha", "CL", "CM");
            let mut last = None;
            for &a in &alpha {
                let sol = solver.solve_alpha(a, mach);
                let per: String = sol
                    .elements
                    .iter()
                    .map(|e| format!("  {:8.4}", e.cl))
                    .collect();
                println!("{a:7.2} {:8.4} {:8.4}{per}", sol.cl, sol.cm);
                if mach > 0.0 {
                    println!("        {}", mach_check_text(&sol.mach_check));
                }
                last = Some(sol);
            }
            if let (Some(path), Some(sol)) = (cp, last) {
                let mut out = String::from("# element x y Cp\n");
                for (k, e) in sol.elements.iter().enumerate() {
                    for i in 0..e.cp.len() {
                        out.push_str(&format!("{k} {:.6} {:.6} {:.6}\n", e.x[i], e.y[i], e.cp[i]));
                    }
                }
                fs::write(path, out)?;
            }
        }
    }

    Ok(())
}
