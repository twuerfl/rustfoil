# RustFoil

**Clean-Room 2D Airfoil Aerodynamics, Control-Surface / Flap Analysis & Viscous-Inviscid Polar Solver in Rust**

Licensed under **MIT OR Apache-2.0** (`LICENSE-MIT` / `LICENSE-APACHE`).

---

## Überblick & Architektur

`rustfoil` ist eine in reinem Rust geschriebene Aerodynamik-Bibliothek und ein CLI-Werkzeug zur Berechnung von 2D-Profilpolaren, Druckverteilungen $C_p(x)$, Grenzschichtgrößen ($\delta^*, \theta, H, C_f, n$) sowie Ruderausschlägen (Klappen/Flaps inkl. Scharniermoment $C_h$).

Das Verfahren kombiniert die Stärken zweier klassischer Ansätze:
1. **Eppler-Stil (schnelle direkte Grenzschicht-Integration)**:
   - Laminare Grenzschicht nach **Thwaites** mit Hiemenz-Staupunktinitialisierung.
   - **Drela-Giles $e^N$-Hüllkurvenverfahren** zur Vorhersage des natürlichen Tollmien-Schlichting-Umschlags ($N_{\text{crit}}$ frei wählbar) sowie erzwungener Transition (`xtr_top`, `xtr_bot`).
   - **Laminare Ablöseblasen (LSB)**: Automatische Erkennung laminarer Ablösung ($\lambda \le -0{,}090$, $H \ge 3{,}85$) mit Kelvin-Helmholtz-Scherlagenverstärkung und turbulentem Wiederanlegen.
   - **2-Gleichungs-Lag-Entrainment-Verfahren** nach **Head / Green / Drela** für die turbulente Grenzschicht und **Squire-Young**-Formel für den Nachlauf-Impulsverlust ($C_D$).
2. **XFOIL-Stil (Viscous-Inviscid Interaction / VII)**:
   - Lineares Wirbel- und Quell-Stromfunktions-Panelverfahren (`PSILIN`) mit Kutta-Bedingung und explizitem Hinterkanten-Spaltpanel, gelöst über **`faer`** (`PartialPivLu`).
   - Rückkopplung der Grenzschicht-Verdrängungsdicke $\delta^*$ über Wandtranspirationsquellen $\sigma_j = \frac{d(u_e \delta^*)}{ds}$ mittels der vorfaktorisierten Einflussmatrix `dgamma_dsigma`.
   - **Karman-Tsien**-Kompressibilitätskorrektur für Unterschall-Machzahlen.
   - **Ruderausschläge (Flaps)**: Beliebige Scharnierposition $(x/c, y/t)$ und Klappenwinkel $\delta_f$ mit glatter $C^1$-Hermite-Spaltabrundung (`seal_arc_ext`), gezielter Panel-Verdichtung am Knick und Berechnung des Ruderscharniermoments $C_h$.

---

## Vergleich: RustFoil vs. PyAero

| Funktion | PyAero | **RustFoil (`rustfoil`)** |
| :--- | :--- | :--- |
| **Panel Method** | Einfach | **Lineares Wirbel- & Quell-Stromfunktions-Panelverfahren (`PSILIN`)** mit Hinterkanten-Spaltpanel, Kutta-Bedingung und `faer` LU-Solver |
| **Viskose Grenzschicht** | Nein | **Ja** — vollständige laminare, transitionelle und turbulente Grenzschicht auf Ober- und Unterseite |
| **Integral Boundary Layer** | Nein | **Ja** — Thwaites (laminar) + Head/Green/Drela 2-Gleichungs-Lag-Entrainment (turbulent) + Squire-Young Nachlaufwiderstand |
| **Transition Prediction** | Nein | **Ja** — Drela-Giles $e^N$-Verfahren ($N_{\text{crit}}$) + erzwungener Umschlag (`xtr_top`, `xtr_bot`) |
| **Laminar Separation Bubble** | Nein | **Ja** — Modellierung laminarer Ablöseblasen mit KH-Verstärkung und turbulentem Wiederanlegen |
| **Viscous-Inviscid Coupling** | Nein | **Ja** — Wandtranspirations-Kopplung $\sigma = d(u_e \delta^*)/ds$ + Kirchhoff/Helmbold-Hinterkantenablösung |
| **Ruderausschläge (Flaps)** | Nein | **Ja** — Klappenausschlag mit $C^1$-Spaltabrundung, Scharnier-Repaneling und Scharniermomentenbeiwert $C_h$ |
| **Polaren-Workflow** | Kein XFOIL-Workflow | **Typ 1** ($Re = \text{const}$), **Typ 2** ($Re\sqrt{C_L} = \text{const}$) und **Typ 3** ($Re \cdot C_L = \text{const}$), parallelisiert via `rayon`, Export als XFOIL-Tabelle, CSV und JSON |
| **Reynolds- / Mach-Einfluss** | Unvollständig | **Vollständige $Re$-Skalierung** + **Karman-Tsien**-Mach-Korrektur |

---

## Kommandozeilen-Nutzung (CLI)

### 1. Validierungs-Benchmark über 12 bekannte Referenzprofile
```bash
cargo run --release -- benchmark
```

### 2. Polarenberechnung (Typ 1, 2, 3, mit/ohne Klappenausschlag)
```bash
# Klassische Typ-1-Polare für NACA 2412 bei Re = 1.0e6, Mach = 0.15
cargo run --release -- polar --naca 2412 --re 1000000 --mach 0.15 --alpha-start -4 --alpha-end 12 --alpha-step 1

# Typ-2-Gleitflugpolare (Re*sqrt(Cl) = const) für Eppler E387 mit +5° Wölbklappe bei x/c = 0.75
cargo run --release -- polar --naca E387 --re 300000 --polar-type 2 --flap-deg 5.0 --hinge-x 0.75

# Polare für eine externe Selig/Lednicer .dat Datei als CSV speichern
cargo run --release -- polar --dat mein_profil.dat --re 500000 --format csv --output polare.csv
```

### 3. Einzelpunkt-Analyse inkl. Grenzschicht- & $C_p(x)$-Export
```bash
cargo run --release -- point --naca SD7037 --alpha 3.0 --re 500000 --flap-deg 5.0 --output sd7037_bl.json
```

### 4. Profilgenerierung, Repaneling & Klappengeometrie-Export (`.dat`)
```bash
cargo run --release -- geometry --naca 0012 --panels 160 --flap-deg 10.0 --hinge-x 0.75 --output naca0012_flap10.dat
```

---

## Nutzung als Rust-Library

```rust
use rustfoil::{
    builtin_airfoil, FlapSpec, OperatingConditions, PanelSolver, Polar, PolarType, SolverMode,
};

fn main() -> rustfoil::Result<()> {
    // Profil aus Katalog/NACA laden und 5° Ruderausschlag bei x/c = 0.75 aufbringen
    let foil = builtin_airfoil("SD7037", 160)?.with_flap(
        FlapSpec {
            hinge_x: 0.75,
            hinge_y_frac: 0.5,
            deflection_deg: 5.0,
            seal_arc_ext: 0.03,
        },
        160,
    )?;

    let cond = OperatingConditions {
        reynolds: 400_000.0,
        mach: 0.08,
        n_crit: 9.0,
        polar_type: PolarType::Type2,
        mode: SolverMode::HybridCoupled,
        ..Default::default()
    };

    // Einzelpunkt lösen
    let solver = PanelSolver::new(foil.clone())?;
    let pt = solver.solve_viscous(2.0, &cond)?;
    println!("CL = {:.4}, CD = {:.5}, CM = {:.4}, Ch = {:?}", pt.cl, pt.cd, pt.cm, pt.ch);

    // Komplette Polare parallel berechnen
    let polar = Polar::sweep_alpha(&foil, &cond, -4.0, 10.0, 1.0)?;
    println!("{}", polar.to_xfoil_table());
    Ok(())
}
```
