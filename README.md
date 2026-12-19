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
   - **Entrainment-Verfahren nach Head** (mit Nachlauf/Lag des Entrainment-Beiwerts) für die turbulente Grenzschicht, Skin-Friction nach Ludwieg-Tillmann, **Squire-Young**-Formel für den Nachlauf-Impulsverlust ($C_D$).
2. **XFOIL-Stil (Viscous-Inviscid Interaction / VII)**:
   - Panelverfahren mit linear verteilter Wirbelbelegung (Stromfunktionsformulierung) mit Kutta-Bedingung und Hinterkanten-Spaltpanel (Wirbel + Quelle) für stumpfe Hinterkanten, gelöst über **`faer`** (`PartialPivLu`).
   - Rückkopplung der Grenzschicht über einen **Verdrängungskörper**: die geglättete Verdrängungsdicke $\delta^*$ wird entlang der Normalen auf die Kontur addiert und die Potentialströmung neu gelöst (unterrelaxierte Fixpunkt-Iteration mit adaptiver Relaxation, gedämpftem Ablösepunkt und nach einigen Iterationen eingefrorenem Umschlagpunkt). Die viskose Auftriebs- und Momentenminderung ergibt sich so direkt aus der Kutta-Bedingung am Verdrängungskörper.
   - **Hinterkantenablösung**: Ablösepunkt bei $H = 2{,}4$ (Head-Verfahren); der Zirkulationsverlust des abgelösten Gebiets wird mit dem **Kirchhoff-Faktor** $((1+\sqrt{f})/2)^2$, $f = x_{\text{sep}}/c$ erfasst (wie bei Eppler bzw. Beddoes-Leishman), das zugehörige Moment über die Glauert-Klappenanalogie.
   - **Karman-Tsien**-Kompressibilitätskorrektur für Unterschall-Machzahlen.
   - **Ruderausschläge (Flaps)**: Beliebige Scharnierposition $(x/c, y/t)$ und Klappenwinkel $\delta_f$ mit glatter $C^1$-Hermite-Spaltabrundung (`seal_arc_ext`), gezielter Panel-Verdichtung am Knick und Berechnung des Ruderscharniermoments $C_h$.

![Beispiel: NACA 4412 mit und ohne 10°-Klappe, Re = 1e6](docs/example.png)

*NACA 4412, Re = 10⁶: Geometrie mit/ohne Klappe (+10° bei x/c = 0,75), viskose Druckverteilung bei α = 4° und Polaren im Vergleich zu XFOIL (erzeugt mit `uv run tools/plot_example.py`).*

---

## Vergleich: RustFoil vs. PyAero

| Funktion | PyAero | **RustFoil (`rustfoil`)** |
| :--- | :--- | :--- |
| **Panel Method** | Einfach | **Lineares Wirbel-Panelverfahren (Stromfunktion)** mit Hinterkanten-Spaltpanel, Kutta-Bedingung und `faer` LU-Solver |
| **Viskose Grenzschicht** | Nein | **Ja** — vollständige laminare, transitionelle und turbulente Grenzschicht auf Ober- und Unterseite |
| **Integral Boundary Layer** | Nein | **Ja** — Thwaites (laminar) + Head-Entrainment mit Lag (turbulent) + Squire-Young Nachlaufwiderstand |
| **Transition Prediction** | Nein | **Ja** — Drela-Giles $e^N$-Verfahren ($N_{\text{crit}}$) + erzwungener Umschlag (`xtr_top`, `xtr_bot`) |
| **Laminar Separation Bubble** | Nein | **Ja** — Modellierung laminarer Ablöseblasen mit KH-Verstärkung und turbulentem Wiederanlegen |
| **Viscous-Inviscid Coupling** | Nein | **Ja** — Verdrängungskörper-Kopplung ($\delta^*$ auf der Kontur) + Kirchhoff-Hinterkantenablösung |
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

---

## Verifikation

```bash
cargo test --release
```

| Test | Inhalt |
| :--- | :--- |
| `tests/xfoil_comparison.rs` | Saubere Profile NACA 0012, 2412, 4412, 23012 bei Re = 10⁶, α = −8…16° gegen XFOIL-Polaren (airfoiltools.com, Ncrit = 9, Daten in `tests/data/`) |
| `tests/wide_alpha_verification.rs` | α = −12…16° bei Re = 3·10⁶: Auftriebsanstieg, Widerstandsanstieg, Wandern von Umschlag- und Ablösepunkt, Monotonie, plausibles $C_{L,\max}$ |
| `tests/flap_verification.rs` | Klappenwirksamkeit τ und $\partial C_m/\partial\delta$ nach Glauert (1927), 0,20c-Klappe nach NACA Rep. 661 (ΔCL, ΔCm, Ch) |
| `tests/correlation_12_airfoils.rs` | 12 Referenzprofile (Nullauftriebswinkel, Anstieg, Cd-Bereiche, Re- und Klappeneinfluss) |

Abweichung gegenüber XFOIL (Re = 10⁶, `python3 tools/compare_xfoil.py`):

| Profil | RMS ΔCL (\|α\| ≤ 8°) | RMS ΔCD/CD (\|α\| ≤ 8°) | RMS ΔCm (\|α\| ≤ 8°) | ΔCL bei 10…16° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 0012 | 0,019 | 10 % | 0,005 | −0,05 … +0,02 |
| NACA 2412 | 0,019 | 9 % | 0,006 | −0,04 … +0,04 |
| NACA 4412 | 0,032 | 9 % | 0,008 | +0,05 … +0,08 |
| NACA 23012 | 0,022 | 12 % | 0,006 | 0,00 (10°), −0,07 (14°), −0,23 (16°, nicht konvergiert) |

Im Stallbereich (14…16°) liegt CD um 25–50 % über XFOIL (empirischer Ablösewiderstand).

### Grenzen des Verfahrens

- Keine simultane Newton-Kopplung wie in XFOIL, sondern eine gedämpfte Fixpunkt-Iteration über den Verdrängungskörper. Bei ausgedehnter Ablösung (Stall) bleibt oft ein kleiner Grenzzyklus; das Ergebnis ist dann der Mittelwert der letzten Iterationen, `converged` ist nur `true`, wenn CL dabei um weniger als 0,02 schwankt.
- Der abgelöste Bereich wird über den Kirchhoff-Faktor (halb-empirisch) erfasst, nicht über eine inverse Grenzschichtrechnung. $C_{L,\max}$ gewölbter Profile wird bei höheren Reynoldszahlen um bis zu ca. 0,2 überschätzt (NACA 4412, Re = 3·10⁶: 1,84 statt ca. 1,65), Vorderkanten-Stall (z. B. NACA 23012) wird nicht abgebildet.
- Die viskose Minderung der Klappenwirksamkeit ist bei natürlicher Transition klein (≈ 3 % bei 10°); NACA-Windkanalwerte für abgedichtete Spaltklappen liegen 10–20 % unter der Glauert-Theorie, rustfoil liegt daher am oberen Rand der NACA-Streuung.
- Die Katalogprofile außer NACA (E387, SD7037, Clark Y, FX 63-137, S809, RAE 2822, AG24) sind parametrische Näherungen; für genaue Ergebnisse die Originalkoordinaten als `.dat` laden.
- Kein Nachlauf-Grenzschichtmodell (der Nachlauf wird über ein Basisquell-Panel an der Hinterkante und Squire-Young erfasst), keine Transsonik (nur Karman-Tsien).

## Python-Hilfsskripte (`tools/`)

| Skript | Zweck |
| :--- | :--- |
| `tools/fetch_xfoil_reference.py` | Lädt XFOIL-Referenzpolaren von airfoiltools.com nach `tests/data/` (nur Standardbibliothek) |
| `tools/compare_xfoil.py` | Vergleichstabelle und RMS-Abweichungen rustfoil ↔ XFOIL |
| `tools/plot_example.py` | Erzeugt `docs/example.png` (Geometrie, Cp, Polaren); `uv run tools/plot_example.py` installiert matplotlib temporär |
