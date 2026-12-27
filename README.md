# RustFoil

**Clean-Room 2D Airfoil Aerodynamics, Control-Surface / Flap Analysis & Viscous-Inviscid Polar Solver in Rust**

Licensed under **MIT OR Apache-2.0** (`LICENSE-MIT` / `LICENSE-APACHE`).

`rustfoil` ist eine Rust-Bibliothek mit CLI für 2D-Profilpolaren, Druckverteilungen, Grenzschichtgrößen und Ruderausschläge:

- **Panelverfahren** mit linearer Wirbelbelegung, Kutta-Bedingung und Hinterkanten-Spaltpanel; Karman-Tsien-Kompressibilitätskorrektur
- **Integrale Grenzschicht** (laminar, $e^N$-Umschlag, turbulent mit Schubspannungs-Lag), laminare Ablöseblasen, Nachlauf
- **Simultane Newton-Kopplung** von Grenzschicht und Potentialströmung wie in XFOIL (Standard), alternativ Verdrängungskörper-Kopplung
- **Klappen** mit glatter Spaltabrundung und Scharniermoment $C_h$
- **Polaren** Typ 1/2/3, Export als XFOIL-Tabelle, CSV oder JSON
- **Mehrelement-Profile** (Vorflügel, Spaltklappen), reibungsfrei; mit Grenzschicht je Element experimentell (Tandem und Spaltklappen bis 20° Klappe konvergieren netzunabhängig)

Validiert gegen XFOIL und gegen Windkanalmessungen (NASA, UIUC) — siehe [Verifikation](docs/validation.md).

![rustfoil gegen Windkanalmessungen: E387 (NASA TM-4062) und NACA 0012 (NASA TM-4074)](docs/example.png)

*Eppler 387 im NASA Langley Low-Turbulence Pressure Tunnel bei Re = 1–4,6·10⁵ (McGhee et al., NASA TM-4062) und NACA 0012 mit Stolperband bei Re = 6·10⁶ (Ladson, NASA TM-4074): Messung (Kreise), rustfoil (Linien) und XFOIL 6.99 (gepunktet) auf derselben Geometrie. Der Knick bei α = 14° (NACA 0012) ist ein Punkt mit Vorbehalt (im Bild noch mit veränderter Schließung, heute `modified-discretization`); den gemessenen Auftriebseinbruch nach CL,max bilden beide Codes nicht ab.*

![Mehrelement-Profile gegen die exakte Lösung von Williams](docs/multi_element.png)

*Zwei-Element-Profile (Hauptflügel + Spaltklappe 30° bzw. 10°), reibungsfrei: rustfoil (Linien) gegen die exakte konforme Abbildung von Williams (Symbole).*

## Schnellstart

```bash
# Polare (Newton-Kopplung), NACA 2412 bei Re = 10⁶
cargo run --release -- polar --naca 2412 --re 1e6 --alpha-start -4 --alpha-end 12

# Einzelpunkt mit 10°-Klappe, Grenzschicht als JSON, Cp als Text
cargo run --release -- point --naca 4412 --re 1e6 --alpha 4 --flap-deg 10 --output bl.json --cp cp.txt

# Eigene Koordinaten (.dat, Selig/Lednicer), Polare als CSV
cargo run --release -- polar --dat mein_profil.dat --re 5e5 --format csv --output polare.csv

# Mehrelement-Profil (reibungsfrei)
cargo run --release -- multi --dat tests/data/multi/williams_a.dat --chord 1 -a 0,4,8
```

Alle Befehle und Optionen: [CLI-Dokumentation](docs/cli.md).

## Nutzung als Rust-Library

```rust
use rustfoil::{Airfoil, FlapSpec, OperatingConditions, PanelSolver, Polar, PolarType};

fn main() -> rustfoil::Result<()> {
    // Koordinatendatei laden, auf 160 Panels verteilen, 5° Klappe bei x/c = 0.75
    let flap = FlapSpec { hinge_x: 0.75, hinge_y_frac: 0.5, deflection_deg: 5.0, seal_arc_ext: 0.03 };
    let foil = Airfoil::from_dat_file("tests/data/airfoils/e387.dat")?
        .repanel(160)?
        .with_flap(flap, 160)?;

    let cond = OperatingConditions {
        reynolds: 400_000.0,
        polar_type: PolarType::Type2,
        ..Default::default()
    };

    let pt = PanelSolver::new(foil.clone())?.solve_viscous(2.0, &cond)?;
    println!("CL = {:.4}, CD = {:.5}, CM = {:.4}, Ch = {:?}", pt.cl, pt.cd, pt.cm, pt.ch);

    // Modus, Kaskadenstufe und Status, z. B. "newton start/free: converged"
    println!("{}", pt.info);

    let polar = Polar::sweep_alpha(&foil, &cond, -4.0, 10.0, 1.0)?;
    println!("{}", polar.to_xfoil_table());
    Ok(())
}
```

## Genauigkeit in Kürze

| Vergleich | rustfoil | XFOIL |
| :--- | :---: | :---: |
| XFOIL, NACA 0012/2412/4412/23012, Re = 10⁶, \|α\| ≤ 8° (RMS ΔCL / ΔCD) | 0,005–0,007 / 0,9–2,2 % | – |
| 21 Windkanal-Messreihen NACA 0012 + UIUC (RMS ΔCL / ΔCD) | 0,095 / 14,2 % | 0,089 / 14,8 % |
| E387, NASA LTPT (RMS ΔCL / ΔCD) | 0,043 / 8 % | 0,041 / 12 % |
| Mehrelement, exakte Lösung Williams (CL gesamt) | ≤ 0,15 % | – |

Details, weitere Fälle (Klappen, Ablöseblasen, Modus `hybrid`) und Datenquellen: [Verifikation](docs/validation.md).

**Höchstauftrieb**: Die turbulente Schließung ist an Messungen durch den Abriss angepasst (Re = 0,7…12·10⁶). An zurückgehaltenen Profilen weicht der Höchstauftrieb im Mittel um −0,7 % ab (RMS 4,6 %, größter Wert +11 %), mit den veröffentlichten Konstanten um +13 % (RMS 14 %). NACA 0009 bleibt 14–15 % zu hoch, der plötzliche Abriss fehlt, und kurz vor dem Höchstauftrieb ist der Widerstand bei Re um 2·10⁵ teils deutlich zu groß ([Zahlen und Verschlechterungen](docs/validation.md#standard-seit-27122026-an-messungen-angepasst-turbulentclosuremeasured)). Für den Vergleich mit XFOIL: `--published-closure`; die Tabelle oben ist damit gerechnet. Mehrelement-Profile verwenden weiter die veröffentlichten Konstanten.

## Dokumentation

| Seite | Inhalt |
| :--- | :--- |
| [Verfahren](docs/methods.md) | Panelverfahren, Grenzschicht, Kopplung, Lösermodi, Mehrelement-Profile, Vergleich mit PyAero |
| [CLI](docs/cli.md) | Alle Befehle mit Beispielen, Diagnose-Umgebungsvariablen |
| [Verifikation](docs/validation.md) | Testsuite, Vergleich mit XFOIL und Windkanalmessungen, Mehrelement-Validierung |
| [Grenzen](docs/limitations.md) | Bekannte Schwächen und nicht konvergierende Fälle |
| [Newton-Kopplung](docs/newton_coupling.md) | Formulierung und Entwicklungsnotizen der simultanen Kopplung |
| [Hilfsskripte](docs/tools.md) | Python-Werkzeuge in `tools/` (Vergleiche, Datenbeschaffung, Plots) |

```bash
cargo test --release
```
