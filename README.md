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
   - Turbulente Grenzschicht mit der **Dissipationsschließung nach Drela & Giles** (Energie-Formfaktor $H^*$, $C_f$, Dissipation $2C_D/H^*$) und **Schubspannungs-Lag-Gleichung** ($C_\tau$), adaptiv unterteilte explizite Integration; **Squire-Young**-Formel für den Nachlauf-Impulsverlust ($C_D$).
2. **XFOIL-Stil (Viscous-Inviscid Interaction / VII)**:
   - Panelverfahren mit linear verteilter Wirbelbelegung (Stromfunktionsformulierung) mit Kutta-Bedingung und Hinterkanten-Spaltpanel (Wirbel + Quelle) für stumpfe Hinterkanten, gelöst über **`faer`** (`PartialPivLu`).
   - Rückkopplung der Grenzschicht über einen **Verdrängungskörper**: die geglättete Verdrängungsdicke $\delta^*$ wird entlang der Normalen auf die Kontur addiert und die Potentialströmung neu gelöst (unterrelaxierte Fixpunkt-Iteration mit adaptiver Relaxation, gedämpftem Ablösepunkt und nach einigen Iterationen eingefrorenem Umschlagpunkt). Die viskose Auftriebs- und Momentenminderung ergibt sich so direkt aus der Kutta-Bedingung am Verdrängungskörper.
   - **Halb-inverse Grenzschicht im abgelösten Gebiet** (Carter / Le Balleur): stromauf der Ablösung direkt (u_e vorgegeben), ab $H = 2{,}5$ (lokale Umschaltung wie in XFOIL; bei Hinterkantenablösung bereits 0,05c davor) bis zur Hinterkante invers ($\delta^*$ vorgegeben, u_e berechnet; in starker Ablösung wird $H \le 6$ gehalten); $\delta^*$ wird mit der Carter-Regel $\delta^*_{neu} = \delta^*\,u_{e,GS}/u_{e,inv}$ nachgeführt. Der Nachlauf wird über die Hinterkanten-Basisquelle plus Senkenpanels für das Abklingen der Nachlauf-Verdrängungsdicke abgebildet. Auftriebs- und Momentenverlust bei Hinterkantenablösung bis in den Stall ergeben sich damit direkt aus der gekoppelten Lösung (kein empirischer Kirchhoff-Faktor mehr; dieser bleibt nur im einseitigen Modus `EpplerDirect`).
   - **Karman-Tsien**-Kompressibilitätskorrektur für Unterschall-Machzahlen.
   - **Ruderausschläge (Flaps)**: Beliebige Scharnierposition $(x/c, y/t)$ und Klappenwinkel $\delta_f$ mit glatter $C^1$-Hermite-Spaltabrundung (`seal_arc_ext`), gezielter Panel-Verdichtung am Knick und Berechnung des Ruderscharniermoments $C_h$.

**Lösermodi** (`--mode` bzw. `SolverMode`):

| Modus | Verfahren |
| :--- | :--- |
| `newton` (Standard, `NewtonCoupled`) | Simultane Newton-Kopplung von Grenzschicht, Nachlauf und Potentialströmung wie in XFOIL (`docs/newton_coupling.md`); laminare Schließung an XFOIL-Ausgaben kalibriert. Polaren werden von Punkt zu Punkt fortgesetzt. Konvergiert ein Punkt nicht, wird das Ergebnis von `hybrid` zurückgegeben (mit dessen Konvergenzflag). |
| `hybrid` (`HybridCoupled`) | Verdrängungskörper-Kopplung wie oben beschrieben; etwa 20-mal schneller, aber ungenauer |
| `eppler` | Einseitige Grenzschicht-Integration ohne Rückkopplung |
| `inviscid` | Reines Panelverfahren |

![Beispiel: NACA 4412 mit und ohne 10°-Klappe, Re = 1e6](docs/example.png)

*NACA 4412, Re = 10⁶: Geometrie mit/ohne Klappe (+10° bei x/c = 0,75), viskose Druckverteilung bei α = 4° und Polaren im Vergleich zu XFOIL (erzeugt mit `uv run tools/plot_example.py`).*

---

## Vergleich: RustFoil vs. PyAero

| Funktion | PyAero | **RustFoil (`rustfoil`)** |
| :--- | :--- | :--- |
| **Panel Method** | Einfach | **Lineares Wirbel-Panelverfahren (Stromfunktion)** mit Hinterkanten-Spaltpanel, Kutta-Bedingung und `faer` LU-Solver |
| **Viskose Grenzschicht** | Nein | **Ja** — vollständige laminare, transitionelle und turbulente Grenzschicht auf Ober- und Unterseite |
| **Integral Boundary Layer** | Nein | **Ja** — Thwaites (laminar) + Drela-Giles-Dissipationsschließung mit Schubspannungs-Lag (turbulent) + Squire-Young Nachlaufwiderstand |
| **Transition Prediction** | Nein | **Ja** — Drela-Giles $e^N$-Verfahren ($N_{\text{crit}}$) + erzwungener Umschlag (`xtr_top`, `xtr_bot`) |
| **Laminar Separation Bubble** | Nein | **Ja** — Modellierung laminarer Ablöseblasen mit KH-Verstärkung und turbulentem Wiederanlegen |
| **Viscous-Inviscid Coupling** | Nein | **Ja** — Verdrängungskörper-Kopplung ($\delta^*$ auf der Kontur), halb-inverse Grenzschicht im abgelösten Gebiet, Nachlauf-Senkenpanels |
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
cargo run --release -- point --naca SD7037 --alpha 3.0 --re 500000 --flap-deg 5.0 --output sd7037_bl.json --cp sd7037_cp.txt
```
`--cp` schreibt die Druckverteilung als Text (Spalten `x/c`, `y/c`, `Cp`, von der oberen Hinterkante über die Nase zur unteren Hinterkante). In der JSON-Datei stehen die zugehörigen Koordinaten in `result.cp_x` / `result.cp_y` (und `x` / `y`). Es sind die Knoten der Panelierung des Lösers; im Newton-Modus wird das Profil dafür neu verteilt, sie weichen also von den Eingabekoordinaten ab.

### 4. Profilgenerierung, Repaneling & Klappengeometrie-Export (`.dat`)
```bash
cargo run --release -- geometry --naca 0012 --panels 160 --flap-deg 10.0 --hinge-x 0.75 --output naca0012_flap10.dat
```

### 5. Mehrelement-Profile (reibungsfrei)
```bash
cargo run --release -- multi --dat tests/data/multi/williams_a.dat --chord 1 -a 0,4,8 --cp cp.txt
```
Die Koordinatendatei enthält je Element eine geschlossene Kontur (Vorflügel, Hauptflügel, Spaltklappen in beliebiger Reihenfolge), getrennt durch eine Zeile `999 999` oder eine Leerzeile. Jedes Element wird in seinem eigenen Sehnensystem neu verteilt (`--panels` je Bezugstiefe, mindestens 40 je Element). Ausgegeben werden CL und CM gesamt sowie CL je Element; `--cp` schreibt `Element x y Cp` für den letzten Anstellwinkel. Bezugstiefe ist standardmäßig die gesamte x-Ausdehnung. Die Grenzschicht wird für Mehrelement-Profile noch nicht gerechnet.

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
        mode: SolverMode::NewtonCoupled,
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
| `tests/flap_verification.rs` | Klappenwirksamkeit τ und $\partial C_m/\partial\delta$ nach Glauert (1927), 0,20c-Klappe nach NACA Rep. 661 (ΔCL, ΔCm, Ch); Klappen-Sweep (δ = −10…15°): Konvergenz, Cl(α)-Verlauf, viskose Wirksamkeit |
| `tests/correlation_12_airfoils.rs` | 12 Referenzprofile (Nullauftriebswinkel, Anstieg, Cd-Bereiche, Re- und Klappeneinfluss) |
| `tests/bubble_regression.rs` | 26 Ablöseblasen-Fälle gegen XFOIL 6.99 (Umschlagort, CD, CL) |
| `tests/measured_regression.rs` | 22 Windkanal-Messreihen (siehe unten): RMS ΔCL bei gleichem α und ΔCD bei gleichem CL je Messreihe |
| `tests/multi_element.rs` | Reibungsfreies Mehrelement-Verfahren gegen die exakte Zwei-Element-Lösung von Williams (ARC R&M 3717, 1973): CL je Element und Cp |

Mehrelement-Profile (reibungsfrei, 480 Panels je Bezugstiefe) gegen die exakte konforme Abbildung von Williams (Hauptflügel + Klappe, `tests/data/multi/`):

| Konfiguration | α | CL gesamt (exakt) | Hauptflügel (exakt) | Klappe (exakt) |
| :--- | :---: | :---: | :---: | :---: |
| A, Klappe 30° | 0° | 3,738 (3,739) | 2,910 (2,907) | 0,828 (0,830) |
| A, Klappe 30° | 10° | 5,140 (5,140) | 4,380 (4,376) | 0,760 (0,762) |
| B, Klappe 10° | 0° | 2,026 (2,029) | 1,691 (1,692) | 0,335 (0,337) |
| B, Klappe 10° | 10° | 3,542 (3,545) | 3,162 (3,162) | 0,380 (0,381) |

Cp an den Tabellenpunkten im Median auf 0,003 genau.

Abweichung gegenüber XFOIL (Re = 10⁶, `python3 tools/compare_xfoil.py`), Standardmodus `newton`:

| Profil | RMS ΔCL (\|α\| ≤ 8°) | RMS ΔCD/CD (\|α\| ≤ 8°) | RMS ΔCm (\|α\| ≤ 8°) | RMS ΔCL bei 10…16° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 0012 | 0,005 | 0,9 % | 0,001 | 0,035 |
| NACA 2412 | 0,007 | 2,2 % | 0,001 | 0,054 |
| NACA 4412 | 0,007 | 2,2 % | 0,002 | 0,047 |
| NACA 23012 | 0,007 | 1,2 % | 0,001 | 0,006 |

NACA 0009 mit 0,25c-Klappe gegen XFOIL 6.99 (α = −4…8°, `tools/compare_local_xfoil.py`), RMS ΔCL / ΔCD: 0° 0,005 / 0,8 %, 5° 0,008 / 2,1 %, 10° 0,008 / 1,7 %, 15° 0,027 / 16 % (15°: bei α = 8° ist XFOIL selbst mehrdeutig, Cd 0,024 oder 0,031 je nach Vorgeschichte; ohne diesen Punkt ≈ 5 %).

Laminare Ablöseblasen (Vorderkante, Klappenknick, Hinterkante; 26 Fälle, `tools/xtr_scan.py`): RMS des Umschlagorts 0,02 c, RMS ΔCD/CD 3,6 %. NLF(1)-0215F bei Re = 8·10⁶ (α = −4…8°): CL 2–3 % und CD 2–5 % über XFOIL.

### Vergleich mit Windkanalmessungen

`tests/data/measured/` (`tools/fetch_measurements.py`): NACA 0012 bei Re = 6·10⁶ (Abbott & von Doenhoff; Ladson, NASA TM 4074, mit Stolperband; über NASA TMR), E387 im Langley Low-Turbulence Pressure Tunnel bei Re = 10⁵…4,6·10⁵ (NASA TM-4062, Tabelle B1, von Hand aus dem Scan übertragen) und 19 Messreihen der UIUC Low-Speed Airfoil Tests bei Re = 10⁵…5·10⁵ (E387, NACA 2414/2415, SD7037 und S7012 mit 0/5/10° Klappe, die Laminarprofile SD7003, FX 63-137, RG15, SD6060, NACA 64A010, MH32, SD7062 und SG6043, die letzten beiden auch mit Stolperband). *The UIUC data were produced under the UIUC Low-Speed Airfoil Tests program* (Selig et al., Summary of Low-Speed Airfoil Data Vols. 1–3); Lizenzbedingungen in `tests/data/measured/UIUC_NOTICE.TXT` und `GPL.TXT`.

RMS über den Bereich anliegender Strömung, ΔCL bei gleichem α, ΔCD/CD bei gleichem CL (`python3 tools/compare_measured.py`, XFOIL 6.99 auf derselben Geometrie):

| Gruppe | rustfoil ΔCL / ΔCD | XFOIL ΔCL / ΔCD |
| :--- | :---: | :---: |
| NACA 0012 (Re 6·10⁶) | 0,03–0,07 / 7–11 % | 0,03–0,07 / 6–12 % |
| Laminarprofile ohne Klappe (Re 10⁵–5·10⁵) | 0,03–0,13 / 8–16 % | 0,04–0,13 / 8–19 % |
| Mit Stolperband (SD7062, SG6043) | 0,06–0,07 / 16–26 % | 0,02–0,05 / 14–22 % |
| SD7037/S7012 mit 5/10° Klappe | 0,10–0,22 / 15–25 % | 0,08–0,20 / 14–24 % |
| **NACA 0012 und UIUC (21 Messreihen)** | **0,095 / 14,2 %** | **0,089 / 14,8 %** |
| E387, NASA LTPT (Re 10⁵–4,6·10⁵) | 0,043 / 8 % | 0,041 / 12 % |

Beide Codes weichen ähnlich stark und meist in dieselbe Richtung ab: bei UIUC liegt CL rechnerisch etwa 0,05 zu hoch (≈ 0,4° Winkelversatz), die Klappen der UIUC-Modelle (Bandscharnier, Spaltabdeckung) wirken in der Messung deutlich schwächer als die ideal glatte Wölbklappe der Rechnung, und der Rauigkeitswiderstand der Stolperbänder ist nicht modelliert.

Modus `hybrid`:

| Profil | RMS ΔCL (\|α\| ≤ 8°) | RMS ΔCD/CD (\|α\| ≤ 8°) | RMS ΔCm (\|α\| ≤ 8°) | ΔCL bei 10…16° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 0012 | 0,025 | 7 % | 0,005 | +0,01 … +0,05 |
| NACA 2412 | 0,016 | 8 % | 0,004 | −0,01 … +0,05 |
| NACA 4412 | 0,028 | 10 % | 0,007 | 0,00 … +0,05 |
| NACA 23012 | 0,028 | 11 % | 0,005 | −0,04 … +0,04 |

Im Stallbereich (12…16°) liegt CD um 20–30 % unter XFOIL. Gegenüber der früheren Kirchhoff-Variante sank die RMS-Abweichung von CL bei α = 10…16° von 0,074 auf 0,035.

Klappen (0,25c-Klappe, Re = 10⁶, NACA 0009/0012/2412/4412/23012, δ = −10…+20°, α = −6…14°): 95 % der Punkte konvergieren. Die viskose Klappenwirksamkeit bei α = 0 (bezogen auf den reibungsfreien Auftriebszuwachs) beträgt ≈ 0,94–1,0 bei 5–10° und sinkt durch Ablösung auf der Klappe auf ≈ 0,75–0,85 bei 15° und ≈ 0,75 bei 20° (NACA 4412: 0,75 bei 10°, 0,53 bei 20°). Das entspricht qualitativ den NACA-Messungen an einfachen Spaltklappen.

### Grenzen des Verfahrens

Modus `newton`:

- Polaren werden von Punkt zu Punkt fortgesetzt, je Richtung sequentiell (nur zwei Threads). Rechenzeit mit 160 Panels, 1°-Schritte: NACA 4412 −8…16° etwa 1 s, NLF(1)-0215F bei Re = 8·10⁶ −4…8° etwa 3 s. Nicht konvergierende Punkte kosten am meisten (die ganze Rückfallkaskade).
- Nicht konvergierte Punkte liefern das `hybrid`-Ergebnis; Polaren können dort springen. Bekannt: NACA 0012 bei Re = 6·10⁶ mit Umschlag bei 5 % oberhalb α ≈ 12°, FX 63-137 bei Re = 10⁵ (einzelne Punkte). `RUSTFOIL_NEWTON_FALLBACK=1` meldet solche Punkte auf stderr.
- Unter Re = 10⁶ konvergiert ein Punkt mit langen laminaren Ablöseblasen oft nur über die Fortsetzung in der Reynoldszahl (Start bei 4·Re, mindestens 10⁶); solche Punkte kosten ein Mehrfaches an Rechenzeit.
- Bei 10…16° liegt CL 0,03–0,06 unter XFOIL (Ablösung zu stark).
- Wo die Anfachung über eine lange Strecke knapp unter Ncrit bleibt (z. B. GU25-5(11)8 bei Re = 2,5·10⁶, Unterseite), springt der Umschlagort schon bei kleinen Änderungen um 0,1–0,2 c; XFOIL zeigt dort dasselbe Verhalten, landet aber nicht immer am selben Ort.

Modus `hybrid`:

- Keine simultane Newton-Kopplung wie in XFOIL, sondern eine gedämpfte Fixpunkt-Iteration über den Verdrängungskörper. Bei ausgedehnter Ablösung (Stall) bleibt oft ein kleiner Grenzzyklus; das Ergebnis ist dann der Median der letzten 12 Iterationen, `converged` ist nur `true`, wenn CL dabei um weniger als 0,02 schwankt.
- Die inverse Grenzschicht wird nicht simultan, sondern über die Carter-Nachführung von $\delta^*$ gekoppelt. Bis α ≈ 16° (Re = 10⁶) stimmt CL gut mit XFOIL überein; darüber (tiefer Stall, α ≳ 20°) konvergiert die Iteration meist nicht und die Werte sind unbrauchbar. Bei höheren Reynoldszahlen fehlt ein ausgeprägter Auftriebsabfall nach $C_{L,\max}$ (NACA 4412, Re = 3·10⁶: Plateau ≈ 1,7 bei 13…16°, danach langsamer Anstieg statt Abfall). Vorderkanten-Stall (z. B. NACA 23012) wird nicht abgebildet.
- Klappen: Wandert der Umschlagpunkt mit α über das Scharnier, springt die Ablösung auf der Klappe; die Polare zeigt dort einen Knick bzw. Auftriebseinbruch von bis zu ≈ 0,05–0,15 (stärker bei 20° und gewölbten Profilen). Bei 15–20° Ausschlag konvergieren einzelne Punkte nicht, und der Auftriebsanstieg oberhalb α ≈ 8° ist bei 20° teils steiler als physikalisch plausibel. Bei kleinen Ausschlägen (≤ 10°) liegt die viskose Minderung der Klappenwirksamkeit (≈ 3–6 %) am oberen Rand der NACA-Streuung.
- Die Katalogprofile außer NACA (E387, SD7037, Clark Y, FX 63-137, S809, RAE 2822, AG24) sind parametrische Näherungen; für genaue Ergebnisse die Originalkoordinaten als `.dat` laden.
- Kein Nachlauf-Grenzschichtmodell (der Nachlauf wird über ein Basisquell-Panel an der Hinterkante und Squire-Young erfasst), keine Transsonik (nur Karman-Tsien).

## Python-Hilfsskripte (`tools/`)

| Skript | Zweck |
| :--- | :--- |
| `tools/fetch_xfoil_reference.py` | Lädt XFOIL-Referenzpolaren von airfoiltools.com nach `tests/data/` (nur Standardbibliothek) |
| `tools/compare_xfoil.py` | Vergleichstabelle und RMS-Abweichungen rustfoil ↔ XFOIL |
| `tools/plot_example.py` | Erzeugt `docs/example.png` (Geometrie, Cp, Polaren); `uv run tools/plot_example.py` installiert matplotlib temporär |
| `tools/fetch_measurements.py` | Lädt Windkanalmessungen (NASA TMR: NACA 0012; UIUC LSATs: E387, SD7037/S7012 mit Klappe, NACA 2414/2415, Laminarprofile SD7003, FX 63-137, RG15, SD6060, NACA 64A010, MH32, SD7062, SG6043, teils mit Stolperband) nach `tests/data/measured/` |
| `tools/compare_measured.py` | rustfoil (und lokales XFOIL) gegen die Messungen: ΔCl bei gleichem α, ΔCd bei gleichem Cl, Rückfälle |
| `tools/xtr_scan.py` | Umschlagorte, CD und CL in Blasenfällen gegen ein lokales XFOIL-Binary |
| `tools/implied_ctau.py` | Aus einem XFOIL-Grenzschicht-Dump rückgerechnete Schubspannung C_τ |
| `tools/amplification_check.py` | Anfachung entlang der Zustände eines XFOIL-Dumps, Umschlagort im Vergleich |
