# Verifikation

[← README](../README.md) · [Verfahren](methods.md) · [CLI](cli.md) · [Grenzen](limitations.md) · [Hilfsskripte](tools.md)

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
| `src/multi.rs` (Modultests `viscous_*`) | Viskose Mehrelement-Kopplung: weit entfernte Elemente gegen das Einzelprofil, Tandem bei 160/240/320 Panels, Spaltklappe 10° (Konvergenz, CL unter dem reibungsfreien Wert) |
| `tests/trailing_edge.rs` | Intern geöffnete scharfe Hinterkante gegen ein bereits glatt geöffnetes Profil (Cl auf 1 %) |
| `tests/mesh_independence.rs` | Grobe UIUC-Koordinaten (GA(W)-1, GU25, NLF(1)-0215F u. a.): Cl mit 160 und 240 Panels innerhalb 3 %, viskoser Auftriebsverlust nie negativ |

## Vergleich mit XFOIL

Abweichung gegenüber XFOIL (Re = 10⁶, `python3 tools/compare_xfoil.py`), Standardmodus `newton`:

| Profil | RMS ΔCL (\|α\| ≤ 8°) | RMS ΔCD/CD (\|α\| ≤ 8°) | RMS ΔCm (\|α\| ≤ 8°) | RMS ΔCL bei 10…16° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 0012 | 0,005 | 0,9 % | 0,001 | 0,035 |
| NACA 2412 | 0,007 | 2,2 % | 0,001 | 0,054 |
| NACA 4412 | 0,007 | 2,2 % | 0,002 | 0,047 |
| NACA 23012 | 0,007 | 1,2 % | 0,001 | 0,006 |

NACA 0009 mit 0,25c-Klappe gegen XFOIL 6.99 (α = −4…8°, `tools/compare_local_xfoil.py`), RMS ΔCL / ΔCD: 0° 0,005 / 0,8 %, 5° 0,008 / 2,1 %, 10° 0,008 / 1,7 %, 15° 0,027 / 16 % (15°: bei α = 8° ist XFOIL selbst mehrdeutig, Cd 0,024 oder 0,031 je nach Vorgeschichte; ohne diesen Punkt ≈ 5 %).

Laminare Ablöseblasen (Vorderkante, Klappenknick, Hinterkante; 26 Fälle, `tools/xtr_scan.py`): RMS des Umschlagorts 0,02 c, RMS ΔCD/CD 3,6 %. NLF(1)-0215F bei Re = 8·10⁶ (α = −4…8°): CL 2–3 % und CD 2–5 % über XFOIL.

### Modus `hybrid`

| Profil | RMS ΔCL (\|α\| ≤ 8°) | RMS ΔCD/CD (\|α\| ≤ 8°) | RMS ΔCm (\|α\| ≤ 8°) | ΔCL bei 10…16° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 0012 | 0,025 | 7 % | 0,005 | +0,01 … +0,05 |
| NACA 2412 | 0,016 | 8 % | 0,004 | −0,01 … +0,05 |
| NACA 4412 | 0,028 | 10 % | 0,007 | 0,00 … +0,05 |
| NACA 23012 | 0,028 | 11 % | 0,005 | −0,04 … +0,04 |

Im Stallbereich (12…16°) liegt CD um 20–30 % unter XFOIL. Gegenüber der früheren Kirchhoff-Variante sank die RMS-Abweichung von CL bei α = 10…16° von 0,074 auf 0,035.

Klappen (0,25c-Klappe, Re = 10⁶, NACA 0009/0012/2412/4412/23012, δ = −10…+20°, α = −6…14°): 95 % der Punkte konvergieren. Die viskose Klappenwirksamkeit bei α = 0 (bezogen auf den reibungsfreien Auftriebszuwachs) beträgt ≈ 0,94–1,0 bei 5–10° und sinkt durch Ablösung auf der Klappe auf ≈ 0,75–0,85 bei 15° und ≈ 0,75 bei 20° (NACA 4412: 0,75 bei 10°, 0,53 bei 20°). Das entspricht qualitativ den NACA-Messungen an einfachen Spaltklappen.

## Vergleich mit Windkanalmessungen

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

![rustfoil gegen Windkanalmessungen: E387 (NASA TM-4062) und NACA 0012 (NASA TM-4074)](example.png)

*E387 (NASA LTPT, Re = 1–4,6·10⁵) und NACA 0012 mit Stolperband (Re = 6·10⁶): Messung (Kreise), rustfoil (Linien), XFOIL 6.99 (gepunktet), `uv run tools/plot_example.py`. NACA 0012 oberhalb α ≈ 13°: Newton-Rückfall auf die Verdrängungskörper-Lösung (siehe [Grenzen](limitations.md)).*

Beide Codes weichen ähnlich stark und meist in dieselbe Richtung ab: bei UIUC liegt CL rechnerisch etwa 0,05 zu hoch (≈ 0,4° Winkelversatz), die Klappen der UIUC-Modelle (Bandscharnier, Spaltabdeckung) wirken in der Messung deutlich schwächer als die ideal glatte Wölbklappe der Rechnung, und der Rauigkeitswiderstand der Stolperbänder ist nicht modelliert.

## Mehrelement-Profile

Reibungsfrei, 480 Panels je Bezugstiefe, gegen die exakte konforme Abbildung von Williams (Hauptflügel + Klappe, Daten und Quelle in `tests/data/multi/`):

| Konfiguration | α | CL gesamt (exakt) | Hauptflügel (exakt) | Klappe (exakt) |
| :--- | :---: | :---: | :---: | :---: |
| A, Klappe 30° | 0° | 3,738 (3,739) | 2,910 (2,907) | 0,828 (0,830) |
| A, Klappe 30° | 10° | 5,140 (5,140) | 4,380 (4,376) | 0,760 (0,762) |
| B, Klappe 10° | 0° | 2,026 (2,029) | 1,691 (1,692) | 0,335 (0,337) |
| B, Klappe 10° | 10° | 3,542 (3,545) | 3,162 (3,162) | 0,380 (0,381) |

Cp an den Tabellenpunkten im Median auf 0,003 genau; größere Abweichungen nur an den Vorderkantenspitzen, wo die Tabelle grob aufgelöst ist.

![Mehrelement-Profile gegen die exakte Lösung von Williams](multi_element.png)

*Williams-Konfigurationen A (Klappe 30°) und B (Klappe 10°): Geometrie, Druckverteilung je Element bei α = 0° und Auftrieb je Element über α, rustfoil (Linien) gegen die exakte Lösung (Symbole) (`uv run tools/plot_multi.py`).*

### Viskos (experimentell)

Noch nicht gegen Messungen geprüft, nur auf Konvergenz und Plausibilität. Re = 10⁶, Ncrit = 9.

Tandem aus zwei NACA 2412 (zweites Element 0,5c hinter und 0,3c über der Hinterkante des ersten), Bezugstiefe 1, CL je Panelzahl:

| α | 160 Panels | 240 Panels | 320 Panels | CD (240) |
| :---: | :---: | :---: | :---: | :---: |
| 0° | 0,4043 | 0,4044 | 0,4044 | 0,0114 |
| 4° | 1,2753 | 1,2751 | 1,2751 | 0,0136 |
| 8° | 2,0569 | 2,0576 | 2,0578 | 0,0253 |

Spaltklappe: NACA 2412 mit NACA 0012-Klappe (0,3c, 10° ausgeschlagen, Nase bei (0,95; −0,04)), 240 Panels, Bezugstiefe = x-Ausdehnung:

| α | CL viskos | CL reibungsfrei | CD |
| :---: | :---: | :---: | :---: |
| −4° | 0,360 | 0,335 | 0,0067 |
| 0° | 0,796 | 0,804 | 0,0082 |
| 4° | 1,233 | 1,268 | 0,0131 |
| 8° | 1,642 | 1,726 | 0,0204 |
| 12° | 1,965 | 2,175 | 0,0352 |

Bei α = −4° liegt CL viskos über dem reibungsfreien Wert; die Ursache ist offen (siehe [Grenzen](limitations.md#mehrelement-profile)).
