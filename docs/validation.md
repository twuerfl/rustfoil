# Verifikation

> **Schließung:** Standard für Einzelprofile ist seit 27.12.2026 `TurbulentClosure::Measured`. Zahlen und Tabellen dieser Seite gelten für die veröffentlichten Konstanten (`Published`), außer im [Abschnitt zum neuen Standard](#standard-seit-27122026-an-messungen-angepasst-turbulentclosuremeasured).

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
| `tests/paneling.rs` | Panelierung nach örtlichen Kriterien (Williams, 30P30N, Panelzahl, Ecken, Wachstum), geöffnete stumpfe Hinterkanten, Prüfung und Reparatur der Konturen |
| `tests/multi_measured.rs` | NLR 7301 mit Klappe gegen Messung (CL, CM, Cp); reibungsfreier Auftrieb der GA(W)-1-Datei zur Messung passend; Auftrieb über dem reibungsfreien Wert |
| `tests/max_lift.rs` | Suche nach dem Höchstauftrieb gegen Polaren in 0,25°-Schritten; Höchstauftrieb des Standards gegen Messungen; dokumentierter Höchstauftrieb bei Re = 6·10⁶ mit veröffentlichten Konstanten und empirischer Schließung; Stufe `upwind-energy` gegen 320 Panels; NLF(1)-0215F aufrecht gegen gespiegelt |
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

RMS über den Bereich anliegender Strömung, ΔCL bei gleichem α, ΔCD/CD bei gleichem CL (`python3 tools/compare_measured.py --published-closure`, XFOIL 6.99 auf derselben Geometrie):

| Gruppe | rustfoil ΔCL / ΔCD | XFOIL ΔCL / ΔCD |
| :--- | :---: | :---: |
| NACA 0012 (Re 6·10⁶) | 0,03–0,07 / 7–11 % | 0,03–0,07 / 6–12 % |
| Laminarprofile ohne Klappe (Re 10⁵–5·10⁵) | 0,03–0,13 / 8–16 % | 0,04–0,13 / 8–19 % |
| Mit Stolperband (SD7062, SG6043) | 0,06–0,07 / 16–26 % | 0,02–0,05 / 14–22 % |
| SD7037/S7012 mit 5/10° Klappe | 0,10–0,22 / 15–25 % | 0,08–0,20 / 14–24 % |
| **NACA 0012 und UIUC (21 Messreihen)** | **0,095 / 14,2 %** | **0,089 / 14,8 %** |
| E387, NASA LTPT (Re 10⁵–4,6·10⁵) | 0,043 / 8 % | 0,041 / 12 % |

Mit dem neuen Standard, in 1°-Schritten gerechnet (`stall_fit low`), geben dieselben 21 Messreihen 0,085 / 13,7 % statt 0,092 / 13,4 % mit den veröffentlichten Konstanten: der Auftrieb wird besser, der Widerstand unwesentlich schlechter.

![rustfoil gegen Windkanalmessungen: E387 (NASA TM-4062) und NACA 0012 (NASA TM-4074)](example.png)

*E387 (NASA LTPT, Re = 1–4,6·10⁵) und NACA 0012 mit Stolperband (Re = 6·10⁶): Messung (Kreise), rustfoil (Linien), XFOIL 6.99 (gepunktet), `uv run tools/plot_example.py` (Bild mit den veröffentlichten Konstanten; neu erzeugt verwendet es den neuen Standard). NACA 0012 bei α = 14°: Punkt mit Vorbehalt, im Bild noch mit veränderter Schließung, heute mit veränderter Diskretisierung (siehe [Grenzen](limitations.md)).*

Beide Codes weichen ähnlich stark und meist in dieselbe Richtung ab: bei UIUC liegt CL rechnerisch etwa 0,05 zu hoch (≈ 0,4° Winkelversatz), die Klappen der UIUC-Modelle (Bandscharnier, Spaltabdeckung) wirken in der Messung deutlich schwächer als die ideal glatte Wölbklappe der Rechnung, und der Rauigkeitswiderstand der Stolperbänder ist nicht modelliert.

## Höchstauftrieb bei Re = 6·10⁶

`cargo run --release --example stall_set published`. NACA 0012: Ladson (NASA TM 4074) mit Stolperband bei 5 %, Rechnung mit demselben Umschlag. Die übrigen Messwerte sind Einzelwerte für glatte Profile mit freiem Umschlag, **aus den Diagrammen von NACA Report 824 abgelesen**; sie sind aus `rustfoil-recommendations.md` übernommen. **Am Bericht nachgelesen** ([Werte und Quellen](../tests/data/stall/README.md)): NACA 0009, 2412 und 4415 stimmen auf 0,01; bei NACA 4412 sind es 1,64 statt 1,67 (1,67 gehört zu Re = 9·10⁶). Die Tabelle verwendet die nachgelesenen Werte und `stall_set published`.

| Profil | Umschlag, M | gemessen | 160 Panels | 240 Panels |
| :--- | :--- | :---: | :---: | :---: |
| NACA 0012 | 5 %, 0,15 | 1,61 bei 17,1° | 1,802 bei 18,0° (+12 %) | 1,836 bei 19,5° (+14 %) |
| NACA 0012 | 5 %, 0 | 1,61 bei 17,1° | 1,743 bei 18,0° (+8 %) | 1,771 bei 19,5° (+10 %) |
| NACA 2412 | frei, 0 | 1,67 | 1,836 bei 17,75° (+10 %) | 1,855 bei 19,0° (+11 %) |
| NACA 4412 | frei, 0 | 1,64 | 1,902 bei 17,75° (+16 %) | 1,908 bei 18,75° (+16 %) |
| NACA 4415 | frei, 0 | 1,57 | 1,871 bei 19,25° (+19 %) | 1,874 bei 19,0° (+19 %) |
| NACA 0009 (getrennt zu sehen) | frei, 0 | 1,32 | 1,658 bei 16,5° (+26 %) | 1,617 bei 17,5° (+22 %) |

Herkunft der Punkte: Alle Maxima und alle Punkte der letzten 4° davor sind Newton-Lösungen der verlangten Gleichungen, vom Nachbarpunkt fortgesetzt. Ausnahmen mit stromab gewichteter Energiegleichung (`modified-discretization`): NACA 0012 mit Stolperband bei 14° und NACA 0009 bei 11 und 12° (je 160 Panels). `hybrid` kommt nur bei NACA 0009 ab 21° vor (160 Panels), hinter dem Maximum.

NACA 0012, M = 0,15, gegen die Messung bei denselben Winkeln (160 Panels; $x_{sep}$ Oberseite):

| α | CL gemessen | CL gerechnet | Verhältnis | | α (ganze Grad) | $x_{sep}$ 160 | $x_{sep}$ 240 |
| :---: | :---: | :---: | :---: | --- | :---: | :---: | :---: |
| 4,04° | 0,432 | 0,463 | 1,07 | | 16° | 1,00 | 1,00 |
| 10,12° | 1,071 | 1,139 | 1,06 | | 17° | 0,99 | 0,98 |
| 14,22° | 1,437 | 1,554 | 1,08 | | 18° | 0,90 | 0,89 |
| 17,13° | 1,612 | 1,774 | 1,10 | | 19° | 0,71 | 0,80 |
| 18,02° | 0,997 | 1,801 | 1,81 | | 20° | 0,46 | 0,67 |

Einfluss der Konstanten (`lag_sensitivity`, 160 Panels, M = 0), Änderung des Höchstauftriebs bei ±20 %; rechts die Änderung des Widerstands bei 4°. A, B, C sind die Konstanten der Gleichgewichtsbeziehung G-β, K die Rate der Lag-Gleichung.

| Konstante | 0012 | 0009 | 2412 | 4412 | 4415 | CD bei 4° |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| K −20 % / +20 % | −2 / +1 % | 0 / +2 %¹ | −3 / +2 % | −3 / +2 % | −4 / +3 % | ±0,4 % |
| A −20 % / +20 % | +21 %¹ / −14 % | +20 %¹ / −11 % | +20 / −14 % | +19 / −15 % | +20 / −16 % | +8 … +10 / −9 … −7 % |
| B −20 % / +20 % | +10 %¹ / −6 % | +6 %¹ / −4 % | +4 / −6 % | +6 / −7 % | +9 / −8 % | +1 / −1 % |
| C −20 % / +20 % | 0 / 0 % | 0 / 0 % | 0 / 0 % | 0 / 0 % | 0 / 0 % | ±0,4 % |
| Umschlag-Schubspannung −20 % / +20 % | +0,3 / −0,3 % | +0,6 / −0,6 % | +0,2 / −0,1 % | 0 / 0 % | 0 / 0 % | 0 % |

¹ Suche nicht zwischen zwei fallenden Ästen abgeschlossen oder bester Punkt mit veränderter Schließung oder Diskretisierung (kein verlässlicher Wert). Mit der Stufe `upwind-energy` neu gerechnet; vorher endete die Suche bei NACA 0009 zum Teil schon bei 10,5…10,75°.

Was die Zahlen stützen und was sie ausschließen:

- **Ausgeschlossen als Ursache**: der Rückfall auf `hybrid` und die veränderte Schließung (keiner der Punkte am Maximum); freier gegen festen Umschlag (nur am NACA 0012 gerechnet: beide Maxima stimmen überein; der freie Umschlag liegt dort nahe dem Maximum bei x < 0,01, bei den übrigen Profilen bei x < 0,02); die Schubspannung am Umschlag (≤ 0,6 %); die Konstante C.
- **Die Panelzahl erklärt den Fehler nicht**: 240 statt 160 Panels ändern das Maximum um höchstens 2,5 %, verschieben aber seinen Winkel um bis zu 1,5°.
- **Beim NACA 0012 besteht etwa die Hälfte der Abweichung schon in anliegender Strömung** (6–7 % bei 4…10° gegen 12 % am Maximum mit 160 und 14 % mit 240 Panels; etwa 2 Punkte davon kommen aus der Karman-Tsien-Korrektur). Dieser Teil kommt nicht aus der Ablösung; ob er in der Rechnung oder im Windkanal (Korrekturen) liegt, ist hier nicht zu entscheiden. Für die anderen Profile fehlt eine gemessene Auftriebskurve zum Vergleich.
- **Gestützt wird ein Anteil der turbulenten Schließung**, und zwar der Gleichgewichts-Schubspannung (A, B), nicht der Lag-Rate: K müsste weit mehr als 20 % geändert werden. A wirkt stark, verschiebt aber den Widerstand in anliegender Strömung um 7–9 %, der bei Re = 10⁶ auf 1–2 % zu XFOIL passt. Das ist ein Gradient, kein Korrekturvorschlag.
- **Der gemessene Abriss ist von anderer Art**: Ladson verliert zwischen 17,1° und 18,0° 0,61 an Auftrieb; gerechnet wandert die Ablösung von der Hinterkante allmählich nach vorn, und CL fällt um 0,04 je Grad.
- **NACA 0009** hat die größte Abweichung. Ein Abriss an der Vorderkante würde dazu passen; belegt ist er damit nicht. NACA 4415, das dickste Profil, liegt mit 19 % an zweiter Stelle, die Abweichung ist also keine reine Funktion der Dicke.

### Standard seit 27.12.2026: an Messungen angepasst (`TurbulentClosure::Measured`)

Entscheidung des Eigentümers: Maßstab der Konstanten sind Windkanalmessungen, nicht mehr XFOIL. Die veröffentlichten Konstanten bleiben als `TurbulentClosure::Published` (CLI `--published-closure`) für den Vergleich mit XFOIL. Alle übrigen Abschnitte dieser Seite (Vergleich mit XFOIL, Höchstauftrieb oben, Einfluss der Konstanten, Laminarprofil bei negativem Auftrieb, Mehrelement) sind mit den veröffentlichten Konstanten gerechnet.

**Form.** Die Konstante B der G-β-Beziehung wächst mit der Stärke des Nachlaufanteils im turbulenten Geschwindigkeitsprofil (Coles-Parameter Π):

$$B = 0{,}75\,(1 + 0{,}35\,w), \qquad w = 1 - \exp(-0{,}243\sqrt z - 0{,}15 z), \quad z = Re_\theta/425 - 1 \ (\ge 0)$$

- **Begründung**: B wirkt über Gleitgeschwindigkeit und Gleichgewichts-Schubspannung auf den äußeren Teil der Grenzschicht. Dessen Nachlaufanteil fehlt bei kleinem $Re_\theta$ und ist erst bei einigen Tausend voll ausgebildet. In kurzen Ablöseblasen ($Re_\theta$ einige Hundert) bleibt es also beim alten Wert, in der dicken Schicht vor der Hinterkante gilt B ≈ 1,0. Das erklärt, **wo** eine Änderung wirken darf; dass sie B betrifft und wie groß sie ist, ist **angepasst, nicht hergeleitet**.
- **Quelle von w**: Hasan, Larsson, Pirozzoli, Pecnik, arXiv 2307.02199, Gl. (5), nachgelesen (dort Π = 0,69·w, an DNS ohne Druckgradient angepasst; die Form geht laut diesem Aufsatz auf Cebeci und Smith 1974 zurück, dort nicht nachgelesen). Die Übertragung auf Strömung mit Druckanstieg ist eine Annahme.
- **Eine freie Konstante** (0,35), nur an der Gruppe `fit` gewählt. RMS-Abweichung des Höchstauftriebs bei 0,30 / 0,35 / 0,40: ohne NACA 0009 5,3 / 4,9 / 5,0 % (Mittel +1,8 / +0,2 / −1,6 %), mit ihm 7,1 / 6,5 / 6,1 %. NACA 0009 wurde wie bisher getrennt gesehen; mit ihm wäre die Wahl 0,40. Bei Re unter 5·10⁵ wurden 0,35 und 0,40 ebenfalls gerechnet, bevor 0,35 endgültig feststand (Widerstand des E387 10,0 gegen 10,9 %). Die zurückgehaltenen Profile wurden erst mit der fertigen Form gerechnet.
- **Wie fest die 0,35 steht** (Parabel durch die drei gerechneten Werte, ohne NACA 0009): bester Wert 0,37; lässt man je eine Messreihe weg, 0,35…0,38; ohne die beiden Reihen mit Messlücke am Maximum (TM 4074, Re = 3,9 und 11,9·10⁶) 0,36. Die Wahl hängt also nicht an einem Profil. **Nach Reynoldszahl geteilt ist sie ein Kompromiss**: 0,47 bei Re ≤ 1,5·10⁶ (über den gerechneten Bereich hinaus), 0,34 bei 2…4·10⁶, 0,32 ab 6·10⁶. Die Form gibt die Abhängigkeit von der Reynoldszahl nur ungefähr wieder.
- **Kein bloßer Ausgleich am Maximum**: der Winkel des Höchstauftriebs liegt an den zurückgehaltenen Profilen im Mittel 0,7° statt 3,2° zu hoch, und der Auftrieb davor wird mit besser. Ein Rest bleibt: in anliegender Strömung ist CL weiter im Mittel um 0,02 (`withheld`) bis 0,05 (`fit`) zu hoch; wo das Maximum trotzdem stimmt, ist die Ablösung entsprechend etwas zu stark.
- **Verworfen**: B überall größer (× 1,3 und 1,4: am Höchstauftrieb gleich gut, aber Widerstand des E387 8 → 27 %); B abhängig vom Formfaktor (Umschlag um H = 2,0, Breite 0,3, Zuwachs 0,4; nur dieser eine Satz gerechnet: RMS 7,3 %, zwei Konstanten mehr); eine geglättete Wurzel bei $Re_\theta$ = 425 (Konvergenz nicht besser).

`stall_fit`, 160 Panels; Mittel / RMS; „vorher“ = `Published`. ΔCL bei gleichem α im anliegenden Bereich (bis 2° vor dem gemessenen Maximum), ΔCD bei gleichem CL; Widerstandspolaren ohne Angabe von α gehen vollständig ein, also auch nahe am Höchstauftrieb:

| Gruppe | CL_max vorher | **CL_max jetzt** | ΔCL vorher | **jetzt** | ΔCD vorher | **jetzt** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `fit`, 34 Reihen, Re 0,7…12·10⁶ | +15,1 / 16,5 % | +1,5 / 6,5 % | 0,092 | 0,068 | −13,8 / 16,0 % | −13,3 / 15,2 % |
| **`withheld`**, 29 Reihen | +13,4 / 14,4 % | **−0,7 / 4,6 %** | 0,082 | **0,053** | −16,7 / 21,9 % | **−11,1 / 19,6 %** |
| – Re ≤ 1,5·10⁶ | +14,4 / 14,7 % | +1,0 / 1,8 % | 0,107 | 0,070 | −16,0 / 18,1 % | −13,6 / 14,5 % |
| – Re 2…4·10⁶ | +14,1 / 15,1 % | +0,3 / 3,5 % | 0,071 | 0,035 | −18,4 / 23,5 % | −12,4 / 17,9 % |
| – Re ab 5·10⁶ | +12,3 / 13,8 % | −2,3 / 6,1 % | 0,081 | 0,058 | −15,8 / 21,3 % | −10,0 / 21,1 % |
| E387 LTPT, Re 10⁵…4,6·10⁵ | +8,8 / 8,8 % | −0,1 / 1,6 % | 0,043 | 0,037 | −4,3 / 8,0 % | −2,7 / **10,0 %** |
| UIUC, Re 10⁵…5·10⁵ | – | – | 0,093 | 0,086 | −8,3 / 13,5 % | −7,1 / 13,9 % |
| UIUC mit 5/10° Klappe | – | – | 0,167 | 0,157 | −15,6 / 20,0 % | −15,2 / 19,7 % |
| NACA 0012, Re 6·10⁶ (Abbott, Ladson) | – | – | 0,051 | 0,036 | −8,3 / 9,3 % | −8,6 / 9,9 % |

Punkte, deren gemessener Auftrieb über dem gerechneten Maximum liegt, haben keinen Widerstandswert und fehlen in ΔCD (`withheld` 185 → 181 Punkte, `measured/` 717 → 711).

Je zurückgehaltenem Profil, CL_max (RMS über die Reynoldszahlen): 1410 19,0 → 6,5 %, 2412 11,3 → 3,0 %, 4415 17,7 → 3,3 %, 23015 12,8 → 3,5 %, GA(W)-1 12,3 → 6,0 %, NLF(1)-0215F 14,3 → 3,7 %, mit Klappe +10° 4,6 → 3,8 %, −10° +12,8 → −10,2 % (ein Punkt).

Bei Re = 6·10⁶ (`stall_set`, 160 / 240 Panels): NACA 0012 mit Umschlag 5 % und M = 0,15 −0,5 / −0,7 % (bei 17,0 / 16,75°, gemessen 17,1°), 2412 −2,6 / −2,6 %, 4412 +1,8 / +2,1 %, 4415 +2,7 / +3,0 %, 0009 +15 / +14 %. Das Maximum hängt also kaum noch von der Panelzahl ab.

**Was schlechter wird:**

- **E387, Re = 2·10⁵: ΔCD 9 → 17 %**, und **SG6043, Re 1,5…3·10⁵: ΔCD 8…9 → 13…16 %** (alle Re: 9,9 → 14,2 %). Punktweise (Re 2·10⁵; SG6043 auch 1,5·10⁵) bleibt der Widerstand in anliegender Strömung gleich oder wird etwas besser; die Verschlechterung sitzt in den letzten Grad vor dem Höchstauftrieb (E387 bei 8°: +26 → +65 %), wo die Rechnung zu früh ablöst. Der Höchstauftrieb selbst wird dort besser (E387 1,33 → 1,25, gemessen 1,23).
- **GA(W)-1 bei Re = 5,7 und 9,2·10⁶**: CL_max +5 → −8 %, ΔCL 0,06 → 0,08 und 0,01 → 0,11; bei 9,2·10⁶ auch ΔCD 31 → 40 %. Die Messwerte sind ohne die Kanalkorrektur von etwa 2 % angegeben.
- **NLF(1)-0215F mit −10° Klappe**: CL_max +12,8 → −10,2 %, ΔCL 0,034 → 0,053. **NLF(1)-0215F bei negativem Auftrieb** (Re = 4,5·10⁶, 160 Panels): Newton-Lösungen enden bei −11° statt −13°.
- **NACA 23012 bei Re = 6 und 9·10⁶** (Gruppe `fit`): CL_max +4 → −9 und −8 %. Beim 23015 wechselt nur das Vorzeichen (+7 → −7 %, +10 → −5 %). Ab 6·10⁶ rechnet der neue Standard also bei 23012, 23015 und GA(W)-1 zu wenig Höchstauftrieb, wo der alte zu viel gab.
- NACA 0012 (TN 1945) bei 3·10⁶: CL_max +0,9 → −5,9 %; TM 4074 mit Rauigkeit bei 4·10⁶ −7,7 % (vorher +12,5 %).
- Kleine Reynoldszahlen, einzelne Reihen: SD7062 ΔCL 0,012 → 0,031 (3·10⁵) und 0,017 → 0,028 (4·10⁵), mit Stolperband ΔCD 23 → 28 % (10⁵); SG6043 ΔCL 0,02…0,035 → 0,03…0,05 (3…5·10⁵).
- NACA 0012 bei 6·10⁶, frei: ΔCD 10,7 → 11,8 %.
- **Konvergenz**: Einzelpunkte ohne Rückfall (`forbid_fallback`, 21 Profile und Klappenprofile, Re 0,2 / 1 / 3 / 8·10⁶, −8…12°): 867 → 854 von 924, davon Klappen bei 2·10⁵ 98 → 90 von 121; Iterationen +8 %. Die Suche nach dem Höchstauftrieb braucht dagegen weniger Iterationen (`fit` 67000 → 32000, `withheld` 40000 → 31000). Laufzeiten sind auf einer stark belasteten Maschine nicht verlässlich gemessen; kein Hinweis auf eine Verlangsamung über die Iterationen hinaus.
- NACA 2412 mit 15° Klappe, Re = 10⁶: Klappenwirksamkeit bei 0° nur 0,70; nur für diesen Fall sind die Schranken in `tests/flap_verification.rs` gelockert (0,70 → 0,65; Auftriebssprung 0,08 → 0,16).

**Kleinster Auftrieb (negativer Abriss)**, nicht in der Anpassung verwendet (`cargo run --release --example min_lift`, Re = 6·10⁶, 160 Panels; Messwerte mit dem Auge aus den Diagrammen, etwa ±0,02):

| Profil | gemessen | `Published` | **`Measured`** |
| :--- | :---: | :---: | :---: |
| NACA 1410 | −1,20 | −1,68 | −1,40 |
| NACA 4412 | −0,79 | −1,48 | −1,29 |
| NACA 4415 | −0,87 | −1,55 (bis −20° kein Minimum) | −1,30 |
| NLF(1)-0215F | −0,49 | −0,81 | −0,71 |

Besser, aber **der Betrag bleibt um 17…63 % zu groß, auf der unsicheren Seite**; für Lasten im Rückenflug ist der gerechnete kleinste Auftrieb gewölbter Profile nicht brauchbar. Die Suche selbst findet mit dem neuen Standard in allen 44 geprüften Fällen (elf Profile, Re = 1, 3, 6 und 9·10⁶) ein Minimum, teils mit Rückfallpunkten; mit den veröffentlichten Konstanten in 36. Beim NLF(1)-0215F bei Re = 10⁶ liegt es schon bei −0,17 und −7,5° (vorher −0,53 bei −20°, ohne Minimum); eine Messung dazu fehlt.

**Nicht behoben**: der Auftrieb in anliegender Strömung beim NACA 0012 (+5…7 % bei 4…10°), der um 10…15 % zu kleine Widerstand bei hohen Reynoldszahlen, der plötzliche Abriss und NACA 0009.

**Mehrelement-Profile rechnen weiter mit den veröffentlichten Konstanten**, auch wenn `Measured` eingestellt ist. Mit der neuen Schließung sinkt beim NLR 7301 (240 Panels) der Überschuss bis 10° etwas (+0,09…+0,13 statt +0,10…+0,19), das Maximum liegt aber bei 2,95 und 10,1° statt 3,19 und 14,1° (`Published`: 3,26 bei 12,1°), bei 14,1° fehlen 0,41. Die Ursache ist nicht untersucht. Zwischen einem Einzelprofil und einem Mehrelement-Profil mit weit entfernten Elementen besteht damit ein Unterschied der Schließung.

### Empirische Schließung für den Höchstauftrieb (Option)

`TurbulentClosure::MaxLiftHighRe` (CLI `--max-lift-closure`), **nicht der Standard**: Konstante B der G-β-Beziehung mal 1,3 (0,975 statt 0,75). Angepasst an zwei Profile (NACA 0012 und 4412; von den Faktoren 1,2 / 1,3 / 1,4 der mit der kleinsten mittleren Abweichung), NACA 2412 und 4415 zurückgehalten. Eine Herleitung oder veröffentlichte Beziehung dafür gibt es nicht; es ist eine Anpassung an Messungen. A statt B zu ändern scheidet aus: das senkt den Widerstand in anliegender Strömung, der bei Re = 6·10⁶ schon unter der Messung liegt.

Höchstauftrieb bei Re = 6·10⁶, M = 0 (`stall_set published`, `stall_set max-lift`; „Standard“ in diesem Abschnitt = `Published`; gemessene Werte von 2412 und 4412 hier noch 1,66 und 1,67, richtig sind 1,67 und 1,64):

| Profil | gemessen | Standard 160 / 240 Panels | Option 160 / 240 Panels | Rolle |
| :--- | :---: | :---: | :---: | :--- |
| NACA 0012, Umschlag 5 % | 1,61 bei 17,1° | +8,2 / +10,0 % | −1,5 / −1,8 % (17,25 / 17,0°) | angepasst |
| NACA 4412 | 1,67 | +13,9 / +14,2 % | +2,3 / +2,4 % | angepasst |
| NACA 2412 | 1,66 | +10,6 / +11,8 % | +0,1 / 0,0 % | **zurückgehalten** |
| NACA 4415 | 1,57 | +19,2 / +19,3 % | +5,2 / +5,3 % | **zurückgehalten** |
| NACA 0009 (getrennt zu sehen) | 1,32 | +25,6 / +22,5 % | +17,0 / +15,0 % | nicht verwendet |

Beide Referenzen (`closure_reference`, 160 Panels; RMS, in Klammern der Mittelwert mit Vorzeichen; Messreihen im anliegenden Bereich):

| Vergleich | Größe | Standard | B × 1,2 | **B × 1,3 (Option)** | B × 1,4 | A × 1,1 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| NACA 0012, Re 6·10⁶, Stolperband | ΔCL | 0,070 | 0,058 | 0,052 | 0,045 | 0,056 |
| | ΔCD | 6,5 % (−5,2) | 6,8 % (−5,8) | 6,8 % (−5,9) | 6,6 % (−5,8) | 8,7 % (−8,3) |
| NACA 0012, Re 6·10⁶, freier Umschlag | ΔCL | 0,028 | 0,027 | 0,027 | 0,026 | 0,027 |
| | ΔCD | 10,7 % (−10,3) | 11,6 % (−11,2) | 12,0 % (−11,6) | 12,4 % (−12,0) | 14,0 % (−13,7) |
| E387 LTPT, Re 10⁵…4,6·10⁵ | ΔCL | 0,043 | 0,033 | 0,055 | 0,097 | 0,029 |
| | ΔCD | 8,0 % (−4,3) | 18,6 % (+7,6) | **27,3 % (+14,4)** | 38,7 % (+23,3) | 14,5 % (+4,4) |
| UIUC, Re 10⁵…5·10⁵ | ΔCL | 0,093 | 0,085 | 0,106 | 0,115 | 0,085 |
| | ΔCD | 13,5 % (−8,3) | 14,2 % (−5,0) | 19,2 % (−2,9) | 23,5 % (−1,3) | 15,1 % (−5,1) |
| XFOIL, Re 10⁶, \|α\| ≤ 8° | ΔCL / ΔCD | 0,007 / 1,6 % | 0,010 / 2,6 % | 0,012 / 3,1 % | 0,015 / 3,7 % | 0,011 / 4,0 % |
| XFOIL, Re 10⁶, 10…16° | ΔCL | 0,041 | 0,126 | **0,175** | 0,225 | 0,144 |

- **Gestützt**: Bei Re = 6·10⁶ trifft die Option den Höchstauftrieb der vier Profile auf 2,3 % im Mittel und 5,3 % im Einzelnen, auch bei den zurückgehaltenen, unabhängig von der Panelzahl. Der Widerstand in anliegender Strömung ändert sich dort um etwa 1 %. Der Auftrieb sinkt aber schon vor dem Maximum: NACA 4412 bei 12° von 1,667 auf 1,552; ob das richtig ist, lässt sich nur am NACA 0012 prüfen, für die anderen Profile fehlt die gemessene Kurve.
- **Nicht gestützt: eine Änderung des Standards.** Bei Re unter 5·10⁵ verschlechtert dieselbe Konstante den gemessenen Widerstand deutlich, und XFOIL widerspricht ihr bei Re = 10⁶ nahe dem Abriss um 0,17 in CL. Eine Konstante passt nicht für beide Bereiche; für eine Abhängigkeit von der Reynoldszahl fehlen Messungen zwischen 5·10⁵ und 6·10⁶.
- **Nicht für Klappenprofile**: NLR 7301 mit Klappe (240 Panels) erreicht damit höchstens CL 2,98 bei 10,1° (Messung 3,19 bei 14,1°, Standard 3,26 bei 12,1°); in anliegender Strömung (0…6°) ändert sich fast nichts (−0,01…−0,02 von +0,10…+0,13).
- Der plötzliche Abriss fehlt weiterhin. Drei der vier Höchstwerte sind aus Diagrammen abgelesen und nicht am Bericht nachgeprüft; damit steht und fällt die Anpassung.
- **Beim NACA 0012 ist der Treffer zum Teil ein Ausgleich zweier Fehler**: bei M = 0,15 wie im Windkanal liegt CL mit der Option in anliegender Strömung weiter um 5–7 % über der Messung (4…10°), nähert sich ihr aber zum Maximum hin (+4 % bei 14,2°, +1,3 % bei 17,1°; Höchstwert 1,636, +1,6 %, Standard 1,802, +11,9 %). Die Option korrigiert also die Ablösung, nicht den Auftriebsanstieg.

### Suche nach dem Höchstauftrieb

`find_max_lift` geht ab 5° in 1°-Schritten vor, bis der Auftrieb fällt, halbiert die Schritte um den besten Punkt bis 0,25° und hört auf (`MaxLiftSearch::minimum()` sucht den kleinsten Auftrieb). In neun Fällen (NACA 0009 bis 23012, Re = 5·10⁵…6·10⁶) fand sie das Maximum der Polare in 0,25°-Schritten auf 10⁻⁴ genau, mit 5–49 % weniger Iterationen als eine Polare bis 20° in 1°-Schritten (kleiner Gewinn, wo das Maximum nahe 20° liegt oder ein teurer Punkt davor; großer Gewinn, wo hinter dem Maximum teure Punkte liegen: NACA 0009 bei Re = 10⁶ 171 gegen 18567 Iterationen). 2°- und 4°-Schritte brauchten meist mehr Iterationen. Der Status unterscheidet ein Maximum (`Found`) vom Ende der Lösungen (`NoSolutionBeyond`) und vom Ende des Bereichs.

## Laminarprofil bei negativem Auftrieb

NLF(1)-0215F von +8 bis −14°, aufrecht und gespiegelt (`cargo run --release --example nlf_inverted`). Kleinster Auftrieb der Suche; „streng“: nur Lösungen der verlangten Gleichungen (`forbid_fallback`).

| Re | Panels | streng | alle Newton-Lösungen | Winkel `modified-discretization` | Winkel `modified-closure` | `hybrid` |
| :---: | :---: | :--- | :--- | :--- | :--- | :--- |
| 4,5·10⁶ | 160 | endet: +0,02 bei −5,5° | −0,712 bei −12,75° | −3, −6, −7° | – | −14° |
| 4,5·10⁶ | 240 | −0,782 bei −14,25° | −0,782 bei −14,25° | – | – | – |
| 4,5·10⁶ | 320 | −0,910 bei −15,25° | −0,910 bei −15,25° | – | −14° | – |
| 8·10⁶ | 160 | endet: +0,30 bei −3,25° | −0,798 bei −12,75°, aufrecht als Ende der Lösungen gemeldet, gespiegelt als Maximum (vorher Ende: +0,18 bei −4,25°) | −4, −6…−9° | −13° | −5° (vorher −5…−9°) |
| 8·10⁶ | 240 | endet: −0,12 bei −6,75° | −1,133 bei −17,5° | −4, −8, −9° | −7° | – |
| 8·10⁶ | 320 | endet: −0,46 bei −9,75° | −1,230 bei −18,75° | −10, −11° | – | – |

**Neue Stufe `upwind-energy`** ([Newton-Kopplung](newton_coupling.md), Nachtrag 12): Bei Re = 8·10⁶ mit 160 Panels liegen die Punkte bei −4 und −6…−9° innerhalb 0,0012 in CL auf der Kurve, die das eigentliche Schema mit 320 Panels ohne diese Stufe liefert (vorher `hybrid`, um 0,11 daneben), CD innerhalb 2 %. Die Tabelle zeigt zugleich, dass die strenge Suche (`forbid_fallback`) unverändert früh endet.

- **Ablösung als Ursache des frühen Endes: ausgeschlossen.** An allen Punkten, an denen die strenge Suche endet, liegt die Strömung bis zur Hinterkante an ($x_{sep}$ = 1,0). Ablösung setzt erst bei −13…−14° (Re = 4,5·10⁶) ein.
- **Gestützt: Newton scheitert am vollen Wert der Umschlag-Schubspannung** in der kurzen Vorderkantenblase der Unterseite (Umschlag bei x = 0,006…0,012, siehe [Newton-Kopplung](newton_coupling.md), Nachtrag 6). Mit dem halben Wert gibt es dort meist eine Lösung, die auf dem Verlauf der Nachbarpunkte liegt; nur bei Re = 8·10⁶ und 160 Panels fehlte sie an fünf Winkeln (mit der neuen Stufe noch an einem), und bei Re = 4,5·10⁶ und −14° an einem. Welche Winkel scheitern, wechselt mit Panelzahl und Re.
- **Ein Abbruchkriterium des aufrufenden Programms, das solche Punkte verwirft, macht daraus ein scheinbares Ende der Auftriebskurve.** Beide Ursachen wirken zusammen. Das Kriterium von MULABIT selbst wurde nicht nachgerechnet; seine Werte (Betrag 0,26…0,46) liegen in der Größenordnung der strengen Suche.
- `hybrid`-Punkte liegen um 0,11 neben der Kurve; sie dürfen nicht in die Suche eingehen. Auch ein Punkt mit veränderter Schließung kann daneben liegen: bei Re = 4,5·10⁶ mit 320 Panels hat er bei −14° (−0,724) Auftrieb verloren, die verlangten Gleichungen gehen bei −15° bis −0,907 weiter. Die Suche hört deshalb an einem solchen Punkt allein nicht auf und wertet ihn nicht als Beleg für ein Maximum.
- Aufrecht und gespiegelt stimmen auf 2·10⁻⁵ in CL überein. Ausnahme Re = 8·10⁶, 160 Panels, −13°: dort führen Rundungsunterschiede in verschiedene Stufen der Kaskade (CL 0,14 auseinander; vor der neuen Stufe auch −10 und −11°, bis 0,30).
- Der gefundene kleinste Auftrieb selbst ist netzabhängig (Re = 4,5·10⁶: −0,71 / −0,78 / −0,91 mit 160 / 240 / 320 Panels) und nicht mit einer Messung verglichen (Daten liegen nicht im Repository).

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

### Konturen und Panelierung

`cargo run --release --example paneling_study` (reibungsfrei), `--example check_contours DATEI…` (Konturfehler).

**Stumpfe Hinterkante in der geschlossenen Kontur (behobener Fehler).** Die Dateien des GA(W)-1 und des 30P30N führen die Klappenkontur über die stumpfe Hinterkante (Höhe 0,0073 und 0,0059 Tiefen) geschlossen herum. Bisher galt die Hinterkantenfläche als umströmte Oberfläche: Kutta-Bedingung nur an einer Ecke, die Strömung lief um die andere herum. Die unabhängige Rechnung mit `tools/hess_smith.py` hatte denselben Fehler, weil sie dieselben Punkte benutzt, und bestätigte deshalb den falschen Wert. `MultiAirfoil::from_contours` öffnet solche Konturen jetzt; scharfe Hinterkanten bleiben, wie sie sind.

| CL reibungsfrei, α = 0° | geschlossen (bisher) | geöffnet | unabhängig, geöffnet | Klappe hinten zugespitzt: rustfoil / unabhängig |
| :--- | :---: | :---: | :---: | :---: |
| GA(W)-1, Klappe 20° | 1,38 | 2,13 | 2,06 | 2,10 / 2,08 |
| 30P30N | 1,81…2,30 | 2,77 | 2,63 | 2,73 / 2,68 |
| NLR 7301 (scharf) | 1,82 | 1,82 | 1,81 | – |

(Unabhängiges Verfahren auf 1400 bzw. 1000 rustfoil-Panels.) Bei der zugespitzten Klappe stimmen beide Verfahren auf 1,2 und 1,9 % überein; der Rest bis 5 % bei offener Hinterkante gehört zur Behandlung der Hinterkante, die beide verschieden lösen.

**Panelierung nach örtlichen Kriterien** (`MultiAirfoil::repanel_adapted`, `PanelCriteria`): Panellänge höchstens 6° Drehung der Kontur, 0,02 Elementtiefen, die Hälfte des Abstands zum Nachbarelement, an Ecken 0,002, an der Hinterkante 0,006, Wachstum höchstens 0,15 je Länge; ein gemeinsamer Faktor stellt die verlangte Panelzahl ein. Ecken bleiben Knoten, und die Splines enden dort (bisher schwang ein Spline über die Ecke, und die Ecke wurde abgeschnitten). `repanel_to_accuracy` erhöht die Panelzahl, bis sich CL jedes Elements um höchstens die Toleranz ändert. Vergleich mit gleicher Panelzahl: bisherige Verteilung, verdichtet an Vorder- und Hinterkante („Kanten“), gegen „Kriterien“; ΔCp ist die Abweichung an den Punkten der Datei von 1400 Panels nach Kriterien (Median / 95 %), die der neuen Verteilung also eher schmeichelt:

| Fall | Panels | CL Kanten | CL Kriterien | ΔCp Kanten | ΔCp Kriterien |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Williams A, 0° (exakt 3,739) | 220 | 3,726 | 3,732 | 0,006 / 0,09 | 0,004 / 0,09 |
| | 658 | 3,736 | 3,736 | 0,001 / 0,02 | 0,001 / 0,02 |
| Williams B, 0° (exakt 2,029) | 218 | 2,020 | 2,024 | 0,003 / 0,03 | 0,002 / 0,02 |
| NLR 7301, 6° | 302 | 2,655 | 2,658 | 0,003 / 0,02 | 0,001 / 0,01 |
| | 1214 | 2,659 | 2,660 | 0,000 / 0,00 | 0,000 / 0,00 |
| GA(W)-1, 0° | 300 | 2,120 | 2,125 | 0,004 / 0,08 | 0,002 / 0,02 |
| | 1200 | 2,127 | 2,128 | 0,000 / 0,01 | 0,000 / 0,00 |
| 30P30N, 0° | 220 | 2,759 | 2,748 | 0,033 / 0,23 | 0,014 / 0,18 |
| | 312 | 2,762 | 2,759 | 0,029 / 0,17 | 0,008 / 0,09 |
| | 614 | 2,702 | 2,766 | 0,028 / 0,09 | 0,003 / 0,03 |
| | 1232 | 2,752 | 2,769 | 0,026 / 0,06 | 0,000 / 0,01 |
| NLF mit offener Aussparung, ohne Klappe | 144 | 0,267 | 0,263 | 0,007 / 0,34 | 0,003 / 0,03 |
| | 864 | 0,258 | 0,265 | 0,003 / 0,08 | 0,000 / 0,00 |

Ohne Ecken ist der Gewinn klein. Mit Ecken läuft CL mit der bisherigen Verteilung bis 1230 Panels nicht zusammen, mit den Kriterien steigt es gleichmäßig (30P30N 0,4 % unter dem Endwert bei 312 Panels). An einer scharfen, konvexen Ecke bleibt der reibungsfreie Druck selbst unbestimmt (Geschwindigkeit unendlich).

**Kleine Änderungen der Kontur** wirken reibungsfrei kaum: Änderungen von 0,0001 Tiefen streuen CL der sieben Benchmark-Fälle bei 10 und 20° Klappe um höchstens 0,002. Ecken mit 0,0005…0,01 Tiefen gerundet (`with_rounded_corners`): 30P30N 2,765…2,772 statt 2,767. Aussparung geschlossen (Anlegepunkt 0,3 / 0,5 / 0,7): 2,765 / 2,764 / 2,762. Die Empfindlichkeit im Benchmark entsteht also erst in der Kopplung.

**Blechenden der konstruierten Fowler-Klappen**: Ober- und Unterseite der Hauptflügel in `tests/data/multi/flaps/` fallen am Ende zusammen (Dicke unter 0,0001 Tiefen auf den letzten 0,5…5 % der Tiefe) und kreuzen sich bei den offenen Aussparungen mehrfach. `Airfoil::with_thick_trailing_edge(0.002)` stellt eine Mindestdicke her; CL reibungsfrei steigt dadurch um 0,01. Der Benchmark rechnet weiter mit den ursprünglichen Konturen, die reparierten mit `lip=0.002`.

### Viskos (experimentell)

Konvergenz und Plausibilität, Re = 10⁶, Ncrit = 9 (Vergleich mit Messungen weiter unten).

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

Bei α = −4° liegt CL viskos um 0,025 über dem reibungsfreien Wert (`cargo run --release --features study --example wake_study`):

- **Kein Diskretisierungsfehler**: 0,0247 / 0,0248 / 0,0248 / 0,0251 mit 160 / 240 / 320 / 480 Panels. **Kein Einfluss der Nachlauflänge**: 0,0247…0,0249 mit 0,5 / 1 / 2 / 4 Tiefen. Bei 5° Klappe (α = 0°) 0,0136…0,0140 über die Panelzahl und 0,0131…0,0139 mit 0,5 bis 1,5 Tiefen Nachlauf. Mit 2 Tiefen gibt es dort nur eine Lösung mit veränderter Schließung (0,0088, nicht vergleichbar) oder keine, mit 3 und 4 Tiefen keine; die Unabhängigkeit ist für 5° also nur bis 1,5 Tiefen gezeigt.
- **Mechanismus nur zum Teil belegt.** Der Auftrieb eines Einzelprofils steigt durch Reibung, wenn seine Grenzschicht an der Hinterkante unten dicker ist als oben. Beim Einzelprofil NACA 2412 geschieht dasselbe (α = −2°: reibungsfrei 0,019, viskos +0,010; δ* unten um 0,002 dicker). Das Vorzeichen der Änderung an der Klappe folgt in 16 von 18 Rechnungen dem Unterschied der Verdrängungsdicken; die zwei Ausnahmen liegen nahe null. Der Überschuss bei 10° Klappe und α = −4° sitzt aber **am Hauptflügel** (+0,0243 von +0,0248), dessen Verdrängungsdicken oben und unten dort gleich sind (Unterschied −0,0001); auch bei −6° und −2° steigt sein Auftrieb, obwohl oben die dickere Schicht liegt. Dort erklärt die eigene Hinterkante die Änderung nicht; eine Wirkung der Klappe und der Verdrängung im Spalt liegt nahe, ist aber nicht untersucht. „Viskos über reibungsfrei“ ist bei kleinem Auftrieb also kein Kennzeichen eines Fehlers.

### Konvergenz von Klappenprofilen

`cargo run --release --example flap_benchmark [full | changes | quick]`: NACA 2412 und NLF(1)-0215F mit NACA 0012-Klappe, drei konstruierte Fowler-Klappen und eine davon mit offener Aussparung (`tests/data/multi/flaps/`). α = −4, 0, 4, 8° als Polare, höchstens 3000 Iterationen je Punkt. Angegeben sind konvergierte Punkte + Punkte mit veränderter Schließung, in der Spalte je Winkel beide zusammen.

`full` (5, 10, 20, 30, 40°; Re = 1 / 2,5 / 4,5 / 9·10⁶; 240 und 320 Panels; je Profil 160 Punkte):

| Profil | vorher | jetzt | jetzt je Winkel 5 / 10 / 20 / 30 / 40° (von 32) |
| :--- | :---: | :---: | :---: |
| NACA 2412 + 0012-Klappe | 93 + 1 | 101 + 0 | 32 / 32 / 25 / 12 / 0 |
| NLF + 0012-Klappe | 91 + 12 | 110 + 9 | 31 / 32 / 31 / 21 / 4 |
| NLF, Fowler 25 % | 38 + 11 | 85 + 14 | 24 / 24 / 20 / 26 / 5 |
| NLF, Fowler 30 % | 5 + 3 | 20 + 2 | 8 / 8 / 6 / 0 / 0 |
| NACA 4415, Fowler 30 % | 6 + 0 | 48 + 2 | 14 / 22 / 13 / 1 / 0 |
| NLF, Fowler 25 %, offene Aussparung | 0 | 1 + 0 | 0 / 1 / 0 / 0 / 0 |
| **alle (960)** | **27,1 %** | **40,8 %** | |

`changes` (10, 20, 30°; Re = 2,5 und 4,5·10⁶; 240 Panels; Entwurfskontur und drei glatte Konturänderungen von höchstens 0,0001 Tiefen): 145 + 25 → 260 + 28 von 576 Punkten (29,5 → 50,0 %). Von 144 Betriebspunkten konvergieren alle vier Konturen bei 55 (vorher 28), keine bei 71 (98), nur ein Teil bei 18 (18). **Die Empfindlichkeit gegen kleine Konturänderungen besteht also weiter.** Wo alle konvergieren, streut CL im Median um 0,002, in 7 von 55 Fällen um mehr als 0,02 (verschiedene Lösungsäste oder Umschlagorte).

Offene Aussparung mit `with_closed_cove(0.5)` geschlossen: 58 + 13 von 96 Punkten statt 0 (`changes`). GA(W)-1 mit Fowler-Klappe (10, 20, 30°) und 30P30N konvergieren auch damit nicht (α = 0, 4, 8°, 240 Panels, Anlegepunkt 0,3 / 0,5 / 0,7).

240 gegen 320 Panels (155 Punkte, die mit beiden konvergieren): Unterschied in CL im Median 0,0015, bei 24 Punkten über 0,02, bei 14 über 0,05, größter Wert 0,61 (NACA 2412 + 0012-Klappe, 30°, α = −4°: verschiedene Lösungsäste). 18 der 24 Fälle liegen bei 30° Klappe. Konvergenz allein heißt also nicht, dass der Wert netzunabhängig ist.

Von den 568 Punkten ohne Lösung scheitern 399 in allen Stufen der Kaskade; 169 erreichen vorher die Grenze von 3000 Iterationen (bisher 15), ihre letzten Stufen sind also nicht geprüft. Der Preis: im Mittel 1262 statt 490 Iterationen je Punkt.

Die Tabellen entstanden, bevor die Fortsetzung von α = 0 vor die Märsche gestellt wurde (Nachtrag 11 in [Newton-Kopplung](newton_coupling.md)). `changes` wurde danach vollständig wiederholt, `full` nur in 48 Punkten (320 Panels, 5 und 20°, Re = 10⁶ und 9·10⁶, nur Fälle ohne Lösung bei α = 0, wo die Reihenfolge wirken kann): alle Beiwerte gleich (fünf Nachkommastellen in CL); die Iterationszahl weicht bei 54 von 576 und 13 von 48 Punkten ab.

**Panelierung nach Kriterien im Benchmark, Stand vor der Pseudozeit** (Ergebnis danach am Ende dieses Abschnitts; `mesh`: 10 und 20° Klappe, Re = 2,5·10⁶, α = −4…8°, 160 / 240 / 320 / 400 Panels je Tiefe, höchstens 600 Iterationen je Punkt; gleiche Panelzahl in beiden Verteilungen; gezählt sind nur Lösungen der vollen Gleichungen):

| Profil | konvergiert Kanten → Kriterien (von 32) | mit allen vier Panelzahlen (von 8 Betriebspunkten) |
| :--- | :---: | :---: |
| NACA 2412 + 0012-Klappe | 28 → 31 | 4 → 7 |
| NLF + 0012-Klappe | 30 → 32 | 6 → 8 |
| NLF, Fowler 25 % | 16 → 18 | 2 → 2 |
| NLF, Fowler 25 %, Aussparung geschlossen | 19 → 19 | 2 → 2 |
| NACA 4415, Fowler 30 % | 9 → 5 | 1 → 1 |
| **zusammen** | **102 → 105 von 160** | **15 → 20 von 40** |

An den 13 Betriebspunkten, die mit beiden Verteilungen und allen Panelzahlen konvergieren, sinkt die Streuung von CL über die Panelzahl im Median von 0,0026 auf 0,0012 (Mittel 0,0045 auf 0,0016). Iterationen 43 100 gegen 43 800; Rechenzeit 683 gegen 995 s, auf einem stark belasteten Rechner nacheinander gemessen und deshalb nur ein Anhalt.

Dasselbe für die Konturänderungen (`changes`, 240 Panels, höchstens 600 Iterationen; NACA 2412 + 0012-Klappe, NLF Fowler 25 %, NACA 4415 Fowler 30 %; je Winkel 96 Punkte, 24 Betriebspunkte):

| Klappe | konvergiert Kanten → Kriterien | alle vier Konturen | nur ein Teil der Konturen |
| :---: | :---: | :---: | :---: |
| 10° | 68 → 67 | 14 → 15 | 5 → 4 |
| 20° | 49 → 58 | 10 → 14 | 3 → 1 |
| 30° | 36 → 9 | 7 → 0 | 3 → 5 |
| **alle** | **153 → 134 von 288** | **31 → 29 von 72** | **11 → 10** |

Wo alle vier Konturen mit beiden Verteilungen konvergieren (21 Betriebspunkte), sinkt die mittlere Streuung von CL von 0,0053 auf 0,0013, und kein Fall liegt mehr über 0,02 (bisher zwei). Bei 30° Klappe war die neue Verteilung in diesem Stand deutlich schlechter; mit der Pseudozeit ist das nicht mehr so (siehe unten). Nicht gerechnet: `full`, höhere Grenzen des Aufwands, die übrigen Profile mit `changes`.

**Abgelöste Klappen** (`high`: 30 und 40° Klappe, Re = 2,5·10⁶, α = −4…8°, 240 und 320 Panels, höchstens 1500 Iterationen je Punkt; vorher → mit Pseudozeit und längerem Nachlauf der Klappe, Nachtrag 14 in [Newton-Kopplung](newton_coupling.md); nur Lösungen der vollen Gleichungen, je Winkel von 8):

| Profil | Kanten 30° | Kanten 40° | Kriterien 30° | Kriterien 40° |
| :--- | :---: | :---: | :---: | :---: |
| NACA 2412 + 0012-Klappe | 0 → 8 | 0 → 5 | 0 → 8 | 0 → 0 |
| NLF + 0012-Klappe | 8 → 8 | 0 → 7 | 7 → 8 | 0 → 6 |
| NLF, Fowler 25 % | 6 → 5 | 0 → 7 | 2 → 6 | 0 → 7 |
| **zusammen (von 48)** | | **14 → 40** | | **9 → 35** |

NLF und NACA 4415 mit 30-%-Fowler-Klappe lösen hier weiterhin keinen Punkt (0 von je 16; mit einem Zwischenstand der Pseudozeit geprüft). Die Iterationen sinken von 51 400 auf 23 500 (Kanten) und von 53 500 auf 26 800 (Kriterien), weil gelöste Punkte nicht mehr die ganze Kaskade durchlaufen. Mit dem längeren Nachlauf allein (Untergrenze von H noch 1,01) sind es 15 statt 14 Punkte (Kanten).

Prüfung der gewonnenen Lösungen: 240 gegen 320 Panels Unterschied in CL im Median 0,0013, höchstens 0,005 (Kanten, 11 Betriebspunkte); CL steigt gleichmäßig mit α; verschiedene Wege (Startmarsch, begrenzter Marsch, Nachbarpunkt) führen meist auf dieselbe Lösung; Newton von der Lösung aus bleibt dort (Modultest). Die Klappe ist dabei ganz abgelöst (NACA 2412 + 0012-Klappe, 30°, α = 0°: CL 1,54, CD 0,073; bei 20° anliegend 1,54). Messungen dazu gibt es nicht. Grenzschichtgleichungen in ganz abgelöster Strömung sind eine Näherung; Netzunabhängigkeit belegt die Lösung der Gleichungen, nicht die Güte der Werte.

Gegenprobe außerhalb der zum Einstellen benutzten Punkte (`changes`, 10…30°, Re = 2,5 und 4,5·10⁶, drei Profile, Kanten, 288 Punkte): 209 → 232, kein Punkt verloren, Iterationen 137 800 → 105 800. An den 209 gemeinsamen Punkten ändert sich CL im Median um 0,0001, an 8 Punkten um mehr als 0,02 und bis 0,18: alle NACA 2412 + 0012-Klappe, 30°, Re = 4,5·10⁶, wo schon vorher jede Konturänderung eine andere Lösung gab (CL 1,02 bis 1,24 bei −4°). Bei kleinen Klappenwinkeln (`mesh`, 10 und 20°, vier Profile, Kanten, 128 Punkte) bringt es nichts: 93 → 89, bei NACA 4415 mit 30-%-Fowler-Klappe 16 → 12 von 32 (fünf Punkte verloren, einer gewonnen; drei davon sind eine Polare mit 160 Panels, deren Start bei α = 0° jetzt scheitert).

**Beide Verteilungen mit Pseudozeit** (`changes`, 240 Panels, höchstens 1500 Iterationen; NACA 2412 + 0012-Klappe, NLF + 0012-Klappe, NLF Fowler 25 %; vier Konturen je Betriebspunkt, die sich um höchstens 0,0001 Tiefen unterscheiden):

| Klappe | konvergiert Kanten → Kriterien (von 96) | alle vier Konturen (von 24) | nur ein Teil der Konturen | mittlere Streuung von CL über die Konturen |
| :---: | :---: | :---: | :---: | :---: |
| 10° | 82 → 88 | 19 → 22 | 2 → 0 | 0,0016 → 0,0015 |
| 20° | 72 → 88 | 16 → 22 | 3 → 0 | 0,0060 → 0,0011 |
| 30° | 78 → 89 | 19 → 20 | 2 → 3 | 0,0278 → 0,0039 |
| **alle** | **232 → 265 von 288** | **54 → 64 von 72** | **7 → 3** | **0,0120 → 0,0022** |

(Streuung an den 52 Betriebspunkten, die mit beiden Verteilungen für alle vier Konturen konvergieren.) 41 Punkte gewonnen, 8 verloren, Iterationen 105 800 → 57 100. An diesen Profilen verschwindet die Abhängigkeit von kleinen Konturänderungen also weitgehend. Dagegen sprechen drei Befunde, deshalb bleibt `repanel_for_coupling` der Standard:

- 40° Klappe (`high`): 13 statt 19 von 24 Punkten.
- NACA 4415, Fowler 30 % (`mesh`, 10 und 20°): 10 statt 12 von 32.
- NLR 7301, der einzige gemessene Fall mit viskoser Polare (240 Panels je Tiefe): bis 11,1° ändert sich CL um höchstens 0,02, aber zwischen 12,1 und 13,1° springt die Lösung von 3,15 auf 3,45 (Kanten 3,26 und 3,25, gemessen 3,06 und 3,14), offenbar auf einen anderen Lösungsast. Der Auftrieb liegt danach 0,3 über der Messung; nicht weiter untersucht.

### Gegen Windkanalmessungen

`cargo run --release --example multi_measured`; Daten in `tests/data/multi/measured/` (digitalisiert, CL ±0,03…0,05, Cp ±0,05), Bezug eingefahrene Tiefe. Je Punkt höchstens 3000 Iterationen; was mehr braucht, zählt als nicht konvergiert.

| Fall | konvergierte Winkel (160 / 240 / 320 Panels) | Ergebnis |
| :--- | :---: | :--- |
| NLR 7301, Klappe 20°, Re = 2,51·10⁶ | 11 / 17 / 17 von 17 | siehe unten (Tabelle vor der Verlängerung des Nachlaufs, Nachtrag 14; danach mit 240 Panels bis 12,1° auf 0,001 gleich, 13,1° 3,247 statt 3,228, 15,1° 3,017 statt 3,130, 16,1° 3,057 statt 3,114); mit 160 Panels erreichen 1, 2, 3° und 14…16° die Aufwandsgrenze (vor den quasi-simultanen Märschen gaben 1, 2, 3° eine Lösung mit veränderter Schließung) |
| GA(W)-1, Fowler-Klappe 20°, Re = 2,2·10⁶ | 0 / 0 / 0 von 6 | keine viskose Lösung (die Zahlen stammen aus der Zeit vor der Korrektur der Hinterkante, danach nur eine Auswahl geprüft, siehe unten) |
| 30P30N, Re = 9·10⁶ | 0 / 0 / 0 von 21 | keine viskose Lösung |

**NLR 7301** (240 Panels):

| α | CL gemessen | CL viskos | ΔCL | CL reibungsfrei | CM gemessen | CM viskos (c/4) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0° | 1,636 | 1,738 | +0,10 | 1,858 | −0,458 | −0,485 |
| 4° | 2,167 | 2,289 | +0,12 | 2,450 | −0,471 | −0,499 |
| 6° | 2,414 | 2,544 | +0,13 | 2,746 | −0,472 | −0,498 |
| 10,1° | 2,875 | 3,061 | +0,19 | 3,359 | −0,463 | −0,489 |
| 12,1° | 3,063 | 3,255 | +0,19 | 3,661 | −0,450 | −0,468 |
| 14,1° | 3,193 | 3,204 | +0,01 | 3,966 | −0,427 | −0,393 |
| 15,1° | 2,029 | 3,130 | +1,10 | 4,120 | −0,521 | −0,364 |

Der gerechnete Auftrieb liegt um 0,10…0,20 (5–7 %) über der Messung, also deutlich über der Ablesegenauigkeit; er unterscheidet sich zwischen 160, 240 und 320 Panels um höchstens 0,05 (bis 12,1°). Das Maximum liegt bei 3,26 (240 und 320 Panels; 160: 3,21) gegen 3,19, den plötzlichen Abriss zwischen 14,1° und 15,1° gibt die Rechnung nicht wieder. CD bei 6° (nur zur Information): 0,0221 / 0,0235 / 0,0218 gegen 0,0229.

Cp gerechnet − gemessen (Median des Betrags, viskos / reibungsfrei):

| α | Hauptflügel oben | Hauptflügel unten | Klappe oben | Klappe unten |
| :---: | :---: | :---: | :---: | :---: |
| 6,0° | 0,07 / 0,06 | 0,08 / 0,11 | 0,02 / 0,09 | 0,03 / 0,06 |
| 13,1° | 0,14 / 0,44 | 0,06 / 0,15 | 0,09 / 0,27 | 0,03 / 0,05 |

Die Klappe stimmt bei 6° innerhalb der Ablesegenauigkeit, der Überschuss sitzt am Hauptflügel. Der Umschlag am Hauptflügel oben liegt bei x = 0,037 (gemessen 0,027…0,040), unten bei 0,696 (0,635…0,675), an der Klappe bei 1,105 (1,063…1,081). Momentenbezug: ΔCM bleibt zwischen −0,023 und −0,030, während CL von 1,6 auf 3,0 steigt (0 bis 11,1°); ein um Δx verschobener Bezugspunkt ergäbe eine Änderung um Δx·ΔCL. Die Annahme c/4 ist damit auf etwa 1 % der Tiefe gestützt, aber nicht belegt. Ob die fehlenden konfluenten Grenzschichten den Überschuss verursachen, zeigen diese Zahlen nicht; ein Überschuss ähnlicher Größe besteht auch beim NACA 0012 ohne Klappe.

**GA(W)-1**: Der frühere Widerspruch (Messung 0,4 über dem reibungsfreien Auftrieb der Datei) war ein Fehler der Rechnung, nicht der Daten: die stumpfe Hinterkante der Klappe wurde als Oberfläche umströmt (siehe [Konturen und Panelierung](#konturen-und-panelierung)). Jetzt ist CL reibungsfrei (M = 0) 2,13 bei 0° und 3,49 bei 10°, gemessen 1,80 und 2,98 (85 %), aus den Drücken 1,95 und 3,18. Die Klappenstellung der Datei stimmt mit dem Bericht überein: Koordinaten (Fig. 1 und 2 stichprobenweise) und Drehpunkt für 20° (Fig. 3: x = 0,920, z = −0,049, eingefahren 0,730, −0,040; Drehung aus der eingefahrenen Lage). Die Zuordnung der abgelesenen Polare zu 20° stützen die Normalkraftbeiwerte in Fig. 31 (1,63 + 0,32 bei 0°). Viskos (freier Umschlag statt des Stolperbands der Messung, α = 0, 4, 8°, 240 und 320 Panels, höchstens 800 Iterationen je Punkt) konvergieren 2 von 24 Rechnungen, beide bei 0° mit 320 Panels und geschlossener Aussparung: CL 2,00 (Panels nach Kriterien) und 1,95 (Kanten) gegen 1,80 und 1,95 der Messung. Das sind die ersten viskosen Lösungen des Falls, aber keine Validierung: mit 240 Panels gibt es keine, und die beiden Werte unterscheiden sich um 0,05. Mit der Pseudozeit (0 und 8°, höchstens 1500 Iterationen) konvergiert nur noch der erste der beiden (CL 2,00).

**30P30N**: Der reibungsfreie Auftrieb ist nach der Korrektur der Klappenhinterkante und mit der Panelierung nach Kriterien netzunabhängig (2,77 bei 0°, M = 0; früher 2,30 / 1,99 / 1,81 mit 160 / 240 / 320 Panels und 2,13 mit dem unabhängigen Verfahren, alle mit der falsch umströmten Hinterkante). Die viskose Rechnung konvergiert trotzdem an keinem geprüften Punkt (0 von 24; α = 0, 4, 8°, 240 und 320 Panels, beide Panelierungen, Aussparungen offen und geschlossen, höchstens 800 Iterationen). Auch mit der Pseudozeit keiner (0 von 12; 0 und 8°, höchstens 1500 Iterationen).
