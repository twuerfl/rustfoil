# Verfahren

[← README](../README.md) · [CLI](cli.md) · [Verifikation](validation.md) · [Grenzen](limitations.md) · [Newton-Kopplung](newton_coupling.md) · [Hilfsskripte](tools.md)

`rustfoil` berechnet 2D-Profilpolaren, Druckverteilungen $C_p(x)$, Grenzschichtgrößen ($\delta^*, \theta, H, C_f, n$) sowie Ruderausschläge (Klappen inkl. Scharniermoment $C_h$). Das Verfahren kombiniert die Stärken zweier klassischer Ansätze:

1. **Eppler-Stil (schnelle direkte Grenzschicht-Integration)**:
   - Laminare Grenzschicht nach **Thwaites** mit Hiemenz-Staupunktinitialisierung.
   - **Drela-Giles $e^N$-Hüllkurvenverfahren** zur Vorhersage des natürlichen Tollmien-Schlichting-Umschlags ($N_{\text{crit}}$ frei wählbar) sowie erzwungener Transition (`xtr_top`, `xtr_bot`).
   - **Laminare Ablöseblasen (LSB)**: Automatische Erkennung laminarer Ablösung ($\lambda \le -0{,}090$, $H \ge 3{,}85$) mit Kelvin-Helmholtz-Scherlagenverstärkung und turbulentem Wiederanlegen.
   - Turbulente Grenzschicht mit der **Dissipationsschließung nach Drela & Giles** (Energie-Formfaktor $H^*$, $C_f$, Dissipation $2C_D/H^*$) und **Schubspannungs-Lag-Gleichung** ($C_\tau$), adaptiv unterteilte explizite Integration; Konstante B der G-β-Beziehung bei Einzelprofilen abhängig von $Re_\theta$ und an Messungen angepasst ([Herleitung und Zahlen](validation.md#standard-seit-27122026-an-messungen-angepasst-turbulentclosuremeasured)); **Squire-Young**-Formel für den Nachlauf-Impulsverlust ($C_D$).
2. **XFOIL-Stil (Viscous-Inviscid Interaction / VII)**:
   - Panelverfahren mit linear verteilter Wirbelbelegung (Stromfunktionsformulierung) mit Kutta-Bedingung und Hinterkanten-Spaltpanel (Wirbel + Quelle) für stumpfe Hinterkanten, gelöst über **`faer`** (`PartialPivLu`).
   - Rückkopplung der Grenzschicht über einen **Verdrängungskörper**: die geglättete Verdrängungsdicke $\delta^*$ wird entlang der Normalen auf die Kontur addiert und die Potentialströmung neu gelöst (unterrelaxierte Fixpunkt-Iteration mit adaptiver Relaxation, gedämpftem Ablösepunkt und nach einigen Iterationen eingefrorenem Umschlagpunkt). Die viskose Auftriebs- und Momentenminderung ergibt sich so direkt aus der Kutta-Bedingung am Verdrängungskörper.
   - **Halb-inverse Grenzschicht im abgelösten Gebiet** (Carter / Le Balleur): stromauf der Ablösung direkt (u_e vorgegeben), ab $H = 2{,}5$ (lokale Umschaltung wie in XFOIL; bei Hinterkantenablösung bereits 0,05c davor) bis zur Hinterkante invers ($\delta^*$ vorgegeben, u_e berechnet; in starker Ablösung wird $H \le 6$ gehalten); $\delta^*$ wird mit der Carter-Regel $\delta^*_{neu} = \delta^*\,u_{e,GS}/u_{e,inv}$ nachgeführt. Der Nachlauf wird über die Hinterkanten-Basisquelle plus Senkenpanels für das Abklingen der Nachlauf-Verdrängungsdicke abgebildet. Auftriebs- und Momentenverlust bei Hinterkantenablösung bis in den Stall ergeben sich damit direkt aus der gekoppelten Lösung (kein empirischer Kirchhoff-Faktor mehr; dieser bleibt nur im einseitigen Modus `EpplerDirect`).
   - **Karman-Tsien**-Kompressibilitätskorrektur der Oberflächendrücke für Unterschall-Machzahlen (Grenzschicht und Widerstand inkompressibel), mit Meldung bei Überschreiten des kritischen Drucks.
   - **Ruderausschläge (Flaps)**: Beliebige Scharnierposition $(x/c, y/t)$ und Klappenwinkel $\delta_f$ mit glatter $C^1$-Hermite-Spaltabrundung (`seal_arc_ext`), gezielter Panel-Verdichtung am Knick und Berechnung des Ruderscharniermoments $C_h$.

## Lösermodi

`--mode` bzw. `SolverMode`:

| Modus | Verfahren |
| :--- | :--- |
| `newton` (Standard, `NewtonCoupled`) | Simultane Newton-Kopplung von Grenzschicht, Nachlauf und Potentialströmung wie in XFOIL ([Newton-Kopplung](newton_coupling.md)); laminare Schließung an XFOIL-Ausgaben kalibriert. Polaren werden von Punkt zu Punkt fortgesetzt. Konvergiert ein Punkt nicht, wird das Ergebnis von `hybrid` zurückgegeben (mit dessen Konvergenzflag; `info` nennt Modus, Kaskadenstufe und Status, `forbid_fallback` verbietet den Rückfall). |
| `hybrid` (`HybridCoupled`) | Verdrängungskörper-Kopplung wie oben beschrieben; etwa 20-mal schneller, aber ungenauer |
| `eppler` | Einseitige Grenzschicht-Integration ohne Rückkopplung |
| `inviscid` | Reines Panelverfahren |

## Mehrelement-Profile

`MultiPanelSolver` (Modul `multi`): je Element eine lineare Wirbelbelegung mit eigenem Hinterkanten-Spaltpanel, eigener Kutta-Bedingung und eigener Stromfunktionskonstante $\Psi_k$ (Gleichungssystem mit $N_\text{ges} + K$ Unbekannten). Die Elemente werden in ihrem eigenen Sehnensystem (Hinterkante → entferntester Konturpunkt) neu verteilt, damit auch stark ausgeschlagene Klappen und Vorflügel korrekt geclustert werden. Die Stromfunktion jeder Quellbelegung springt entlang ihrer Schnittlinie um die Quellstärke; diese Schnittlinien werden so gedreht, dass sie kein anderes Element schneiden (sonst entstehen falsche Cp-Spitzen auf dem stromab liegenden Element). Viskos (experimentell): Grenzschicht und Nachlauf jedes Elements werden in einem gemeinsamen Newton-System gekoppelt; die Massendefekte aller Elemente und Nachläufe wirken über die Einflussmatrizen auf die Randgeschwindigkeit jedes Elements. Jeder Nachlauf folgt einer Stromlinie der reibungsfreien Gesamtströmung und endet eine Elementtiefe hinter der hintersten Hinterkante. Nachläufe und Grenzschichten werden nicht zusammengeführt (keine konfluenten Grenzschichten). Die Startlösung ist je Element ein lokaler Marsch mit der reibungsfreien Randgeschwindigkeit; am Hinterkantenknoten nimmt er mindestens die Geschwindigkeit des Nachbarknotens (der reibungsfreie Abfall zum Hinterkanten-Staupunkt verschwindet in der gekoppelten Lösung). Bei der α-Fortsetzung wird der Staupunkt jedes Elements für den neuen Winkel bestimmt und die Grenzschicht jeder Seite linear in der Bogenlänge zwischen Staupunkt und Hinterkante mitgedehnt; die Hinterkanten bleiben fest. Ein Newton-Schritt wird nur gekürzt, wenn ein Umschlagpunkt seine letzte Bewegung umkehrt oder den Hinterkantenknoten erreicht bzw. verlässt; Bewegungen in einer Richtung, auch über mehrere Intervalle, werden ganz genommen. Nicht konvergierte Punkte durchlaufen dieselbe Rückfallkaskade wie beim Einzelprofil (festgehaltener Umschlag, Homotopie in den Umschlagparametern, Re-Fortsetzung unter 10⁶, schwächere Umschlag-Schubspannung), ohne Verdrängungskörper-Ergebnis als letzte Stufe. Validierung: [Verifikation](validation.md#mehrelement-profile).

Konturen: `check_contours` meldet Kreuzungen, doppelte Punkte, Ecken und Knicke; `with_rounded_corners`, `with_closed_coves` und `with_thick_trailing_edge` ändern sie auf Wunsch. Eine stumpfe Hinterkante, die eine Datei in die geschlossene Kontur einbezieht, wird beim Lesen geöffnet. Panelierung: `repanel_for_coupling` (Verdichtung an Vorder- und Hinterkante, Standard) oder `repanel_adapted` / `repanel_to_accuracy` (örtliche Kriterien: Krümmung, Ecken, Spalt, Wachstum); siehe [Verifikation](validation.md#konturen-und-panelierung).

## Vergleich: RustFoil vs. PyAero

| Funktion | PyAero | **RustFoil (`rustfoil`)** |
| :--- | :--- | :--- |
| **Panel Method** | Einfach | **Lineares Wirbel-Panelverfahren (Stromfunktion)** mit Hinterkanten-Spaltpanel, Kutta-Bedingung und `faer` LU-Solver; Mehrelement-Profile |
| **Viskose Grenzschicht** | Nein | **Ja** — vollständige laminare, transitionelle und turbulente Grenzschicht auf Ober- und Unterseite |
| **Integral Boundary Layer** | Nein | **Ja** — Thwaites (laminar) + Drela-Giles-Dissipationsschließung mit Schubspannungs-Lag (turbulent) + Squire-Young Nachlaufwiderstand |
| **Transition Prediction** | Nein | **Ja** — Drela-Giles $e^N$-Verfahren ($N_{\text{crit}}$) + erzwungener Umschlag (`xtr_top`, `xtr_bot`) |
| **Laminar Separation Bubble** | Nein | **Ja** — Modellierung laminarer Ablöseblasen mit KH-Verstärkung und turbulentem Wiederanlegen |
| **Viscous-Inviscid Coupling** | Nein | **Ja** — simultane Newton-Kopplung (Standard) oder Verdrängungskörper-Kopplung mit halb-inverser Grenzschicht |
| **Ruderausschläge (Flaps)** | Nein | **Ja** — Klappenausschlag mit $C^1$-Spaltabrundung, Scharnier-Repaneling und Scharniermomentenbeiwert $C_h$ |
| **Polaren-Workflow** | Kein XFOIL-Workflow | **Typ 1** ($Re = \text{const}$), **Typ 2** ($Re\sqrt{C_L} = \text{const}$) und **Typ 3** ($Re \cdot C_L = \text{const}$), Export als XFOIL-Tabelle, CSV und JSON |
| **Reynolds- / Mach-Einfluss** | Unvollständig | **Vollständige $Re$-Skalierung** + **Karman-Tsien**-Mach-Korrektur |
