# Simultane (Newton-)Kopplung – Entwurf und Arbeitsstand

Ziel: Grenzschicht und Potentialströmung werden gemeinsam in einem Newton-Verfahren gelöst
(statt der bisherigen Fixpunkt-Iteration über den Verdrängungskörper). Damit sollen starke
Ablösung, große Klappenwinkel und der Stall robust und konsistent berechnet werden.

## Formulierung

Unbekannte je Grenzschichtknoten (Ober-, Unterseite, Nachlauf):

- laminar: Anfachungsexponent `n`, Impulsverlustdicke `theta`, Massendefekt `m = u_e delta*`
- turbulent / Nachlauf: `sqrt(C_tau)`, `theta`, `m`

Die Randgeschwindigkeit hängt linear vom Massendefekt ab:

    u_e,i = u_e,inv,i(alpha) + sum_j D_ij m_j

`D` beschreibt die Wirkung der Quellbelegung `sigma = dm/ds` auf Kontur und Nachlauf
(Quellen auf der Kontur und entlang der Nachlauflinie). Die Wirbelbelegung des Panelverfahrens
reagiert über die Kutta-Bedingung, daher enthält `D` auch die Zirkulationsänderung.

### Quellen in der Stromfunktionsformulierung

Das Panelverfahren erzwingt `psi = const` auf der Kontur. Quellen werden mit ihrer
Stromfunktion `sigma/(2 pi) * phi` in die rechte Seite eingebracht. Der Winkel `phi` hat einen
Verzweigungsschnitt; damit die Innenströmung in Ruhe bleibt (und `gamma = u_e` gilt), muss die
Quell-Stromfunktion im ganzen Profilinneren stetig sein:

- Konturquellen: Schnitt nach außen entlang der äußeren Panelnormalen.
- Nachlaufquellen (linear veränderlich): Schnitt stromab.

(Ein erster Versuch mit Schnitten im Profilinneren entlang der Skelettlinie war falsch: Die
Innenströmung ist dann nicht mehr in Ruhe, weil die Stromfunktion an den Schnitten springt.)

Für Geschwindigkeiten im Nachlauf werden die Quellen direkt (analytische Panelformeln)
ausgewertet, dort spielen die Schnitte keine Rolle.

Vorzeichen: Massendefekt und Geschwindigkeit werden konturbezogen geführt
(`m~ = -m`, `u = -gamma` auf der Oberseite), damit `D` unabhängig von der Lage des
Staupunkts ist. Der Massendefekt des ersten Nachlaufknotens ist die Summe der beiden
Hinterkantenwerte (Massenerhaltung).

## Stufen

1. **Einflussmatrix** `D` (Kontur + Nachlauf), Nachlaufgeometrie (Stromlinie).
   Tests: Nachlaufquellen gegen `solve_alpha_with_sources`, Konturquellen gegen einen
   Verdrängungskörper mit kleinem `delta*`.
2. **Diskretisierte Grenzschichtgleichungen** (laminar mit Drela-Giles-Schließung, turbulent,
   Nachlauf) als implizite Residuen je Intervall mit Jacobi-Matrizen.
   Tests: Marsch mit vorgegebenem `u_e` reproduziert die bisherigen Ergebnisse.
3. **Globales Newton-Verfahren** mit `D`-Kopplung, Startlösung aus dem bisherigen Löser,
   Umschlag (Intervall mit `n = n_crit`), Staupunktverschiebung.
4. **Beiwerte** (Cl aus Zirkulation, Cd aus Nachlaufende/Squire-Young, Cm, Ch), neuer
   `SolverMode`, Vergleich mit XFOIL-Referenzen und Klappen-Sweep; Umstellung des Standards,
   wenn besser.

## Stand

- Stufe 1: erledigt (`src/interaction.rs`). Verifikation: Konturquellen eines kleinen,
  zur Hinterkante verschwindenden `delta*` stimmen mit dem Verdrängungskörper auf 0,5 %
  überein (nach Umrechnung der Geschwindigkeit von der verschobenen Oberfläche auf die Wand,
  Faktor `1 + kappa delta*`), eine lokale Beule ebenso; der Fehler ist zweiter Ordnung.
  Offen: Reicht `delta*` bis zur Hinterkante, weichen Quellenmodell und Verdrängungskörper
  um 30–45 % der Änderung ab (unterschiedliche Hinterkantenmodelle). Das wird im
  Polarenvergleich (Stufe 4) bewertet.
- Stufe 2: erledigt (`src/bl_equations.rs`). Residuen je Intervall (Impuls, Energie,
  Anfachung bzw. Schubspannungs-Lag; Nachlauf mit `Cf = 0` und doppelter Dissipation),
  Umschlagintervall mit laminarem Anteil `f_t`, Jacobi-Matrizen (finite Differenzen),
  Staupunkt-Startknoten (Hiemenz), lokaler Marsch mit inversem Rückfall bei Ablösung
  (Startlösung). Tests: Blasius (theta, H), turbulente Platte gegen den expliziten Marsch,
  freier Umschlag auf der Platte bei Re_x ≈ 3·10⁶ (e⁹), NACA 0012 mit reibungsfreiem `u_e`
  (Cd 0,00583 gegenüber XFOIL 0,00540).
  Nebenbefund: Die Steigung `dn/dRe_theta` der Hüllkurve im bestehenden Löser war falsch
  (anderer tanh-Term, etwa 2,3-fach zu groß); korrigiert.
- Stufe 3: erledigt (`src/newton/`). Unbekannte je Knoten (n bzw. C_tau, theta, M) mit
  konturorientiertem Massendefekt, `u_e` über `D`, Jacobi-Matrix geprüft gegen finite
  Differenzen des globalen Residuums (Test). Wesentliche Punkte:
  - Eigene Panelierung (`repanel_for_coupling`) mit längeren Hinterkantenpanels; sonst wird
    die Selbstinduktion `du_e/dm ~ 1/(pi ds)` an der Hinterkante instabil.
  - Erster Knoten je Seite: Ähnlichkeitslösung, linear in `m` und `u_e` geschrieben
    (`theta = c/sqrt(Re k)`, `m = H_s u_e theta`, `k` aus den beiden Staupunktknoten), damit
    die Linearisierung auch für `u_e -> 0` gilt. Liegt der Staupunkt näher als 0,2 Panel an
    einem Knoten, folgt auch der nächste Knoten der Ähnlichkeitslösung (`k = u_e/s`) und die
    Grenzschicht beginnt erst dort (das Intervall zum Staupunktknoten wäre singulär).
  - Umschlag: `f_t` aus dem Iterat, Anfachung bis zum Umschlagpunkt mit dem zwischen den
    Knoten interpolierten Zustand (wie XFOIL), Schubspannungs-Lag ab dem Umschlagpunkt. So
    ist der Umschlagort stetig, wenn er von einem Intervall ins nächste wandert (vorher
    Periode-2-Zyklen). Wird ein turbulenter Knoten laminar, bekommt er die laminare Lösung
    für das aktuelle `u_e` (mit der turbulenten Formfaktor-Lage käme der Umschlag nie
    zurück). Die Umschlagpunkte der Startlösung bleiben im ersten Schritt erhalten.
  - Relaxation: relative Änderungen von theta und delta* (nicht an Ähnlichkeitsknoten),
    `dn` wie XFOIL (+15/−5), `dgamma`; Schritt halbieren, solange er unphysikalische
    Zustände erzeugt.
  - Startlösung: Ergebnis der Verdrängungskörper-Kopplung.
- Stufe 4: `SolverMode::NewtonCoupled` (CLI `--mode newton`). Cl/Cm aus der Zirkulation,
  Cd nach Squire-Young am Nachlaufende. Konvergiert Newton nicht, wird das Ergebnis der
  Verdrängungskörper-Kopplung geliefert. Konvergenz am Ende quadratisch.
  Vergleich mit XFOIL (Re 10⁶, `tools/compare_xfoil.py`), RMS-Abweichungen
  Newton (nicht konvergierte Punkte mit dem Rückfallergebnis) / bisheriger Standard:

  | Profil | dCl \|α\|≤8° | dCd \|α\|≤8° | dCl α≥10° |
  |---|---|---|---|
  | 0012 | 0,015 / 0,026 | 4,5 % / 6,6 % | 0,037 / 0,029 |
  | 2412 | 0,013 / 0,016 | 3,7 % / 7,4 % | 0,064 / 0,026 |
  | 4412 | 0,012 / 0,028 | 6,8 % / 9,6 % | 0,048 / 0,031 |
  | 23012 | 0,018 / 0,026 | 10,7 % / 10,2 % | 0,035 / 0,033 |

  Nachtrag (Kalibrierung der laminaren Schließung): Die Drela-Giles-Funktionen stimmen mit
  exakten Falkner-Skan-Lösungen überein (`tools/falkner_skan.py`), XFOIL rechnet aber mit
  höherem H* und kleinerem Cf bei Druckanstieg; dadurch war H bei uns zu groß und der
  Umschlag 0,03–0,07 c zu früh. H*(H) und Cf(H) sind jetzt an XFOIL-6.99-Ausgaben angepasst
  (nur als Black Box betrieben, `tools/xfoil_closure_fit.py`, `tools/closure_fit.py`,
  ca. 6700 laminare Stationen), die Dissipation bleibt Drela-Giles. Außerdem: Lag-Gleichung
  des Umschlagknotens wird bei grobem Widerspruch direkt erfüllt, Fortsetzung von Punkt zu
  Punkt in Newton-Polaren, Massendefekt-Vorzeichen bei Staupunktsprüngen über mehrere
  Knoten. Ergebnis (|α| ≤ 8°, Newton): dCl 0,015 / 0,018 / 0,008 / 0,020, dCd 2,0 % /
  2,9 % / 3,0 % / 10,0 % (0012 / 2412 / 4412 / 23012); 11 von 52 Punkten −8°…16°
  konvergieren nicht (meist ab 10°). Klappen (NACA 0009, 25 %, gegen lokales XFOIL,
  `tools/compare_local_xfoil.py`): ab 10° Ausschlag Cl 0,05–0,1 zu hoch, Cd 20–28 % zu
  niedrig in beiden Lösern; Newton konvergiert dort meist nicht.

  Nachtrag 2 (Ablöseblasen, Klappen, Robustheit):
  - Formfaktor-Untergrenze nach jedem Schritt (Oberfläche 1,05, Nachlauf 1,01): darunter
    sind die Schließungen abgeschnitten und der Newton-Schritt hat keine Rückstellrichtung.
  - Fortsetzung im Anstellwinkel mit Schrittteilung bis 0,25°; ein Einzelpunkt, der vom
    Verdrängungskörper-Start nicht konvergiert, wird von α = 0 aus angefahren.
  - Laminare Schließung für abgelöste Strömung (H > 4) an XFOIL-Daten aus Ablöseblasen
    neu angepasst (`tools/xfoil_closure_fit.py --bubbles`,
    `tools/closure_fit_separated.py`, H bis 16).
  - C_tau am Umschlag mit dem tatsächlichen Formfaktor bis H = 6 (vorher auf 2,5
    begrenzt): in Vorderkanten-Blasen setzte die turbulente Schubspannung viel zu schwach
    ein, die Blase wurde zu lang und θ dahinter bis 80 % zu groß.
  Ergebnis (|α| ≤ 8°, Newton): dCl 0,014 / 0,009 / 0,008 / 0,011, dCd 3,3 / 1,7 / 1,4 /
  3,0 % (0012 / 2412 / 4412 / 23012), α ≥ 10°: dCl 0,037 / 0,058 / 0,052 / 0,009. NACA 0009
  mit 25 %-Klappe gegen lokales XFOIL (α −4…8°), dCl / dCd: 0° 0,006 / 2,3 %, 5° 0,010 /
  5,1 %, 10° 0,010 / 5,0 %, 15° 0,029 / 25 % (zwei Punkte: −4° nicht konvergiert, 8° nahe
  Abriss). Konvergenz (`tools/newton_convergence.py`): 69 von 73 Punkten. Offen: NLF(1)-0215F
  bei Re 8·10⁶ konvergiert mit 160 Panels nicht (turbulentes H läuft nach dem Umschlag
  gegen die Untergrenze; Rückfall auf den Verdrängungskörper, Cl dort 0,1 über XFOIL);
  Rechenzeit einer Polare etwa 20-mal so hoch wie im Verdrängungskörper-Verfahren.

  Nachtrag 3 (Robustheit, Newton als Standard):
  - Umschlagbestimmung eindeutig: Der Formfaktor für die Anfachung bis zum Umschlagpunkt
    wird nicht unter den des laminaren Knotens a interpoliert. Vorher bestätigte sich ein
    Umschlag nahe dem turbulenten Knoten b ebenso wie einer nahe a (ft pendelte 0 ↔ 1).
  - Hysterese: Stromauf wandert der Umschlag erst bei ft < 0,98 im vorherigen Intervall
    (Umschlag genau auf einem Knoten pendelte sonst zwischen zwei Intervallen).
  - Formfaktor der C_τ-Korrelation am Umschlag zwischen 2,1 und 10 begrenzt (vorher
    1,4…6): kein C_τ ≈ 0, wenn der interpolierte Zustand fast turbulent ist; kräftigere
    Turbulenz hinter Blasen am Klappenknick.
  - Rückfallkaskade je Punkt: freier Umschlag → Umschlag zunächst an den Startknoten
    festgehalten, nach Konvergenz freigegeben → Obergrenze der Korrelation 6, fortgesetzt
    über 8 auf 10. Anlauf von α = 0 auch innerhalb von Polaren.
  - Verworfen (geprüft, schlechter): Residuen-Schrittkontrolle, früher Abbruch stagnierender
    Versuche, Dämpfung des Umschlags auf einen Knoten je Iteration, Sperre bei Pendeln,
    engere Schrittbegrenzung, laminarer Formfaktor statt interpoliertem in der Korrelation.
  Ergebnis: 73 von 73 Testpunkten konvergieren; |α| ≤ 8° dCl 0,007 / 0,010 / 0,008 /
  0,009, dCd 2,6 / 1,5 / 1,9 / 6,8 % (23012: nur −8° mit +20 %, Vorderkanten-Blase der
  Unterseite); Klappe 0° / 5° / 10° / 15°: dCd 1,2 / 9,5 / 2,1 / 16,8 %. Offen: laminares H
  in Blasen steigt höher als bei XFOIL (etwa 22 statt 13); NLF(1)-0215F bei Re 8·10⁶
  fällt bei 2–4 Punkten zurück.

  Nachtrag 4 (Ursachenanalyse an XFOIL-Dumps, Blasen, NLF, Rechenzeit):
  - Diagnose: Mit XFOILs Massendefekt (DUMP) liefern die Interaktionsmatrizen XFOILs
    Randgeschwindigkeit auf 3–4 Stellen; die laminaren Gleichungen haben mit XFOILs
    Zuständen kleine Residuen, H* und Cf stimmen exakt. Aus XFOILs Zuständen und der
    Energiegleichung folgt die Schubspannung C_τ (`tools/implied_ctau.py`); mit ihr als
    Startwert reproduziert ein Marsch mit XFOILs ue dessen turbulente Grenzschicht
    (H 1,48 statt 1,46, θ < 1 %; ignorierter Test `laminar_march_on_xfoil_dump`).
  - Ursache der zu hohen Widerstände hinter Blasen und Umschlägen: zu viel C_τ beim
    Wiederanlegen. Die turbulente Grenzschicht fällt dann auf einen Zustand mit zu kleinem
    H (≈ 1,26 statt 1,46) und zu hohem Cf, der sich über die halbe Profiltiefe hält (H*(H)
    ist dort sehr flach). Zwei Beiträge:
    - Die zentrale Mittelung der Lag-Quelle über ein Intervall, in dem H stark fällt, treibt
      C_τ zum Gleichgewicht des stromaufwärtigen Knotens (hohes H). Jetzt wird die Quelle
      bei großer Änderung von ln H stromab gewichtet (`lag_upwind`, Skala 0,3).
    - Die Umschlag-Korrelation (Drela-Giles) gibt in Blasen etwa doppelt so viel C_τ wie
      aus XFOIL rückgerechnet: Faktor 0,5 (`CTAU_TR_FACTOR`).
  - Umschlag in Blasen zu spät (Klappenknick 0,837 statt 0,831): zusätzliche Anfachung bei
    abgelöster laminarer Strömung `0,1 exp(−15/(H−1))` im Faktor (m+1)/2 l(H), kalibriert
    an XFOIL-Umschlagorten (`tools/xtr_scan.py`, `tools/amplification_check.py`).
  - Robustheit: Hysterese der Stauzone (der Wechsel auf zwei Ähnlichkeitsknoten pendelte an
    der Schwelle), Dämpfung von 2er-Zyklen, Schritthalbierung (höchstens 2) bei Wechsel des
    Umschlagintervalls, Umschlag-Hysterese 0,05 in beide Richtungen, C_τ-Abnahme je
    Schritt knotenweise auf Faktor 0,5 begrenzt statt den ganzen Schritt zu verkürzen,
    Anfachung laminarer Knoten nicht negativ. Wichtigster Fehler: Für Regimeentscheidungen
    (laminarer Knoten b) wird der Zustand am Umschlagpunkt jetzt ohne die H-Untergrenze
    interpoliert; nur so stimmt das Umschlagintegral bei ft = 1 mit der laminaren
    Intervallgleichung überein. Vorher pendelte der Umschlag zwischen zwei Intervallen,
    weil beide Entscheidungen einander widersprachen (NACA 4412 bei 0°, NLF).
  - Homotopie zusätzlich in Anfachung und C_τ-Faktor; Homotopieschritte notfalls mit
    festgehaltenem Umschlag.
  Ergebnis: 73 von 73 Testpunkten konvergieren; |α| ≤ 8° dCl 0,005 / 0,007 / 0,007 / 0,007,
  dCd 0,9 / 2,2 / 2,2 / 1,2 %; α ≥ 10° dCl 0,035 / 0,054 / 0,047 / 0,006. Klappe 0° / 5° /
  10° / 15°: dCd 0,8 / 2,1 / 1,7 / 15,9 % (15°: α = 8° mehrdeutig, XFOIL selbst je nach
  Vorgeschichte Cd 0,024 oder 0,031; ohne diesen Punkt ≈ 5 %). Blasen-Testsatz (26 Fälle):
  RMS Cd 3,6 % (vorher 9,9 %). NLF(1)-0215F bei Re 8·10⁶, α = −4…8°: ein Rückfall (−4°),
  sonst Cl 2–3 % über, Cd 2–5 % über XFOIL; 160/240 Panels innerhalb 3 %.
  Rechenzeit (Newton-Iterationen je Polare, Schritt 1°): NACA 4412 −8…16° 2900 → 710,
  NLF −4…8° 15 300 → 3250.

  Nachtrag 5 (Rechenzeit):
  - Lineares System: Nur die Massendefekt-Spalten sind voll besetzt (über die
    Randgeschwindigkeit). Die Jacobi-Matrix wird getrennt gespeichert (dünne Spalten als
    Listen je Zeile, Massendefekt-Spalten zeilenweise dicht, `src/bordered_lu.rs`). Gauß mit
    Spaltenpivotsuche eliminiert zuerst die dünnen Spalten (berührt nur wenige Zeilen), das
    verbleibende Schur-Komplement (≈ N × N) zerlegt faer sequentiell; Threads lohnen bei
    dieser Größe nicht (mit Threads dreimal so viel CPU-Zeit). Gleiche Stabilität wie die
    dichte Zerlegung, Ergebnisse auf 5 Stellen identisch.
  - Die Startlösung des Verdrängungskörper-Lösers wird nur noch berechnet, wenn sie
    gebraucht wird (kein Vorgängerzustand, Rückfall, Polaren Typ 2/3).
  - Innerhalb von Polaren kein zusätzlicher Anlauf von α = 0 mehr bei Fehlschlag: in allen
    Testpolaren ohne Wirkung auf die Konvergenz, aber bis zur Hälfte der Rechenzeit.
  Wandzeit (160 Panels, 1°): NACA 4412 −8…16° 6,2 s → 1,0 s; NLF −4…8° 57 s → 3,1 s.
  Testsuite: Gitterunabhängigkeit 202 s → 14 s.

  Code-Aufteilung (`src/newton/`): `mod.rs` (Typen, Indizierung der Unbekannten, Knoten),
  `start.rs` (Startlösungen), `stagnation.rs` (Staupunkt, Stauzone), `transition.rs`
  (Regimes, Umschlag), `assembly.rs` (Residuen, Jacobi-Matrix), `iteration.rs`
  (Newton-Schleife, Schrittkontrolle, Stabilisierung), `cascade.rs` (Rückfallkaskade,
  Homotopie, Fortsetzung, Polaren), `result.rs` (Beiwerte), `tests.rs`. Die Konstanten
  stehen jeweils in dem Modul, das sie verwendet.

  Nachtrag 6 (kleine Reynoldszahlen, Vergleich mit Messungen):
  - Der Vergleich mit Windkanalmessungen (`tools/compare_measured.py`,
    `tests/measured_regression.rs`) zeigte bei Re 10⁵–3·10⁵ viele Rückfälle (etwa 250 von
    rund 1000 Polarpunkten; FX 63-137 bei Re 2·10⁵ an keinem Punkt konvergiert), mit
    schlechten Ergebnissen des Verdrängungskörpers (dort Cl teils über dem reibungsfreien
    Wert). Mehr Iterationen helfen nicht (300 statt 60 ohne Wirkung).
  - Neue letzte Stufe der Rückfallkaskade unter Re = 10⁶: Fortsetzung in der Reynoldszahl.
    Anlauf bei 4·Re (mindestens 10⁶), wo keine langen laminaren Blasen auftreten, dann
    geometrisch mit Faktor 0,7 auf den Zielwert; ein scheiternder Schritt wird (im
    Logarithmus) halbiert, bis zum Faktor 0,95. Über 10⁶ ohne Nutzen, deshalb dort nicht.
  - Wird ein turbulenter Knoten wieder laminar und ist seine laminare Lösung abgelöst
    (H > 4) und ändert den Massendefekt um mehr als 30 %, behält er θ und m und übernimmt
    nur die Anfachung. Die direkte laminare Lösung ist in abgelöster Strömung schlecht
    konditioniert; der Sprung im Massendefekt kehrte an den Nachbarknoten die
    Randgeschwindigkeit um (SD6060, Re 1,8·10⁵: Iteration endete bei |R| ≈ 6·10⁷).
  Ergebnis: Rückfälle in den 21 Messreihen von etwa 250 auf 4 (FX 63-137 bei Re 10⁵: 1,
  NACA 0012 Ladson bei hohem α: 3). RMS gegen die Messungen über alle Reihen
  ΔCl 0,122 → 0,095, ΔCd 17 % → 14,2 % (XFOIL 0,089 / 14,8 %). XFOIL-Vergleiche bei Re 10⁶
  und der Blasen-Testsatz unverändert.
  - Turbulente Wandreibung nicht unter der laminaren desselben Zustands (Dissipation mit
    derselben Cf). Damit stimmt Cf an allen 9300 turbulenten Stationen von XFOIL-Dumps
    (`tools/xfoil_closure_fit.py --turbulent`, H 1,2–20) auf 10⁻⁶ überein; vorher lag sie
    bei kleinem Re_θ und größerem H bis 2·10⁻⁴ darunter. Wirkung: Messreihen mit
    Stolperband besser (SD7062 ΔCl 0,055 → 0,036, SG6043 ΔCd 25,5 → 22,3 %), sonst kaum
    verändert. Die Klappenblase (NACA 0009, 15°, α = −4°, Cd 10 % über XFOIL) ändert sich
    dadurch nicht; dort ist C_τ beim Wiederanlegen etwa so groß wie aus XFOIL rückgerechnet,
    die Ursache liegt woanders (laminares H in der Blase höher, Umschlag später).
  - NLF(1)-0215F bei Re 8·10⁶, α ≤ −3,5°: kurze Vorderkantenblase der Unterseite (H bis 8).
    Die Umschlag-Schubspannung ist dort so stark, dass der Newton-Schritt hinter dem
    Wiederanlegen H unter die Untergrenze 1,05 drücken will (XFOIL: H = 3,5 am ersten
    turbulenten Knoten); unter der Klemme gibt es keine Lösung. Ein kleinerer globaler
    C_τ-Faktor löst das, verschlechtert aber die Klappenblasen (Blasen-Testsatz 3,7 → 6,4 %):
    das Wiederanlegen im Umschlagintervall hängt vom Verhältnis Intervalllänge zu θ ab
    (NLF-Blase ≈ 230 θ, Klappenknick ≈ 35 θ), eine einzige Konstante passt nicht. Notbehelf:
    letzte Stufe der Kaskade mit halbem C_τ-Faktor (nur wenn alles andere scheitert). Damit
    α = −4°: Cl 0,211 / Cd 0,00643 (XFOIL 0,203 / 0,00620), kein Rückfall mehr in der
    NLF-Polare. Diagnose und Patch: Subagent im Worktree, geprüft und übernommen.
  - Geprüft und verworfen: Aufteilung des Umschlagintervalls in einen laminaren und einen
    turbulenten Teil am interpolierten Umschlagpunkt. Ergebnisse praktisch unverändert
    (Klappe 15° bei −4° Cd 0,01004 wie zuvor); NLF bei −4° konvergiert damit direkt mit
    vollem C_τ (gleiches Ergebnis wie der Notbehelf), dafür scheitert −3° (lineare
    Konvergenz an turbulenten Knoten weit hinter dem Umschlag); α ≥ 10° etwas schlechter.
    Auch XFOIL ist im Klappenfall netzabhängig (Cd 0,00906 / 0,00855 / 0,00835 bei
    160 / 240 / 320 Panels), rustfoil nicht monoton (0,01004 / 0,00935 / 0,01049);
    krümmungsabhängige Knotenverdichtung am Klappenknick wie XFOILs PANE (Blasen-Testsatz
    Cd 3,7 → 5,0 %, Klappe 15° bei −4° unverändert).
  - E387-Messung aus dem Langley LTPT (NASA TM-4062, von Hand übertragen): ΔCl 0,043,
    ΔCd 8 % (XFOIL 0,041 / 12 %).

  Nachtrag 7 (Mehrelement, Spaltklappe):
  - Diagnose an NACA 2412 + NACA 0012-Klappe (0,3c, Nase bei (0,95; −0,04)), Re 10⁶,
    240 Panels. Der Nachlauf des Hauptflügels schneidet die Klappe nicht; sein kleinster
    Abstand zur Klappenkontur ist der Spalt selbst (0,043 an der Hinterkante, 0,07 an der
    Klappenhinterkante). Daran lag es nicht.
  - Ursache bei 5° und 10° Klappe: die Startlösung. Die reibungsfreie Geschwindigkeit fällt
    am letzten Panel vor der Hinterkante zum Staupunktwert der Hinterkante ab (Hauptflügel
    oben 1,09 → 0,99). Der Startmarsch folgt diesem Abfall, die Grenzschicht löst innerhalb
    eines Panels ab, der Massendefekt verdoppelt sich. Der Quellsprung kehrt am Nachbarknoten
    die Randgeschwindigkeit um (u_e ≈ −0,03, H ≈ 2·10⁶); der Newton-Schritt wird dort auf
    nahezu null begrenzt, die Iteration bleibt bei |R| ≈ 10⁷ stehen. Beim Einzelprofil
    tritt derselbe Effekt schwächer auf (NACA 2412, 0°: u_e fällt am Nachbarknoten auf 0,6).
    In der gekoppelten Lösung beseitigt die Verdrängung des Nachlaufs diesen Abfall.
  - Abhilfe: Der Startmarsch nimmt am Hinterkantenknoten mindestens die Geschwindigkeit
    des Nachbarknotens. Nur die Startlösung ändert sich, nicht die Gleichungen.
    Ergebnis: Klappe 5°, 10°, 15°, 20° konvergieren für α = −4…12° bei 240 Panels, 10° auch
    bei 320 Panels mit gleichen Beiwerten (ΔCL ≤ 0,0002). Nebenwirkung: das Tandem aus zwei
    NACA 2412 konvergiert jetzt auch bei 240 und 320 Panels für α = 0, 4, 8°.
  - Klappe 25° konvergiert weiterhin nicht (seit Nachtrag 11 mit 320 Panels bei 8 und 12°). Die Klappennase hat dort reibungsfrei
    Cp ≈ −15 bis −18 (bei allen α). Das liegt jenseits dessen, was die Newton-Kopplung beim
    Einzelprofil schafft (NACA 0012 bei Re 4·10⁵: 14° mit Cp,min −11,5 konvergiert,
    16° mit −14,7 nicht). Lösungen existieren (mit `--ncrit 3` konvergiert α = 0, 4, 8° mit
    abgelöster Klappe, Klappen-CD ≈ 0,036; vor der Änderung bei 320 Panels zufällig α = 4,
    8°), werden aus dem Startmarsch aber nicht erreicht. Bei 20° gibt es zwei Lösungsäste
    (α ≤ 2°: Klappe abgelöst, Klappen-CD ≈ 0,02; α ≥ 4°: anliegend, ≈ 0,006).
  - Geprüft und verworfen: (a) Schnittlinien der Quellen durch den Hinterkantenspalt eines
    anderen Elements ausschließen (möglicher Fehler, aber ohne Wirkung in allen Fällen);
    (b) zweiter Startmarsch mit den Geschwindigkeiten, die die Startgrenzschichten der
    anderen Elemente induzieren (20°-Klappe konvergierte danach nicht mehr); (c) Fortsetzung
    in N_crit von 1–4 aus (schon der Anlauf bei 25° konvergiert nicht aus dem Startmarsch).
    Eine Finite-Differenzen-Prüfung der Jacobi-Matrix im Mehrelement-Fall zeigte keinen
    Fehler in den Kopplungsableitungen (Abweichung ≈ 2 % bei ε = 10⁻⁶).

  Nachtrag 8 (Mehrelement, Tandem netzunabhängig):
  - Tandem aus zwei NACA 2412, Re 10⁶, α = 0…8°. Vorher: 240 Panels α = 0, 2° `NaN`,
    320 Panels alle `NaN`. Die Ursache am Startmarsch (Nachtrag 7) war unabhängig davon
    gefunden worden: Der Marsch mit reibungsfreier Geschwindigkeit ergab am Hinterkantenknoten
    einen Sprung in θ, der Quellsprung eine Geschwindigkeitsspitze (u_e 2,0 statt 0,8 bei
    320 Panels, 1,6 bei 160); dasselbe zeigt das Einzelprofil mit Marschstart (NACA 2412, 0°:
    160 Panels konvergiert, 240 und 320 nicht). Ein verschachtelter Start aus der Lösung mit
    halber Panelzahl half, ist nach Nachtrag 7 aber überflüssig und wieder entfernt.
  - α-Fortsetzung: Mit den Zuständen des Nachbarwinkels an denselben Knoten lagen die
    dünnen Schichten des alten Staupunkts (hinteres Element, Staupunkt 2 Knoten weiter) in
    schneller Strömung, H < 1, Schritt 0,000. Jetzt wird der Staupunkt mit den neuen
    Geschwindigkeiten bestimmt und die Grenzschicht jeder Seite linear zwischen Staupunkt und
    Hinterkante gedehnt (Laminar- und Turbulenzbereich getrennt interpoliert, Umschlag an
    gleicher relativer Stelle).
  - Langsame Konvergenz: Jeder Schritt, der einen Umschlag in ein anderes Intervall schob,
    wurde bis zu zweimal halbiert. Wandert der Umschlag zu seinem Intervall, bleibt er beim
    halben Schritt liegen; das Residuum fällt genau auf die Hälfte je Iteration (α = 2°,
    160 Panels: 109 Iterationen, je 5–6 pro Knoten). Die Linearisierung des Umschlagorts war nicht
    schuld (die Jacobi-Matrix entsteht aus Finiten Differenzen der Intervallresiduen, der
    Umschlaganteil im Intervall ist darin enthalten). Jetzt wird nur gekürzt, wenn ein Umschlag
    seine letzte Bewegung umkehrt (Hin und Her) oder den Hinterkantenknoten erreicht bzw.
    verlässt (Nachlaufbeginn ändert sich sprunghaft; 320 Panels, α = 4°: Sprung des Umschlags
    an die Hinterkante, sonst Residuum 10). Geprüft und verworfen: auch Sprünge über mehrere
    Intervalle kürzen (wieder Halbierung je Iteration), Sprünge erst beim zweiten Mal
    zulassen (mehr Iterationen, zwei Punkte mehr in der Rückfallstufe).
  - Ergebnis (Iterationen des letzten Laufs je α = 0, 2, 4, 6, 8°): 160 Panels 10/24/40/17/14,
    240 Panels 12/30/24/15/33 (8° mit festgehaltenem Umschlag), 320 Panels 37/21/32/14/11.
    CL: 0,4043/0,8294/1,2753/1,7107/2,0569 (160) gegen 0,4044/0,8294/1,2751/1,7110/2,0578
    (320).
  - Rückfallkaskade wie beim Einzelprofil, gemeinsamer Code. Spaltklappe 25°, 240 Panels:
    α = 4° konvergiert damit (CL 2,07), α = 0° nicht.

  Nachtrag 9 (Status, Aufwand, Einflussmatrizen):
  - Ergebnisse nennen Modus, Kaskadenstufe, Versuch, Status und letzten Schritt
    (`crate::status`). Beispiel NACA 0009 mit 0,20c-Klappe, Re 2,76·10⁶, α = 0°: bei 5°
    Newton direkt, bei 40° `hybrid` nach 507 Iterationen in allen Versuchen.
  - Die Einflussmatrizen hängen nur von Geometrie und Anstellwinkel ab und werden jetzt je
    Winkel innerhalb der Kaskade eines Punktes behalten (`newton/cache.rs`), statt in jedem
    Versuch neu aufgebaut zu werden. Ergebnisse bitgleich (14 Fälle: Polaren mit und ohne
    Klappe, Re 10⁵ bis 8·10⁶, Typ 2, Spaltklappe 10° und 25°). Der Gewinn ist klein: ein
    Aufbau kostet etwa 9 ms (160 Panels) bzw. 30 ms (Spaltklappe, 252 Knoten), eingespart
    werden je nach Fall 0–5 % der Rechenzeit (gezählt: Wiederverwendungen × gemessene
    Aufbauzeit; NACA 0009 Klappe 40° 4 %, FX 63-137 bei Re 10⁵ 5 %, NACA 4412 1,5 %,
    Spaltklappe 10° 0 %). Der direkte Vergleich der Laufzeiten vorher/nachher war wegen
    anderer Last auf dem Rechner nicht aussagekräftig (Streuung ±15 %). Die Zeit steckt also in
    den Newton-Iterationen selbst; weniger Versuche helfen mehr als billigere Matrizen.
  - Mehrelement: Für einen gescheiterten Punkt wurde der erste Versuch am Ende noch einmal
    gerechnet, um seine Grenzschichten auszugeben; jetzt wird seine Iterierte behalten.
  - Berichtigung mit den neuen Statusangaben: NACA 0012 bei Re 6·10⁶ (Ladson, Umschlag bei
    5 %, M 0,15) fällt oberhalb 13° nicht mehr auf `hybrid` zurück, wie bisher angegeben. Von
    51 Punkten (−5…20°, 0,5°-Schritte) sind 50 Newton-Lösungen, 14° hat die veränderte
    Schließung. CL,max 1,80 bei 18°, gemessen 1,61 bei 17°: die Abweichung liegt also nicht am
    Rückfall.
  - Abbruch während der Rechnung (Merker nach 50, 300 und 700 ms gesetzt; Klappe 40°,
    Spaltklappe 25°, Polare): Rückkehr nach höchstens 27 ms, bei Last auf dem Rechner.

  Nachtrag 10 (Messungen, keine Änderung der Gleichungen):
  - Höchstauftrieb, NLF(1)-0215F bei negativem Auftrieb, Mehrelement-Fälle gegen Messungen:
    Tabellen und Schlüsse in `docs/validation.md`. Konstanten für die Empfindlichkeitsstudien
    sind nur mit dem Cargo-Feature `study` veränderbar; ohne es sind die Ergebnisse
    bitgleich (geprüft an vier Polaren und zwei Mehrelement-Punkten).
  - Suche nach dem Höchstauftrieb, verworfen: Schritte von 2° und 4° (Schritte scheitern und
    werden halbiert, meist mehr Iterationen als mit 1°); Punkte mit veränderter Schließung
    ausschließen (NACA 0009 endet dann bei 10,25°, NLF(1)-0215F bei −3…−10°); einen
    Auftriebsverlust an einem Punkt mit veränderter Schließung als Ende der Suche nehmen
    (NLF(1)-0215F, Re = 4,5·10⁶, 320 Panels: scheinbares Minimum −0,83 statt −0,91).
  - Gescheitert: GA(W)-1 mit Fowler-Klappe und 30P30N konvergieren mit 160, 240 und 320
    Panels an keinem Winkel; GA(W)-1 auch nicht mit gerade verkleideter Aussparung und
    freiem Umschlag. Die Aussparung allein erklärt das Scheitern dort also nicht.

  Nachtrag 11 (Klappen mit Fowler-Form, `examples/flap_benchmark.rs`):
  - Benchmark und Ergebnisse in `docs/validation.md`. Vorher scheiterten die Fowler-Klappen
    schon bei 10° fast immer, obwohl die reibungsfreie Saugspitze nur Cp ≈ −1,4 beträgt.
  - Ursache am Fall NLF(1)-0215F, 25 %-Klappe, 10°, Re 2,5·10⁶: wieder die Startlösung, nicht
    die Nase und nicht das Laminarprofil (mit NACA 0012-Klappe konvergiert es). Hinter der
    Lippe der Aussparung steigt Cp reibungsfrei von etwa 0 auf 0,8. Der Startmarsch löst dort
    ab, sein Massendefekt springt, und im dünnen Hinterkantenbereich kehrt die induzierte
    Geschwindigkeit um (u_e = −0,64, H ≈ 7·10⁵). Der erste Newton-Schritt wird auf null
    begrenzt.
  - Abhilfe (`src/newton/quasi.rs`): quasi-simultane Märsche nach Veldman (AIAA J. 19, 1981).
    Jede Station löst ihre Gleichungen mit u_e = U + D_ii m, U aus allen übrigen
    Massendefekten; D_ii ist die Diagonale der eigenen Einflussmatrix. Das ist auch in
    abgelöster Strömung lösbar. Im genannten Fall konvergiert Newton danach in 5 Iterationen.
    Nur der Startwert ändert sich, nicht die Gleichungen. Die Märsche kommen erst an die Reihe,
    wenn der bisherige Startmarsch scheitert, sowohl am Punkt selbst als auch bei α = 0 mit
    anschließender Fortsetzung. Zuerst standen sie vor der Fortsetzung von α = 0; dann
    wechselte ein Einzelpunkt den Lösungsast (NACA 2412 + 0012-Klappe 20°, α = 4°, 240 Panels
    je Bezugstiefe: CL 1,687 statt 1,677 in der Polare). Punkte, die bisher erst über die
    Homotopie konvergierten, können weiterhin eine andere Lösung bekommen.
    In Polaren kann ein Punkt außerdem einen anderen Nachbarn haben: von 233 vorher und
    nachher konvergierten Punkten ändern 3 ihr CL um mehr als 0,001 (0,010–0,017), und 6
    vorher vorhandene Lösungen fehlen jetzt (Aufwandsgrenze oder anderer Weg). Bei den
    Konturänderungen fehlen ebenfalls 6, und ein Punkt ändert sein CL um 0,08 (NLF +
    0012-Klappe 30°, α = 8°). NLR 7301 verliert mit 160 Panels drei Lösungen mit
    veränderter Schließung an die Aufwandsgrenze.
  - Die Märsche selbst konvergieren meist nicht (Änderung 0,1–1 je Durchlauf), benutzt wird der
    beste Durchlauf. Zwei Einstellungen (Relaxation 0,4 mit 30 und 1,0 mit 20 Durchläufen)
    werden nacheinander versucht. Beide sind am schnellen Teil des Benchmarks ausgewählt
    (48 Punkte: 17 ohne, 32 mit einer, 35 mit beiden); geprüft wurden auch 0,7 mit größter
    Änderung 3 (27) und 1,5 (28).
  - Geprüft und verworfen, jeweils zusätzlich zu den Märschen:
    (a) Fortsetzung in der Reynoldszahl auch über 10⁶ (Anlauf bei 4·Re): 264 + 8 statt
    260 + 28 von 576 Punkten (konvergiert + veränderte Schließung), 16 % mehr Iterationen. Sie
    verbraucht den Aufwand, der sonst für die letzte Stufe bleibt.
    (b) Fortsetzung im Spalt (Klappe um 0,1 Tiefen abgerückt, schrittweise zurück):
    263 + 23 von 576; 2 Punkte gewonnen, 4 verloren.
    (c) Spalt und halber Klappenwinkel zugleich, Spalt 0,03: nur am schnellen Teil geprüft,
    kein Gewinn. Fortsetzung allein im Klappenwinkel wurde nicht geprüft.
    (d) N_crit von 1 oder 3 aus: von 19 Punkten hatte schon der Anlauf bei 18 keine Lösung.
    (e) Erster Marsch ohne die Massendefekte des Startmarschs (stromab konstant
    fortgesetzt): 21 bis 23 statt 27 bis 32 von 48.
  - Offen: das Scheitern sitzt jetzt meist an der Lippe der Aussparung (kurze Blase, Rundung
    kürzer als ein Panel) oder am Staupunkt der Klappennase; der Newton-Schritt wird dort auf
    wenige Prozent begrenzt.

  Nachtrag 13 (Konturen und örtliche Auflösung):
  - `docs/validation.md` (Konturen und Panelierung). Umströmte stumpfe Hinterkanten behoben,
    Panelierung nach örtlichen Kriterien als Option (`repanel_adapted`), Standard unverändert.
  - Kriterien im schnellen Teil des Benchmarks variiert (vier Profile, 32 Punkte, höchstens 400
    Iterationen; ein Kriterium geändert, sonst längstes Panel 0,03): Kanten 17, Kriterien 14,
    längstes Panel 0,015: 17, Drehung 3°: 16, Hinterkante 0,01: 16, Wachstum 0,3: 14; Ecke 0,004 und
    Spaltanteil 1 zusammen ändern hier nichts. Die
    Unterschiede sind bei 32 Punkten kaum mehr als Streuung. Gewählt ist 0,02 als Mittelweg:
    0,03 war reibungsfrei genauer, 0,015 konvergierte besser.
  - Blechende 0,002 Tiefen dick statt ohne Dicke, bisherige Panelierung, höchstens 3000
    Iterationen: NLF Fowler 30 % 1 statt 3 + 1, NACA 4415 Fowler 30 % 3 statt 6 + 2 von je 8
    Punkten. Die fehlende Dicke ist also nicht die Ursache der fehlenden Lösungen.

  Nachtrag 14 (Pseudozeit für abgelöste Klappen):
  - Warum Newton scheitert, NACA 2412 + 0012-Klappe, 30°, Re 2,5·10⁶, 240 Panels, α = 4°: aus dem
    Startmarsch und den quasi-simultanen Märschen werden die ersten Schritte auf wenige Prozent
    begrenzt (Klappe oben, u_e-Änderung und Hinterkante), danach kehrt die Geschwindigkeit um und
    das Residuum wächst auf 10⁷ und mehr. Verfolgung über den Klappenwinkel (nur
    Newton, 240 Panels, Kanten): CL steigt bis 22° (2,17) und fällt dann, während die Klappe ablöst
    (24°: 2,10); bei 25° wurde daneben eine zweite Lösung mit weitgehend anliegender Klappe
    gefunden (2,29). Über 25,4° hinaus führt kein Schritt, auch nicht mit 0,06°. Ob der Ast dort
    umkehrt, ist nicht geklärt. Bei 30° existiert eine Lösung mit abgelöster Klappe;
    ein Newton-Start aus anliegender Strömung ist dafür zu weit weg.
  - **Implizite Schritte in der Pseudozeit** (`Method::PseudoTime`): Zur Jacobi-Matrix kommen die
    Zeitglieder der instationären Integralgleichungen (`bl_equations::time_jacobian`, eigene
    Herleitung durch Integration der instationären Grenzschichtgleichungen über y): Impuls
    ∂(u_e δ*)/∂t / u_e², kinetische Energie (∂[u_e²(δ* + θ)]/∂t − 2 u_e δ* ∂u_e/∂t) / u_e³, dazu n und ln C_τ
    mit u_e getragen; örtlicher Zeitschritt C·Δs/u_e. Die Residuen bleiben die der stationären
    Gleichungen, die Verdrängungswirkung bleibt voll. C beginnt bei 1 und wächst mit dem fallenden
    Residuum (höchstens × 2 je Schritt, fällt höchstens auf 1/5, nie unter 1); ab 10⁵ entfallen die
    Zeitglieder, und nur solche reinen Newton-Schritte können als konvergiert gelten. Auf dem Weg
    durchläuft die Klappe Zustände mit H bis über 100.
  - **Zwei Fehlerquellen am Nachlauf der Klappe**, ohne deren Behebung auch die Pseudozeit
    nicht zum Ziel kam: (a) der Nachlauf endete eine Klappentiefe hinter der Hinterkante; hinter der
    abgelösten Klappe ist die Verdrängung dort noch lange nicht abgeklungen, und der letzte Knoten
    nahm den Rest auf (u_e 1,76, H an der Untergrenze). Jetzt enden alle Nachläufe eine Tiefe des
    größten Elements hinter der letzten Hinterkante. (b) Die Untergrenze von H im Nachlauf war 1,01;
    der dünne Nachlauf einer anliegenden Klappe kommt über diese Länge auf 1,009. Sie ist jetzt 1,002,
    aber nur bei Mehrelement-Profilen: beim Einzelprofil brachte sie an 200 geprüften Punkten keine
    andere Lösung, an einzelnen Punkten aber deutlich mehr Iterationen (z. B. 60 → 258), und zwei Punkte
    kamen nicht mehr unter 400 Iterationen zum Ziel.
    Ohne (b) kostete (a) 12 von 16 Punkten bei NLF + 0012-Klappe 10°.
  - Kaskade: nach dem Schritt vom Nachbarpunkt und vor dessen Halbierung; sonst nach allen Wegen
    zum vollen Gleichungssystem, vor der Homotopie; nicht in der letzten Stufe. Starts: Startmarsch, dann Marsch mit
    begrenzter Verdrängung (H ≤ 2,6 laminar, 1,6 turbulent) und stromab gewichteter
    Energiegleichung, deren Anteil 1 → 0,5 → 0 zurückgenommen wird (Glättung). Endet die
    Rücknahme nicht bei 0, gilt der Punkt als nicht gelöst.
  - Einstellungen, an 24 schwierigen Punkten nur mit einem Start geprüft (konvergiert; Nachlauf (a) mit
    abgeänderten Knotenzahlen und Endbedingungen, also nur untereinander vergleichbar): kleinster C-Wert 0,05 / 1 / 3: 6 / 7 / 4; Anfang C = 0,3 / 5:
    2 / 5; Wachstum höchstens 1,3: 1; schwächere Kopplung an das Residuum (Exponent 0,5): 3; mit
    begrenztem Start und Glättung 8, davon drei Punkte, die der Startmarsch nicht löst. Kleine
    Zeitschritte sind schlechter. Mögliche Erklärung, nicht nachgewiesen: in abgelöster Strömung
    laufen Störungen auch stromauf, und die nach stromauf blickenden Intervallgleichungen dämpfen
    sie nur bei großen Schritten. Größte Schrittzahl 300 statt 180: 40 statt 33 von 48 Punkten.
  - Nachprüfung: An allen konvergierten Endständen (`high`, NACA 2412 + 0012, NLF + 0012, NLF Fowler 25 %) ist das größte Residuum
    der vollen Gleichungen höchstens 4·10⁻⁹, bei den Lösungen aus der Pseudozeit wie bei den übrigen.
  - Verloren gegenüber vorher: NLF, Fowler 25 %, Aussparung offen, 10°, Re 10⁶, α = −4° (240 Panels) hatte
    eine Lösung über die Homotopie und hat jetzt auch mit 3000 Iterationen keine. NACA 2412 + 0012, 20°, Re 10⁶,
    α = 4° konvergiert jetzt schon vom Startmarsch; die Tests in `tests/flap_benchmark.rs` benutzen deshalb
    andere Beispielpunkte.
  - Nicht versucht: Diffusion in Strömungsrichtung als Glättung.
  - Nicht gelöst: 30-%-Fowler-Klappen bei 30 und 40°. Bei NACA 4415, 30°, liegt es an der Unterseite des
    Hauptflügels in der Aussparung (Knoten 130–135 bei 240 Panels): lange laminare Blase mit H über
    50, θ fällt gegen null, der Umschlag springt zwischen Intervallen.

  Im Bereich anliegender Strömung ist Newton genauer, bei hohen Anstellwinkeln schlechter
  (zu frühe Ablösung, nicht konvergierte Punkte), deshalb bleibt der bisherige Löser
  Standard. Offen: hohe Anstellwinkel; nicht konvergierte Punkte bei negativen Winkeln
  gewölbter Profile (laminare Ablöseblase an der Vorderkante der Unterseite); Umschlag
  systematisch etwa 0,03–0,07 c früher als XFOIL; NACA 0009 bei 4° liefert eine konvergierte
  Lösung mit Ablösung auf der Unterseite nahe der Hinterkante und Cl über dem reibungsfreien
  Wert (verdächtig, nicht geklärt).

  Nachtrag 12 (Energiegleichung stromab gewichtet, Höchstauftrieb):
  - Überlegung: Hinter dem Umschlag einer kurzen Blase fällt H innerhalb einer Länge l von etwa
    zehn θ auf das Gleichgewicht, das Intervall ist dort bis zu einigen hundert θ lang. Für die
    Modellgleichung H' = (H_eq − H)/l und z = Δs/l ergibt die Trapezregel den Faktor
    (1 − z/2)/(1 + z/2), der für z > 2 negativ wird: der Endknoten schießt über das Gleichgewicht
    hinaus, bis unter die Untergrenze von H. Das passt zum Befund aus Nachtrag 6 (Newton will H
    unter 1,05 drücken) und dazu, dass ein einziger C_τ-Faktor nicht für 35 θ und 230 θ passt.
    Mit Gewicht w am Endknoten ist der Faktor (1 − (1−w) z)/(1 + w z) → 0 für w = 1. Eigene
    Herleitung am Modell; als Funktion und Maßstab dient die Gewichtung der Lag-Gleichung
    (`lag_upwind`), keine neue Konstante.
  - Als neue Stufe `upwind-energy` vor der halbierten Umschlag-Schubspannung, nur Einzelprofil,
    Status `modified-discretization`. Punkte, die vorher konvergierten, sind unverändert (fünf
    Polaren verglichen, alle Ausgaben gleich); in Polaren kann ein Punkt hinter einem geänderten
    einen anderen Startwert und damit in seltenen Fällen ein anderes Ergebnis haben.
  - Wirkung, 441 Einzelpunkte (NACA 0006, 0009, 0012, 2412, 4412, 4415, 23012; Re 3, 6, 9·10⁶,
    160 Panels, α = −16…−6° und 10…19°):
    `hybrid` 31 → 19, halbierte Schubspannung 45 → 5, neue Stufe 52. NLF(1)-0215F bei negativem
    Auftrieb: `docs/validation.md`.
  - Gegenprobe an denselben Einzelpunkten: 49 der 52 Punkte der neuen Stufe haben mit 320 Panels
    eine Lösung des eigentlichen Schemas. Median der Abweichung davon, vorher → jetzt:

    | vorher | \|α\| | Punkte | ΔCL | ΔCD | CL jetzt näher |
    | :--- | :---: | :---: | :---: | :---: | :---: |
    | halbierte Schubspannung | ≤ 14° | 19 | 0,0037 → 0,0010 | 5,7 → 0,9 % | 15 |
    | `hybrid` | ≤ 14° | 10 | 0,0163 → 0,0009 | 10,7 → 1,8 % | 10 |
    | halbierte Schubspannung | > 14° | 18 | 0,020 → 0,012 | 9,2 → 3,9 % | 11 |
    | `hybrid` | > 14° | 2 | 0,087 → 0,027 | 8,9 → 4,7 % | 2 |

    Zum Vergleich: Punkte ohne Rückfall weichen bis 14° zwischen 160 und 320 Panels im Median um
    0,0008 in CL ab. Schlechter als vorher ist die Stufe bei NACA 0009, 18°, Re 6·10⁶ (CL 0,113
    statt 0,053 daneben) und 16°, Re 3·10⁶ (0,092 statt 0,060), bei NACA 2412, 18°, Re 9·10⁶
    (0,052 statt 0,015) und im CD der NACA 0006, 11°, Re 6·10⁶ (23 statt 3 %).
  - Güte: Überall eingeschaltet (nur mit Feature `study`) ändert sie CL in 14 Polaren im Median um
    0,0001…0,0006 und CD um 0,1…0,6 %. Nahe und hinter dem Höchstauftrieb sind die Unterschiede
    groß (NACA 0012, Re 6·10⁶, 160 Panels, 20°: 1,757 statt 1,596). Gegen das eigentliche Schema mit
    240 Panels ist sie dort bei NACA 0012 und 4412 näher (0,02 statt bis 0,25 daneben), bei NACA
    0009 nicht (bis 0,19). NLF(1)-0215F, Re 4,5·10⁶, −9…−12°: sie lässt die Blase zu früh aufplatzen
    (CL um 0,15 falsch bei −10°, 160 Panels). Deshalb kein Ersatz für das Schema, nur Rückfall.
  - Geprüft und verworfen: (a) von der neuen Lösung aus zum eigentlichen Schema zurück (Anteil
    0,5, dann 0): in zwölf Polaren an keinem Punkt erfolgreich, deshalb hilft die Stufe der
    strengen Rechnung (`forbid_fallback`) nicht; (b) Gewichtung nur bei fallendem H und nicht im
    Nachlauf: gleich viele gefüllte Punkte (60 von 85 ohne Lösung, 25 Polaren mit höchstens
    500 Iterationen je Punkt); (c) nur im Umschlagintervall: füllt 25 statt 60 dieser Punkte.
  - Höchstauftrieb: Konstanten A und B gegen Messungen und XFOIL (`closure_reference`, Tabelle in
    `docs/validation.md`). B × 1,3 trifft vier Profile bei Re 6·10⁶, auch die zwei zurückgehaltenen,
    verschlechtert aber den gemessenen Widerstand des E387 bei Re ≤ 4,6·10⁵ von 8 auf 27 %. Daher
    nur als Option (`TurbulentClosure::MaxLiftHighRe`), Standard unverändert (Stand
    damals; heute `TurbulentClosure::Measured`, B abhängig von Re_θ, siehe `docs/validation.md`). A × 1,05 und 1,1
    verworfen (Widerstand bei Re 6·10⁶ weiter unter die Messung), ebenso A × 1,05 mit B × 1,2.
