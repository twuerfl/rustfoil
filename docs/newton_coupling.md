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
- Stufe 3: als Nächstes. Offene Fragen: Behandlung des Staupunkts bei Verschiebung zwischen
  Knoten, Nachlauf-Startknoten (theta, C_tau aus beiden Hinterkantenwerten), Umschlag im
  Newton (f_t aus dem aktuellen Iterat, Regime-Wechsel zwischen Iterationen).
