# Projektstatus

Stand: 27.12.2026 (neue Rückfallstufe für Vorderkantenblasen, empirische Schließung für den Höchstauftrieb als Option).

## Erreicht

- **Einzelprofil, Newton-Kopplung (Standard)**: Grenzschicht, Nachlauf und Potentialströmung simultan gekoppelt; Rückfallkaskade (α-Fortsetzung, Re-Fortsetzung unter 10⁶, `hybrid`-Start, Nullanker). Gegen XFOIL bei Re = 10⁶ RMS ΔCL 0,005–0,007 und ΔCD 0,9–2,2 % (|α| ≤ 8°); gegen 21 Windkanal-Messreihen gleich gut wie XFOIL (RMS ΔCL 0,095 / ΔCD 14,2 % gegen 0,089 / 14,8 %).
- **Klappen** mit glatter Spaltabrundung und Scharniermoment; Ablöseblasen am Klappenknick.
- **Mehrelement-Profile, reibungsfrei**: eine Wirbelbelegung je Element mit Kutta-Bedingung und Ψ_k; Schnittlinien der Quellen drehen sich von anderen Elementen weg. Gegen die exakte Lösung von Williams (ARC R&M 3717): CL gesamt ≤ 0,15 %, je Element ≤ 0,7 %, Cp im Median 0,003.
- **Mehrelement-Profile, viskos (experimentell)**: gemeinsames Newton-System über alle Elemente und Nachläufe (keine Zusammenführung von Nachläufen und Grenzschichten). Weit entfernte Elemente stimmen mit dem Einzelprofil überein; ein Tandem aus zwei NACA 2412 konvergiert bei 160, 240 und 320 Panels für α = 0…8° (CL netzunabhängig auf 0,03 %); Spaltklappe (NACA 2412 + 0012-Klappe) konvergiert für 5…20° Klappe bei α = −4…12°. Rückfallkaskade wie beim Einzelprofil (Homotopie in den Umschlagparametern, Re-Fortsetzung unter 10⁶, schwächere Umschlag-Schubspannung), aber ohne Verdrängungskörper-Ergebnis als letzte Stufe.
- **Akzeptanzkriterien** erfüllt und als Tests hinterlegt: scharfe gegen offene Hinterkante (Cl 1 %), GA(W)-1/GU25/NLF(1)-0215F mit 160 und 240 Panels (3 %), viskoser Auftriebsverlust nie negativ.
- **Herkunft der Ergebnisse**: Punkte, Polaren und Mehrelement-Ergebnisse nennen Modus, Kaskadenstufe, Status, letzten Schritt und Gesamtaufwand (`info`); Rückfälle lassen sich verbieten (`forbid_fallback`), der Aufwand je Punkt begrenzen (`max_total_iterations`) und Rechnungen abbrechen (`…_cancellable`). Polaren behalten jeden Winkel als Zeile, ein verfehlter Zielauftrieb wird gemeldet. Tests in `tests/solution_status.rs`.
- **Machzahl**: kleinster und kritischer Druckbeiwert, größte lokale Machzahl und Status (`mach_check`); Machzahlen über 0,85 werden abgelehnt. Widerstand und Grenzschicht bleiben inkompressibel.
- **Rückfallstufe `upwind-energy`** (Einzelprofil): stromab gewichtete Energiegleichung, wo Newton in kurzen Vorderkantenblasen scheitert. NLF(1)-0215F bei Re = 8·10⁶ und 160 Panels: vier `hybrid`-Punkte mit 0,11 Fehler in CL durch Lösungen auf der Kurve der feinen Panelierung ersetzt ([Newton-Kopplung](docs/newton_coupling.md), Nachtrag 12).
- **Option `MaxLiftHighRe`** (`--max-lift-closure`): Höchstauftrieb bei Re = 6·10⁶ für vier Profile auf 5 % (Standard +8…+19 %); empirisch, Standard unverändert.
- **Suche nach dem Höchstauftrieb** (`find_max_lift`, auch kleinster Auftrieb): findet das Maximum einer 0,25°-Polare und hört dahinter auf; der Status unterscheidet Maximum und Ende der Lösungen. Tests in `tests/max_lift.rs`.
- **Messprogramme** in `examples/` für alle folgenden Zahlen ([Hilfsskripte](docs/tools.md)).
- Dokumentation in `README.md` und `docs/` (Verfahren, CLI, Verifikation, Grenzen, Newton-Kopplung, Hilfsskripte); CI auf Linux und Windows.

## Offene Punkte

### Mehrelement viskos

1. **Spaltklappen** (NACA 2412 + 0012-Klappe): 5…20° Klappe konvergieren jetzt (α = −4…12°, 240 und 320 Panels). Ursache war die Startlösung, nicht der Nachlauf: der Startmarsch folgte dem reibungsfreien Geschwindigkeitsabfall am letzten Panel vor der Hinterkante und kehrte am Nachbarknoten die Strömung um (Details in [Newton-Kopplung](docs/newton_coupling.md), Nachtrag 7). Der Nachlauf schneidet die Klappe nicht (kleinster Abstand = Spalt). Dieselbe Änderung lässt auch das Tandem bei 240 und 320 Panels für α = 0, 4, 8° konvergieren. **Offen:** 25° Klappe konvergiert nicht (Klappennase reibungsfrei Cp ≈ −15…−18, Strömungsabriss jenseits dessen, was Newton beim Einzelprofil schafft); bei 20° zwei Lösungsäste (Klappe abgelöst / anliegend); langfristig konfluente Grenzschichten.
2. ~~Netzabhängige Konvergenz beim Tandem~~ (erledigt): Ursache war die Startlösung am Hinterkantenknoten (Punkt 1). Zusätzlich verschiebt die α-Fortsetzung die Grenzschichten jetzt mit dem Staupunkt (sonst lagen die dünnen Schichten des alten Staupunkts in schneller Strömung, H weit unter der Grenze, Schritt fast null). Tandem α = 0…8°: konvergiert bei 160/240/320 Panels, CL gleich auf 0,03 %, 10–62 Iterationen je Punkt (Test `viscous_tandem_independent_of_paneling`). Bei 240 Panels braucht α = 8° noch die Stufe mit festgehaltenem Umschlag (Umschlag auf der Unterseite des hinteren Elements erreicht die Hinterkante).
3. ~~Langsame Konvergenz~~ (erledigt): Die Linearisierung war nicht schuld. Jeder Schritt, der den Umschlag in ein anderes Intervall schob, wurde halbiert; der halbe Schritt ließ den Umschlag liegen, der nächste volle Schritt wollte wieder springen, das Residuum fiel genau auf die Hälfte je Iteration. Jetzt wird nur noch gekürzt, wenn der Umschlag die letzte Bewegung umkehrt oder den Hinterkantenknoten erreicht bzw. verlässt. Tandem 160 Panels, α = 2°: 109 → 24 Iterationen.
4. ~~Kein Rückfall~~ (erledigt): Rückfallkaskade wie beim Einzelprofil, gemeinsamer Code (`homotopy_params`, `re_continuation`). Ein Verdrängungskörper-Ergebnis für Mehrelement-Profile gibt es nicht; was auch die Kaskade nicht schafft, bleibt `NaN`. Beispiele: Spaltklappe 25° bei α = 4° konvergiert jetzt (CL 2,07), α = 0° nicht; Tandem bei Re = 10⁵: α = 4…12° konvergieren, 0° und 16° nicht (Re-Fortsetzung bleibt bei Re ≈ 1,2·10⁵ stehen).
5. Auftrieb über dem reibungsfreien Wert bei kleinen Klappenwinkeln: kein Diskretisierungsfehler (bei 10° Klappe unabhängig von Panelzahl und Nachlauflänge). Beim Einzelprofil und an der Klappe passt er zur Verdrängungswirkung an der Hinterkante; am Hauptflügel, wo er bei 10° Klappe sitzt, ist der Mechanismus nicht belegt. Nur Polarentyp 1; Umschlag `xtr_*` gilt für alle Elemente gleich (in x, nicht je Element in Sehnenkoordinaten).

5a. **Fowler-Klappen**: Benchmark (`examples/flap_benchmark.rs`, schneller Teil in `tests/flap_benchmark.rs`) von 27 auf 41 % konvergierte Punkte, Ursache war erneut die Startlösung; Abhilfe quasi-simultane Märsche ([Newton-Kopplung](docs/newton_coupling.md), Nachtrag 11). Neu: `with_closed_cove(s)`, `viscous_branches`. Fortsetzung in Reynoldszahl und Spalt geprüft und verworfen. **Offen:** Abhängigkeit von Konturänderungen um 0,0001 c (18 von 144 Betriebspunkten, unverändert), 30–40° Klappe, Auflösung der Lippe der Aussparung; ein Zielwert für den Anteil ist nicht vereinbart.

### Validierung Mehrelement gegen Messungen

6. Messdaten liegen in `tests/data/multi/measured/` (Quellen und Herkunft in `README.md` dort). **Ausgewertet** (`examples/multi_measured.rs`, `tests/multi_measured.rs`, Tabellen in [Verifikation](docs/validation.md)): NLR 7301 konvergiert fast überall (11 / 17 / 17 von 17 Winkeln mit 160 / 240 / 320 Panels), CL 0,10…0,20 über der Messung. GA(W)-1 und 30P30N haben an keinem Winkel eine viskose Lösung. Alle Werte sind aus Diagrammen digitalisiert (±0,03–0,05 in Cp, ±0,03 in CL):
   - NLR 7301 mit Klappe, Spalt 2,6 % (AGARD AR-303, Fall A9): Geometrie, CL/CM für α = 0–16° (CD nur bei 6°), Cp bei 6,0° und 13,1°, Umschlagorte.
   - GA(W)-1 mit 29 % Fowler-Klappe (NASA CR-2443): Geometrien 0/10/20/30/40°, Cp bei 20° Klappe für α = 0/5/10°, CL-Polaren (20° und eingefahren; Zuordnung der 20°-Kurve nur mittel sicher).
   - 30P30N (NASA TM-112858): Geometrie, Polare bei Re = 9·10⁶ (CL, CD, CM, α = 0–23°), Cp bei 8,12° und 21,29° (Re = 5·10⁶, also nicht passend zur Polare), nur Teil der Messstellen (123 bzw. 112 Punkte; Vorderkanten, Slat-Cove und Hinterkanten ausgelassen).

   Noch zu klären (vor einer Weitergabe der Daten oder einer Veröffentlichung als Validierung):
   - 30P30N-Geometrie stammt aus einem GPL-3-Repository unklarer Herkunft; NLR-7301-Geometrie von einer METU-Seite (Herkunft unklar); GA(W)-1-Hauptflügelaussparung rekonstruiert.
   - **GA(W)-1: Geometrie und Messung passen nicht zusammen** (Messung 0,4 über dem reibungsfreien Auftrieb der Datei, auch mit unabhängigem Verfahren): Klappenstellung und Zuordnung am Bericht CR-2443 prüfen.
   - Momentenbezugspunkt bei NLR und 30P30N nicht belegt; bei NLR stützt der Verlauf von ΔCM über CL die Annahme c/4 auf etwa 1 % der Tiefe.
   - Die NASA-Berichte sind gemeinfrei; AGARD AR-303: STO nennt Open Access, NTRS weist auf möglicherweise geschütztes Material hin.
   - Nicht beschafft: NLR mit 1,3 % Spalt, GA(W)-1 CD/CM, weitere GA(W)-1-Cp-Fälle, AGARD A2, NACA-Spaltklappen, 30P30N-Polare bei Re = 5·10⁶.
7. Danach: Panelverdichtung an den Ecken der Aussparungen (30P30N: reibungsfreies CL 2,30 / 1,99 / 1,81 mit 160 / 240 / 320 Panels), dann Konvergenz von Profilen mit Aussparung; Ursache des Auftriebsüberschusses am Hauptflügel beim NLR 7301. Ein Modell konfluenter Grenzschichten ist aus den heutigen Zahlen nicht begründbar.

### Einzelprofil (bekannt, akzeptiert)

8. NACA 0009 mit 15°-Klappe bei α = −4°: Cd etwa 10 % über XFOIL (Ablöseblase am Klappenknick).
9. Höchstauftrieb bei Re = 6·10⁶ (Empfehlung 2): Standard für NACA 0012, 2412, 4412, 4415 um 8…19 % zu hoch, NACA 0009 um 22…26 %; bei Re = 10⁶ und 10…16° dagegen 0,03–0,06 unter XFOIL. Der plötzliche Abriss fehlt. Ausgeschlossen sind Rückfall, Umschlagort, Umschlag-Schubspannung und Panelzahl. Die Option `MaxLiftHighRe` (Konstante B × 1,3) behebt es bei Re = 6·10⁶, auch an zwei zurückgehaltenen Profilen, verschlechtert aber den Widerstand des E387 bei Re ≤ 4,6·10⁵ (8 → 27 %) und passt nicht für Klappenprofile ([Tabelle](docs/validation.md#empirische-schließung-für-den-höchstauftrieb-option)). **Entscheidung des Eigentümers nötig**: Messung oder XFOIL als Referenz. Nächster Schritt davor: die Höchstwerte aus Report 824 am Bericht nachprüfen und Messreihen mit Abriss bei Re = 10⁶ und 3·10⁶ beschaffen; erst dann lässt sich eine Abhängigkeit von der Reynoldszahl begründen.
   - NLF(1)-0215F bei negativem Auftrieb (Empfehlung 5): das frühe Ende ist keine Ablösung, sondern das Scheitern von Newton in der Vorderkantenblase der Unterseite. Mit der Stufe `upwind-energy` findet die Suche in fünf von sechs Fällen einen kleinsten Auftrieb, wenn das aufrufende Programm Punkte mit Vorbehalt zulässt; im sechsten (Re = 8·10⁶, 160 Panels) kommt sie bis −0,80 bei −12,75° statt +0,18 bei −4,25°, meldet dort aufrecht aber `NoSolutionBeyond`. **Offen:** Mit `forbid_fallback` endet die Kurve weiterhin früh; der kleinste Auftrieb ist netzabhängig und mit keiner Messung verglichen (NASA TP-1865 nicht vorhanden); bei Re = 8·10⁶, 160 Panels, fehlt −5°. Nächster Schritt: Knoten hinter dem Umschlag verdichten, sodass das Intervall höchstens etwa 2·l lang ist (Nachtrag 12); dann wäre keine geänderte Gewichtung nötig.
   - Die neue Stufe ist für Mehrelement-Profile nicht eingebaut und nicht geprüft.
   - `docs/example.png` zeigt bei NACA 0012, 14° noch den Punkt mit veränderter Schließung (CL 0,003 Unterschied); mit `tools/plot_example.py` neu zu erzeugen (matplotlib fehlte).
10. Rechenzeit: ein Punkt, der die ganze Kaskade durchläuft, braucht 500–4500 Iterationen; die Einflussmatrizen je Winkel zu behalten spart nur 0–5 % ([Newton-Kopplung](docs/newton_coupling.md), Nachtrag 9). Polaren nur zwei Threads (je Richtung sequentiell); weitere Parallelisierung und `--tu` wurden bewusst nicht umgesetzt.

## Hinweise zur Weiterarbeit

- Diagnose: `RUSTFOIL_NEWTON_DEBUG`, `RUSTFOIL_NEWTON_TRACE`, `RUSTFOIL_NEWTON_FALLBACK`, `RUSTFOIL_NEWTON_NODES` (Mehrelement: `element,first,last`), siehe [CLI](docs/cli.md).
- Referenz-XFOIL wird nur als Black Box betrieben (Clean Room: kein XFOIL-Quelltext).
- Tests: `cargo test --release` (≈ 5 min); Vergleiche mit `tools/compare_xfoil.py`, `tools/compare_measured.py`, `tools/xtr_scan.py`.
