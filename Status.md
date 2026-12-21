# Projektstatus

Stand: 20.12.2026, Commit nach `1b974dc`.

## Erreicht

- **Einzelprofil, Newton-Kopplung (Standard)**: Grenzschicht, Nachlauf und Potentialströmung simultan gekoppelt; Rückfallkaskade (α-Fortsetzung, Re-Fortsetzung unter 10⁶, `hybrid`-Start, Nullanker). Gegen XFOIL bei Re = 10⁶ RMS ΔCL 0,005–0,007 und ΔCD 0,9–2,2 % (|α| ≤ 8°); gegen 21 Windkanal-Messreihen gleich gut wie XFOIL (RMS ΔCL 0,095 / ΔCD 14,2 % gegen 0,089 / 14,8 %).
- **Klappen** mit glatter Spaltabrundung und Scharniermoment; Ablöseblasen am Klappenknick.
- **Mehrelement-Profile, reibungsfrei**: eine Wirbelbelegung je Element mit Kutta-Bedingung und Ψ_k; Schnittlinien der Quellen drehen sich von anderen Elementen weg. Gegen die exakte Lösung von Williams (ARC R&M 3717): CL gesamt ≤ 0,15 %, je Element ≤ 0,7 %, Cp im Median 0,003.
- **Mehrelement-Profile, viskos (experimentell)**: gemeinsames Newton-System über alle Elemente und Nachläufe (keine Zusammenführung von Nachläufen und Grenzschichten). Weit entfernte Elemente stimmen mit dem Einzelprofil überein; ein Tandem aus zwei NACA 2412 konvergiert bei 160 Panels für α = 0…8°.
- **Akzeptanzkriterien** erfüllt und als Tests hinterlegt: scharfe gegen offene Hinterkante (Cl 1 %), GA(W)-1/GU25/NLF(1)-0215F mit 160 und 240 Panels (3 %), viskoser Auftriebsverlust nie negativ.
- Dokumentation in `README.md` und `docs/` (Verfahren, CLI, Verifikation, Grenzen, Newton-Kopplung, Hilfsskripte); CI auf Linux und Windows.

## Offene Punkte

### Mehrelement viskos

1. **Spaltklappen** (NACA 2412 + 0012-Klappe): 5…20° Klappe konvergieren jetzt (α = −4…12°, 240 und 320 Panels). Ursache war die Startlösung, nicht der Nachlauf: der Startmarsch folgte dem reibungsfreien Geschwindigkeitsabfall am letzten Panel vor der Hinterkante und kehrte am Nachbarknoten die Strömung um (Details in [Newton-Kopplung](docs/newton_coupling.md), Nachtrag 7). Der Nachlauf schneidet die Klappe nicht (kleinster Abstand = Spalt). Dieselbe Änderung lässt auch das Tandem bei 240 und 320 Panels für α = 0, 4, 8° konvergieren. **Offen:** 25° Klappe konvergiert nicht (Klappennase reibungsfrei Cp ≈ −15…−18, Strömungsabriss jenseits dessen, was Newton beim Einzelprofil schafft); bei 20° zwei Lösungsäste (Klappe abgelöst / anliegend); langfristig konfluente Grenzschichten.
2. **Netzabhängige Konvergenz** beim Tandem: 240 Panels nur α = 4…8°, 320 Panels nicht (bei 320 Panels springt der Staupunkt des vorderen Elements in einer Rückfallstufe auf die Oberseite). Robustheit wie beim Einzelprofil fehlt noch: `hybrid`-ähnlicher Start, Re-Fortsetzung, Nullanker je Element.
3. **Langsame Konvergenz**, wenn der Umschlagpunkt knotenweise wandert (Tandem: 44 Iterationen, Residuum halbiert sich je Iteration). Zu prüfen: Linearisierung des Umschlagorts im Mehrelement-Fall.
4. Kein Rückfall für nicht konvergierte Punkte (Beiwerte `NaN`).
5. Nur Polarentyp 1; Umschlag `xtr_*` gilt für alle Elemente gleich (in x, nicht je Element in Sehnenkoordinaten).

### Validierung Mehrelement gegen Messungen

6. Messdaten liegen in `tests/data/multi/measured/` (Quellen und Herkunft in `README.md` dort). **Noch nicht gegen rustfoil ausgewertet, von keinem Test benutzt.** Alle Werte sind aus Diagrammen digitalisiert (±0,03–0,05 in Cp, ±0,03 in CL):
   - NLR 7301 mit Klappe, Spalt 2,6 % (AGARD AR-303, Fall A9): Geometrie, CL/CM für α = 0–16° (CD nur bei 6°), Cp bei 6,0° und 13,1°, Umschlagorte.
   - GA(W)-1 mit 29 % Fowler-Klappe (NASA CR-2443): Geometrien 0/10/20/30/40°, Cp bei 20° Klappe für α = 0/5/10°, CL-Polaren (20° und eingefahren; Zuordnung der 20°-Kurve nur mittel sicher).
   - 30P30N (NASA TM-112858): Geometrie, Polare bei Re = 9·10⁶ (CL, CD, CM, α = 0–23°), Cp bei 8,12° und 21,29° (Re = 5·10⁶, also nicht passend zur Polare), nur Teil der Messstellen (123 bzw. 112 Punkte; Vorderkanten, Slat-Cove und Hinterkanten ausgelassen).

   Noch zu klären (vor einer Weitergabe der Daten oder einer Veröffentlichung als Validierung):
   - 30P30N-Geometrie stammt aus einem GPL-3-Repository unklarer Herkunft; NLR-7301-Geometrie von einer METU-Seite (Herkunft unklar); GA(W)-1-Hauptflügelaussparung rekonstruiert.
   - Momentenbezugspunkt bei NLR und 30P30N nicht belegt (c/4 angenommen).
   - Die NASA-Berichte sind gemeinfrei; AGARD AR-303: STO nennt Open Access, NTRS weist auf möglicherweise geschütztes Material hin.
   - Nicht beschafft: NLR mit 1,3 % Spalt, GA(W)-1 CD/CM, weitere GA(W)-1-Cp-Fälle, AGARD A2, NACA-Spaltklappen, 30P30N-Polare bei Re = 5·10⁶.
   - Die Daten-Dateien wurden in rustfoil bisher nur eingelesen (reibungsfreie Rechnung läuft für alle drei Konfigurationen).
7. Danach: reibungsfreie und viskose Rechnung gegen diese Daten, Tests mit Toleranzen passend zur Digitalisierungsgenauigkeit, Doku ergänzen.

### Einzelprofil (bekannt, akzeptiert)

8. NACA 0009 mit 15°-Klappe bei α = −4°: Cd etwa 10 % über XFOIL (Ablöseblase am Klappenknick).
9. Stall: CL bei 10…16° 0,03–0,06 unter XFOIL; NACA 0012 bei Re = 6·10⁶ oberhalb α ≈ 13° Rückfall auf `hybrid`; kein Auftriebseinbruch nach CL,max.
10. Rechenzeit: Polaren nur zwei Threads (je Richtung sequentiell); weitere Parallelisierung und `--tu` wurden bewusst nicht umgesetzt.

## Hinweise zur Weiterarbeit

- Diagnose: `RUSTFOIL_NEWTON_DEBUG`, `RUSTFOIL_NEWTON_TRACE`, `RUSTFOIL_NEWTON_FALLBACK`, `RUSTFOIL_NEWTON_NODES` (Mehrelement: `element,first,last`), siehe [CLI](docs/cli.md).
- Referenz-XFOIL wird nur als Black Box betrieben (Clean Room: kein XFOIL-Quelltext).
- Tests: `cargo test --release` (≈ 5 min); Vergleiche mit `tools/compare_xfoil.py`, `tools/compare_measured.py`, `tools/xtr_scan.py`.
