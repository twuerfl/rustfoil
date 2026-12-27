# Windkanal-Messdaten für 2D-Mehrelementprofile

Ausgewertet mit `examples/multi_measured.rs`, NLR 7301 und der reibungsfreie Auftrieb des GA(W)-1 in `tests/multi_measured.rs` (Ergebnisse in `docs/validation.md`). Vor einer Weitergabe außerhalb dieses Repositorys die Herkunfts- und Lizenzhinweise unten beachten; die Geometrie `30p30n.dat` stammt aus einem GPL-3-Repository (Lizenztext in `30P30N_GEOMETRY_LICENSE.txt`).

Alle Messwerte sind **aus Plots digitalisiert**, wenn nichts anderes steht. In keiner der Quellen gibt es frei verfügbare Messwerttabellen. Die Genauigkeitsangaben sind meine Abschätzungen aus der Digitalisierung (Pixelauflösung, Achsenkalibrierung). Die Messunsicherheit des Experiments kommt on top.

Dateiformat:
- `<name>.dat`: Zeile 1 ist der Name. Danach folgt je Element eine geschlossene Kontur, gegen den Uhrzeigersinn, von der Hinterkante oben über die Vorderkante zur Hinterkante unten, mit wiederholtem Startpunkt. Die Elemente sind stromab geordnet und durch `999 999` getrennt. Bezugstiefe ist 1.
- `*_polar.csv`: Spalten `alpha,cl,cd,cm`, fehlende Werte sind leer. Die Kopfzeilen mit `#` nennen Quelle, Re, M, Transition und Momentenbezug.
- `*_cp_a<alpha>.csv`: Spalten `element,surf,x,y,cp`. Gegenüber der Vorgabe (`element,x,y,cp`) ist `surf` (upper/lower) zusätzlich. `y` wurde auf der `.dat`-Kontur interpoliert, nicht gemessen.

Quell-PDFs, Digitalisierungsskripte und Zwischenbilder sind nicht eingecheckt; die Quellen sind unten mit URL angegeben.

---

## 1. NLR 7301 mit Klappe (AGARD AR-303 Vol. 2, Fall A9)

Bedingungen: Klappe 20°, Überlappung 5,3 %c, Spalt 2,6 %c, Re = 2,51e6 (bezogen auf die eingefahrene Tiefe), M = 0,185, Transition frei, NLR-LST 3 m × 2 m. Bezugstiefe ist die eingefahrene Tiefe, bei Faktor-Normierung c = 1.

| Datei | Inhalt, Quelle, Verfahren | Genauigkeit |
|---|---|---|
| `nlr7301_flap_gap2.6.dat` | Hauptflügel (149 Punkte) und Klappe (139 Punkte). Geometrie aus `metu_nlr7301.dat` (METU-Kursseite, Wayback-Kopie), mit Faktor 0,9436 auf c = 1 normiert. | Überlappung 5,33 % (Soll 5,3), Spalt 2,61 % (Soll 2,6), Klappentiefe 0,3207 (Soll 32 %). Die Oberseite weicht von UIUC-NLR-7301 (`nlr7301_uiuc.dat`) um etwa 0,001 ab, die Unterseite stimmt bis x = 0,6. Es gibt nur Hinterkantenknicke (> 25°). |
| `nlr7301_flap_gap2.6_polar.csv` | CL(α) und CM(α) für α = 0…16° aus van Dam et al., AIAA SciTech 2021, Fig. 17/18 (NTRS 20210025480, Symbole „Van den Berg (NLR)“). Für α ≥ 7 stehen die Werte bei α + 0,1° (7,1; 8,1 …). CD nur bei α = 6,0°: 0,0229 aus Hosseini et al. (NTRS 20190031725, Tab. 2). | CL etwa ±0,03. CL(6,0) = 2,414 stimmt mit dem zitierten Wert 2,416 überein. AGARD nennt für das Experiment CL ±0,01, CM ±0,005, CD ±2 %. Der Stall liegt zwischen 14,1° und 15,1°. |
| `nlr7301_flap_gap2.6_cp_a6.0.csv` (58 Punkte), `…_cp_a13.1.csv` (40 Punkte) | AGARD A9, Fig. 2, digitalisiert (Kreismarker per Bilderkennung). | Cp etwa ±0,03…0,05. Vorderkanten- und Klappen-Hinterkantentaps fehlen, weil die Seite nicht eindeutig ist. |
| `nlr7301_flap_gap2.6_transition.csv` | Transitionsbereiche aus Lei et al., TJSASS 49(163), 2006, Tab. 2. | Lei et al. rechnen den 1,3-%-Spalt. Ob die Transitionsdaten zum 2,6-%-Spalt gehören, ist unsicher. Der Abgleich mit AGARD Fig. 2 stimmt auf etwa 0,03 c. |

**Lizenz und Herkunft:**
- AGARD AR-303 Vol. 2 (1998): Die NATO-STO-Seite führt das Dokument als „Open Access / public release“. Die NTRS-Eintragung nennt dagegen „may include copyright protected material“. Ich habe die Kopie von Abbott Aerospace verwendet, weil der STO-Server HTTP 524 lieferte. Die Rechte sind nicht abschließend geklärt. Die abgeleiteten Werte sind digitalisierte Messwerte, nicht der Originaltext.
- URL: https://www.sto.nato.int/document/a-selection-of-experimental-test-cases-for-the-validation-of-cfd-codes-volume-2/
- NASA-NTRS-Dokumente (van Dam, Hosseini): US-Bundesbehörde, gemeinfrei, sofern nicht anders markiert.
- Die METU-Geometrie hat keine erkennbare Lizenz und eine unklare Herkunft (vermutlich vom NLR abgeleitet, aber nicht belegt).

**Offene Punkte:**
- Der Momentenbezugspunkt ist nicht belegt (vermutlich c/4, unverifiziert).
- Die Variante mit 1,3-%-Spalt fehlt, weil die Geometrie nicht verfügbar ist.
- Die Tabellenwerte von AGARD (NLR TR 79009 U) sind nicht öffentlich.
- Die Polare stammen aus Sekundärquellen (Plots von van Dam et al. mit Daten des NLR), nicht aus dem AGARD-Originalplot.

---

## 2. GA(W)-1 mit 29 %c Fowler-Klappe (NASA CR-2443, Wentz & Seetharam 1974)

Bedingungen: Re = 2,2e6, WSU-Tunnel 7×10 ft, Transition beidseitig bei 5 %c fixiert (Rauheit #80), klassische 2D-Wandkorrekturen. Bezugstiefe ist die Tiefe des eingefahrenen Profils (nested), Momente auf 25 % dieser Tiefe. M = 0,14 in den Cp-Abbildungen, in der Legende von Fig. 7 steht „Mach .21“.

| Datei | Inhalt, Quelle, Verfahren | Genauigkeit und Hinweise |
|---|---|---|
| `gaw1_29flap_d{0,10,20,30,40}.dat` | Hauptflügel (89 Punkte) und Klappe (50 Punkte). Koordinatentabellen (Fig. 1, 2, 4) und Drehpunkte (Fig. 3) aus dem Bericht abgelesen. d0 ist die eingefahrene Stellung. Klappe um den Drehpunkt rotiert, positiv bedeutet Hinterkante nach unten. | Die Transformation ist bestätigt: Das Klappenprofil in der METU-Datei `gaw.txt` entspricht exakt der 10°-Stellung. **Die Cove des Hauptflügels (Rekonstruktion entlang der eingefahrenen Klappenoberseite) ist eine Annahme.** Die Drehpunkte sind die Computer-Design-Positionen laut Fig. 3, nicht notwendig die tatsächlich gefahrenen Windkanalstellungen. Spalt/Überlappung wurden berechnet (Spalt 0,020–0,023 c, Überlappung in x 0,097–0,017 c für 10…40°). |
| `gaw1_29flap_d20_cp_a0.csv` (59), `_a5.csv` (61), `_a10.csv` (64) | Cp für δf = 20°, aus Fig. 31/32/33 digitalisiert. | Cp etwa ±0,05. Plausibilität: das aus Cp integrierte cn des Hauptflügels beträgt 1,57 / 2,24 / 2,61 gegen berichtete 1,63 / 2,35 / 2,87. Der Fehler von etwa 5–10 % kommt von fehlenden Vorderkantentaps und Teilintegration. Die Klappe: 0,30 / 0,31 / 0,30 gegen 0,32 / 0,32 / 0,31. |
| `gaw1_29flap_d20_polar.csv` | CL für α = −2,5…15° aus Fig. 7. CD und CM sind leer. | CL etwa ±0,05. **Die Zuordnung der Kurve zu δf = 20° ist nur mit mittlerer Sicherheit belegt** (nach Symbolreihenfolge, gestützt durch cn aus Cp). Der Punkt bei α = 15° liegt in einem Überlappungscluster aller Klappenstellungen und ist post-stall und unsicher. |
| `gaw1_29flap_nested_polar.csv` | CL für α = −2…20° aus Fig. 7, eingefahren. CD und CM sind leer. | CL etwa ±0,05, Schiefstand des Millimeterpapiers (etwa 0,7°) korrigiert. |

**Lizenz und Herkunft:** NASA CR-2443 (NTRS 19750004871) ist ein US-Regierungsbericht und gemeinfrei. URL: https://ntrs.nasa.gov/api/citations/19750004871/downloads/19750004871.pdf. Der Bericht enthält Messdaten nur als Plots. Eine Cp-Messung für die 29-%c-Klappe gibt es dort nicht (nur für die 20°-Konfiguration, die ich digitalisiert habe).

**Offene Punkte:**
- CD und CM (Fig. 8, 9 des Berichts) sind nicht digitalisiert.
- Es gibt keine Cp-Dateien für die eingefahrene Stellung und für 40°.
- CR-2948 (Fowler-Klappen-Folgebericht) wurde nicht geprüft.
- Die Cove-Rekonstruktion ist unverifiziert. Das Ergebnis eines Panelverfahrens ist dort besonders empfindlich auf Spalt und Cove.

---

## 3. 30P30N (NASA TM-112858, Rumsey et al. 1997; Geometrie A)

Bedingungen: Slat 30°, Klappe 30°. Bezugstiefe ist die eingefahrene Tiefe (22 in). Spalt und Überhang der Klappe betragen 1,27 / 0,25 %c, die des Slats 2,95 / −2,5 %c. M = 0,2. Die Experimente stammen aus dem NASA-Langley-LTPT (Chin et al., AIAA 93-3137, nicht frei zugänglich).

| Datei | Inhalt, Quelle, Verfahren | Genauigkeit und Hinweise |
|---|---|---|
| `30p30n.dat` | Slat (201 Punkte), Hauptflügel (221), Klappe (243), aus den GitHub-Rohdateien `30P-30N-{Slat,Main,Flap}-raw.dat` (im Uhrzeigersinn, gedreht). | Gap und Überhang beider Elemente stimmen mit TM-112858 Tab. 1 überein (Klappe 1,27 / 0,25 %c, Slat 2,95 / −2,5 %c). Die Ausdehnung geht von x = −0,0854 bis 1,1309. Die Hinterkanten der Klappe und des Slats sind stumpf. Die Knicke liegen an Slat-Cusp, Cove-Ecken und Hinterkanten. Hauptflügel-Cove mit Knicken von etwa 90° bei x = 0,70. |
| `30p30n_polar.csv` | CL(α), CD und CM aus Fig. 3 (Geometrie A, **Re = 9e6**, Kurve „exp“, oberes Teilbild), α = 0…23°. | CL etwa ±0,03, CD ±0,0008, CM ±0,01. CD und CM wurden als Funktion von CL gelesen und über CL(α) auf α abgebildet. Sie sind daher nur gültig bis CD für α ≤ 15° (CL ≤ 3,9), CM bis α ≤ 18°. Bei α = 8, 16 und 21° ist die Messkurve von CFD-Symbolen verdeckt, diese Zeilen fehlen. CL(0) = 2,18 ist aus der linearen Anfangssteigung extrapoliert. Berichtete Unsicherheit im Experiment: CL ±0,02, CD ±0,0010. |
| `30p30n_cp_a8.12.csv`, `30p30n_cp_a21.29.csv` | Cp-Verteilungen für α = 8,12° und 21,29° bei **Re = 5e6** (nicht 9e6), aus Fig. 12–17 digitalisiert, Kreismarker „Exp“. | **Teildatensatz.** Die automatische Kreiserkennung findet etwa die Hälfte bis zwei Drittel der gezeichneten Messtaps. Unterseiten sind dünner belegt, einzelne falsche Treffer auf CFD-Kurven können verbleiben. Cp etwa ±0,03–0,1, in steilen Saugspitzenbereichen mehr. Punkte: 123 (α = 8,12°) und 112 (α = 21,29°). |

Auslassungen in den Cp-Dateien (Seite nicht eindeutig zuzuordnen):
- Vorderkantentaps aller Elemente
- Slat-Cove und Slat-Hinterkante
- Klappen-Hinterkante (x > 1,115)
- bei α = 21,29° alle Slat-Taps mit x < −0,074 sowie Cp < −14

Die Slat-Unterseite enthält nur die Außenhaut vor dem Cusp (x ≤ −0,05). Die Taps der Hauptflügel-Cove (x > 0,702) sind der Cove-Decke zugeordnet. Taps bei x ≈ 0,70 fehlen.

**Lizenz und Herkunft:**
- TM-112858 (NTRS 19970027380) ist ein NASA-Bericht und gemeinfrei. URL: https://ntrs.nasa.gov/api/citations/19970027380/downloads/19970027380.pdf
- Die Geometrie stammt aus dem GitHub-Repository „30P-30N-Validation-Case“ von linuxguy123 (GPL-3). Die Herkunft der Koordinaten ist dort nicht dokumentiert. Die Prüfung gegen Tab. 1 ist nur eine Stichprobe (Gap, Überhang, Ausdehnung), keine Koordinatenverifikation. Die GPL-3 gilt für das Repository, die Rechtslage an den Koordinaten selbst ist unklar. Vor einer Weitergabe sollte die Herkunft der Koordinaten geklärt werden (z. B. offizielle NASA-Geometriedateien des 30P30N-Falls).

**Offene Punkte:**
- Der Momentenbezugspunkt ist im Bericht nicht angegeben (c/4 der eingefahrenen Tiefe angenommen, unverifiziert).
- Die Polare für Re = 5e6 (Fig. 2) sind nicht digitalisiert. Die Cp-Fälle gehören zu Re = 5e6, die Polare zu Re = 9e6, was beim Vergleich zu beachten ist.
- Die Transition ist nur in Plots belegt (Heißfilm, Preston-Rohr, TM-112858 Fig. 18 ff.) und nicht digitalisiert.
- Die Klappenablösung bei α ≈ 8° (Re = 5e6) ist im Experiment berichtet und für eine Validierung relevant.
- Geometrie B (30P30AD) ist nicht erzeugt.

---

## Nicht bearbeitet

- NLR 7301 mit 1,3-%-Spalt (Geometrie nicht frei verfügbar).
- NACA 23012 / Clark Y / NACA 4412 mit Spaltklappe (Priorität 4, nicht angegangen).
- AGARD A2 (Moir/BAC, Slat + Klappe, Re = 3,5e6) wurde als weiterer Mehrelement-Datensatz identifiziert, aber nicht ausgewertet.
- Die Klappenkonturen des GA(W)-1 und des 30P30N enthalten die stumpfe Hinterkante als letztes Segment; `MultiAirfoil` öffnet sie beim Lesen. Eigene Programme müssen das auch tun.
- GA(W)-1: CD/CM, Cp für eingefahren und 40°.

## Verwendete Quellen (Zusammenfassung)

| Quelle | Status |
|---|---|
| AGARD AR-303 Vol. 2 (A9, A2) | STO: Open Access. NTRS: möglicherweise urheberrechtlich geschütztes Material. Genutzte Kopie: Abbott Aerospace. |
| NASA CR-2443 (GA(W)-1) | gemeinfrei |
| NASA TM-112858 (30P30N) | gemeinfrei |
| van Dam et al. 2021 (NTRS 20210025480), Hosseini et al. 2019 (NTRS 20190031725) | NASA/NTRS, überwiegend gemeinfrei |
| Lei et al., TJSASS 49(163), 2006 | J-STAGE, Journal-Artikel, nur die Zahlen aus Tab. 2 genutzt |
| METU AE546 (`nlr7301.dat`, `gaw.txt`, 30P30N-Punkte) | keine Lizenz, Herkunft unklar, über Wayback-Archiv |
| GitHub linuxguy123 / 30P-30N-Validation-Case | GPL-3, Herkunft unklar |
