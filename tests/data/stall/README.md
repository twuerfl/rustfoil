# Gemessene Auftriebskurven durch den Abriss

**Stand:** `fit/` hat den Zuwachs 0,35 in `TurbulentClosure::Measured` bestimmt; `withheld/` ist damit einmal geprüft und für weitere Anpassungen kein unbekannter Prüfsatz mehr.

Glatte Profile (freier Umschlag) und eine Reihe mit Rauigkeitsstreifen, Re = 0,7·10⁶ bis 12·10⁶. Zweck: die Konstanten der turbulenten Schließung an Messungen anpassen (Entscheidung des Eigentümers: Messung statt XFOIL) und das Ergebnis an Profilen prüfen, die nicht in die Anpassung eingehen.

- `fit/`: zum Anpassen
- `withheld/`: **zurückgehalten**, nur zur Prüfung. Nicht zur Wahl von Konstanten verwenden.

Aufteilung nach Profilen, nie nach Reynoldszahlen eines Profils; festgelegt, bevor etwas mit diesen Daten gerechnet wurde. Nicht unbekannt sind die Höchstwerte von NACA 2412 und 4415 bei Re = 6·10⁶: Sie waren schon bei `MaxLiftHighRe` als zurückgehaltene Prüfwerte in Gebrauch.

Format wie `tests/data/measured/`: Kopfzeilen `# Schlüssel: Wert`, Spalten `re,alpha,cl,cd`, leere Felder fehlen in der Quelle. Auftrieb und Widerstand stammen meist aus getrennten Diagrammen: dann hat eine Zeile α und CL oder CL und CD. Zusätzliche Schlüssel: `group`, `accuracy` (nur Ablesung), `tunnel`, `surface`. Das Verzeichnis liegt außerhalb von `measured/`, damit bestehende Vergleiche unverändert bleiben. `mach: 0.0` heißt: in der Quelle nicht zum Diagramm angegeben.

## Quellen

Alle Berichte sind Veröffentlichungen der NACA/NASA, geladen von NTRS. Die Dokumente sind nicht eingecheckt.

| Dateien | Quelle | Herkunft der Werte |
| :--- | :--- | :--- |
| `*_tn1945` | Loftin, Smith, NACA TN 1945 (1949), Abb. 11–15 | Diagramm |
| `*_tr824` | Abbott, von Doenhoff, Stivers, NACA Report 824 (1945), Diagramme S. 132, 134, 136, 137 | Diagramm |
| `naca0012_tm4074_*` | Ladson, NASA TM 4074 (1988), Tabellen I und IX | gedruckte Tabelle, jede Zeile mit dem gedruckten l/d geprüft |
| `gaw1_tnd7428` | McGhee, Beasley, NASA TN D-7428 (1973), Abb. 10(a) | Diagramm, nur mit dem Auge |
| `nlf0215f_*_tp1865` | Somers, NASA TP-1865 (1981), Abb. 24 | Diagramm |

**Ablesung der Diagramme** (außer GA(W)-1): Symbole mit dem Auge angesteuert, dann durch Mustervergleich auf die Symbolmitte gesetzt; Achsen aus den Gitterlinien des Diagramms (Restfehler meist um 0,03° und 0,001 in CL). Die Ablesepunkte wurden dem Diagramm überlagert und angesehen: Auftrieb aus TN 1945 und Report 824, Widerstand bei Re ≥ 3·10⁶, NLF(1)-0215F Auftrieb bei 6·10⁶; nicht so geprüft sind der Widerstand bei Re = 10⁶ und die übrigen NLF-Reihen. Nicht jeder Messpunkt ist abgelesen; am Maximum möglichst alle.

## Was beim Vergleich zu beachten ist

- TN 1945: Re ≤ 2·10⁶ im atmosphärischen Kanal, ab 3·10⁶ im Druckkanal und überwiegend aus Report 824 übernommen. **TN 1945 und Report 824 sind bei Re ≥ 3·10⁶ also keine unabhängigen Messungen.** Der Übergang zwischen 2 und 3·10⁶ kann einen Kanalunterschied enthalten.
- Turbulenz: Report 824 nennt für diese Kanäle „a few hundredths of 1 percent“ (S. 57). In TM 4074 heißt es dagegen, sie sei zur Zeit der Versuche unbekannt und vermutlich erhöht gewesen; die Reihe mit freiem Umschlag ist entsprechend vorsichtig zu lesen. `ncrit: 9` ist eine Annahme, keine Messangabe.
- NACA 0012, Re ≈ 6·10⁶, frei: 1,59 (TN 1945) gegen 1,66 (TM 4074). Diese Streuung zweier Messungen (4 %) begrenzt, was eine Anpassung leisten kann. In TM 4074 sinkt der höchste Tabellenwert von 1,69 (Re = 8,9·10⁶) auf 1,62 (11,9·10⁶); zwischen 16° und 18° liegt dort kein Messpunkt.
- GA(W)-1: Kanalkorrekturen von etwa 2 % sind im Bericht **nicht** angebracht und auch hier nicht.
- NACA 0009, Re = 3·10⁶: bei 13,3° zwei Werte (1,32 und 0,87), im Diagramm mit gestrichelter Linie verbunden.
- Hinter dem Abriss ist die Strömung im Kanal nicht mehr sicher zweidimensional; diese Punkte belegen den Ort des Abrisses, nicht den Betrag des Auftriebs dahinter.
- Nicht abgelesen: Widerstand aus Report 824 (0009, 1410, 2412, 2415) und TN 1945 für 0012 und 23015; bei 4412, 4415 und 23012 nur Re = 1, 3, 6 und 9·10⁶. Dazu alle 6er-Profile, die rauen Reihen und die Spreizklappen; NLF(1)-0215F bei 9·10⁶.

## Geprüfte Höchstwerte aus Report 824 (glatt, Re = 6·10⁶)

| Profil | Seite | bisher im Repository | nachgelesen |
| :--- | :---: | :---: | :---: |
| NACA 0009 | 132 | 1,32 | 1,32 ✓ |
| NACA 2412 | 136 | 1,66 | 1,67 ✓ |
| NACA 4412 | 141 | 1,67 | **1,64** (1,67–1,68 gehört zu Re = 9·10⁶) |
| NACA 4415 | 142 | 1,57 | 1,57 ✓ |

4412 und 4415 sind über die gleiche Kurve im TN 1945 vermessen und am Diagramm in Report 824 nur mit dem Auge verglichen (4412: etwa 1,645). NACA 0012 hat in Report 824 kein eigenes Diagramm.

## Größter abgelesener Auftrieb

Größter Messpunkt, keine Interpolation.

| Gruppe | Datei | Re/10⁶ | CL, α |
| :--- | :--- | :---: | :---: |
| fit | naca0012_tn1945 | 0,70 | 1,051 bei 13,3° |
| fit | naca0012_tn1945 | 1,00 | 1,167 bei 14,2° |
| fit | naca0012_tn1945 | 1,50 | 1,232 bei 15,2° |
| fit | naca0012_tn1945 | 2,00 | 1,327 bei 16,3° |
| fit | naca0012_tn1945 | 3,00 | 1,506 bei 15,8° |
| fit | naca0012_tn1945 | 6,00 | 1,590 bei 16,2° |
| fit | naca0012_tn1945 | 9,00 | 1,579 bei 15,8° |
| fit | naca4412_tn1945 | 0,70 | 1,374 bei 15,2° |
| fit | naca4412_tn1945 | 1,00 | 1,389 bei 14,1° |
| fit | naca4412_tn1945 | 1,50 | 1,432 bei 14,1° |
| fit | naca4412_tn1945 | 2,00 | 1,489 bei 14,2° |
| fit | naca4412_tn1945 | 3,00 | 1,508 bei 13,3° |
| fit | naca4412_tn1945 | 6,00 | 1,637 bei 14,5° |
| fit | naca4412_tn1945 | 9,00 | 1,676 bei 13,9° |
| withheld | naca4415_tn1945 | 0,70 | 1,414 bei 15,2° |
| withheld | naca4415_tn1945 | 1,00 | 1,391 bei 13,2° |
| withheld | naca4415_tn1945 | 1,50 | 1,413 bei 13,2° |
| withheld | naca4415_tn1945 | 2,00 | 1,466 bei 13,1° |
| withheld | naca4415_tn1945 | 3,00 | 1,427 bei 12,2° |
| withheld | naca4415_tn1945 | 6,00 | 1,569 bei 14,2° |
| withheld | naca4415_tn1945 | 9,00 | 1,635 bei 14,2° |
| fit | naca23012_tn1945 | 0,70 | 1,173 bei 14,3° |
| fit | naca23012_tn1945 | 1,00 | 1,300 bei 14,3° |
| fit | naca23012_tn1945 | 1,50 | 1,430 bei 15,3° |
| fit | naca23012_tn1945 | 2,00 | 1,502 bei 15,3° |
| fit | naca23012_tn1945 | 3,00 | 1,610 bei 16,2° |
| fit | naca23012_tn1945 | 6,00 | 1,747 bei 17,8° |
| fit | naca23012_tn1945 | 9,00 | 1,791 bei 17,9° |
| withheld | naca23015_tn1945 | 0,70 | 1,316 bei 14,3° |
| withheld | naca23015_tn1945 | 1,00 | 1,349 bei 14,2° |
| withheld | naca23015_tn1945 | 1,50 | 1,395 bei 15,2° |
| withheld | naca23015_tn1945 | 2,00 | 1,480 bei 15,2° |
| withheld | naca23015_tn1945 | 2,60 | 1,473 bei 15,4° |
| withheld | naca23015_tn1945 | 6,00 | 1,673 bei 17,4° |
| withheld | naca23015_tn1945 | 8,90 | 1,687 bei 18,1° |
| fit | naca0009_tr824 | 3,00 | 1,320 bei 13,4° |
| fit | naca0009_tr824 | 6,00 | 1,321 bei 13,4° |
| fit | naca0009_tr824 | 9,00 | 1,317 bei 13,4° |
| withheld | naca1410_tr824 | 3,00 | 1,505 bei 14,3° |
| withheld | naca1410_tr824 | 6,00 | 1,505 bei 14,3° |
| withheld | naca1410_tr824 | 9,00 | 1,506 bei 14,3° |
| withheld | naca2412_tr824 | 3,00 | 1,590 bei 15,8° |
| withheld | naca2412_tr824 | 6,00 | 1,672 bei 18,2° |
| withheld | naca2412_tr824 | 9,00 | 1,671 bei 17,1° |
| fit | naca2415_tr824 | 3,00 | 1,412 bei 13,9° |
| fit | naca2415_tr824 | 6,00 | 1,590 bei 16,1° |
| fit | naca2415_tr824 | 9,00 | 1,634 bei 16,2° |
| fit | naca0012_tm4074_free | 2,00 | 1,408 bei 15,2° |
| fit | naca0012_tm4074_free | 3,94 | 1,484 bei 15,1° |
| fit | naca0012_tm4074_free | 5,97 | 1,660 bei 17,4° |
| fit | naca0012_tm4074_free | 8,86 | 1,693 bei 18,4° |
| fit | naca0012_tm4074_free | 11,90 | 1,617 bei 18,0° |
| fit | naca0012_tm4074_grit80 | 2,00 | 1,375 bei 15,2° |
| fit | naca0012_tm4074_grit80 | 3,99 | 1,569 bei 17,3° |
| withheld | gaw1_tnd7428 | 1,90 | 1,631 bei 15,9° |
| withheld | gaw1_tnd7428 | 3,90 | 1,783 bei 15,9° |
| withheld | gaw1_tnd7428 | 5,70 | 2,000 bei 18,3° |
| withheld | gaw1_tnd7428 | 9,20 | 2,083 bei 17,9° |
| withheld | nlf0215f_flap0_tp1865 | 3,00 | 1,559 bei 11,2° |
| withheld | nlf0215f_flap0_tp1865 | 6,00 | 1,733 bei 13,2° |
| withheld | nlf0215f_flap10_tp1865 | 3,00 | 1,805 bei 11,4° |
| withheld | nlf0215f_flap10_tp1865 | 6,00 | 1,891 bei 12,2° |
| withheld | nlf0215f_flapm10_tp1865 | 6,00 | 1,551 bei 15,3° |
