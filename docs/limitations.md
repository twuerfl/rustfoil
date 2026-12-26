# Grenzen des Verfahrens

[← README](../README.md) · [Verfahren](methods.md) · [CLI](cli.md) · [Verifikation](validation.md)

## Modus `newton`

- Polaren werden von Punkt zu Punkt fortgesetzt, je Richtung sequentiell (nur zwei Threads). Rechenzeit mit 160 Panels, 1°-Schritte: NACA 4412 −8…16° etwa 1 s, NLF(1)-0215F bei Re = 8·10⁶ −4…8° etwa 3 s. Nicht konvergierende Punkte kosten am meisten (die ganze Rückfallkaskade).
- Nicht konvergierte Punkte liefern das `hybrid`-Ergebnis; Polaren können dort springen. Das Ergebnis nennt den Modus, der es geliefert hat, und die Stufe der Kaskade (`info`, siehe [CLI](cli.md#status-und-aufwand)); `--no-fallback` bzw. `forbid_fallback` verbietet den Rückfall. Bekannt: NACA 0009 mit 0,20c-Klappe 40° bei Re = 2,76·10⁶, α = 0°. `RUSTFOIL_NEWTON_FALLBACK=1` meldet solche Punkte auf stderr.
- Die letzte Stufe der Kaskade löst veränderte Gleichungen (Schubspannung am Umschlag halbiert). Solche Punkte gelten als konvergiert, tragen aber den Status `modified-closure`; Polaren können dort einen Knick haben. Bekannt: NLF(1)-0215F bei Re = 8·10⁶, α = −4°; FX 63-137 bei Re = 10⁵, 2°; NACA 0012 bei Re = 6·10⁶ mit Umschlag bei 5 %, 14° (0,5°- und 1°-Schritte, CD fällt dort von 0,0166 auf 0,0146). Die übrigen Punkte dieser NACA-0012-Polare bis 20° sind Newton-Lösungen der verlangten Gleichungen; das Maximum liegt bei CL 1,80 und 18°, gemessen (Ladson) sind 1,61 bei 17°.
- Einzelaufrufe hängen nur von ihren eigenen Eingaben ab. In Polaren startet jeder Punkt vom Nachbarpunkt; nahe der Konvergenzgrenze oder bei mehreren Lösungsästen hängt das Ergebnis deshalb von der Winkelliste ab.
- Der Aufwand je Punkt ist ohne Vorgabe nur je Versuch begrenzt; ein Punkt kann mehrere tausend Iterationen brauchen (FX 63-137 bei Re = 10⁵, 2°: 4445). `max_total_iterations` begrenzt die Summe; in einer Polare fehlt dem Nachbarpunkt dann eventuell der Startwert.
- Unter Re = 10⁶ konvergiert ein Punkt mit langen laminaren Ablöseblasen oft nur über die Fortsetzung in der Reynoldszahl (Start bei 4·Re, mindestens 10⁶); solche Punkte kosten ein Mehrfaches an Rechenzeit.
- Bei 10…16° liegt CL 0,03–0,06 unter XFOIL (Ablösung zu stark).
- Wo die Anfachung über eine lange Strecke knapp unter Ncrit bleibt (z. B. GU25-5(11)8 bei Re = 2,5·10⁶, Unterseite), springt der Umschlagort schon bei kleinen Änderungen um 0,1–0,2 c; XFOIL zeigt dort dasselbe Verhalten, landet aber nicht immer am selben Ort.
- Ablöseblase am Klappenknick (NACA 0009, Klappe 15°, α = −4°, Re = 10⁶): Cd etwa 10 % über XFOIL; Ursachen und geprüfte Ansätze in [Newton-Kopplung](newton_coupling.md).

## Modus `hybrid`

- Keine simultane Newton-Kopplung wie in XFOIL, sondern eine gedämpfte Fixpunkt-Iteration über den Verdrängungskörper. Bei ausgedehnter Ablösung (Stall) bleibt oft ein kleiner Grenzzyklus; das Ergebnis ist dann der Median der letzten 12 Iterationen, `converged` ist nur `true`, wenn CL dabei um weniger als 0,02 schwankt.
- Die inverse Grenzschicht wird nicht simultan, sondern über die Carter-Nachführung von $\delta^*$ gekoppelt. Bis α ≈ 16° (Re = 10⁶) stimmt CL gut mit XFOIL überein; darüber (tiefer Stall, α ≳ 20°) konvergiert die Iteration meist nicht und die Werte sind unbrauchbar. Bei höheren Reynoldszahlen fehlt ein ausgeprägter Auftriebsabfall nach $C_{L,\max}$ (NACA 4412, Re = 3·10⁶: Plateau ≈ 1,7 bei 13…16°, danach langsamer Anstieg statt Abfall). Vorderkanten-Stall (z. B. NACA 23012) wird nicht abgebildet.
- Klappen: Wandert der Umschlagpunkt mit α über das Scharnier, springt die Ablösung auf der Klappe; die Polare zeigt dort einen Knick bzw. Auftriebseinbruch von bis zu ≈ 0,05–0,15 (stärker bei 20° und gewölbten Profilen). Bei 15–20° Ausschlag konvergieren einzelne Punkte nicht, und der Auftriebsanstieg oberhalb α ≈ 8° ist bei 20° teils steiler als physikalisch plausibel. Bei kleinen Ausschlägen (≤ 10°) liegt die viskose Minderung der Klappenwirksamkeit (≈ 3–6 %) am oberen Rand der NACA-Streuung.
- Kein Nachlauf-Grenzschichtmodell (der Nachlauf wird über ein Basisquell-Panel an der Hinterkante und Squire-Young erfasst).

## Allgemein

- Die Katalogprofile außer NACA (E387, SD7037, Clark Y, FX 63-137, S809, RAE 2822, AG24) sind parametrische Näherungen; für genaue Ergebnisse die Originalkoordinaten als `.dat` laden.
- Die Machzahl korrigiert nur die Oberflächendrücke nach der Rechnung (Karman-Tsien) und damit CL, CM und Ch. Grenzschicht, Umschlag, Nachlauf und **Widerstand sind bei jeder Machzahl inkompressibel**; Wellenwiderstand und Stöße fehlen. Der dadurch entstehende Fehler ist nicht gemessen.
- Machzahlen außerhalb 0…0,85 werden abgelehnt. Innerhalb meldet `mach_check`, ob der kleinste Druck unter dem kritischen liegt (`Supercritical`: örtlich Überschall, das Verfahren gilt dort nicht) oder ob eine Begrenzung greift (`Clamped`: Nenner der Karman-Tsien-Formel auf 0,15 gehalten, oder effektive Machzahl einer Typ-2-Polare bei kleinem Auftrieb auf 0,85). Der kritische Druck folgt aus Energiesatz und Isentropenbeziehung für ideales Gas (κ = 1,4). Die reibungsfreien Funktionen `solve_alpha` können keinen Fehler zurückgeben; sie begrenzen die Machzahl und melden `Clamped`.
- `solve_viscous_cl` liefert den letzten Punkt der Suche, auch wenn der Zielauftrieb nicht erreicht wurde; `target_reached` sagt das.

## Mehrelement-Profile

- Die viskose Rechnung ist experimentell und noch nicht gegen Messungen validiert. Getestet: weit entfernte Elemente stimmen mit der Einzelprofilrechnung überein (CL < 1 %, CD < 5 %), ein Tandem aus zwei NACA 2412 (zweites Element 0,5c hinter und 0,3c über der Hinterkante des ersten) konvergiert bei 160, 240 und 320 Panels je Bezugstiefe für α = 0…8°, CL netzunabhängig auf 0,03 %.
- Spaltklappen: NACA 2412 mit NACA 0012-Klappe (0,3c, Nase bei (0,95; −0,04)) konvergiert bei Re = 10⁶ für 5…20° Klappe und α = −4…12°. Bei 25° konvergiert kein Punkt: die Klappennase hat reibungsfrei Cp ≈ −15…−18, mehr als die Newton-Kopplung schon beim Einzelprofil schafft (Strömungsabriss). Bei 20° gibt es zwei Lösungsäste (Klappe abgelöst bzw. anliegend); welcher erreicht wird, hängt von der Fortsetzung und vom Netz ab (α = 0°: CL 1,05 bei 240, 1,25 bei 320 Panels). Bei kleinem Klappenwinkel und kleinem Auftrieb liegt CL bis 0,025 über dem reibungsfreien Wert (5°, α = 0°; 10°, α = −4°; nicht geklärt). Konfluente Grenzschichten (Zusammenwachsen von Nachlauf und Grenzschicht) sind nicht modelliert.
- Rückfallkaskade wie beim Einzelprofil, aber ohne Verdrängungskörper-Ergebnis: Punkte, die auch die Kaskade nicht schafft, liefern `NaN` und den Status `not-converged` (z. B. Tandem bei Re = 10⁵ und α = 0° oder 16°, Spaltklappe 25° bei α = 0°). Die Homotopie kann bei mehreren Lösungsästen (Spaltklappe 20°) einen anderen Ast erreichen als die direkte Rechnung.
