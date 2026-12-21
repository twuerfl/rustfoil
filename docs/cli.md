# Kommandozeilen-Nutzung (CLI)

[← README](../README.md) · [Verfahren](methods.md) · [Verifikation](validation.md) · [Grenzen](limitations.md) · [Hilfsskripte](tools.md)

Alle Befehle mit `cargo run --release -- <befehl>` oder dem gebauten Binary `rustfoil <befehl>`; `--help` zeigt sämtliche Optionen.

## Validierungs-Benchmark über 12 bekannte Referenzprofile
```bash
cargo run --release -- benchmark
```

## Polarenberechnung (Typ 1, 2, 3, mit/ohne Klappenausschlag)
```bash
# Klassische Typ-1-Polare für NACA 2412 bei Re = 1.0e6, Mach = 0.15
cargo run --release -- polar --naca 2412 --re 1000000 --mach 0.15 --alpha-start -4 --alpha-end 12 --alpha-step 1

# Typ-2-Gleitflugpolare (Re*sqrt(Cl) = const) für Eppler E387 mit +5° Wölbklappe bei x/c = 0.75
cargo run --release -- polar --naca E387 --re 300000 --polar-type 2 --flap-deg 5.0 --hinge-x 0.75

# Polare für eine externe Selig/Lednicer .dat Datei als CSV speichern
cargo run --release -- polar --dat mein_profil.dat --re 500000 --format csv --output polare.csv
```

## Einzelpunkt-Analyse inkl. Grenzschicht- & $C_p(x)$-Export
```bash
cargo run --release -- point --naca SD7037 --alpha 3.0 --re 500000 --flap-deg 5.0 --output sd7037_bl.json --cp sd7037_cp.txt
```
`--cp` schreibt die Druckverteilung als Text (Spalten `x/c`, `y/c`, `Cp`, von der oberen Hinterkante über die Nase zur unteren Hinterkante). In der JSON-Datei stehen die zugehörigen Koordinaten in `result.cp_x` / `result.cp_y` (und `x` / `y`). Es sind die Knoten der Panelierung des Lösers; im Newton-Modus wird das Profil dafür neu verteilt, sie weichen also von den Eingabekoordinaten ab.

## Profilgenerierung, Repaneling & Klappengeometrie-Export (`.dat`)
```bash
cargo run --release -- geometry --naca 0012 --panels 160 --flap-deg 10.0 --hinge-x 0.75 --output naca0012_flap10.dat
```

## Mehrelement-Profile
```bash
cargo run --release -- multi --dat tests/data/multi/williams_a.dat --chord 1 -a 0,4,8 --cp cp.txt
```
Die Koordinatendatei enthält je Element eine geschlossene Kontur (Vorflügel, Hauptflügel, Spaltklappen in beliebiger Reihenfolge), getrennt durch eine Zeile `999 999` oder eine Leerzeile. Jedes Element wird in seinem eigenen Sehnensystem neu verteilt (`--panels` je Bezugstiefe, mindestens 40 je Element; `--panels 0` behält die Eingabepunkte). Ausgegeben werden CL und CM gesamt sowie CL je Element; `--cp` schreibt `Element x y Cp` für den letzten Anstellwinkel. Bezugstiefe ist standardmäßig die gesamte x-Ausdehnung (`--chord` überschreibt sie).

Mit `--re` (experimentell) werden Grenzschicht und Nachlauf jedes Elements simultan mit der Potentialströmung gekoppelt (`--ncrit`, `--xtr-top`, `--xtr-bot` gelten für alle Elemente); ausgegeben werden zusätzlich CD gesamt sowie CL, CD und Umschlagorte je Element, `-o` schreibt das vollständige Ergebnis als JSON. Punkte, die auch nach der Rückfallkaskade (wie beim Einzelprofil) nicht konvergieren, erhalten `NaN` als Beiwerte. Die Umschlagorte je Element stehen in globalem x, nicht in der Sehne des Elements. Grenzen: [Mehrelement-Profile](limitations.md#mehrelement-profile).
```bash
cargo run --release -- multi --dat tandem.dat --chord 1 --panels 160 --re 1e6 -a 0,2,4,6,8
```

## Diagnose-Umgebungsvariablen (Newton-Modus)

| Variable | Wirkung |
| :--- | :--- |
| `RUSTFOIL_NEWTON_FALLBACK=1` | meldet nicht konvergierte Punkte (Rückfall auf `hybrid`) auf stderr |
| `RUSTFOIL_NEWTON_TRACE=1` | eine Zeile je Newton-Lösung (α, Re, konvergiert, Iterationen) |
| `RUSTFOIL_NEWTON_DEBUG=1` | Residuen, Schrittweiten und Begrenzungen je Iteration |
| `RUSTFOIL_NEWTON_NODES=a,b` | mit `DEBUG`: Zustände der Knoten `a..b` je Iteration |
