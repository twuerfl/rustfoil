# Python-Hilfsskripte (`tools/`)

[← README](../README.md) · [Verifikation](validation.md)

Die Skripte rufen das CLI über `cargo run --release` auf (`tools/rustfoil_cli.py`). Plot-Skripte mit `uv run …` starten; `uv` installiert matplotlib dafür temporär.

| Skript | Zweck |
| :--- | :--- |
| `tools/fetch_xfoil_reference.py` | Lädt XFOIL-Referenzpolaren von airfoiltools.com nach `tests/data/` (nur Standardbibliothek) |
| `tools/compare_xfoil.py` | Vergleichstabelle und RMS-Abweichungen rustfoil ↔ XFOIL |
| `tools/compare_local_xfoil.py` | Vergleich mit einem lokalen XFOIL-Binary (z. B. Klappenprofile) |
| `tools/plot_example.py` | Erzeugt `docs/example.png` (E387 NASA LTPT und NACA 0012 Ladson: Messung, rustfoil, optional lokales XFOIL mit `--xfoil`) |
| `tools/hess_smith.py` | Unabhängige reibungsfreie Nachrechnung von Mehrelement-Koordinatendateien (Panelverfahren nach Hess und Smith), auch mit verkleideter Aussparung |
| `tools/plot_multi.py` | Erzeugt `docs/multi_element.png` (Williams-Mehrelementfälle gegen die exakte Lösung) |
| `tools/fetch_measurements.py` | Lädt Windkanalmessungen (NASA TMR: NACA 0012; UIUC LSATs: E387, SD7037/S7012 mit Klappe, NACA 2414/2415, Laminarprofile SD7003, FX 63-137, RG15, SD6060, NACA 64A010, MH32, SD7062, SG6043, teils mit Stolperband) nach `tests/data/measured/` |
| `tools/compare_measured.py` | rustfoil (und lokales XFOIL) gegen die Messungen: ΔCl bei gleichem α, ΔCd bei gleichem Cl, Rückfälle |
| `tools/xtr_scan.py` | Umschlagorte, CD und CL in Blasenfällen gegen ein lokales XFOIL-Binary |
| `tools/compare_bl.py` | Grenzschichtgrößen (ue, θ, H, Cf, n) rustfoil gegen einen XFOIL-Dump |
| `tools/implied_ctau.py` | Aus einem XFOIL-Grenzschicht-Dump rückgerechnete Schubspannung C_τ |
| `tools/amplification_check.py` | Anfachung entlang der Zustände eines XFOIL-Dumps, Umschlagort im Vergleich |
| `tools/xfoil_closure_fit.py` | Schließungsdaten aus XFOIL-Dumps (laminar in Blasen, turbulent) |

# Messprogramme (`examples/`)

Sie rechnen die Tabellen unter [Höchstauftrieb](validation.md#höchstauftrieb-bei-re--610) und [Mehrelement-Profile](validation.md#gegen-windkanalmessungen) neu.

| Aufruf | Inhalt |
| :--- | :--- |
| `cargo run --release --features study --example stall_fit fit\|withheld\|low [Variante …]` | Turbulente Schließung gegen Messreihen durch den Abriss und bei kleinen Reynoldszahlen (je Gruppe und Variante 2–7 min); Zusammenfassung mit `tools/stall_summary.py` |
| `cargo run --release --example min_lift` | Kleinster Auftrieb bei Re = 6·10⁶ mit beiden Schließungen gegen Messungen |
| `cargo run --release --example stall_set [max-lift \| published] [Panels …]` | Höchstauftrieb bei Re = 6·10⁶ gegen Messungen; Modus, Stufe und Ablösepunkt je Winkel; `max-lift` mit der empirischen Schließung |
| `cargo run --release --features study --example closure_reference [A,B …]` | Konstanten A und B der G-β-Beziehung (Faktoren) gegen beide Referenzen, Messungen und XFOIL |
| `cargo run --release --features study --example lag_sensitivity [%]` | Einfluss der Konstanten der Schubspannungs-Lag-Gleichung und der Umschlag-Schubspannung auf den Höchstauftrieb |
| `cargo run --release --example nlf_inverted [Re …]` | NLF(1)-0215F von +8 bis −14°, aufrecht und gespiegelt, 160/240/320 Panels (etwa 6 min) |
| `cargo run --release --example paneling_study [Eckenradius]` | Reibungsfreie Beiwerte und Drücke über die Panelzahl, beide Panelierungen |
| `cargo run --release --example check_contours DATEI…` | Fehler in Mehrelement-Konturen: doppelte Punkte, Kreuzungen, Ecken, Knicke |
| `cargo run --release --example multi_measured [0–2 \| all] [Panels] [free] [adapted] [closed]` | NLR 7301, GA(W)-1 und 30P30N gegen die Messdaten |
| `cargo run --release --features study --example wake_study` | Auftrieb über dem reibungsfreien Wert: Panelzahl, Nachlauflänge |
| `cargo run --release --example flap_benchmark [full \| changes \| quick] [Profil \| all] [Datei.csv]` | Konvergenz von Klappenprofilen (`quick` wenige Minuten, `changes` und `full` Stunden) |

Das Cargo-Feature `study` macht einige Konstanten zur Laufzeit veränderbar (`src/study.rs`). Es ist nur für diese Messungen gedacht; ohne das Feature sind die Konstanten fest und die Ergebnisse bitgleich zu vorher.
