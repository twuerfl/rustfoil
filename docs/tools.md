# Python-Hilfsskripte (`tools/`)

[← README](../README.md) · [Verifikation](validation.md)

Die Skripte rufen das CLI über `cargo run --release` auf (`tools/rustfoil_cli.py`). Plot-Skripte mit `uv run …` starten; `uv` installiert matplotlib dafür temporär.

| Skript | Zweck |
| :--- | :--- |
| `tools/fetch_xfoil_reference.py` | Lädt XFOIL-Referenzpolaren von airfoiltools.com nach `tests/data/` (nur Standardbibliothek) |
| `tools/compare_xfoil.py` | Vergleichstabelle und RMS-Abweichungen rustfoil ↔ XFOIL |
| `tools/compare_local_xfoil.py` | Vergleich mit einem lokalen XFOIL-Binary (z. B. Klappenprofile) |
| `tools/plot_example.py` | Erzeugt `docs/example.png` (E387 NASA LTPT und NACA 0012 Ladson: Messung, rustfoil, optional lokales XFOIL mit `--xfoil`) |
| `tools/plot_multi.py` | Erzeugt `docs/multi_element.png` (Williams-Mehrelementfälle gegen die exakte Lösung) |
| `tools/fetch_measurements.py` | Lädt Windkanalmessungen (NASA TMR: NACA 0012; UIUC LSATs: E387, SD7037/S7012 mit Klappe, NACA 2414/2415, Laminarprofile SD7003, FX 63-137, RG15, SD6060, NACA 64A010, MH32, SD7062, SG6043, teils mit Stolperband) nach `tests/data/measured/` |
| `tools/compare_measured.py` | rustfoil (und lokales XFOIL) gegen die Messungen: ΔCl bei gleichem α, ΔCd bei gleichem Cl, Rückfälle |
| `tools/xtr_scan.py` | Umschlagorte, CD und CL in Blasenfällen gegen ein lokales XFOIL-Binary |
| `tools/compare_bl.py` | Grenzschichtgrößen (ue, θ, H, Cf, n) rustfoil gegen einen XFOIL-Dump |
| `tools/implied_ctau.py` | Aus einem XFOIL-Grenzschicht-Dump rückgerechnete Schubspannung C_τ |
| `tools/amplification_check.py` | Anfachung entlang der Zustände eines XFOIL-Dumps, Umschlagort im Vergleich |
| `tools/xfoil_closure_fit.py` | Schließungsdaten aus XFOIL-Dumps (laminar in Blasen, turbulent) |
