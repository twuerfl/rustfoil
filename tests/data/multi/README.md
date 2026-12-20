# Multi-element reference data

Exact potential-flow solutions for two-element aerofoils (main element + flap) from

> B. R. Williams, *An Exact Test-Case for the Plane Potential Flow about Two Adjacent
> Lifting Aerofoils*, ARC R&M 3717, RAE Farnborough, 1971 (published 1973).

The solution maps two circles (method of images, series truncated at 1e-8) conformally onto
the two aerofoils with Karman-Trefftz transformations. Main-element chord 1, free stream
along the x axis (alpha = 0), `Cp = 1 - (q/U)^2`.

| File | Content |
|---|---|
| `williams_a.dat`, `williams_a_cp.txt` | Configuration A, flap 30 deg (Table 2a): CL main 2.9065, flap 0.8302, total 3.7386 |
| `williams_b.dat`, `williams_b_cp.txt` | Configuration B, flap 10 deg (Table 2b): CL main 1.6915, flap 0.3366, total 2.0290 |

Table 3 of the report adds the lift per element at alpha = 10 deg for the same two
geometries (A: main 4.3758, flap 0.7622, total 5.1404; B: 3.1617, 0.3814, 3.5448); these are
used in `tests/multi_element.rs` as well.

Transcribed from the report's tables (text layer checked against the rendered pages; the
integrated pressures reproduce the tabulated normal and axial forces to 0.1-0.3 %). The
tables list the points clockwise with the trailing edge once; here they run
counter-clockwise (upper trailing edge -> leading edge -> lower trailing edge) and the
coordinate files repeat the trailing edge at the end of each element.

Source: Cranfield AERADE archive, <https://reports.aerade.cranfield.ac.uk/handle/1826.2/2993>.
The report is a published Crown-copyright work of 1973; the 50-year term of Crown copyright
for published works has expired.

Wind-tunnel data (NLR 7301 with flap, GA(W)-1 with Fowler flap, 30P30N), digitized from
plots, with sources and provenance notes: `measured/README.md`.
