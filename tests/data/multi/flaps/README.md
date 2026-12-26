# Flap geometries of the convergence benchmark

Used by `examples/flap_benchmark.rs` and `tests/flap_benchmark.rs`. No measurements belong to them.

Every file holds three closed contours, separated by `999 999`: the main element with an
"effective cove" (fairing along an assumed dividing streamline), the same main element with the
recessed cove that the retracted flap leaves, and the retracted flap (chord of the clean section
= 1). The benchmark turns and places the flap.

| File | Clean section | Flap chord | Shroud to | Gap / overlap in the benchmark |
| :--- | :--- | :---: | :---: | :---: |
| `nlf_fowler25.dat` | NLF(1)-0215F (`tests/data/airfoils/nlf1-0215f.dat`) | 0.25 | 0.90 | 0.025 / 0.02 |
| `nlf_fowler30.dat` | NLF(1)-0215F | 0.30 | 0.95 | 0.015 / 0 |
| `naca4415_fowler30.dat` | NACA 4415, closed trailing edge | 0.30 | 0.90 | 0.02 / 0.01 |

Origin: cut from the clean sections with the Fowler flap generator of the program MULABIT (same
owner), 2026-12-26: flap lower side = clean lower side, nose with the NACA four-digit thickness law
(NACA Report 460), fairing of the cove by a quadratic curve tangent to the shroud after the
"effective cove" of NASA CR-2833. These are constructed shapes, not those of a wind-tunnel model.
