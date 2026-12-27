// SPDX-License-Identifier: MIT OR Apache-2.0

//! Faults of multi-element coordinate files: `cargo run --example check_contours FILE...`

fn main() {
    for file in std::env::args().skip(1) {
        let geo = rustfoil::MultiAirfoil::from_file(&file).unwrap();
        println!("{file}: {} elements", geo.elements.len());
        for (k, e) in geo.elements.iter().enumerate() {
            let n = e.points.len();
            println!(
                "  element {k}: {n} points, trailing edge {:.5}",
                e.points[0].dist(e.points[n - 1])
            );
        }
        for f in geo.check_contours() {
            println!("  {f}");
        }
    }
}
