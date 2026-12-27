// SPDX-License-Identifier: MIT OR Apache-2.0

//! Measured lift curves through the stall (`tests/data/stall/`): the files are readable and
//! the groups for fitting and for checking share no section.

use std::collections::BTreeSet;

fn read_group(group: &str) -> BTreeSet<String> {
    let mut sections = BTreeSet::new();
    for entry in std::fs::read_dir(format!("tests/data/stall/{group}")).unwrap() {
        let path = entry.unwrap().path();
        let text = std::fs::read_to_string(&path).unwrap();
        let header = |key: &str| {
            text.lines()
                .filter_map(|l| l.strip_prefix("# ")?.split_once(": "))
                .find(|(k, _)| *k == key)
                .unwrap_or_else(|| panic!("{path:?}: {key}"))
                .1
        };
        assert_eq!(header("group"), group, "{path:?}");
        for key in [
            "name", "source", "xtr", "mach", "accuracy", "tunnel", "surface",
        ] {
            header(key);
        }
        sections.insert(header("geometry").to_string());
        let mut lift_points = 0;
        for row in text.lines().filter(|l| !l.starts_with(['#', 'r'])) {
            let f: Vec<Option<f64>> = row
                .split(',')
                .map(|t| (!t.is_empty()).then(|| t.parse().unwrap()))
                .collect();
            assert_eq!(f.len(), 4, "{path:?}: {row}");
            assert!((5e5..2e7).contains(&f[0].unwrap()), "{path:?}: {row}");
            assert!(f[2].unwrap().abs() < 2.5, "{path:?}: {row}");
            assert!(f[1].is_some() || f[3].is_some(), "{path:?}: {row}");
            assert!(
                f[3].is_none_or(|cd| (0.003..0.4).contains(&cd)),
                "{path:?}: {row}"
            );
            lift_points += f[1].is_some() as usize;
        }
        assert!(lift_points > 10, "{path:?}");
    }
    sections
}

#[test]
fn groups_are_readable_and_disjoint() {
    let (fit, withheld) = (read_group("fit"), read_group("withheld"));
    assert!(fit.len() >= 5 && withheld.len() >= 5);
    assert!(fit.is_disjoint(&withheld), "{fit:?} {withheld:?}");
}
