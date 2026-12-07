//! The README's generated migration-status region must match what the library and the
//! checked-in data files produce. `UPDATE_README=1` rewrites the region instead of failing;
//! `CCX_SOURCE=<CalculiX checkout>` first refreshes docs/ccx-inventory.toml and docs/ccx-decks.toml
//! from the manual, the keyword parser and the test decks of that checkout.

mod decks;
mod evidence;
mod inventory;
mod notes;
mod refresh;
mod render;

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

const BEGIN: &str = "<!-- BEGIN GENERATED: migration status (tests/readme) -->";
const END: &str = "<!-- END GENERATED: migration status -->";
const REGENERATE: &str = "UPDATE_README=1 cargo test --release --test readme";

pub fn repo_path(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(relative)
}

pub fn read(relative: &str) -> String {
    std::fs::read_to_string(repo_path(relative))
        .unwrap_or_else(|e| panic!("cannot read {relative}: {e}"))
}

pub fn read_toml(relative: &str) -> toml::Table {
    read(relative)
        .parse()
        .unwrap_or_else(|e| panic!("{relative} is not valid TOML: {e}"))
}

pub fn write(relative: &str, contents: &str) {
    std::fs::write(repo_path(relative), contents)
        .unwrap_or_else(|e| panic!("cannot write {relative}: {e}"));
}

/// The inputs of the generated region, refreshed from `CCX_SOURCE` first when it is set.
fn inputs() -> &'static render::Inputs {
    static INPUTS: OnceLock<render::Inputs> = OnceLock::new();
    INPUTS.get_or_init(|| {
        if let Some(source) = std::env::var_os("CCX_SOURCE") {
            refresh::refresh(Path::new(&source));
        }
        render::Inputs::load()
    })
}

#[test]
fn readme_status_region_is_up_to_date() {
    let region = render::region(inputs());
    let readme = read("README.md");
    let (before, current, after) = split_region(&readme);
    if current == region {
        return;
    }
    if std::env::var_os("UPDATE_README").is_some() {
        write("README.md", &format!("{before}{region}{after}"));
        return;
    }
    panic!(
        "README.md's migration status is out of date (- README, + generated):\n{}\nRegenerate with: {REGENERATE}",
        line_diff(current, &region)
    );
}

#[test]
fn deck_summary_covers_every_classified_deck() {
    let inputs = inputs();
    let summarised: BTreeSet<&str> = inputs.decks.iter().map(|d| d.name.as_str()).collect();
    let classified: BTreeSet<&str> = inputs
        .classification
        .decks
        .iter()
        .map(String::as_str)
        .collect();
    assert!(
        summarised == classified,
        "docs/ccx-decks.toml and tests/suite/classification.txt name different decks \
         (only summarised: {:?}, only classified: {:?}); refresh with \
         CCX_SOURCE=<CalculiX checkout> {REGENERATE}",
        summarised.difference(&classified).collect::<Vec<_>>(),
        classified.difference(&summarised).collect::<Vec<_>>(),
    );
}

#[test]
fn every_note_names_an_inventory_item() {
    let inputs = inputs();
    let tables = &inputs.tables;
    let unknown: Vec<&str> = inputs
        .notes
        .items
        .keys()
        .filter(|name| tables.rows().all(|row| &row.name != *name))
        .map(String::as_str)
        .collect();
    assert!(
        unknown.is_empty(),
        "{} has notes for items that are not in the inventory tables: {unknown:?}",
        notes::PATH
    );
}

#[test]
fn accepted_keywords_have_a_reason() {
    let inputs = inputs();
    let without_reason: Vec<&str> = inputs
        .tables
        .rows()
        .filter(|row| row.status() == render::Status::AcceptedNoEffect)
        .filter(|row| !inputs.notes.items.contains_key(&row.name))
        .map(|row| row.name.as_str())
        .collect();
    assert!(
        without_reason.is_empty(),
        "Accepted (no effect) keywords without a reason in {}: {without_reason:?}",
        notes::PATH
    );
}

#[test]
fn only_supported_items_are_partial() {
    let inputs = inputs();
    let misplaced: Vec<&str> = inputs
        .tables
        .rows()
        .filter(|row| inputs.notes.items.get(&row.name).is_some_and(|n| n.partial))
        .filter(|row| row.status() != render::Status::Partial)
        .map(|row| row.name.as_str())
        .collect();
    assert!(
        misplaced.is_empty(),
        "{} marks items partial that ccx-rs does not support: {misplaced:?}",
        notes::PATH
    );
}

#[test]
fn supported_items_are_used_by_a_compared_deck() {
    let tables = &inputs().tables;
    let evidence = evidence::Evidence::collect();
    let unused: Vec<&str> = tables
        .rows()
        .filter(|row| row.status().is_supported())
        .filter(|row| match row.kind {
            render::Kind::Element => !evidence.elements.contains(&row.name),
            _ => !evidence
                .keywords
                .contains(&inventory::keyword_key(&row.name)),
        })
        .map(|row| row.name.as_str())
        .collect();
    assert!(
        unused.is_empty(),
        "Supported items that no compared test deck uses (tests/suite/decks, tests/decks, the patch \
         tests): {unused:?}. Add a deck compared with ccx 2.24 or a known solution."
    );
}

#[test]
fn statuses_follow_the_library_keyword_and_element_tables() {
    let tables = &inputs().tables;
    let status = |name: &str| {
        tables
            .rows()
            .find(|row| row.name == name)
            .unwrap_or_else(|| panic!("{name} is not in the tables"))
            .status()
    };
    for name in ["*EXPANSION", "*CONDUCTIVITY", "*PART", "*RESTART"] {
        assert_eq!(status(name), render::Status::AcceptedNoEffect, "{name}");
    }
    for name in ["*HEADING", "*INCLUDE", "*NODE"] {
        assert_eq!(status(name), render::Status::Supported, "{name}");
    }
    for name in ["*FREQUENCY", "*CONTACT PAIR"] {
        assert_eq!(status(name), render::Status::NotSupported, "{name}");
    }
    for label in ccx_rs::ElementType::ALL.iter().map(|t| t.label()) {
        assert_eq!(status(label), render::Status::Supported, "{label}");
    }
    assert!(tables.rows().all(|row| row.name != "*"));
}

/// Splits README.md into the text before the region, the region (markers included) and the rest.
fn split_region(readme: &str) -> (&str, &str, &str) {
    let missing = || panic!("README.md must contain the lines\n{BEGIN}\n{END}");
    let start = readme.find(BEGIN).unwrap_or_else(missing);
    let end = readme[start..].find(END).unwrap_or_else(missing) + start + END.len();
    (&readme[..start], &readme[start..end], &readme[end..])
}

/// Wraps the generated body in the region markers.
pub fn wrap_region(body: &str) -> String {
    format!("{BEGIN}\n{body}{END}")
}

/// Changed lines between `old` and `new` (longest common subsequence), with one line of context.
fn line_diff(old: &str, new: &str) -> String {
    let old: Vec<&str> = old.lines().collect();
    let new: Vec<&str> = new.lines().collect();
    let mut common = vec![vec![0usize; new.len() + 1]; old.len() + 1];
    for i in (0..old.len()).rev() {
        for j in (0..new.len()).rev() {
            common[i][j] = if old[i] == new[j] {
                common[i + 1][j + 1] + 1
            } else {
                common[i + 1][j].max(common[i][j + 1])
            };
        }
    }
    let mut lines = Vec::new();
    let (mut i, mut j) = (0, 0);
    while i < old.len() || j < new.len() {
        if i < old.len() && j < new.len() && old[i] == new[j] {
            lines.push((' ', old[i]));
            i += 1;
            j += 1;
        } else if j < new.len() && (i == old.len() || common[i][j + 1] >= common[i + 1][j]) {
            lines.push(('+', new[j]));
            j += 1;
        } else {
            lines.push(('-', old[i]));
            i += 1;
        }
    }
    let changed = |k: usize| lines.get(k).is_some_and(|(mark, _)| *mark != ' ');
    lines
        .iter()
        .enumerate()
        .filter(|&(k, _)| changed(k) || (k > 0 && changed(k - 1)) || changed(k + 1))
        .map(|(_, (mark, line))| format!("{mark} {line}\n"))
        .collect()
}

/// The README text before its first `## ` heading.
fn readme_intro() -> String {
    let readme = read("README.md");
    readme.split("\n## ").next().unwrap().to_string()
}

#[test]
fn intro_links_to_the_software_factory() {
    let intro = readme_intro();
    assert!(
        intro.contains("](AGENTS.md#software-factory)"),
        "the README intro should link to the software factory section of AGENTS.md"
    );
    let agents = read("AGENTS.md");
    assert!(
        agents.lines().any(|line| line == "## Software factory"),
        "AGENTS.md should have a `## Software factory` heading for the README link"
    );
}

#[test]
fn intro_says_the_project_is_not_affiliated_with_calculix() {
    let intro = readme_intro();
    let intro = intro.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        intro.contains(
            "ccx-rs is an independent project. It is not affiliated with or endorsed by the \
             CalculiX authors (Guido Dhondt, Klaus Wittig)."
        ),
        "the README intro should say ccx-rs is unofficial"
    );
}

#[test]
fn agents_md_tracks_issues_on_the_renamed_repo() {
    let agents = read("AGENTS.md");
    let tracker = agents
        .lines()
        .find(|line| line.starts_with("Issues are tracked in GitHub Issues on "))
        .expect("AGENTS.md should say where issues are tracked");
    assert!(
        tracker.contains("`acc-aqt/ccx-rs`"),
        "AGENTS.md should track issues on the renamed repo acc-aqt/ccx-rs: {tracker}"
    );
}

fn newest_changelog_entry() -> String {
    let changelog = read("CHANGELOG.md");
    let mut entries = changelog.split("\n## [").skip(1);
    let mut entry = entries.next();
    if entry.is_some_and(|e| e.starts_with("Unreleased]")) {
        entry = entries.next();
    }
    entry
        .expect("CHANGELOG.md should have a release entry headed `## [X.Y.Z] - date`")
        .to_string()
}

#[test]
fn newest_changelog_entry_matches_the_crate_version_and_coverage() {
    let entry = newest_changelog_entry();
    let version = &entry[..entry.find(']').unwrap()];
    let crate_version = env!("CARGO_PKG_VERSION");
    assert_eq!(
        version, crate_version,
        "CHANGELOG.md's newest entry is {version} but Cargo.toml's version is {crate_version}; \
         fix CHANGELOG.md or Cargo.toml"
    );
    let heading = entry.lines().next().unwrap_or_default();
    if heading.ends_with("- unreleased") {
        // Coverage is written at release time; epic tickets change it before then.
        return;
    }
    let section = entry
        .split("\n### Coverage\n")
        .nth(1)
        .unwrap_or_else(|| panic!("CHANGELOG.md's {version} entry has no `### Coverage` section"));
    let before_of = &section[..section.find(" of ").unwrap_or(0)];
    let stated: usize = before_of
        .split_whitespace()
        .last()
        .and_then(|word| word.trim_matches('*').parse().ok())
        .unwrap_or_else(|| {
            panic!("CHANGELOG.md's {version} Coverage should start `<coverage> of <total>`")
        });
    let coverage = inputs().classification.coverage();
    assert_eq!(
        stated, coverage,
        "CHANGELOG.md's {version} Coverage says {stated} decks but coverage \
         (tests/suite/classification.txt minus tests/suite/expected_failures.txt) is {coverage}; \
         fix CHANGELOG.md"
    );
}
