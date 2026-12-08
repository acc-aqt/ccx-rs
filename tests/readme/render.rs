//! Renders the migration-status region from the library tables and the checked-in data files.

use std::fmt;

use ccx_rs::{Handling, KEYWORDS, supported_element_labels};

use crate::decks::{self, Deck};
use crate::inventory::{Inventory, Item, keyword_key};
use crate::notes::{self, Notes};

pub struct Inputs {
    pub inventory: Inventory,
    pub decks: Vec<Deck>,
    pub classification: Classification,
    pub notes: Notes,
    /// The inventory tables, built from `inventory` and `notes`.
    pub tables: Tables,
}

impl Inputs {
    pub fn load() -> Self {
        let inventory = Inventory::load();
        let notes = Notes::load();
        Inputs {
            tables: Tables::new(&inventory, &notes),
            inventory,
            decks: decks::load(),
            classification: Classification::load(),
            notes,
        }
    }
}

/// Every suite deck (tests/suite/classification.txt) and how many of them count towards coverage.
pub struct Classification {
    pub decks: Vec<String>,
    compared: usize,
    excluded: usize,
    /// Decks that pass check mode but are neither stored nor compared.
    not_stored: usize,
    expected_failures: usize,
}

impl Classification {
    const PATH: &str = "tests/suite/classification.txt";
    const EXPECTED_FAILURES_PATH: &str = "tests/suite/expected_failures.txt";

    fn load() -> Self {
        Self::parse(
            &crate::read(Self::PATH),
            &crate::read(Self::EXPECTED_FAILURES_PATH),
        )
    }

    /// `classification` has one `<deck>\t<status>[\t<reason>]` line per suite deck,
    /// `expected_failures` one `<deck> <reason>` line per expected failure; `#` starts a comment.
    fn parse(classification: &str, expected_failures: &str) -> Self {
        let mut decks = Vec::new();
        let (mut compared, mut excluded, mut not_stored) = (0, 0, 0);
        for line in data_lines(classification) {
            let mut fields = line.split('\t');
            decks.push(fields.next().unwrap().to_string());
            match fields.next() {
                Some("in-scope") => compared += 1,
                Some("excluded") => excluded += 1,
                Some("not-stored") => not_stored += 1,
                _ => {}
            }
        }
        Classification {
            decks,
            compared,
            excluded,
            not_stored,
            expected_failures: data_lines(expected_failures).count(),
        }
    }

    /// Decks that pass check mode and are stored, excluded decks included.
    pub fn in_scope(&self) -> usize {
        self.compared + self.excluded
    }

    /// In-scope decks that pass the gate: neither excluded nor an expected failure.
    pub fn coverage(&self) -> usize {
        self.compared - self.expected_failures
    }
}

fn data_lines(text: &str) -> impl Iterator<Item = &str> {
    text.lines()
        .filter(|line| !line.trim().is_empty() && !line.trim_start().starts_with('#'))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Supported,
    Partial,
    AcceptedNoEffect,
    NotSupported,
}

impl fmt::Display for Status {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(match self {
            Status::Supported => "Supported",
            Status::Partial => "Partial",
            Status::AcceptedNoEffect => "Accepted (no effect)",
            Status::NotSupported => "Not supported",
        })
    }
}

impl Status {
    /// Supported, fully or partially.
    pub fn is_supported(self) -> bool {
        matches!(self, Status::Supported | Status::Partial)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Procedure,
    Element,
    Keyword,
}

/// One line of an inventory table. `source` is set for items missing from the manual's lists;
/// `partial` when the notes file marks the item partial.
#[derive(Debug, Clone)]
pub struct Row {
    pub kind: Kind,
    pub name: String,
    pub source: Option<String>,
    pub partial: bool,
}

impl Row {
    fn new(kind: Kind, item: &Item, notes: &Notes) -> Self {
        Row {
            kind,
            name: item.name.clone(),
            source: item.source.clone(),
            partial: notes.items.get(&item.name).is_some_and(|n| n.partial),
        }
    }

    /// Handled keywords and element types are Supported, or Partial if the notes say so;
    /// skipped keywords are Accepted (no effect); anything else is Not supported. A procedure
    /// follows the keyword rule.
    pub fn status(&self) -> Status {
        let status = match self.kind {
            Kind::Element => element_status(&self.name),
            Kind::Procedure | Kind::Keyword => keyword_status(&keyword_key(&self.name)),
        };
        match status {
            Status::Supported if self.partial => Status::Partial,
            status => status,
        }
    }
}

fn keyword_status(key: &str) -> Status {
    match KEYWORDS.iter().find(|k| k.name == key).map(|k| k.handling) {
        Some(Handling::Ordered { .. } | Handling::BeforeOrdering) => Status::Supported,
        Some(Handling::Skipped | Handling::SkippedIf(_)) => Status::AcceptedNoEffect,
        None => Status::NotSupported,
    }
}

fn element_status(label: &str) -> Status {
    if supported_element_labels().any(|supported| supported == label) {
        Status::Supported
    } else {
        Status::NotSupported
    }
}

/// A column of the inventory tables: its header and how to fill a cell.
pub struct Column<'a> {
    pub header: &'static str,
    pub cell: Box<dyn Fn(&Row) -> String + 'a>,
}

impl<'a> Column<'a> {
    pub fn new(header: &'static str, cell: impl Fn(&Row) -> String + 'a) -> Self {
        Column {
            header,
            cell: Box::new(cell),
        }
    }
}

fn columns(inputs: &Inputs) -> Vec<Column<'_>> {
    let mut columns = vec![
        Column::new("Name", name_cell),
        Column::new("Status", |row| row.status().to_string()),
    ];
    columns.extend(notes::columns(inputs));
    columns.extend(decks::columns(inputs));
    columns
}

fn name_cell(row: &Row) -> String {
    let marker = if row.source.is_some() { " †" } else { "" };
    format!("`{}`{marker}", row.name)
}

pub struct Tables {
    pub procedures: Vec<Row>,
    pub elements: Vec<Row>,
    pub keywords: Vec<Row>,
}

impl Tables {
    /// The inventory rows, plus keywords that ccx-rs skips but CalculiX does not know (hidden
    /// entries excepted), each table sorted by name.
    pub fn new(inventory: &Inventory, notes: &Notes) -> Self {
        let rows = |kind, items: &[Item]| -> Vec<Row> {
            items
                .iter()
                .map(|item| Row::new(kind, item, notes))
                .collect()
        };
        let mut keywords = rows(Kind::Keyword, &inventory.keywords);
        let known: Vec<String> = inventory.keywords.iter().map(Item::key).collect();
        let ccx_rs_only = KEYWORDS
            .iter()
            .filter(|k| !k.hidden && !known.contains(&keyword_key(k.name)))
            .map(|k| Item {
                name: k.name.to_string(),
                source: Some("ccx-rs".to_string()),
            });
        keywords.extend(ccx_rs_only.map(|item| Row::new(Kind::Keyword, &item, notes)));
        let mut tables = Tables {
            procedures: rows(Kind::Procedure, &inventory.procedures),
            elements: rows(Kind::Element, &inventory.elements),
            keywords,
        };
        for table in [
            &mut tables.procedures,
            &mut tables.elements,
            &mut tables.keywords,
        ] {
            table.sort_by(|a, b| a.name.cmp(&b.name));
        }
        tables
    }

    pub fn rows(&self) -> impl Iterator<Item = &Row> {
        self.procedures
            .iter()
            .chain(&self.elements)
            .chain(&self.keywords)
    }
}

/// The whole generated region, markers included.
pub fn region(inputs: &Inputs) -> String {
    let tables = &inputs.tables;
    let columns = columns(inputs);
    let mut out = String::from("## Migration status\n\n");
    out += &headline(&inputs.classification, tables);
    out += "### Analysis procedures\n\n";
    out += &table(&tables.procedures, &columns);
    out += &details("Element types", &tables.elements, &columns);
    out += &details("Keywords", &tables.keywords, &columns);
    out += &notes::differences_section(&inputs.notes);
    out += &footnote(inputs);
    crate::wrap_region(&out)
}

fn headline(classification: &Classification, tables: &Tables) -> String {
    let total = classification.decks.len();
    let coverage = classification.coverage();
    let expected_failures = classification.expected_failures;
    let not_stored = match classification.not_stored {
        0 => String::new(),
        n => format!("; {n} more supported but not stored"),
    };
    let accepted = count(&tables.keywords, Status::AcceptedNoEffect);
    let partial = tables
        .rows()
        .filter(|row| row.status() == Status::Partial)
        .count();
    format!(
        "**{coverage} of {total} CalculiX test decks** ({:.1}%) pass the gate against ccx 2.24 \
         ({} in scope, {} excluded, {expected_failures} expected failure{}{not_stored}).\n\n\
         Supported: {} of {} analysis procedures, {} of {} element types and {} of {} keywords \
         ({partial} of these items partially; {accepted} more keywords are accepted but have no \
         effect).\n\n",
        100.0 * coverage as f64 / total as f64,
        classification.in_scope(),
        classification.excluded,
        if expected_failures == 1 { "" } else { "s" },
        supported(&tables.procedures),
        tables.procedures.len(),
        supported(&tables.elements),
        tables.elements.len(),
        supported(&tables.keywords),
        tables.keywords.len(),
    )
}

fn count(rows: &[Row], status: Status) -> usize {
    rows.iter().filter(|row| row.status() == status).count()
}

/// Rows that are Supported or Partial.
fn supported(rows: &[Row]) -> usize {
    rows.iter()
        .filter(|row| row.status().is_supported())
        .count()
}

fn table(rows: &[Row], columns: &[Column]) -> String {
    let line = |cells: Vec<String>| format!("| {} |\n", cells.join(" | "));
    let mut out = line(columns.iter().map(|c| c.header.to_string()).collect());
    out += &line(columns.iter().map(|_| "---".to_string()).collect());
    for row in rows {
        out += &line(columns.iter().map(|c| (c.cell)(row)).collect());
    }
    out + "\n"
}

fn details(title: &str, rows: &[Row], columns: &[Column]) -> String {
    format!(
        "<details>\n<summary>{title}: {} of {} supported</summary>\n\n{}</details>\n\n",
        supported(rows),
        rows.len(),
        table(rows, columns)
    )
}

fn footnote(inputs: &Inputs) -> String {
    format!(
        "The inventory comes from the manual (doc/CalculiX.tex) of the CalculiX {}, cross-checked \
         against its keyword parser (src/calinput.f) and test decks. That version is newer than \
         ccx 2.24, the baseline for ccx-rs's behaviour and accuracy. † marks items missing from \
         the manual's lists: keywords found only in calinput.f or in the test decks, element types \
         found only in the test decks, and Abaqus-style cards that ccx-rs skips. {}\n\n",
        inputs.inventory.ccx_version,
        decks::FOOTNOTE
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(kind: Kind, name: &str, partial: bool) -> Row {
        Row {
            kind,
            name: name.to_string(),
            source: None,
            partial,
        }
    }

    #[test]
    fn headline_counts_partial_items_of_every_table() {
        let tables = Tables {
            procedures: vec![row(Kind::Procedure, "*STATIC", true)],
            elements: vec![
                row(Kind::Element, "C3D8", true),
                row(Kind::Element, "S8R", false),
            ],
            keywords: vec![
                row(Kind::Keyword, "*STATIC", true),
                row(Kind::Keyword, "*NODE", false),
                row(Kind::Keyword, "*PART", false),
            ],
        };
        let classification = Classification::parse("a\tin-scope\nb\tunsupported\tkeyword\n", "");
        let text = headline(&classification, &tables);
        assert!(
            text.contains(
                "Supported: 1 of 1 analysis procedures, 1 of 2 element types and 2 of 3 keywords \
                 (3 of these items partially; 1 more keywords are accepted but have no effect)."
            ),
            "{text}"
        );
    }

    const CLASSIFIED: &str = "# decks: 4\n\
        a\tin-scope\n\
        b\tin-scope\n\
        c\texcluded\till-posed\n\
        d\tunsupported\tunsupported keyword *TIE\n";

    #[test]
    fn an_expected_failure_lowers_coverage_but_not_the_in_scope_count() {
        let passing = Classification::parse(CLASSIFIED, "# none\n");
        assert_eq!((passing.in_scope(), passing.coverage()), (3, 2));

        let failing = Classification::parse(CLASSIFIED, "# one\nb differs from ccx\n");
        assert_eq!((failing.in_scope(), failing.coverage()), (3, 1));
    }

    #[test]
    fn headline_states_coverage_with_its_breakdown() {
        let tables = Tables {
            procedures: vec![],
            elements: vec![],
            keywords: vec![],
        };
        let classification = Classification::parse(CLASSIFIED, "b differs from ccx\n");
        let text = headline(&classification, &tables);
        assert!(
            text.starts_with(
                "**1 of 4 CalculiX test decks** (25.0%) pass the gate against ccx 2.24 \
                 (3 in scope, 1 excluded, 1 expected failure).\n\n"
            ),
            "{text}"
        );
    }

    #[test]
    fn headline_names_not_stored_decks_apart_from_the_decks_in_scope() {
        let tables = Tables {
            procedures: vec![],
            elements: vec![],
            keywords: vec![],
        };
        let classified = format!("{CLASSIFIED}e\tnot-stored\t2 MB input\n");
        let classification = Classification::parse(&classified, "");
        assert_eq!(
            (classification.in_scope(), classification.coverage()),
            (3, 2)
        );
        let text = headline(&classification, &tables);
        assert!(
            text.starts_with(
                "**2 of 5 CalculiX test decks** (40.0%) pass the gate against ccx 2.24 \
                 (3 in scope, 1 excluded, 0 expected failures; 1 more supported but not \
                 stored).\n\n"
            ),
            "{text}"
        );
    }
}
