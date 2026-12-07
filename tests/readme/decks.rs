//! docs/ccx-decks.toml: the keywords and element types each CalculiX test deck uses, generated
//! by the `CCX_SOURCE` refresh so that no CalculiX checkout is needed afterwards.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use crate::render::{Column, Inputs, Kind, Row, Status};

pub const PATH: &str = "docs/ccx-decks.toml";

/// One test deck. Keywords are inventory item names (ccx's prefix matching already applied);
/// element types are `*ELEMENT, TYPE=` values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Deck {
    pub name: String,
    pub keywords: Vec<String>,
    pub elements: Vec<String>,
}

pub fn load() -> Vec<Deck> {
    let table = crate::read_toml(PATH);
    let strings = |value: &toml::Value| -> Vec<String> {
        value
            .as_array()
            .unwrap()
            .iter()
            .map(|s| s.as_str().unwrap().to_string())
            .collect()
    };
    let decks = table["decks"].as_table().expect("[decks] table");
    decks
        .iter()
        .map(|(name, deck)| Deck {
            name: name.clone(),
            keywords: strings(&deck["keywords"]),
            elements: strings(&deck["elements"]),
        })
        .collect()
}

/// What a deck can use: a keyword (inventory name) or an element type.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum DeckItem {
    Keyword(String),
    Element(String),
}

impl DeckItem {
    fn of_row(row: &Row) -> Self {
        match row.kind {
            Kind::Element => DeckItem::Element(row.name.clone()),
            Kind::Procedure | Kind::Keyword => DeckItem::Keyword(row.name.clone()),
        }
    }
}

impl Deck {
    fn items(&self) -> impl Iterator<Item = DeckItem> + '_ {
        let keywords = self.keywords.iter().cloned().map(DeckItem::Keyword);
        keywords.chain(self.elements.iter().cloned().map(DeckItem::Element))
    }
}

/// Per item: how many decks use it, and how many decks it is the only unsupported item of.
pub struct DeckCounts {
    using: BTreeMap<DeckItem, usize>,
    blocked_only: BTreeMap<DeckItem, usize>,
}

impl DeckCounts {
    pub fn new(decks: &[Deck], unsupported: impl Fn(&DeckItem) -> bool) -> Self {
        let mut using = BTreeMap::new();
        let mut blocked_only = BTreeMap::new();
        for deck in decks {
            let items: BTreeSet<DeckItem> = deck.items().collect();
            let blockers: Vec<&DeckItem> = items.iter().filter(|i| unsupported(i)).collect();
            if let [only] = blockers[..] {
                *blocked_only.entry(only.clone()).or_insert(0) += 1;
            }
            for item in items {
                *using.entry(item).or_insert(0) += 1;
            }
        }
        DeckCounts {
            using,
            blocked_only,
        }
    }

    pub fn using(&self, item: &DeckItem) -> usize {
        self.using.get(item).copied().unwrap_or(0)
    }

    pub fn blocked_only(&self, item: &DeckItem) -> usize {
        self.blocked_only.get(item).copied().unwrap_or(0)
    }
}

/// Appended to the README footnote: what the deck counts do not see.
pub const FOOTNOTE: &str = "Decks using counts the CalculiX test decks that contain the keyword or \
    element type; Blocked only by this counts those whose only Not supported keyword or element \
    type it is. Both come from a static scan of keyword names and *ELEMENT TYPE= values, so \
    parameter-level blockers (an unsupported parameter or option of a supported keyword) are not \
    counted, and a deck counted as blocked only by an item may still need more work.";

/// The deck-count columns of the inventory tables.
pub fn columns(inputs: &Inputs) -> Vec<Column<'_>> {
    let tables = &inputs.tables;
    let unsupported: BTreeSet<DeckItem> = tables
        .rows()
        .filter(|row| row.status() == Status::NotSupported)
        .map(DeckItem::of_row)
        .collect();
    let counts = Rc::new(DeckCounts::new(&inputs.decks, |item| {
        unsupported.contains(item)
    }));
    let blocked = Rc::clone(&counts);
    vec![
        Column::new("Decks using", move |row| {
            counts.using(&DeckItem::of_row(row)).to_string()
        }),
        Column::new("Blocked only by this", move |row| {
            if row.status() == Status::NotSupported {
                blocked.blocked_only(&DeckItem::of_row(row)).to_string()
            } else {
                "—".to_string()
            }
        }),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn deck(name: &str, keywords: &[&str], elements: &[&str]) -> Deck {
        let strings = |items: &[&str]| items.iter().map(|s| s.to_string()).collect();
        Deck {
            name: name.to_string(),
            keywords: strings(keywords),
            elements: strings(elements),
        }
    }

    #[test]
    fn blocked_only_counts_decks_whose_single_unsupported_item_is_that_item() {
        let decks = [
            deck("a", &["*NODE", "*CREEP"], &["C3D8"]),
            deck("b", &["*NODE", "*CREEP"], &["S8R"]),
            deck("c", &["*NODE", "*CREEP", "*NODE PRINT"], &["C3D8"]),
            deck("d", &["*NODE"], &["S8R"]),
        ];
        let unsupported = |item: &DeckItem| {
            matches!(item, DeckItem::Keyword(k) if k == "*CREEP")
                || matches!(item, DeckItem::Element(e) if e == "S8R")
        };
        let counts = DeckCounts::new(&decks, unsupported);
        let creep = DeckItem::Keyword("*CREEP".into());
        let s8r = DeckItem::Element("S8R".into());
        assert_eq!(counts.using(&creep), 3);
        assert_eq!(counts.blocked_only(&creep), 2);
        assert_eq!(counts.using(&s8r), 2);
        assert_eq!(counts.blocked_only(&s8r), 1);
        assert_eq!(counts.blocked_only(&DeckItem::Keyword("*NODE".into())), 0);
    }

    /// Hand-checked on the suite: one deck (beampik) uses *CYCLIC HARDENING, and its other
    /// keywords and its element type are supported.
    #[test]
    fn cyclic_hardening_blocks_only_the_hand_checked_deck() {
        let row = Row {
            kind: Kind::Keyword,
            name: "*CYCLIC HARDENING".to_string(),
            source: None,
            partial: false,
        };
        let cells: Vec<String> = columns(crate::inputs())
            .iter()
            .map(|c| (c.cell)(&row))
            .collect();
        assert_eq!(cells, ["1", "1"]);
    }
}
