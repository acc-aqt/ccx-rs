//! Reads a deck into keyword cards following ccx's line conventions (readinput.c,
//! splitline.f): `*INCLUDE` files are spliced in place, blanks are stripped everywhere,
//! `**` lines and empty lines are skipped, text is uppercased (except file names), fields are
//! comma separated (at most 16 per line). There is no general continuation-line mechanism.

use std::rc::Rc;

use super::{DeckSource, Diagnostic, DiagnosticLog};
use crate::error::{Error, Result};

/// ccx allows 9 nested levels of `*INCLUDE`.
const MAX_INCLUDE_DEPTH: usize = 9;
/// splitline.f: at most 16 fields per line.
const MAX_FIELDS: usize = 16;
/// ccx reads real fields with `f20.0`: longer fields are truncated to 20 characters.
const REAL_FIELD_WIDTH: usize = 20;
/// headings.f keeps 66 characters of each heading line.
const HEADING_WIDTH: usize = 66;
/// Parameters whose value keeps its case (readinput.c); OUTPUT= is uppercased here.
const CASE_PRESERVING_PARAMS: [&str; 5] =
    ["INPUT", "FILE", "FILENAME", "MASSFILE", "STIFFNESSFILE"];

#[derive(Debug, Clone)]
pub struct Card {
    /// Keyword without blanks, uppercase, e.g. `*NODEPRINT`.
    pub keyword: String,
    pub params: Vec<Param>,
    /// For `*HEADING`, each data line has one field: the raw line (case and blanks kept).
    pub data: Vec<DataLine>,
    pub file: Rc<str>,
    pub line: usize,
    /// The stripped keyword line, for error messages.
    pub text: String,
}

#[derive(Debug, Clone)]
pub struct Param {
    pub name: String,
    pub value: Option<String>,
}

#[derive(Debug, Clone)]
pub struct DataLine {
    pub file: Rc<str>,
    pub line: usize,
    pub fields: Vec<String>,
    /// Where reading a field reports its warnings.
    diagnostics: DiagnosticLog,
}

/// A non-empty, non-comment physical line of the deck or of an included file.
struct SourceLine {
    file: Rc<str>,
    line: usize,
    raw: String,
    /// Blanks, tabs and CR removed; case kept.
    stripped: String,
}

impl SourceLine {
    fn error(&self, message: impl Into<String>) -> Error {
        Error::input(&self.file, self.line, &self.stripped, message)
    }
}

/// Reads the deck `path` and every `*INCLUDE` from `source` into cards. Warnings from
/// reading the cards' fields later go to `diagnostics`.
pub fn read_cards(
    source: &DeckSource,
    path: &str,
    diagnostics: &DiagnosticLog,
) -> Result<Vec<Card>> {
    let text = source
        .read(path)
        .map_err(|e| Error::Io(format!("cannot open input file {path}: {e}")))?;
    let mut lines = Vec::new();
    read_lines(source, path, &text, 0, &mut lines)?;
    split_cards(lines, diagnostics)
}

/// Collects the lines of one file, splicing `*INCLUDE` files in place: the include line does
/// not end the current card, so an included file may hold data lines only.
fn read_lines(
    source: &DeckSource,
    path: &str,
    text: &str,
    depth: usize,
    out: &mut Vec<SourceLine>,
) -> Result<()> {
    let file: Rc<str> = Rc::from(path);
    for (index, raw) in text.lines().enumerate() {
        let stripped: String = raw
            .chars()
            .filter(|c| !matches!(c, ' ' | '\t' | '\r'))
            .collect();
        if stripped.is_empty() || stripped.starts_with("**") {
            continue;
        }
        let line = SourceLine {
            file: Rc::clone(&file),
            line: index + 1,
            raw: raw.trim_end_matches('\r').to_string(),
            stripped,
        };
        let keyword = split_fields(&line.stripped)[0].to_uppercase();
        if keyword != "*INCLUDE" {
            out.push(line);
            continue;
        }
        if depth + 1 > MAX_INCLUDE_DEPTH {
            return Err(line.error(format!(
                "more than {MAX_INCLUDE_DEPTH} nested *INCLUDE levels"
            )));
        }
        let name = include_file_name(&line)?;
        let included = source
            .read(&name)
            .map_err(|e| line.error(format!("cannot open include file {name}: {e}")))?;
        read_lines(source, &name, &included, depth + 1, out)?;
    }
    Ok(())
}

fn include_file_name(line: &SourceLine) -> Result<String> {
    let card = keyword_card(line)?;
    card.check_params(&["INPUT"])?;
    let name = card.required_param("INPUT")?;
    Ok(name.trim_matches('"').to_string())
}

fn split_cards(lines: Vec<SourceLine>, diagnostics: &DiagnosticLog) -> Result<Vec<Card>> {
    let mut cards: Vec<Card> = Vec::new();
    for line in lines {
        if is_keyword_line(&line.stripped) {
            cards.push(keyword_card(&line)?);
            continue;
        }
        // ccx silently ignores data lines before the first keyword.
        let Some(card) = cards.last_mut() else {
            continue;
        };
        let fields = if card.keyword == "*HEADING" {
            vec![line.raw.chars().take(HEADING_WIDTH).collect()]
        } else {
            checked_fields(&line)?
                .iter()
                .map(|f| f.to_uppercase())
                .collect()
        };
        card.data.push(DataLine {
            file: line.file,
            line: line.line,
            fields,
            diagnostics: diagnostics.clone(),
        });
    }
    Ok(cards)
}

/// getnewline.f: a line starting with `*` but not `**`.
fn is_keyword_line(stripped: &str) -> bool {
    stripped.starts_with('*') && !stripped.starts_with("**")
}

fn keyword_card(line: &SourceLine) -> Result<Card> {
    let fields = checked_fields(line)?;
    let params: Vec<Param> = fields[1..]
        .iter()
        .filter(|f| !f.is_empty())
        .map(|f| match f.split_once('=') {
            Some((name, value)) => {
                let name = name.to_uppercase();
                let value = if CASE_PRESERVING_PARAMS.contains(&name.as_str()) {
                    value.to_string()
                } else {
                    value.to_uppercase()
                };
                Param {
                    name,
                    value: Some(value),
                }
            }
            None => Param {
                name: f.to_uppercase(),
                value: None,
            },
        })
        .collect();
    let text = std::iter::once(fields[0].to_uppercase())
        .chain(params.iter().map(|p| match &p.value {
            Some(value) => format!("{}={value}", p.name),
            None => p.name.clone(),
        }))
        .collect::<Vec<_>>()
        .join(",");
    Ok(Card {
        keyword: fields[0].to_uppercase(),
        params,
        data: Vec::new(),
        file: Rc::clone(&line.file),
        line: line.line,
        text,
    })
}

fn checked_fields(line: &SourceLine) -> Result<Vec<String>> {
    let fields = split_fields(&line.stripped);
    if fields.len() > MAX_FIELDS {
        return Err(line.error(format!(
            "more than {MAX_FIELDS} fields on one line (ccx has no continuation lines here)"
        )));
    }
    Ok(fields)
}

/// A trailing comma does not create an empty field; inner empty fields are kept.
fn split_fields(line: &str) -> Vec<String> {
    let mut fields: Vec<String> = line.split(',').map(str::to_string).collect();
    while fields.len() > 1 && fields.last().is_some_and(String::is_empty) {
        fields.pop();
    }
    fields
}

/// A reader warning in ccx's `*WARNING reading input` style, naming the line.
fn input_warning(file: &str, line: usize, message: impl std::fmt::Display) -> Diagnostic {
    Diagnostic::Warning(format!(
        "*WARNING reading input, line {line} of {file}: {message}"
    ))
}

impl Card {
    pub fn error(&self, message: impl Into<String>) -> Error {
        Error::input(&self.file, self.line, &self.text, message)
    }

    pub fn warning(&self, message: impl std::fmt::Display) -> Diagnostic {
        input_warning(&self.file, self.line, message)
    }

    /// Fails on any parameter not in `allowed`.
    pub fn check_params(&self, allowed: &[&str]) -> Result<()> {
        match self
            .params
            .iter()
            .find(|p| !allowed.contains(&p.name.as_str()))
        {
            Some(p) => Err(self.error(format!(
                "unsupported parameter {} on {}",
                p.name, self.keyword
            ))),
            None => Ok(()),
        }
    }

    pub fn param(&self, name: &str) -> Option<&str> {
        self.params
            .iter()
            .find(|p| p.name == name)
            .and_then(|p| p.value.as_deref())
    }

    pub fn required_param(&self, name: &str) -> Result<&str> {
        self.param(name)
            .filter(|v| !v.is_empty())
            .ok_or_else(|| self.error(format!("{} requires {name}=", self.keyword)))
    }

    pub fn expect_no_data(&self) -> Result<()> {
        match self.data.first() {
            Some(d) => Err(d.error(format!("unexpected data line for {}", self.keyword))),
            None => Ok(()),
        }
    }
}

impl DataLine {
    pub fn error(&self, message: impl Into<String>) -> Error {
        Error::input(&self.file, self.line, &self.fields.join(","), message)
    }

    pub fn warning(&self, message: impl std::fmt::Display) -> Diagnostic {
        input_warning(&self.file, self.line, message)
    }

    pub fn field(&self, index: usize) -> &str {
        self.fields.get(index).map_or("", String::as_str)
    }

    /// Fortran `i10` semantics: blank reads as 0.
    pub fn int(&self, index: usize) -> Result<i64> {
        let text = self.field(index);
        if text.is_empty() {
            return Ok(0);
        }
        text.parse()
            .map_err(|_| self.error(format!("field {} is not an integer: {text}", index + 1)))
    }

    /// Fortran `f20.0` semantics: blank reads as 0, `D` exponents and a missing exponent
    /// letter (`1.5-3`) are accepted. Unlike ccx, a field longer than 20 characters is read
    /// in full, with a warning that ccx would truncate it.
    pub fn real(&self, index: usize) -> Result<f64> {
        let text = self.field(index);
        let value = parse_fortran_real(text)
            .ok_or_else(|| self.error(format!("field {} is not a number: {text}", index + 1)))?;
        if text.len() > REAL_FIELD_WIDTH {
            self.diagnostics.push(self.warning(format_args!(
                "field {} ({text}) has more than {REAL_FIELD_WIDTH} characters; ccx-rs reads it \
                 in full, ccx 2.24 would truncate it to {}",
                index + 1,
                &text[..REAL_FIELD_WIDTH]
            )));
        }
        Ok(value)
    }
}

pub fn parse_fortran_real(text: &str) -> Option<f64> {
    if text.is_empty() {
        return Some(0.0);
    }
    let text = text.replace(['D', 'd'], "E");
    if let Ok(value) = text.parse() {
        return Some(value);
    }
    let split = text
        .rfind(['+', '-'])
        .filter(|&p| p > 0 && !text[..p].ends_with('E'))?;
    format!("{}E{}", &text[..split], &text[split..])
        .parse()
        .ok()
}
