use std::fmt::{Display, Formatter};

/// Escapes control characters so a header occupies exactly one TSV field.
pub struct EscapedField<'a>(pub &'a str);

impl Display for EscapedField<'_> {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        use std::fmt::Write;
        for ch in self.0.chars() {
            match ch {
                '\t' => f.write_str("\\t")?,
                '\n' => f.write_str("\\n")?,
                '\r' => f.write_str("\\r")?,
                '\\' => f.write_str("\\\\")?,
                _ => f.write_char(ch)?,
            }
        }
        Ok(())
    }
}

pub fn sequence_id(header: &str) -> &str {
    header.split_whitespace().next().unwrap_or_default()
}
