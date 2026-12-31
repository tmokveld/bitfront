use std::fmt::Display;
use std::io::{self, BufRead, Write};

pub fn read(reader: &mut dyn BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    Ok(reader.read_until(b'\n', line)? != 0)
}

pub fn content(line: &[u8]) -> &[u8] {
    match line.strip_suffix(b"\n") {
        Some(s) => s.strip_suffix(b"\r").unwrap_or(s),
        None => line,
    }
}

// Keep tabs, backslashes and terminal control bytes out of unquoted fields.
pub fn escape(b: u8) -> bool {
    b.is_ascii_control() || b == b'\\'
}

pub fn field(out: &mut impl Write, bytes: &[u8]) -> io::Result<()> {
    let mut start = 0;
    for (i, &b) in bytes.iter().enumerate() {
        if escape(b) {
            out.write_all(&bytes[start..i])?;
            write!(out, "\\x{b:02x}")?;
            start = i + 1;
        }
    }
    out.write_all(&bytes[start..])
}

pub fn hex(out: &mut impl Write, bytes: &[u8]) -> io::Result<()> {
    for b in bytes {
        write!(out, "{b:02x}")?;
    }
    Ok(())
}

pub fn sequence(out: &mut impl Write, json: bool, name: &str, bytes: &[u8]) -> io::Result<()> {
    if !json {
        out.write_all(b"\t")?;
        return field(out, bytes);
    }
    write!(out, r#","{name}":"#)?;
    match str::from_utf8(bytes) {
        Ok(text) => json_string(out, text),
        Err(_) => {
            write!(out, r#"null,"{name}_hex":""#)?;
            hex(out, bytes)?;
            out.write_all(b"\"")
        }
    }
}

pub fn nullable(
    out: &mut impl Write,
    json: bool,
    name: &str,
    value: Option<impl Display>,
) -> io::Result<()> {
    if json {
        write!(out, ",\"{name}\":")?;
    } else {
        out.write_all(b"\t")?;
    }
    number(out, json, value)
}

pub fn number(out: &mut impl Write, json: bool, value: Option<impl Display>) -> io::Result<()> {
    match value {
        Some(n) => write!(out, "{n}"),
        None if json => out.write_all(b"null"),
        None => out.write_all(b"."),
    }
}

pub fn json_string(out: &mut impl Write, value: &str) -> io::Result<()> {
    out.write_all(b"\"")?;
    let mut start = 0;
    for (i, c) in value.char_indices() {
        if c.is_control() || matches!(c, '"' | '\\' | '\u{2028}' | '\u{2029}') {
            out.write_all(&value.as_bytes()[start..i])?;
            match c {
                '"' | '\\' => write!(out, "\\{c}")?,
                _ => write!(out, "\\u{:04x}", c as u32)?,
            }
            start = i + c.len_utf8();
        }
    }
    out.write_all(&value.as_bytes()[start..])?;
    out.write_all(b"\"")
}
