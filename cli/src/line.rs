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
