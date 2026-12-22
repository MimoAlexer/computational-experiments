//! Dependency-free binary64 variance experiment. Each call uses explicit
//! arithmetic order. Population variance is M2/n throughout.
pub mod data;
pub mod kernels;
pub mod structural;
pub mod study;
pub mod timing;

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Never silently replace a previous run.
pub fn csv(path: &Path, header: &str) -> Result<BufWriter<File>> {
    let mut out = BufWriter::with_capacity(128 * 1024, File::create_new(path)?);
    writeln!(out, "{header}")?;
    Ok(out)
}

/// A reader may have closed a pipe after the first few lines. Keep emitting
/// the requested CSVs in that case. Filesystem errors still propagate.
pub fn report(args: std::fmt::Arguments<'_>) -> std::io::Result<()> {
    match writeln!(std::io::stdout().lock(), "{args}") {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
        other => other,
    }
}
