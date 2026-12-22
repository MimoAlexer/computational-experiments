//! Maze experiment, Rust 2021, standard library only.
mod audit;
mod census;
mod exact;
mod grid;
mod measure;
mod rng;
mod sample;
mod stats;
mod study;
#[cfg(test)]
mod tests;

use std::fs::File;
use std::io::{self, BufWriter};
use std::path::Path;

const TINY: [(usize, usize); 3] = [(2, 2), (3, 2), (3, 3)];

fn writer(dir: &Path, name: &str) -> io::Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create_new(dir.join(name))?))
}
fn main() -> io::Result<()> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 3 {
        eprintln!("Usage: maze exact|audit|large|census DIRECTORY");
        std::process::exit(2)
    }
    let dir = Path::new(&args[2]);
    std::fs::create_dir_all(dir)?;
    match args[1].as_str() {
        "large" => study::write(dir),
        "audit" => audit::write(dir),
        "exact" => exact::write(dir),
        "census" => census::write(dir),
        _ => Err(io::Error::new(io::ErrorKind::InvalidInput, "Unknown stage")),
    }
}
