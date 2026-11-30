//! Inspect bounded preflight sampling without running variant calling.
//! Usage: cargo run --release --example read_provenance -- SAMPLE.bam [...]
use anyhow::{bail, Result};
use std::path::Path;

fn main() -> Result<()> {
    let paths: Vec<_> = std::env::args_os().skip(1).collect();
    if paths.is_empty() {
        bail!("usage: read_provenance SAMPLE.bam [...]");
    }
    for path in paths {
        let d = minorcall::preflight::detect_platform(Path::new(&path), None, None)?;
        println!(
            "{}",
            serde_json::json!({
                "bam": Path::new(&path),
                "platform": format!("{:?}", d.platform),
                "chemistry": d.chemistry.name(),
                "sampled_reads": d.sampled_reads,
                "provenance": d.provenance,
                "base_qualities": d.qualities,
            })
        );
    }
    Ok(())
}
