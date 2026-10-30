//! Records the git commit the binary was built from, so a VCF or audit file can be traced to it.

use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    out.status.success().then(|| String::from_utf8_lossy(&out.stdout).trim().to_owned())
}

fn main() {
    let build = match git(&["rev-parse", "--short", "HEAD"]) {
        Some(hash) => {
            let dirty = git(&["status", "--porcelain", "--untracked-files=no"]).is_some_and(|s| !s.is_empty());
            format!("{hash}{}", if dirty { "-dirty" } else { "" })
        }
        None => "unknown".to_owned(),
    };
    println!("cargo:rustc-env=MINORCALL_BUILD={build}");
    for path in ["src", "Cargo.toml", ".git/HEAD", ".git/refs/heads", ".git/index"] {
        println!("cargo:rerun-if-changed={path}");
    }
}
