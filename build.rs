//! Links PaStiX and spm when the `pastix` feature is on; does nothing otherwise.
//! The libraries are found through pkg-config; `PASTIX_DIR` (the PaStiX install prefix)
//! puts `$PASTIX_DIR/lib/pkgconfig` first on the search path.

use std::env;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    if env::var_os("CARGO_FEATURE_PASTIX").is_none() {
        return;
    }
    println!("cargo:rerun-if-env-changed=PASTIX_DIR");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");

    let mut search_path = env::var("PKG_CONFIG_PATH").unwrap_or_default();
    if let Ok(prefix) = env::var("PASTIX_DIR") {
        search_path = format!("{prefix}/lib/pkgconfig:{search_path}");
    }
    let output = Command::new("pkg-config")
        .args(["--libs", "pastix", "spm"])
        .env("PKG_CONFIG_PATH", search_path)
        .output()
        .unwrap_or_else(|e| panic!("the `pastix` feature needs pkg-config: {e}"));
    if !output.status.success() {
        panic!(
            "pkg-config cannot find PaStiX and spm (set PASTIX_DIR to the PaStiX prefix): {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    for flag in String::from_utf8_lossy(&output.stdout).split_whitespace() {
        if let Some(dir) = flag.strip_prefix("-L") {
            println!("cargo:rustc-link-search=native={dir}");
        } else if let Some(lib) = flag.strip_prefix("-l") {
            println!("cargo:rustc-link-lib={lib}");
        }
    }
}
