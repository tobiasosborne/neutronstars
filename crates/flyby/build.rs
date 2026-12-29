//! The commit this binary was built from goes into every manifest.
use std::process::Command;

fn git(a: &[&str]) -> String {
    let o = Command::new("git").args(a).output().expect("git is needed to stamp the build");
    assert!(o.status.success(), "git {a:?}: {}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout).unwrap().trim().to_string()
}

fn main() {
    let dirty = git(&["status", "--porcelain", "--untracked-files=no", "--", "../../crates", "../../Cargo.toml", "../../Cargo.lock"]);
    println!("cargo:rustc-env=FLYBY_GIT_SHA={}{}", git(&["rev-parse", "HEAD"]), if dirty.is_empty() { "" } else { "-dirty" });
    let rustc = Command::new(std::env::var("RUSTC").unwrap()).arg("-V").output().unwrap();
    println!("cargo:rustc-env=FLYBY_RUSTC={}", String::from_utf8(rustc.stdout).unwrap().trim());
    // Any commit or source edit changes the stamp.
    println!("cargo:rerun-if-changed={}", git(&["rev-parse", "--path-format=absolute", "--git-path", "logs/HEAD"]));
    println!("cargo:rerun-if-changed=../../crates");
    println!("cargo:rerun-if-changed=../../Cargo.lock");
}
