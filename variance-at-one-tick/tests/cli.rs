use std::{fs, path::PathBuf, process::Command};

fn exe() -> Command {
    Command::new(env!("CARGO_BIN_EXE_variance-at-one-tick"))
}
fn unique(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("target")
        .join(format!("test-{}-{name}", std::process::id()))
}

#[test]
fn default_witness_and_help() {
    let result = exe().output().unwrap();
    assert!(result.status.success());
    let text = String::from_utf8(result.stdout).unwrap();
    assert!(text.contains("4095/16777216"));
    assert!(text.contains("2.04800000e3"));
    assert!(exe().arg("--help").output().unwrap().status.success());
}

#[test]
fn invalid_options_leave_no_partial_output() {
    let path = unique("invalid");
    assert!(!path.exists());
    for opts in [
        ["--n", "0"],
        ["--n", "-3"],
        ["--chunks", "0"],
        ["--chunks", "2,2"],
        ["--dist", "normal"],
        ["--orders", "nope"],
        ["--orders", "given,given"],
        ["--bogus", "42"],
    ] {
        let output = exe().arg("case").arg(&path).args(opts).output().unwrap();
        assert_eq!(output.status.code(), Some(2));
        assert!(!path.exists());
    }
}

#[test]
fn custom_case_exports_inputs_and_refuses_overwrite() {
    let path = unique("custom");
    assert!(!path.exists());
    let out = exe()
        .arg("case")
        .arg(&path)
        .args([
            "--dist", "rare1", "--n", "4", "--orders", "given", "--scale", "10", "--base-q", "4",
            "--p", "42", "--chunks", "1,2",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let inp = fs::read_to_string(path.join("inputs.csv")).unwrap();
    assert_eq!(inp.lines().count(), 5);
    assert!(inp.contains("4330000000000001"));
    let result = fs::read_to_string(path.join("estimates.csv")).unwrap();
    assert_eq!(result.lines().count(), 1 + 5 + 2 * 6);
    assert!(result.contains("given,chan,1,balanced,3fd8000000000000"));
    assert!(result.contains("given,chan,1,left,3fc8000000000000"));
    let conflict = exe().arg("study").arg(&path).output().unwrap();
    assert_eq!(conflict.status.code(), Some(2));
    assert_eq!(
        fs::read_to_string(path.join("estimates.csv")).unwrap(),
        result
    );
    fs::remove_dir_all(path).unwrap();
}

#[test]
fn early_pipe_close_does_not_panic() {
    use std::process::Stdio;
    let mut child = exe()
        .args(["witness", "65536"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    drop(child.stdout.take());
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.stderr.is_empty());
}
