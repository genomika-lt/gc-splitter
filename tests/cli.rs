//! End-to-end tests of the gc-splitter binary.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_gc-splitter");

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

fn run(args: &[&str]) -> Output {
    Command::new(BIN)
        .args(args)
        .output()
        .expect("failed to run gc-splitter")
}

fn tmp(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("gc-splitter-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

fn assert_same(got: &[u8], expected_file: &str) {
    let expected = std::fs::read(data(expected_file)).unwrap();
    if got != expected.as_slice() {
        let got = String::from_utf8_lossy(got);
        let exp = String::from_utf8_lossy(&expected);
        for (i, (g, e)) in got.lines().zip(exp.lines()).enumerate() {
            assert_eq!(
                g,
                e,
                "first difference on line {} of {expected_file}",
                i + 1
            );
        }
        panic!(
            "{expected_file}: {} lines produced, {} expected",
            got.lines().count(),
            exp.lines().count()
        );
    }
}

#[test]
fn edge_cases_match_golden_sam() {
    let edge = data("edge.bam");
    let out = run(&[
        "-i",
        edge.to_str().unwrap(),
        "-o",
        "-",
        "-O",
        "sam",
        "--no-pg",
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_same(&out.stdout, "edge.expected.sam");
}

#[test]
fn dorado_reads_match_golden_sam() {
    let input = data("dorado_300.bam");
    for threads in ["1", "4"] {
        let out = run(&[
            "-i",
            input.to_str().unwrap(),
            "-o",
            "-",
            "-O",
            "sam",
            "--no-pg",
            "-t",
            threads,
        ]);
        assert!(out.status.success());
        assert_same(&out.stdout, "dorado_300.expected.sam");
    }
}

#[test]
fn reads_from_stdin() {
    let input = std::fs::read(data("edge.bam")).unwrap();
    let mut child = Command::new(BIN)
        .args(["-i", "-", "-o", "-", "-O", "sam", "--no-pg"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&input).unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());
    assert_same(&out.stdout, "edge.expected.sam");
}

#[test]
fn stats_tsv() {
    let stats = tmp("edge.tsv");
    let edge = data("edge.bam");
    let out = run(&[
        "-i",
        edge.to_str().unwrap(),
        "-o",
        tmp("edge.bam").to_str().unwrap(),
        "-s",
        stats.to_str().unwrap(),
    ]);
    assert!(out.status.success());
    let text = std::fs::read_to_string(stats).unwrap();
    let lines: Vec<Vec<&str>> = text.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(lines.len(), 2);
    let get = |k: &str| -> u64 {
        let i = lines[0].iter().position(|c| *c == k).unwrap();
        lines[1][i].parse().unwrap()
    };
    assert_eq!(get("reads_in"), 10);
    assert_eq!(get("reads_unchanged"), 2);
    assert_eq!(get("reads_split"), 5);
    assert_eq!(get("reads_discarded"), 3);
    assert_eq!(get("segments_out"), 12);
    // Every input base is accounted for exactly once.
    assert_eq!(
        get("bases_in"),
        get("bases_out") + get("gc_bases_removed") + get("bases_too_short")
    );
}

#[test]
fn adds_pg_line() {
    let edge = data("edge.bam");
    let out = run(&["-i", edge.to_str().unwrap(), "-o", "-", "-O", "sam"]);
    let text = String::from_utf8(out.stdout).unwrap();
    let pg = text
        .lines()
        .find(|l| l.starts_with("@PG\tID:gc-splitter"))
        .expect("no @PG line");
    assert!(pg.contains("\tPN:gc-splitter\tPP:basecaller\tVN:"), "{pg}");
}

#[test]
fn rejects_aligned_input() {
    let out = run(&[
        "-i",
        data("aligned.bam").to_str().unwrap(),
        "-o",
        "-",
        "-O",
        "sam",
    ]);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("unaligned BAM"));
}

#[test]
fn rejects_non_bam_input() {
    let out = run(&[
        "-i",
        data("edge.sam").to_str().unwrap(),
        "-o",
        "-",
        "-O",
        "sam",
    ]);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("not BGZF"));
}

#[test]
fn rejects_truncated_input() {
    let mut bytes = std::fs::read(data("dorado_300.bam")).unwrap();
    bytes.truncate(bytes.len() / 2);
    let path = tmp("truncated.bam");
    std::fs::write(&path, bytes).unwrap();
    let out = run(&["-i", path.to_str().unwrap(), "-o", "-", "-O", "sam"]);
    assert_eq!(out.status.code(), Some(1));
}

#[test]
fn bad_arguments_exit_2() {
    assert_eq!(run(&["-i", "x.bam"]).status.code(), Some(2));
    assert_eq!(
        run(&["-i", "x", "-o", "y", "-T", "0"]).status.code(),
        Some(2)
    );
    assert_eq!(
        run(&["-i", "x", "-o", "y", "-O", "fastq"]).status.code(),
        Some(2)
    );
    assert!(run(&["--version"]).status.success());
}
