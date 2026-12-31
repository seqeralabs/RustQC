//! Integration tests comparing RustQC output against R dupRadar reference output.
//!
//! These tests run RustQC on the same test BAM/GTF data used to generate
//! the R reference outputs in tests/expected/.

use std::fs;
use std::path::Path;
use std::path::PathBuf;
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

use rustqc::rna::bam;
use rustqc::rna::bam::header::{HeaderRecord, HeaderView};

/// Helper: get the path to the rustqc binary.
///
/// Cargo sets `CARGO_BIN_EXE_rustqc` at compile time for integration tests, so
/// the path is always available. (At run time the variable is only set by newer
/// Cargo versions, which made these tests fail on the MSRV toolchain.)
fn rustqc_binary() -> String {
    env!("CARGO_BIN_EXE_rustqc").to_string()
}

/// Helper: run rustqc rna on test data and return the output directory
fn run_rustqc(outdir: &str) -> std::process::Output {
    run_rustqc_with_input(outdir, "tests/data/test.bam")
}

/// Helper: run rustqc rna with a specified input file and return the output.
/// When `skip_dup_check` is true (the default for most tests), passes
/// `--skip-dup-check` so the test doesn't depend on duplicate flags.
fn run_rustqc_impl(outdir: &str, input: &str, skip_dup_check: bool) -> std::process::Output {
    let binary = rustqc_binary();
    let mut args = vec![
        "rna",
        input,
        "--gtf",
        "tests/data/test.gtf",
        "--outdir",
        outdir,
    ];
    if skip_dup_check {
        args.push("--skip-dup-check");
    }
    Command::new(&binary)
        .args(&args)
        .output()
        .expect("Failed to execute rustqc")
}

/// Helper: run rustqc rna with custom arguments and environment.
fn run_rustqc_custom(
    outdir: &Path,
    input: &Path,
    gtf: &Path,
    threads: usize,
    skip_dup_check: bool,
    extra_env: &[(&str, &str)],
) -> std::process::Output {
    let binary = rustqc_binary();
    let mut args = vec![
        "rna".to_string(),
        input.display().to_string(),
        "--gtf".to_string(),
        gtf.display().to_string(),
        "--outdir".to_string(),
        outdir.display().to_string(),
        "--threads".to_string(),
        threads.to_string(),
    ];
    if skip_dup_check {
        args.push("--skip-dup-check".to_string());
    }

    let mut cmd = Command::new(&binary);
    cmd.args(&args);
    for (key, value) in extra_env {
        cmd.env(key, value);
    }
    cmd.output().expect("Failed to execute rustqc")
}

fn unique_test_dir(label: &str) -> PathBuf {
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir =
        std::env::temp_dir().join(format!("rustqc-{}-{}-{}", label, std::process::id(), nonce));
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_test_gtf(path: &Path, chroms: &[&str]) {
    let mut gtf = String::new();
    for (i, chrom) in chroms.iter().enumerate() {
        let gene_id = format!("GENE_{}", i + 1);
        gtf.push_str(&format!(
            "{chrom}\ttest\tgene\t1\t100\t.\t+\t.\tgene_id \"{gene_id}\"; gene_name \"{gene_id}\";\n"
        ));
        gtf.push_str(&format!(
            "{chrom}\ttest\texon\t1\t100\t.\t+\t.\tgene_id \"{gene_id}\"; gene_name \"{gene_id}\"; exon_number \"1\";\n"
        ));
    }
    fs::write(path, gtf).unwrap();
}

fn write_bam_fixture(path: &Path, chroms: &[(&str, u64)], sam_lines: &[&str]) {
    let mut header = bam::Header::new();
    header.push_record(
        HeaderRecord::new(b"HD")
            .push_tag(b"VN", "1.6")
            .push_tag(b"SO", "coordinate"),
    );
    for (chrom, len) in chroms {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", *chrom)
                .push_tag(b"LN", len.to_string()),
        );
    }

    let header_view = HeaderView::from_header(&header);
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for line in sam_lines {
        let record = bam::Record::from_sam(&header_view, line.as_bytes()).unwrap();
        writer.write(&record).unwrap();
    }
    drop(writer);

    let bai_path = PathBuf::from(format!("{}.bai", path.display()));
    bam::index::build(path, Some(&bai_path), bam::index::Type::Bai, 1).unwrap();
}

fn build_late_duplicate_fixture(root: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let bam_path = root.join("late-dup.bam");
    let gtf_path = root.join("late-dup.gtf");
    let outdir = root.join("out");
    fs::create_dir_all(&outdir).unwrap();

    write_test_gtf(&gtf_path, &["chrLate"]);
    write_bam_fixture(
        &bam_path,
        &[("chrLate", 1000)],
        &[
            "late1\t0\tchrLate\t1\t60\t4M\t*\t0\t0\tACGT\tIIII",
            "late2\t0\tchrLate\t10\t60\t4M\t*\t0\t0\tTGCA\tIIII",
            "late3\t1024\tchrLate\t20\t60\t4M\t*\t0\t0\tGATC\tIIII",
        ],
    );

    (bam_path, gtf_path, outdir)
}

fn build_parallel_duplicate_fixture(root: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let bam_path = root.join("parallel-dup.bam");
    let gtf_path = root.join("parallel-dup.gtf");
    let outdir = root.join("out");
    fs::create_dir_all(&outdir).unwrap();

    write_test_gtf(&gtf_path, &["chrDup", "chrNoDup"]);
    write_bam_fixture(
        &bam_path,
        &[("chrDup", 1000), ("chrNoDup", 1000)],
        &[
            "dup1\t1024\tchrDup\t1\t60\t4M\t*\t0\t0\tACGT\tIIII",
            "nodup1\t0\tchrNoDup\t1\t60\t4M\t*\t0\t0\tTGCA\tIIII",
            "nodup2\t0\tchrNoDup\t10\t60\t4M\t*\t0\t0\tGATC\tIIII",
        ],
    );

    (bam_path, gtf_path, outdir)
}

/// Convenience: run with a custom input and --skip-dup-check.
fn run_rustqc_with_input(outdir: &str, input: &str) -> std::process::Output {
    run_rustqc_impl(outdir, input, true)
}

/// Helper: run rustqc rna with --flat-output flag (all files in outdir, no subdirectories)
fn run_rustqc_flat(outdir: &str) -> std::process::Output {
    let binary = rustqc_binary();
    Command::new(&binary)
        .args([
            "rna",
            "tests/data/test.bam",
            "--gtf",
            "tests/data/test.gtf",
            "--outdir",
            outdir,
            "--skip-dup-check",
            "--flat-output",
        ])
        .output()
        .expect("Failed to execute rustqc")
}

/// Parse a dupMatrix TSV file into a Vec of (gene_id, HashMap<col_name, value_string>)
fn parse_dup_matrix(path: &str) -> Vec<(String, Vec<String>)> {
    let content = fs::read_to_string(path).expect("Failed to read dup matrix");
    let mut lines = content.lines();
    let _header = lines.next().expect("Missing header");
    let mut rows = Vec::new();
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        let fields: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
        let gene_id = fields[0].clone();
        rows.push((gene_id, fields));
    }
    rows
}

/// Parse the intercept/slope file (format: "label\tvalue\n")
fn parse_intercept_slope(path: &str) -> (f64, f64) {
    let content = fs::read_to_string(path).expect("Failed to read intercept/slope");
    let mut intercept = 0.0;
    let mut slope = 0.0;
    for line in content.lines() {
        let line = line.trim();
        if let Some(val) = line.strip_prefix("intercept\t") {
            // Legacy tab-separated format
            intercept = val.trim().parse().unwrap();
        } else if let Some(val) = line.strip_prefix("slope\t") {
            slope = val.trim().parse().unwrap();
        } else if line.contains("dupRadar Int") {
            // Upstream R dupRadar format: "sample - dupRadar Int (...): <value>"
            if let Some(val) = line.rsplit(": ").next() {
                intercept = val.trim().parse().unwrap();
            }
        } else if line.contains("dupRadar Sl") {
            if let Some(val) = line.rsplit(": ").next() {
                slope = val.trim().parse().unwrap();
            }
        }
    }
    (intercept, slope)
}

/// Helper: run rustqc rna on test data with multiple BAM files
fn run_rustqc_multi(outdir: &str) -> std::process::Output {
    let binary = rustqc_binary();

    // Ensure output directory exists before copying files into it
    fs::create_dir_all(outdir).expect("Failed to create output directory");

    // Create a copy of test.bam with a different stem so outputs don't collide
    let copy_bam = format!("{}/test_copy.bam", outdir);
    let copy_bai = format!("{}/test_copy.bam.bai", outdir);
    fs::copy("tests/data/test.bam", &copy_bam).expect("Failed to copy BAM");
    fs::copy("tests/data/test.bam.bai", &copy_bai).expect("Failed to copy BAI");

    Command::new(&binary)
        .args([
            "rna",
            "tests/data/test.bam",
            &copy_bam,
            "--gtf",
            "tests/data/test.gtf",
            "--outdir",
            outdir,
            "--skip-dup-check",
        ])
        .output()
        .expect("Failed to execute rustqc")
}

/// Compare two floating-point values with a relative tolerance
fn approx_eq(a: f64, b: f64, rel_tol: f64) -> bool {
    if a.is_nan() && b.is_nan() {
        return true;
    }
    if a == b {
        return true;
    }
    let max_abs = a.abs().max(b.abs());
    if max_abs == 0.0 {
        return (a - b).abs() < 1e-15;
    }
    (a - b).abs() / max_abs < rel_tol
}

#[test]
fn test_dup_matrix_exact_match() {
    let outdir = "tests/output_integration";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(
        output.status.success(),
        "rustqc failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    // Compare dup matrix files
    let r_matrix = parse_dup_matrix("tests/expected/dupMatrix.txt");
    let rust_matrix = parse_dup_matrix(&format!("{}/dupradar/test_dupMatrix.txt", outdir));

    assert_eq!(
        r_matrix.len(),
        rust_matrix.len(),
        "Different number of genes: R={}, Rust={}",
        r_matrix.len(),
        rust_matrix.len()
    );

    for (r_row, rust_row) in r_matrix.iter().zip(rust_matrix.iter()) {
        assert_eq!(
            r_row.0, rust_row.0,
            "Gene order mismatch: R={}, Rust={}",
            r_row.0, rust_row.0
        );

        assert_eq!(
            r_row.1.len(),
            rust_row.1.len(),
            "Different number of columns for gene {}",
            r_row.0
        );

        for (col_idx, (r_val, rust_val)) in r_row.1.iter().zip(rust_row.1.iter()).enumerate() {
            // Gene ID and gene length are exact
            if col_idx <= 1 {
                assert_eq!(
                    r_val, rust_val,
                    "Column {} mismatch for gene {}: R='{}', Rust='{}'",
                    col_idx, r_row.0, r_val, rust_val
                );
                continue;
            }

            // For numeric columns, compare as floats with tolerance
            if r_val == "NA" || rust_val == "NA" {
                assert_eq!(
                    r_val, rust_val,
                    "NA mismatch at col {} for gene {}: R='{}', Rust='{}'",
                    col_idx, r_row.0, r_val, rust_val
                );
                continue;
            }

            let r_f: f64 = r_val.parse().unwrap_or_else(|_| {
                panic!(
                    "Failed to parse R value '{}' at col {} for gene {}",
                    r_val, col_idx, r_row.0
                )
            });
            let rust_f: f64 = rust_val.parse().unwrap_or_else(|_| {
                panic!(
                    "Failed to parse Rust value '{}' at col {} for gene {}",
                    rust_val, col_idx, r_row.0
                )
            });

            assert!(
                approx_eq(r_f, rust_f, 1e-6),
                "Value mismatch at col {} for gene {}: R={}, Rust={} (diff={})",
                col_idx,
                r_row.0,
                r_f,
                rust_f,
                (r_f - rust_f).abs()
            );
        }
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_intercept_slope_match() {
    let outdir = "tests/output_integration_fit";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(
        output.status.success(),
        "rustqc failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let (r_intercept, r_slope) = parse_intercept_slope("tests/expected/intercept_slope.txt");
    let (rust_intercept, rust_slope) =
        parse_intercept_slope(&format!("{}/dupradar/test_intercept_slope.txt", outdir));

    // Allow slightly more tolerance for the IRLS implementation differences
    assert!(
        approx_eq(r_intercept, rust_intercept, 1e-6),
        "Intercept mismatch: R={}, Rust={} (diff={})",
        r_intercept,
        rust_intercept,
        (r_intercept - rust_intercept).abs()
    );
    assert!(
        approx_eq(r_slope, rust_slope, 1e-6),
        "Slope mismatch: R={}, Rust={} (diff={})",
        r_slope,
        rust_slope,
        (r_slope - rust_slope).abs()
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_all_output_files_generated() {
    let outdir = "tests/output_integration_files";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(
        output.status.success(),
        "rustqc failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    // Check all expected output files exist
    let expected_files = vec![
        "dupradar/test_dupMatrix.txt",
        "dupradar/test_intercept_slope.txt",
        "dupradar/test_duprateExpDens.png",
        "dupradar/test_duprateExpDens.svg",
        "dupradar/test_duprateExpBoxplot.png",
        "dupradar/test_duprateExpBoxplot.svg",
        "dupradar/test_expressionHist.png",
        "dupradar/test_expressionHist.svg",
        "dupradar/test_dup_intercept_mqc.txt",
        "dupradar/test_duprateExpDensCurve_mqc.txt",
        "featurecounts/test.featureCounts.tsv",
        "featurecounts/test.featureCounts.tsv.summary",
        "rseqc/bam_stat/test.bam_stat.txt",
        "rseqc/infer_experiment/test.infer_experiment.txt",
        "rseqc/read_duplication/test.pos.DupRate.xls",
        "rseqc/read_duplication/test.seq.DupRate.xls",
        "rseqc/read_distribution/test.read_distribution.txt",
        "rseqc/junction_annotation/test.junction_annotation.log",
        "rseqc/junction_saturation/test.junctionSaturation_summary.txt",
        "rseqc/inner_distance/test.inner_distance.txt",
    ];

    // Files that may be empty with a small test dataset (e.g. no proper pairs
    // for inner distance calculation)
    let allow_empty: Vec<&str> = vec!["rseqc/inner_distance/test.inner_distance.txt"];

    for file in &expected_files {
        let path = format!("{}/{}", outdir, file);
        assert!(Path::new(&path).exists(), "Missing output file: {}", file);

        // Check file is non-empty (unless it is expected to be empty for the small test data)
        if !allow_empty.contains(file) {
            let metadata = fs::metadata(&path).unwrap();
            assert!(metadata.len() > 0, "Output file is empty: {}", file);
        }
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_dup_matrix_header() {
    let outdir = "tests/output_integration_header";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(output.status.success());

    let content = fs::read_to_string(format!("{}/dupradar/test_dupMatrix.txt", outdir)).unwrap();
    let header = content.lines().next().unwrap();
    let expected_cols = vec![
        "ID",
        "geneLength",
        "allCountsMulti",
        "filteredCountsMulti",
        "dupRateMulti",
        "dupsPerIdMulti",
        "RPKMulti",
        "PKMMulti",
        "allCounts",
        "filteredCounts",
        "dupRate",
        "dupsPerId",
        "RPK",
        "RPKM",
    ];

    let actual_cols: Vec<&str> = header.split('\t').collect();
    assert_eq!(
        actual_cols.len(),
        expected_cols.len(),
        "Wrong number of columns: expected {}, got {}",
        expected_cols.len(),
        actual_cols.len()
    );

    for (i, (expected, actual)) in expected_cols.iter().zip(actual_cols.iter()).enumerate() {
        assert_eq!(
            expected, actual,
            "Column {} name mismatch: expected '{}', got '{}'",
            i, expected, actual
        );
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_mqc_intercept_format() {
    let outdir = "tests/output_integration_mqc";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(output.status.success());

    // Same layout as the nf-core dupradar module's file: a YAML header in `#`
    // lines, then space-separated "Sample dupRadar_intercept" and value lines.
    let content =
        fs::read_to_string(format!("{}/dupradar/test_dup_intercept_mqc.txt", outdir)).unwrap();
    assert!(content.starts_with("#id: DupInt\n#plot_type: 'generalstats'\n"));
    let data_lines: Vec<&str> = content.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(data_lines.len(), 2, "MultiQC intercept file: {content}");
    assert_eq!(data_lines[0], "Sample dupRadar_intercept");
    let parts: Vec<&str> = data_lines[1].split(' ').collect();
    assert_eq!(parts.len(), 2, "MQC data line should have 2 columns");
    assert_eq!(parts[0], "test");
    let intercept: f64 = parts[1].parse().expect("MQC intercept should be numeric");

    // The same intercept as in the R fixture.
    let (r_intercept, _) = parse_intercept_slope("tests/expected/intercept_slope.txt");
    assert!(
        approx_eq(r_intercept, intercept, 1e-6),
        "MQC intercept {intercept} vs R {r_intercept}"
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_mqc_curve_format() {
    let outdir = "tests/output_integration_curve";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(output.status.success());

    // Same layout as the nf-core dupradar module's file: a YAML header in `#`
    // lines, then "RPK duplication-percent" rows (space-separated, no header).
    let content = fs::read_to_string(format!(
        "{}/dupradar/test_duprateExpDensCurve_mqc.txt",
        outdir
    ))
    .unwrap();
    assert!(content.starts_with("#id: dupradar\n#plot_type: 'linegraph'\n"));
    let data_lines: Vec<&str> = content.lines().filter(|l| !l.starts_with('#')).collect();
    // One row per 10 expressed genes (RPK > 0), starting with the least expressed.
    let matrix = fs::read_to_string(format!("{}/dupradar/test_dupMatrix.txt", outdir)).unwrap();
    let rpk_col = matrix
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == "RPK")
        .unwrap();
    let expressed = matrix
        .lines()
        .skip(1)
        .filter(|l| l.split('\t').nth(rpk_col).unwrap() != "0")
        .count();
    assert!(expressed > 0);
    assert_eq!(data_lines.len(), expressed.div_ceil(10), "{content}");
    let mut prev_x = 0.0;
    for line in &data_lines {
        let parts: Vec<&str> = line.split(' ').collect();
        assert_eq!(parts.len(), 2, "Curve data should have 2 columns: {line}");
        let x: f64 = parts[0].parse().expect("X should be numeric");
        let y: f64 = parts[1].parse().expect("Y should be numeric");
        // Rows are genes sorted by expression; y is a percentage.
        assert!(x > 0.0 && x >= prev_x, "{line}");
        assert!((0.0..=100.0).contains(&y), "{line}");
        prev_x = x;
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_gene_order_preserved() {
    let outdir = "tests/output_integration_order";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(output.status.success());

    // Both R and Rust should output genes in the same order (GTF order)
    let r_matrix = parse_dup_matrix("tests/expected/dupMatrix.txt");
    let rust_matrix = parse_dup_matrix(&format!("{}/dupradar/test_dupMatrix.txt", outdir));

    let r_genes: Vec<&str> = r_matrix.iter().map(|(id, _)| id.as_str()).collect();
    let rust_genes: Vec<&str> = rust_matrix.iter().map(|(id, _)| id.as_str()).collect();

    assert_eq!(
        r_genes, rust_genes,
        "Gene order differs:\nR: {:?}\nRust: {:?}",
        r_genes, rust_genes
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_count_values_exact() {
    let outdir = "tests/output_integration_counts";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc(outdir);
    assert!(output.status.success());

    let r_matrix = parse_dup_matrix("tests/expected/dupMatrix.txt");
    let rust_matrix = parse_dup_matrix(&format!("{}/dupradar/test_dupMatrix.txt", outdir));

    // Integer count columns should match EXACTLY (columns 2-3, 5, 8-9, 11)
    // col indices: 2=allCountsMulti, 3=filteredCountsMulti, 5=dupsPerIdMulti,
    //              8=allCounts, 9=filteredCounts, 11=dupsPerId
    let count_cols = [2, 3, 5, 8, 9, 11];

    for (r_row, rust_row) in r_matrix.iter().zip(rust_matrix.iter()) {
        for &col in &count_cols {
            assert_eq!(
                r_row.1[col], rust_row.1[col],
                "Count mismatch at col {} for gene {}: R='{}', Rust='{}'",
                col, r_row.0, r_row.1[col], rust_row.1[col]
            );
        }
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

/// The user config is read from `$XDG_CONFIG_HOME`, else `~/.config`, on
/// every platform (macOS included), as the configuration docs describe.
#[test]
fn test_user_config_follows_xdg_paths() {
    let root = unique_test_dir("xdg-config");
    let write_config = |dir: &Path, sample: &str| {
        let dir = dir.join("rustqc");
        fs::create_dir_all(&dir).unwrap();
        fs::write(
            dir.join("rustqc.yml"),
            format!("rna:\n  sample_name: {sample}\n"),
        )
        .unwrap();
    };
    let home = root.join("home");
    write_config(&home.join(".config"), "from_home");
    let xdg = root.join("xdg");
    write_config(&xdg, "from_xdg");

    for (xdg_config_home, expected) in [(Some(&xdg), "from_xdg"), (None, "from_home")] {
        let outdir = root.join(format!("out_{expected}"));
        let mut cmd = Command::new(rustqc_binary());
        cmd.args([
            "rna",
            "tests/data/test.bam",
            "--tools",
            "flagstat",
            "--outdir",
        ])
        .arg(&outdir)
        .env("HOME", &home)
        .env("XDG_CONFIG_DIRS", root.join("no-system-config"))
        .env_remove("RUSTQC_CONFIG")
        .env_remove("XDG_CONFIG_HOME");
        if let Some(dir) = xdg_config_home {
            cmd.env("XDG_CONFIG_HOME", dir);
        }
        let out = cmd.output().expect("Failed to execute rustqc");
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            relative_files(&outdir),
            vec![
                PathBuf::from("CITATIONS.md"),
                PathBuf::from(format!("samtools/{expected}.flagstat")),
            ]
        );
    }
    fs::remove_dir_all(root).unwrap();
}

// ===================================================================
// Multi-BAM tests
// ===================================================================

/// Multiple BAM files should each produce their own output files.
#[test]
fn test_multiple_bam_files() {
    let outdir = "tests/output_multi_bam";
    let output = run_rustqc_multi(outdir);

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "rustqc failed with multiple BAMs:\n{}",
        stderr
    );

    // Both BAM stems should have produced output files
    let expected_files = [
        "dupradar/test_dupMatrix.txt",
        "dupradar/test_duprateExpDens.png",
        "dupradar/test_duprateExpBoxplot.png",
        "dupradar/test_expressionHist.png",
        "dupradar/test_copy_dupMatrix.txt",
        "dupradar/test_copy_duprateExpDens.png",
        "dupradar/test_copy_duprateExpBoxplot.png",
        "dupradar/test_copy_expressionHist.png",
    ];

    for filename in &expected_files {
        let path = format!("{}/{}", outdir, filename);
        assert!(
            std::path::Path::new(&path).exists(),
            "Expected output file missing: {}",
            path
        );
    }

    // Both dupMatrix files should match the R reference (same input data)
    let r_matrix = parse_dup_matrix("tests/expected/dupMatrix.txt");
    for stem in &["test", "test_copy"] {
        let rust_matrix = parse_dup_matrix(&format!("{}/dupradar/{}_dupMatrix.txt", outdir, stem));
        assert_eq!(
            r_matrix.len(),
            rust_matrix.len(),
            "Row count mismatch for {} matrix",
            stem
        );
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

#[test]
fn test_multi_input_qualimap_keeps_both_reports() {
    let root = unique_test_dir("multi-input-qualimap");
    let gtf = root.join("genes.gtf");
    write_test_gtf(&gtf, &["chrQ"]);
    let alpha = root.join("alpha.bam");
    let beta = root.join("beta.bam");
    let first = "first\t0\tchrQ\t1\t60\t4M\t*\t0\t0\tACGT\tIIII";
    let second = "second\t0\tchrQ\t10\t60\t4M\t*\t0\t0\tACGT\tIIII";
    write_bam_fixture(&alpha, &[("chrQ", 1000)], &[first]);
    write_bam_fixture(&beta, &[("chrQ", 1000)], &[first, second]);

    for (label, flat, threads, inputs) in [
        ("nested", false, "1", [&alpha, &beta]),
        ("nested-reversed", false, "4", [&beta, &alpha]),
        ("flat", true, "1", [&alpha, &beta]),
        ("flat-reversed", true, "4", [&beta, &alpha]),
    ] {
        let outdir = root.join(label);
        let mut command = Command::new(rustqc_binary());
        command
            .args(["rna", "--tools", "qualimap", "--threads", threads])
            .args(["--gtf"])
            .arg(&gtf)
            .args(["--outdir"])
            .arg(&outdir)
            .args(inputs);
        if flat {
            command.arg("--flat-output");
        }
        let output = command.output().expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "Qualimap failed for {label}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let qualimap_root = if flat {
            outdir
        } else {
            outdir.join("qualimap")
        };
        for (sample, aligned) in [("alpha", 1), ("beta", 2)] {
            let report_dir = qualimap_root.join(format!("{sample}.qualimap"));
            let report = fs::read_to_string(report_dir.join("rnaseq_qc_results.txt"))
                .unwrap_or_else(|error| {
                    panic!("Missing Qualimap report for {label}/{sample}: {error}");
                });
            assert!(report.contains(&format!("    reads aligned  = {aligned}\n")));
            assert!(report_dir.join("qualimapReport.html").is_file());
        }
    }
    fs::remove_dir_all(root).unwrap();
}

/// Run `--tools qualimap` on `tests/data/<fixture>/<fixture>.bam` at one and four
/// threads and compare `rnaseq_qc_results.txt` with the Qualimap 2.3 report made by
/// `tests/create_qualimap_sa_test_data.sh`.
fn assert_qualimap_report_matches(fixture: &str) {
    let input_lines = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|line| !line.contains("bam file =") && !line.contains("gff file ="))
            .map(str::to_string)
            .collect()
    };
    let expected =
        fs::read_to_string(format!("tests/expected/{fixture}/rnaseq_qc_results.txt")).unwrap();
    let root = unique_test_dir(fixture);
    for threads in ["1", "4"] {
        let outdir = root.join(format!("t{threads}"));
        let output = Command::new(rustqc_binary())
            .args(["rna", &format!("tests/data/{fixture}/{fixture}.bam")])
            .args(["--gtf", &format!("tests/data/{fixture}/genes.gtf")])
            .args(["--paired", "--tools", "qualimap", "--threads", threads])
            .arg("--outdir")
            .arg(&outdir)
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report =
            fs::read_to_string(outdir.join("qualimap").join("rnaseq_qc_results.txt")).unwrap();
        assert_eq!(
            input_lines(&report),
            input_lines(&expected),
            "{fixture}: rnaseq_qc_results.txt differs from Qualimap 2.3 at --threads {threads}"
        );
    }
    fs::remove_dir_all(root).unwrap();
}

/// A chimeric proper pair (SA tag plus a supplementary record) is a three-record
/// group, which Qualimap 2.3 leaves out of the counts, whether the supplementary
/// record sorts before or after the pair (#240).
#[test]
fn test_qualimap_skips_chimeric_proper_pairs_like_qualimap() {
    assert_qualimap_report_matches("qualimap_sa");
}

/// Without NH tags, Qualimap 2.3 groups secondary records with the pair of the
/// same name and leaves the group out, whether they sort before or after the
/// pair or on another chromosome (#276).
#[test]
fn test_qualimap_skips_pairs_with_secondary_records_without_nh() {
    assert_qualimap_report_matches("qualimap_nh");
}

/// With a single BAM, the Qualimap report must stay directly under `qualimap/`
/// (or the output directory in flat mode). nf-core/rnaseq depends on this.
#[test]
fn test_single_input_qualimap_keeps_flat_layout() {
    let root = unique_test_dir("single-input-qualimap");
    let gtf = root.join("genes.gtf");
    write_test_gtf(&gtf, &["chrQ"]);
    let alpha = root.join("alpha.bam");
    let read = "first\t0\tchrQ\t1\t60\t4M\t*\t0\t0\tACGT\tIIII";
    write_bam_fixture(&alpha, &[("chrQ", 1000)], &[read]);

    for (label, flat) in [("nested", false), ("flat", true)] {
        let outdir = root.join(label);
        let mut command = Command::new(rustqc_binary());
        command
            .args(["rna", "--tools", "qualimap", "--gtf"])
            .arg(&gtf)
            .args(["--outdir"])
            .arg(&outdir)
            .arg(&alpha);
        if flat {
            command.arg("--flat-output");
        }
        let output = command.output().expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "Qualimap failed for {label}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let qualimap_root = if flat {
            outdir.clone()
        } else {
            outdir.join("qualimap")
        };
        assert!(
            qualimap_root.join("rnaseq_qc_results.txt").is_file(),
            "Missing Qualimap report for {label}"
        );
        for dir in [&outdir, &qualimap_root] {
            for entry in fs::read_dir(dir).unwrap() {
                let name = entry.unwrap().file_name().to_string_lossy().into_owned();
                assert!(
                    !name.ends_with(".qualimap"),
                    "Unexpected {name} directory for {label}"
                );
            }
        }
    }
    fs::remove_dir_all(root).unwrap();
}

/// Passing the same BAM file twice should fail with a duplicate-stem error.
#[test]
fn test_duplicate_bam_stems_rejected() {
    let bin = rustqc_binary();
    // A missing GTF shows the stems are checked before the annotation is read.
    let output = Command::new(&bin)
        .args([
            "rna",
            "tests/data/test.bam",
            "tests/data/test.bam",
            "--gtf",
            "tests/data/missing.gtf",
            "--outdir",
            "tests/output_dup_stems",
        ])
        .output()
        .expect("Failed to execute rustqc");

    assert!(
        !output.status.success(),
        "rustqc should fail with duplicate BAM stems"
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Duplicate BAM file stem 'test'"),
        "Error message should mention duplicate stems, got:\n{}",
        stderr
    );

    // Cleanup (may not exist if it failed early)
    let _ = fs::remove_dir_all("tests/output_dup_stems");
}

#[test]
fn test_sam_input_matches_bam() {
    // SAM input should produce identical results to BAM input.
    // SAM files have no index, so this exercises the single-threaded code path.
    let outdir_bam = "tests/output_integration_sam_bam";
    let outdir_sam = "tests/output_integration_sam_sam";
    let _ = fs::remove_dir_all(outdir_bam);
    let _ = fs::remove_dir_all(outdir_sam);
    fs::create_dir_all(outdir_bam).unwrap();
    fs::create_dir_all(outdir_sam).unwrap();

    let output_bam = run_rustqc_with_input(outdir_bam, "tests/data/test.bam");
    assert!(
        output_bam.status.success(),
        "rustqc with BAM input failed: {}",
        String::from_utf8_lossy(&output_bam.stderr)
    );

    let output_sam = run_rustqc_with_input(outdir_sam, "tests/data/test.sam");
    assert!(
        output_sam.status.success(),
        "rustqc with SAM input failed: {}",
        String::from_utf8_lossy(&output_sam.stderr)
    );

    // Compare dup matrices — SAM and BAM should produce identical output
    let bam_matrix = parse_dup_matrix(&format!("{}/dupradar/test_dupMatrix.txt", outdir_bam));
    let sam_matrix = parse_dup_matrix(&format!("{}/dupradar/test_dupMatrix.txt", outdir_sam));

    assert_eq!(
        bam_matrix.len(),
        sam_matrix.len(),
        "Different number of genes: BAM={}, SAM={}",
        bam_matrix.len(),
        sam_matrix.len()
    );

    for (bam_row, sam_row) in bam_matrix.iter().zip(sam_matrix.iter()) {
        assert_eq!(
            bam_row.0, sam_row.0,
            "Gene order mismatch: BAM={}, SAM={}",
            bam_row.0, sam_row.0
        );

        for (col_idx, (bam_val, sam_val)) in bam_row.1.iter().zip(sam_row.1.iter()).enumerate() {
            assert_eq!(
                bam_val, sam_val,
                "Value mismatch at col {} for gene {}: BAM='{}', SAM='{}'",
                col_idx, bam_row.0, bam_val, sam_val
            );
        }
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir_bam);
    let _ = fs::remove_dir_all(outdir_sam);
}

/// TIN, geneBody_coverage, bigWig and the samtools stats COV/GCD sections need
/// coordinate-sorted input: on unsorted input they are skipped with a warning,
/// and files an earlier run left are removed.
#[test]
fn test_unsorted_input_skips_sorted_only_outputs() {
    let root = unique_test_dir("unsorted");
    let sam = fs::read_to_string("tests/data/test.sam").unwrap();
    let (header, records): (Vec<&str>, Vec<&str>) = sam.lines().partition(|l| l.starts_with('@'));
    let unsorted_sam = root.join("test.sam");
    let mut text = header.join("\n") + "\n";
    for line in records.iter().rev() {
        text.push_str(line);
        text.push('\n');
    }
    fs::write(&unsorted_sam, text).unwrap();

    let gtf = Path::new("tests/data/test.gtf");
    let sorted_out = root.join("sorted");
    let output = run_rustqc_custom(
        &sorted_out,
        Path::new("tests/data/test.sam"),
        gtf,
        1,
        true,
        &[],
    );
    assert!(output.status.success());
    assert!(sorted_out.join("rseqc/tin/test.tin.xls").exists());

    let out = root.join("unsorted");
    let stale = [
        "rseqc/tin/test.tin.xls",
        "rseqc/tin/test.summary.txt",
        "rseqc/gene_body_coverage/test.geneBodyCoverage.txt",
        "rseqc/gene_body_coverage/test.geneBodyCoverage.curves.png",
        "bigwig/test.bigWig",
    ];
    for f in stale {
        let path = out.join(f);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, "stale").unwrap();
    }
    let output = run_rustqc_custom(&out, &unsorted_sam, gtf, 1, true, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "rustqc failed:\n{stderr}");
    for tool in ["TIN", "geneBody_coverage"] {
        assert!(
            stderr.contains(&format!("is not coordinate-sorted, so {tool} was not run")),
            "no {tool} warning:\n{stderr}"
        );
    }
    assert!(stderr.contains("is not coordinate-sorted, so no bigWig tracks were written"));
    for f in stale {
        assert!(!out.join(f).exists(), "{f} survived");
    }

    let stats = |dir: &Path| fs::read_to_string(dir.join("samtools/test.stats")).unwrap();
    let unsorted_stats = stats(&out);
    assert!(unsorted_stats.contains("SN\tis sorted:\t0\t# not sorted by coordinate\n"));
    assert!(!unsorted_stats.contains("\nCOV\t") && !unsorted_stats.contains("\nGCD\t"));
    // Everything else matches the sorted run.
    let same = |text: &str| -> Vec<String> {
        text.lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("COV") && !l.starts_with("GCD"))
            .filter(|l| !l.starts_with("SN\tis sorted:"))
            .map(str::to_string)
            .collect()
    };
    assert_eq!(same(&unsorted_stats), same(&stats(&sorted_out)));

    let _ = fs::remove_dir_all(&root);
}

/// SAM has no index, so the hint for single-threaded reading must not
/// suggest `samtools index`; and a pipe, which cannot be read more than once,
/// is refused with a clear error instead of being read as BAM.
#[cfg(unix)]
#[test]
fn test_sam_hint_and_pipe_input() {
    let root = unique_test_dir("sam-pipe");
    let gtf = Path::new("tests/data/test.gtf");
    let output = run_rustqc_custom(
        &root.join("sam"),
        Path::new("tests/data/test.sam"),
        gtf,
        2,
        true,
        &[],
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    assert!(
        stderr.contains("is SAM, which is read on a single thread"),
        "{stderr}"
    );
    assert!(!stderr.contains("samtools index"), "{stderr}");

    let fifo = root.join("pipe.sam");
    let status = Command::new("mkfifo").arg(&fifo).status().unwrap();
    assert!(status.success());
    let output = run_rustqc_custom(&root.join("pipe"), &fifo, gtf, 1, true, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(stderr.contains("is not a regular file"), "{stderr}");

    let _ = fs::remove_dir_all(&root);
}

// ===================================================================
// Flat output mode tests
// ===================================================================

/// With --flat-output, all files should be written directly in the output directory
/// with no subdirectories.
#[test]
fn test_flat_output_no_subdirectories() {
    let outdir = "tests/output_integration_flat";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc_flat(outdir);
    assert!(
        output.status.success(),
        "rustqc --flat-output failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    // These files should exist directly in outdir (no subdirectories)
    let expected_flat_files = vec![
        "test_dupMatrix.txt",
        "test_intercept_slope.txt",
        "test_duprateExpDens.png",
        "test.featureCounts.tsv",
        "test.featureCounts.tsv.summary",
        "test.bam_stat.txt",
        "test.infer_experiment.txt",
        "test.pos.DupRate.xls",
        "test.seq.DupRate.xls",
        "test.read_distribution.txt",
        "test.junction_annotation.log",
        "test.junctionSaturation_summary.txt",
        "test.inner_distance.txt",
    ];

    for file in &expected_flat_files {
        let path = format!("{}/{}", outdir, file);
        assert!(
            Path::new(&path).exists(),
            "Missing flat output file: {}",
            file
        );
    }

    // Subdirectories should NOT exist in flat mode
    let nested_dirs = vec!["dupradar", "featurecounts", "rseqc", "samtools"];
    for dir in &nested_dirs {
        let path = format!("{}/{}", outdir, dir);
        assert!(
            !Path::new(&path).is_dir(),
            "Subdirectory '{}' should not exist in flat output mode",
            dir
        );
    }

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

// ===================================================================
// Duplicate-flag detection tests (https://github.com/seqeralabs/RustQC/issues/71)
//
// PR #84 replaced the fragile @PG header check with runtime inspection of
// the actual 0x400 duplicate flag. These tests exercise that logic.
// ===================================================================

/// Convenience: run WITHOUT --skip-dup-check (the default user experience).
fn run_rustqc_dup_check(outdir: &str, input: &str) -> std::process::Output {
    run_rustqc_impl(outdir, input, false)
}

/// A BAM with duplicates marked (0x400) should succeed without --skip-dup-check.
/// This is the normal happy path — tools like Picard, samblaster, or Parabricks
/// set the duplicate flag, and RustQC should accept the file.
#[test]
fn test_dup_check_passes_with_marked_duplicates() {
    let outdir = "tests/output_dup_check_pass";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    // test.bam has 137/488 reads with 0x400 set
    let output = run_rustqc_dup_check(outdir, "tests/data/test.bam");
    assert!(
        output.status.success(),
        "rustqc should succeed when BAM has duplicate-flagged reads:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

/// A BAM with NO duplicates flagged should fail with a clear error message.
/// test_nodup.bam is test.bam with all 0x400 flags cleared.
#[test]
fn test_dup_check_fails_without_marked_duplicates() {
    let outdir = "tests/output_dup_check_fail";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc_dup_check(outdir, "tests/data/test_nodup.bam");
    assert!(
        !output.status.success(),
        "rustqc should fail when BAM has no duplicate-flagged reads"
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "Error should mention missing duplicate flags, got:\n{}",
        stderr
    );
    assert!(
        stderr.contains("--skip-dup-check"),
        "Error should suggest --skip-dup-check, got:\n{}",
        stderr
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

/// --skip-dup-check should bypass the duplicate flag requirement,
/// allowing a no-duplicate BAM to be processed successfully.
#[test]
fn test_skip_dup_check_bypasses_failure() {
    let outdir = "tests/output_dup_check_skip";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc_with_input(outdir, "tests/data/test_nodup.bam");
    assert!(
        output.status.success(),
        "rustqc --skip-dup-check should succeed even without duplicate flags:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

/// SAM input (single-threaded path) should also detect missing duplicates.
/// This exercises the non-parallel code path in count_reads().
#[test]
fn test_dup_check_fails_for_sam_without_duplicates() {
    let outdir = "tests/output_dup_check_sam";
    let _ = fs::remove_dir_all(outdir);
    fs::create_dir_all(outdir).unwrap();

    let output = run_rustqc_dup_check(outdir, "tests/data/test_nodup.sam");
    assert!(
        !output.status.success(),
        "rustqc should fail for SAM input without duplicate flags"
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "Error should mention missing duplicate flags for SAM input, got:\n{}",
        stderr
    );

    // Cleanup
    let _ = fs::remove_dir_all(outdir);
}

/// A valid BAM should still pass if its only duplicate-flagged read comes
/// last. The validation must consider the complete input rather than a prefix.
#[test]
fn test_dup_check_allows_late_duplicate_flags() {
    let root = unique_test_dir("late-dup");
    let (bam_path, gtf_path, outdir) = build_late_duplicate_fixture(&root);

    let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, 1, false, &[]);

    assert!(
        output.status.success(),
        "rustqc should succeed when duplicate-flagged reads appear later in the file:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let _ = fs::remove_dir_all(root);
}

/// Parallel duplicate validation must use the global duplicate count, not a
/// per-worker count. One chromosome batch here has duplicate flags and the
/// other does not; the BAM should still be accepted.
#[test]
fn test_dup_check_parallel_uses_global_duplicate_state() {
    let root = unique_test_dir("parallel-dup");
    let (bam_path, gtf_path, outdir) = build_parallel_duplicate_fixture(&root);

    let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, 2, false, &[]);

    assert!(
        output.status.success(),
        "rustqc should succeed in parallel mode when duplicates exist globally:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let _ = fs::remove_dir_all(root);
}

/// The duplicate check runs before the GTF is parsed: with a GTF path that
/// does not exist, an unmarked BAM still fails with the duplicate error, and
/// a marked BAM gets past the check and fails on the GTF instead.
#[test]
fn test_dup_check_runs_before_gtf_parse() {
    let missing_gtf = "tests/data/does_not_exist.gtf";
    let (a, out) = run_tools(
        "dup-before-gtf-nodup",
        "tests/data/test_nodup.bam",
        &["--gtf", missing_gtf],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );
    assert!(!stderr.contains("Parsing GTF"), "{stderr}");

    let (b, out) = run_tools(
        "dup-before-gtf-marked",
        "tests/data/test.bam",
        &["--gtf", missing_gtf],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        !stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );

    let _ = fs::remove_dir_all(a);
    let _ = fs::remove_dir_all(b);
}

/// With several inputs, one BAM without duplicate flags stops the whole run
/// before any input is processed.
#[test]
fn test_dup_check_unmarked_input_stops_multi_bam_run() {
    let outdir = unique_test_dir("dup-multi");
    let output = Command::new(rustqc_binary())
        .args([
            "rna",
            "tests/data/test.bam",
            "tests/data/test_nodup.bam",
            "--gtf",
            "tests/data/test.gtf",
            "--outdir",
        ])
        .arg(&outdir)
        .output()
        .expect("Failed to execute rustqc");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );
    assert!(stderr.contains("test_nodup.bam"), "{stderr}");
    let written = if outdir.exists() {
        relative_files(&outdir)
    } else {
        Vec::new()
    };
    assert!(written.is_empty(), "no outputs expected, found {written:?}");

    let _ = fs::remove_dir_all(outdir);
}

/// For paired-end libraries the check ignores unpaired reads, as the counting
/// pass does. Here only an unpaired read is flagged: it counts single-end and
/// is ignored with --paired. A missing GTF shows which check decided.
#[test]
fn test_dup_check_ignores_unpaired_reads_when_paired() {
    let root = unique_test_dir("dup-paired");
    fs::create_dir_all(&root).unwrap();
    let bam_path = root.join("paired.bam");
    write_bam_fixture(
        &bam_path,
        &[("chrP", 1000)],
        &[
            "p1\t99\tchrP\t1\t60\t4M\t=\t20\t23\tACGT\tIIII",
            "p1\t147\tchrP\t20\t60\t4M\t=\t1\t-23\tTGCA\tIIII",
            "u1\t1024\tchrP\t30\t60\t4M\t*\t0\t0\tGATC\tIIII",
        ],
    );
    let bam = bam_path.to_str().unwrap();
    let missing_gtf = "tests/data/does_not_exist.gtf";

    let (a, out) = run_tools("dup-paired-pe", bam, &["--gtf", missing_gtf, "--paired"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );

    let (b, out) = run_tools("dup-paired-se", bam, &["--gtf", missing_gtf]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        !stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );

    let _ = fs::remove_dir_all(a);
    let _ = fs::remove_dir_all(b);
    let _ = fs::remove_dir_all(root);
}

// ===================================================================
// split_bam — parity with RSeQC 5.0.4 split_bam.py
// ===================================================================
//
// tests/expected/split_bam/ holds the real split_bam.py output for the
// tests/data/split_bam_test.{bam,bed} fixture; regenerate both with
// tests/create_split_bam_test_data.sh.

const SPLIT_BAM_FIXTURE: &str = "tests/data/split_bam_test.bam";
const SPLIT_BAM_BED: &str = "tests/data/split_bam_test.bed";
const SPLIT_BAM_EXPECTED: &str = "tests/expected/split_bam";

/// Run rustqc on the split_bam fixture with the given extra arguments.
fn run_split_bam(outdir: &Path, extra: &[&str]) -> std::process::Output {
    let mut args = vec![
        "rna",
        SPLIT_BAM_FIXTURE,
        "--gtf",
        "tests/data/test.gtf",
        "--skip-dup-check",
        "--outdir",
        outdir.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    Command::new(rustqc_binary())
        .args(&args)
        .output()
        .expect("Failed to execute rustqc")
}

/// Read a BAM's header text and all records.
fn read_bam(path: &Path) -> (noodles::sam::Header, Vec<bam::Record>) {
    use rustqc::rna::bam::Read;
    let mut reader = bam::Reader::from_path(path)
        .unwrap_or_else(|e| panic!("cannot open {}: {e}", path.display()));
    let header = reader.header().noodles_header().clone();
    let mut records = Vec::new();
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result.unwrap();
        records.push(record.clone());
    }
    (header, records)
}

/// Assert the split_bam summary is byte-identical to RSeQC's stdout.
fn assert_split_bam_stats_match(split_dir: &Path) {
    let got = fs::read_to_string(split_dir.join("split_bam_test.split_bam.txt"))
        .expect("split_bam summary not written");
    let expected =
        fs::read_to_string(Path::new(SPLIT_BAM_EXPECTED).join("split_bam_test.split_bam.txt"))
            .unwrap();
    assert_eq!(got, expected, "split_bam summary differs from RSeQC");
}

/// Counts and the three BAMs must equal RSeQC's, record for record and in
/// order, on both the sequential (-t 1) and parallel indexed (-t 2) paths.
#[test]
fn test_split_bam_matches_rseqc() {
    for threads in ["1", "2"] {
        let root = unique_test_dir(&format!("split-bam-t{threads}"));
        let output = run_split_bam(
            &root,
            &[
                "--split-bam-bed",
                SPLIT_BAM_BED,
                "--split-bam-write-bams",
                "--threads",
                threads,
            ],
        );
        assert!(
            output.status.success(),
            "rustqc failed (-t {threads}):\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let split_dir = root.join("rseqc").join("split_bam");
        assert_split_bam_stats_match(&split_dir);

        for class in ["in", "ex", "junk"] {
            let name = format!("split_bam_test.{class}.bam");
            let (got_header, got) = read_bam(&split_dir.join(&name));
            let (exp_header, expected) = read_bam(&Path::new(SPLIT_BAM_EXPECTED).join(&name));
            assert_eq!(
                got_header, exp_header,
                "{name} header differs (-t {threads})"
            );
            assert_eq!(
                got.len(),
                expected.len(),
                "{name} record count differs (-t {threads})"
            );
            for (i, (g, e)) in got.iter().zip(expected.iter()).enumerate() {
                assert!(
                    g == e,
                    "{name} record {i} differs (-t {threads}): got {}, expected {}",
                    String::from_utf8_lossy(g.qname()),
                    String::from_utf8_lossy(e.qname())
                );
            }
        }
        let _ = fs::remove_dir_all(root);
    }
}

#[test]
fn test_split_bam_preserves_expected_unmapped_mapq() {
    let root = unique_test_dir("split-bam-mapq");
    let data = Path::new("tests/data/unmapped_sweep");
    let bed = root.join("all.bed");
    fs::write(&bed, "chr1\t0\t1000\nchr2\t0\t1000\n").unwrap();
    let bam_input = root.join("unavailable.bam");
    write_bam_fixture(
        &bam_input,
        &[("chr1", 1000)],
        &["unmapped\t4\t*\t0\t255\t*\t*\t0\t0\tACGT\tIIII"],
    );

    for (input, expected_mapq) in [
        (data.join("multi_ref_slice.cram"), vec![0, 0, 0]),
        (bam_input, vec![255]),
    ] {
        let sample = input.file_stem().unwrap().to_str().unwrap();
        let outdir = root.join(sample);
        let output = Command::new(rustqc_binary())
            .args(["rna", "--tools", "split_bam", "--split-bam-write-bams"])
            .arg("--split-bam-bed")
            .arg(&bed)
            .arg("--reference")
            .arg(data.join("sweep.fa"))
            .arg("--outdir")
            .arg(&outdir)
            .arg(&input)
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed for {sample}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let (_, reads) = read_bam(&outdir.join(format!("rseqc/split_bam/{sample}.junk.bam")));
        let mapq: Vec<_> = reads.iter().map(bam::Record::mapq).collect();
        assert_eq!(mapq, expected_mapq, "Unmapped MAPQ for {sample}");
    }
    fs::remove_dir_all(root).unwrap();
}

/// Config-file activation, no BAMs by default, and BED names matched against
/// alignment names even when a GTF chromosome mapping renames a contig
/// (chr2 → gtf_chr2 for GTF lookups; the BED's chr2 blocks must still apply).
#[test]
fn test_split_bam_config_and_counts_only() {
    let root = unique_test_dir("split-bam-config");
    let config_path = root.join("rustqc.yml");
    fs::write(
        &config_path,
        format!(
            "rna:\n  chromosome_mapping:\n    gtf_chr2: chr2\n  split_bam:\n    bed: {}\n",
            fs::canonicalize(SPLIT_BAM_BED).unwrap().display()
        ),
    )
    .unwrap();
    let outdir = root.join("out");
    let output = run_split_bam(&outdir, &["-c", config_path.to_str().unwrap()]);
    assert!(
        output.status.success(),
        "rustqc failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let split_dir = outdir.join("rseqc").join("split_bam");
    assert_split_bam_stats_match(&split_dir);
    for class in ["in", "ex", "junk"] {
        assert!(
            !split_dir
                .join(format!("split_bam_test.{class}.bam"))
                .exists(),
            "{class}.bam must not be written unless requested"
        );
    }
    let _ = fs::remove_dir_all(root);
}

/// split_bam stays off when no BED file is configured.
#[test]
fn test_split_bam_off_without_bed() {
    let root = unique_test_dir("split-bam-off");
    let output = run_split_bam(&root, &[]);
    assert!(
        output.status.success(),
        "rustqc failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        !root.join("rseqc").join("split_bam").exists(),
        "split_bam output written without a BED file"
    );
    let _ = fs::remove_dir_all(root);
}

// ===================================================================
// samtools flagstat / stats parity for QC-failed and dual-flagged records
//
// Cases adapted from seqeralabs/RustQC#175 (Nico DeVeaux) and #131
// (Benjamin Demaille). Expected text is samtools 1.25 output.
// ===================================================================

/// The two plain mapped reads every flagstat case sits between, so that some
/// read lands in a gene and `rustqc rna` produces its outputs.
const FLAGSTAT_BACKGROUND: [&str; 2] = [
    "r0\t0\tchr1\t1001\t60\t50M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\t??????????????????????????????????????????????????",
    "r1\t0\tchr1\t1201\t60\t50M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\t??????????????????????????????????????????????????",
];

/// Run `rustqc rna` on the background reads plus one record with `flag` (and
/// mate field `rnext`) and return its flagstat and stats outputs.
fn samtools_for_one_record(label: &str, flag: u16, rnext: &str) -> (String, String) {
    let root = unique_test_dir(label);
    let bam_path = root.join("s.bam");
    let gtf_path = root.join("a.gtf");
    let outdir = root.join("out");
    fs::create_dir_all(&outdir).unwrap();
    fs::write(
        &gtf_path,
        "chr1\tt\tgene\t900\t3000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
         chr1\tt\texon\t900\t3000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n",
    )
    .unwrap();
    let pnext = if rnext == "*" { 0 } else { 1001 };
    let case = format!(
        "r2\t{flag}\tchr1\t1001\t60\t50M\t{rnext}\t{pnext}\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\t??????????????????????????????????????????????????"
    );
    write_bam_fixture(
        &bam_path,
        &[("chr1", 100_000), ("chr2", 100_000)],
        &[FLAGSTAT_BACKGROUND[0], &case, FLAGSTAT_BACKGROUND[1]],
    );

    let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, 1, true, &[]);
    assert!(
        output.status.success(),
        "rustqc failed on flag {flag:#06x}:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let flagstat = fs::read_to_string(outdir.join("samtools/s.flagstat")).unwrap();
    let stats = fs::read_to_string(outdir.join("samtools/s.stats")).unwrap();
    let _ = fs::remove_dir_all(root);
    (flagstat, stats)
}

fn flagstat_for_one_record(label: &str, flag: u16, rnext: &str) -> String {
    samtools_for_one_record(label, flag, rnext).0
}

/// A SAM read flagged as mapped but with POS 0 has no position. htslib treats
/// it as unmapped (and moves it to the `*` row of idxstats); RustQC used to
/// turn its position of -1 into u64::MAX in the RSeQC tools. Values from
/// `samtools flagstat` and `samtools idxstats` 1.24 on the same SAM.
#[test]
fn test_mapped_sam_read_at_pos_0_is_unmapped_like_samtools() {
    let root = unique_test_dir("pos0");
    let sam_path = root.join("pos0.sam");
    let gtf_path = root.join("pos0.gtf");
    let seq = "ACGT".repeat(13);
    let (seq, qual) = (&seq[..50], "?".repeat(50));
    fs::write(
        &sam_path,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
             r1\t0\tchr1\t0\t60\t50M\t*\t0\t0\t{seq}\t{qual}\n\
             r2\t0\tchr1\t1001\t60\t50M\t*\t0\t0\t{seq}\t{qual}\n"
        ),
    )
    .unwrap();
    fs::write(
        &gtf_path,
        "chr1\tt\tgene\t900\t3000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
         chr1\tt\texon\t900\t3000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n",
    )
    .unwrap();

    let (outdir, output) = run_tools(
        "pos0-out",
        sam_path.to_str().unwrap(),
        &["--gtf", gtf_path.to_str().unwrap(), "--skip-dup-check"],
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let flagstat = fs::read_to_string(outdir.join("samtools/pos0.flagstat")).unwrap();
    assert!(flagstat.contains("2 + 0 in total"), "{flagstat}");
    assert!(
        flagstat.contains("1 + 0 mapped (50.00% : N/A)"),
        "{flagstat}"
    );
    let idxstats = fs::read_to_string(outdir.join("samtools/pos0.idxstats")).unwrap();
    assert_eq!(idxstats, "chr1\t100000\t1\t0\n*\t0\t0\t1\n");
    let _ = fs::remove_dir_all(outdir);
    fs::remove_dir_all(root).unwrap();
}

/// A QC-failed read (0x200) belongs in samtools' second column.
#[test]
fn test_flagstat_qc_failed_column() {
    let expected = "\
2 + 1 in total (QC-passed reads + QC-failed reads)
2 + 1 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
2 + 1 mapped (100.00% : 100.00%)
2 + 1 primary mapped (100.00% : 100.00%)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    assert_eq!(flagstat_for_one_record("fs-qcfail", 0x200, "*"), expected);
}

/// "properly paired" needs the read itself mapped (samtools bam_stat.c),
/// so PAIRED|PROPER_PAIR|UNMAP|MUNMAP|READ1 (0x4f) does not count.
#[test]
fn test_flagstat_properly_paired_requires_mapped_read() {
    let expected = "\
3 + 0 in total (QC-passed reads + QC-failed reads)
3 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
2 + 0 mapped (66.67% : N/A)
2 + 0 primary mapped (66.67% : N/A)
1 + 0 paired in sequencing
1 + 0 read1
0 + 0 read2
0 + 0 properly paired (0.00% : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (0.00% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    assert_eq!(
        flagstat_for_one_record("fs-proper-unmapped", 0x4f, "="),
        expected
    );
}

/// A QC-failed duplicate (0x600) is a duplicate in the QC-failed column, so
/// "primary duplicates" never exceeds "duplicates".
#[test]
fn test_flagstat_qc_failed_duplicate_counts_as_duplicate() {
    let expected = "\
2 + 1 in total (QC-passed reads + QC-failed reads)
2 + 1 primary
0 + 0 secondary
0 + 0 supplementary
0 + 1 duplicates
0 + 1 primary duplicates
2 + 1 mapped (100.00% : 100.00%)
2 + 1 primary mapped (100.00% : 100.00%)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    assert_eq!(
        flagstat_for_one_record("fs-qcfail-dup", 0x600, "*"),
        expected
    );
}

/// SECONDARY takes priority over SUPPLEMENTARY, in flagstat and in the
/// `stats` summary numbers alike (samtools 1.25 `flagstat_loop` and
/// `stats.c`): a record with both flags is secondary only.
#[test]
fn test_secondary_supplementary_overlap_counts_secondary_only() {
    let (flagstat, stats) = samtools_for_one_record("fs-sec-supp", 0x900, "*");
    let expected = "\
3 + 0 in total (QC-passed reads + QC-failed reads)
2 + 0 primary
1 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
3 + 0 mapped (100.00% : N/A)
2 + 0 primary mapped (100.00% : N/A)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    assert_eq!(flagstat, expected);
    assert!(
        stats.contains("SN\tnon-primary alignments:\t1\n"),
        "{stats}"
    );
    assert!(
        stats.contains("SN\tsupplementary alignments:\t0\n"),
        "{stats}"
    );
}

/// A supplementary-only record is not a "non-primary alignment" in `stats`.
#[test]
fn test_stats_supplementary_is_not_non_primary() {
    let (_, stats) = samtools_for_one_record("stats-supp-only", 0x800, "*");
    assert!(
        stats.contains("SN\tnon-primary alignments:\t0\n"),
        "{stats}"
    );
    assert!(
        stats.contains("SN\tsupplementary alignments:\t1\n"),
        "{stats}"
    );
}

/// A dual-flagged QC-failed duplicate is secondary in the failed column,
/// stays a duplicate, and contributes to neither supplementary nor primary.
#[test]
fn test_flagstat_secondary_supplementary_qcfail_duplicate() {
    let (flagstat, stats) = samtools_for_one_record("fs-sec-supp-qcfail-dup", 0xf00, "*");
    let expected = "\
2 + 1 in total (QC-passed reads + QC-failed reads)
2 + 0 primary
0 + 1 secondary
0 + 0 supplementary
0 + 1 duplicates
0 + 0 primary duplicates
2 + 1 mapped (100.00% : 100.00%)
2 + 0 primary mapped (100.00% : N/A)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    assert_eq!(flagstat, expected);
    assert!(
        stats.contains("SN\tnon-primary alignments:\t1\n"),
        "{stats}"
    );
    assert!(
        stats.contains("SN\tsupplementary alignments:\t0\n"),
        "{stats}"
    );
}

/// SAM lines for every 12-bit flag in three placements: mate on the same
/// contig, mate on the other contig (MAPQ 60), and mate on the other contig
/// with MAPQ 3. `tests/expected/samtools/all_flags.*` is samtools 1.25's
/// output for exactly these records (see the README there).
fn all_flags_sam_lines() -> Vec<String> {
    let mut chr1 = Vec::new();
    let mut chr2 = Vec::new();
    for flag in 0..4096u16 {
        chr1.push(format!(
            "f{flag}a\t{flag}\tchr1\t10\t60\t4M\t=\t10\t0\tACGT\tIIII"
        ));
        chr1.push(format!(
            "f{flag}b\t{flag}\tchr1\t10\t60\t4M\tchr2\t10\t0\tACGT\tIIII"
        ));
        chr2.push(format!(
            "f{flag}c\t{flag}\tchr2\t10\t3\t4M\tchr1\t10\t0\tACGT\tIIII"
        ));
    }
    chr1.extend(chr2);
    chr1
}

/// Every flag, against the unmodified samtools 1.25 golden output, on both
/// the serial and per-contig parallel paths: all of `flagstat` and the `SN`
/// section of `stats`.
#[test]
fn test_samtools_flagstat_and_stats_match_on_every_flag() {
    let expected_flagstat =
        fs::read_to_string("tests/expected/samtools/all_flags.flagstat").unwrap();
    let expected_sn = fs::read_to_string("tests/expected/samtools/all_flags.stats.sn").unwrap();

    let lines = all_flags_sam_lines();
    let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
    for threads in [1, 2] {
        let root = unique_test_dir(&format!("fs-all-flags-t{threads}"));
        let bam_path = root.join("all_flags.bam");
        let gtf_path = root.join("all_flags.gtf");
        let outdir = root.join("out");
        fs::create_dir_all(&outdir).unwrap();
        write_test_gtf(&gtf_path, &["chr1", "chr2"]);
        write_bam_fixture(&bam_path, &[("chr1", 1000), ("chr2", 1000)], &lines);

        let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, threads, true, &[]);
        assert!(
            output.status.success(),
            "rustqc failed with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat = fs::read_to_string(outdir.join("samtools/all_flags.flagstat")).unwrap();
        assert_eq!(
            flagstat, expected_flagstat,
            "flagstat with --threads {threads}"
        );
        let stats = fs::read_to_string(outdir.join("samtools/all_flags.stats")).unwrap();
        let sn: String = stats
            .lines()
            .filter(|l| l.starts_with("SN\t"))
            .map(|l| format!("{l}\n"))
            .collect();
        assert_eq!(sn, expected_sn, "stats SN section with --threads {threads}");
        let _ = fs::remove_dir_all(root);
    }
}

/// The samtools 1.25 `stats` regression inputs for the changes since 1.22.1
/// (`tests/data/samtools_stats/`): a spliced read past the coverage buffer,
/// a read longer than the buffer, duplicate-flagged supplementary records and
/// pairs with TLEN 0. All non-comment lines must match samtools 1.25.
#[test]
fn test_samtools_stats_matches_1_25_regression_inputs() {
    for name in [
        "20_spliced",
        "21_mixed_lengths",
        "22_dup_supp",
        "23_isize_zero",
    ] {
        let sam = fs::read_to_string(format!("tests/data/samtools_stats/{name}.sam")).unwrap();
        let chroms: Vec<(String, u64)> = sam
            .lines()
            .filter(|l| l.starts_with("@SQ"))
            .map(|l| {
                let tag = |t: &str| {
                    l.split('\t')
                        .find_map(|f| f.strip_prefix(t))
                        .unwrap()
                        .to_string()
                };
                (tag("SN:"), tag("LN:").parse().unwrap())
            })
            .collect();
        let chrom_refs: Vec<(&str, u64)> = chroms.iter().map(|(c, l)| (c.as_str(), *l)).collect();
        let records: Vec<&str> = sam.lines().filter(|l| !l.starts_with('@')).collect();
        let expected = fs::read_to_string(format!("tests/expected/samtools/{name}.stats")).unwrap();

        for threads in [1, 2] {
            let root = unique_test_dir(&format!("stats-{name}-t{threads}"));
            let bam_path = root.join(format!("{name}.bam"));
            let gtf_path = root.join("a.gtf");
            let outdir = root.join("out");
            fs::create_dir_all(&outdir).unwrap();
            // One gene over the whole contig, so that every read is assigned.
            let len = chroms[0].1;
            fs::write(
                &gtf_path,
                format!(
                    "ref\tt\tgene\t1\t{len}\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
                     ref\tt\texon\t1\t{len}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n"
                ),
            )
            .unwrap();
            write_bam_fixture(&bam_path, &chrom_refs, &records);

            let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, threads, true, &[]);
            assert!(
                output.status.success(),
                "rustqc failed on {name} with --threads {threads}:\n{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let stats = fs::read_to_string(outdir.join(format!("samtools/{name}.stats"))).unwrap();
            let data: String = stats
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| format!("{l}\n"))
                .collect();
            assert_eq!(data, expected, "{name} stats with --threads {threads}");
            let _ = fs::remove_dir_all(root);
        }
    }
}

// ===================================================================
// Unmapped sweep on the parallel path
// ===================================================================

/// A placed unmapped mate (0x4 with a reference) in the last reference's final
/// 16 kb, plus two unplaced reads. The parallel path's unmapped sweep must not
/// count the placed mate a second time. Expected text is `samtools flagstat`
/// 1.25 output for this input.
#[test]
fn test_parallel_unmapped_sweep_counts_placed_unmapped_mate_once() {
    let expected = "\
6 + 0 in total (QC-passed reads + QC-failed reads)
6 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
3 + 0 mapped (50.00% : N/A)
3 + 0 primary mapped (50.00% : N/A)
2 + 0 paired in sequencing
1 + 0 read1
1 + 0 read2
0 + 0 properly paired (0.00% : N/A)
0 + 0 with itself and mate mapped
1 + 0 singletons (50.00% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC";
    let qual = "??????????????????????????????????????????????????";
    let lines: Vec<String> = [
        "r0\t0\tchr1\t1001\t60\t50M\t*\t0\t0",
        "r1\t0\tchr1\t1201\t60\t50M\t*\t0\t0",
        "r2\t73\tchr2\t99001\t60\t50M\t=\t99001\t0",
        "r3\t133\tchr2\t99001\t0\t*\t=\t99001\t0",
        "u1\t4\t*\t0\t0\t*\t*\t0\t0",
        "u2\t4\t*\t0\t0\t*\t*\t0\t0",
    ]
    .iter()
    .map(|fields| format!("{fields}\t{seq}\t{qual}"))
    .collect();
    let lines: Vec<&str> = lines.iter().map(String::as_str).collect();

    for threads in [1, 4] {
        let root = unique_test_dir(&format!("unmapped-sweep-t{threads}"));
        let bam_path = root.join("s.bam");
        let gtf_path = root.join("a.gtf");
        let outdir = root.join("out");
        fs::create_dir_all(&outdir).unwrap();
        fs::write(
            &gtf_path,
            "chr1\tt\tgene\t900\t3000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
             chr1\tt\texon\t900\t3000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n",
        )
        .unwrap();
        write_bam_fixture(&bam_path, &[("chr1", 100_000), ("chr2", 100_000)], &lines);

        let output = run_rustqc_custom(&outdir, &bam_path, &gtf_path, threads, true, &[]);
        assert!(
            output.status.success(),
            "rustqc failed with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat = fs::read_to_string(outdir.join("samtools/s.flagstat")).unwrap();
        assert_eq!(flagstat, expected, "flagstat with --threads {threads}");
        let _ = fs::remove_dir_all(root);
    }
}

/// The same records as a samtools-written CRAM holding all of them in one
/// multi-reference slice: each per-reference fetch on the parallel path must
/// return only its own reference's records. Expected text is `samtools
/// flagstat` 1.25 output for this file.
#[test]
fn test_parallel_cram_multi_reference_slice_counts_each_record_once() {
    let expected = "\
6 + 0 in total (QC-passed reads + QC-failed reads)
6 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
3 + 0 mapped (50.00% : N/A)
3 + 0 primary mapped (50.00% : N/A)
2 + 0 paired in sequencing
1 + 0 read1
1 + 0 read2
0 + 0 properly paired (0.00% : N/A)
0 + 0 with itself and mate mapped
1 + 0 singletons (50.00% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    let data = Path::new("tests/data/unmapped_sweep");
    for threads in [1, 4] {
        let root = unique_test_dir(&format!("cram-multi-ref-t{threads}"));
        let gtf_path = root.join("a.gtf");
        let outdir = root.join("out");
        fs::create_dir_all(&outdir).unwrap();
        fs::write(
            &gtf_path,
            "chr1\tt\tgene\t1\t1000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
             chr1\tt\texon\t1\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n",
        )
        .unwrap();

        let output = Command::new(rustqc_binary())
            .args(["rna", "--skip-dup-check", "--threads", &threads.to_string()])
            .arg("--reference")
            .arg(data.join("sweep.fa"))
            .arg("--gtf")
            .arg(&gtf_path)
            .arg("--outdir")
            .arg(&outdir)
            .arg(data.join("multi_ref_slice.cram"))
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat =
            fs::read_to_string(outdir.join("samtools/multi_ref_slice.flagstat")).unwrap();
        assert_eq!(flagstat, expected, "flagstat with --threads {threads}");
        let _ = fs::remove_dir_all(root);
    }
}

/// CRAM 3.1 with samtools' default codecs decodes on worker threads (#151).
#[test]
fn test_cram_31_default_codecs_on_worker_threads() {
    let data = Path::new("tests/data/cram31");
    let root = unique_test_dir("cram31");

    let bam_out = root.join("bam");
    let output = Command::new(rustqc_binary())
        .args(["rna", "--skip-dup-check", "--threads", "1", "--gtf"])
        .arg("tests/data/test.gtf")
        .arg("--outdir")
        .arg(&bam_out)
        .arg("tests/data/test.bam")
        .output()
        .expect("Failed to execute rustqc");
    assert!(
        output.status.success(),
        "rustqc failed on the BAM:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let expected = fs::read_to_string(bam_out.join("samtools/test.flagstat")).unwrap();

    for threads in [1, 4] {
        let outdir = root.join(format!("cram-t{threads}"));
        let output = Command::new(rustqc_binary())
            .args(["rna", "--skip-dup-check", "--cram-decode-md", "never"])
            .args(["--threads", &threads.to_string()])
            .arg("--reference")
            .arg(data.join("ref.fa"))
            .arg("--gtf")
            .arg("tests/data/test.gtf")
            .arg("--outdir")
            .arg(&outdir)
            .arg(data.join("test.cram"))
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed on CRAM 3.1 with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat = fs::read_to_string(outdir.join("samtools/test.flagstat")).unwrap();
        assert_eq!(
            flagstat, expected,
            "CRAM 3.1 flagstat with --threads {threads}"
        );
    }
    let _ = fs::remove_dir_all(root);
}

/// Multiple CRAI slice entries for one reference/container must not duplicate reads.
#[test]
fn test_parallel_cram_same_reference_multi_slice_counts_each_record_once() {
    let expected = "\
6 + 0 in total (QC-passed reads + QC-failed reads)
6 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
4 + 0 mapped (66.67% : N/A)
4 + 0 primary mapped (66.67% : N/A)
0 + 0 paired in sequencing
0 + 0 read1
0 + 0 read2
0 + 0 properly paired (N/A : N/A)
0 + 0 with itself and mate mapped
0 + 0 singletons (N/A : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    let data = Path::new("tests/data/unmapped_sweep");
    for threads in [1, 4] {
        let root = unique_test_dir(&format!("cram-same-reference-multi-slice-t{threads}"));
        let gtf_path = root.join("a.gtf");
        let outdir = root.join("out");
        fs::write(&gtf_path,
            "chr1\tt\tgene\t1\t1000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
             chr1\tt\texon\t1\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n"
        ).unwrap();
        let output = Command::new(rustqc_binary())
            .args(["rna", "--skip-dup-check", "--threads", &threads.to_string()])
            .arg("--reference")
            .arg(data.join("sweep.fa"))
            .arg("--gtf")
            .arg(&gtf_path)
            .arg("--outdir")
            .arg(&outdir)
            .arg(data.join("same_reference_multi_slice.cram"))
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat =
            fs::read_to_string(outdir.join("samtools/same_reference_multi_slice.flagstat"))
                .unwrap();
        assert_eq!(flagstat, expected, "flagstat with --threads {threads}");
        fs::remove_dir_all(root).unwrap();
    }
}

/// A CRAM with no unplaced records must succeed on the parallel sweep path too.
#[test]
fn test_parallel_cram_with_no_unplaced_reads() {
    let expected = "\
4 + 0 in total (QC-passed reads + QC-failed reads)
4 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
3 + 0 mapped (75.00% : N/A)
3 + 0 primary mapped (75.00% : N/A)
2 + 0 paired in sequencing
1 + 0 read1
1 + 0 read2
0 + 0 properly paired (0.00% : N/A)
0 + 0 with itself and mate mapped
1 + 0 singletons (50.00% : N/A)
0 + 0 with mate mapped to a different chr
0 + 0 with mate mapped to a different chr (mapQ>=5)
";
    let data = Path::new("tests/data/unmapped_sweep");
    for threads in [1, 4] {
        let root = unique_test_dir(&format!("cram-no-unplaced-t{threads}"));
        let gtf_path = root.join("a.gtf");
        let outdir = root.join("out");
        fs::write(&gtf_path,
            "chr1\tt\tgene\t1\t1000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
             chr1\tt\texon\t1\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n"
        ).unwrap();
        let output = Command::new(rustqc_binary())
            .args(["rna", "--skip-dup-check", "--threads", &threads.to_string()])
            .arg("--reference")
            .arg(data.join("sweep.fa"))
            .arg("--gtf")
            .arg(&gtf_path)
            .arg("--outdir")
            .arg(&outdir)
            .arg(data.join("placed_only.cram"))
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed with --threads {threads}:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let flagstat = fs::read_to_string(outdir.join("samtools/placed_only.flagstat")).unwrap();
        assert_eq!(flagstat, expected, "flagstat with --threads {threads}");
        fs::remove_dir_all(root).unwrap();
    }
}

// ============================================================================
// bigWig coverage tracks (bedtools genomecov + UCSC bedGraphToBigWig)
// ============================================================================
//
// tests/expected/bigwig/<bam>.<case>.bedGraph is real bedtools genomecov
// v2.31.1 output for tests/data/test.bam and tests/data/bigwig_edge.bam; see
// tests/create_bigwig_test_data.sh for the command behind each case.

type BedGraph = Vec<(String, u32, u32, f32)>;

/// Read every interval stored in a bigWig, in file order, by walking its
/// chromosome B+ tree and data R-tree.
fn read_bigwig(path: &Path) -> BedGraph {
    use std::io::Read;
    let buf = fs::read(path).unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()));
    let u16_at = |o: usize| u16::from_le_bytes(buf[o..o + 2].try_into().unwrap()) as usize;
    let u32_at = |o: usize| u32::from_le_bytes(buf[o..o + 4].try_into().unwrap());
    let u64_at = |o: usize| u64::from_le_bytes(buf[o..o + 8].try_into().unwrap()) as usize;
    assert_eq!(u32_at(0), 0x888F_FC26, "bigWig magic");

    let tree = u64_at(8);
    let key_size = u32_at(tree + 8) as usize;
    let mut names = std::collections::HashMap::new();
    let mut nodes = vec![tree + 32];
    while let Some(node) = nodes.pop() {
        for i in 0..u16_at(node + 2) {
            let slot = node + 4 + i * (key_size + 8);
            if buf[node] == 1 {
                let key = &buf[slot..slot + key_size];
                let name = key.iter().take_while(|&&b| b != 0).copied().collect();
                names.insert(u32_at(slot + key_size), String::from_utf8(name).unwrap());
            } else {
                nodes.push(u64_at(slot + key_size));
            }
        }
    }

    let mut blocks = Vec::new();
    let mut nodes = vec![u64_at(24) + 48];
    while let Some(node) = nodes.pop() {
        for i in 0..u16_at(node + 2) {
            if buf[node] == 1 {
                let slot = node + 4 + i * 32;
                blocks.push((u64_at(slot + 16), u64_at(slot + 24)));
            } else {
                nodes.push(u64_at(node + 4 + i * 24 + 16));
            }
        }
    }
    blocks.sort_unstable();

    let mut out = Vec::new();
    for (offset, size) in blocks {
        let mut raw = Vec::new();
        flate2::read::ZlibDecoder::new(&buf[offset..offset + size])
            .read_to_end(&mut raw)
            .unwrap();
        let word = |o: usize| u32::from_le_bytes(raw[o..o + 4].try_into().unwrap());
        assert_eq!(raw[20], 1, "bedGraph section");
        let chrom = &names[&word(0)];
        let count = u16::from_le_bytes([raw[22], raw[23]]) as usize;
        for item in 0..count {
            let o = 24 + item * 12;
            let value = f32::from_bits(word(o + 8));
            out.push((chrom.clone(), word(o), word(o + 4), value));
        }
    }
    out
}

fn read_bedgraph(path: &Path) -> BedGraph {
    fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()))
        .lines()
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (
                f[0].to_string(),
                f[1].parse().unwrap(),
                f[2].parse().unwrap(),
                f[3].parse().unwrap(),
            )
        })
        .collect()
}

/// Run rustqc and return its output directory.
fn run_bigwig(root: &Path, label: &str, bam: &Path, gtf: &Path, extra: &[&str]) -> PathBuf {
    let outdir = root.join(label);
    let output = Command::new(rustqc_binary())
        .args(["rna", "--skip-dup-check", "--gtf"])
        .arg(gtf)
        .arg("--outdir")
        .arg(&outdir)
        .arg(bam)
        .args(extra)
        .output()
        .expect("Failed to execute rustqc");
    assert!(
        output.status.success(),
        "rustqc failed ({label}):\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    outdir
}

/// RustQC flags, then the tracks to check: output file suffix and fixture case.
type BigwigRun = (
    &'static [&'static str],
    &'static [(&'static str, &'static str)],
);

/// Runs whose fixtures exist for every BAM. Forward-stranded libraries get
/// `-strand +` as the forward track; reverse-stranded ones swap the labels.
const BIGWIG_RUNS: &[BigwigRun] = &[
    (&[], &[("", "combined")]),
    (
        &["-s", "forward"],
        &[
            ("", "combined"),
            (".forward", "plus"),
            (".reverse", "minus"),
        ],
    ),
    (
        &["-s", "reverse"],
        &[(".forward", "minus"), (".reverse", "plus")],
    ),
    (&["--bigwig-tracks", "forward"], &[(".forward", "plus")]),
    (&["--bigwig-bga"], &[("", "bga")]),
    (&["--bigwig-scale", "0.37"], &[("", "scale")]),
    (&["--bigwig-read-end", "5p"], &[("", "5p")]),
    (&["--bigwig-read-end", "3p"], &[("", "3p")]),
    (&["--bigwig-fragment-size", "25"], &[("", "fs25")]),
];

/// Runs only checked on the edge-case BAM, where they change the output.
const BIGWIG_EDGE_RUNS: &[BigwigRun] = &[
    (&["--bigwig-split=false"], &[("", "nosplit")]),
    (
        &[
            "-s",
            "forward",
            "--bigwig-du=false",
            "--bigwig-tracks",
            "reverse",
        ],
        &[(".reverse", "nodu.minus")],
    ),
];

/// Every track and option, read back from the bigWig container, matches real
/// `bedtools genomecov` on both the sequential and the parallel path. An empty
/// bedtools track means the bigWig is not written.
#[test]
fn test_bigwig_tracks_match_bedtools_fixtures() {
    let root = unique_test_dir("bigwig-fixtures");
    let gtf = Path::new("tests/data/test.gtf");
    let edge_gtf = root.join("edge.gtf");
    write_test_gtf(&edge_gtf, &["chrTest", "chrTest2"]);
    let bams = [
        ("test", gtf, &[][..]),
        ("bigwig_edge", edge_gtf.as_path(), BIGWIG_EDGE_RUNS),
    ];

    for (name, gtf, extra_runs) in bams {
        let bam = PathBuf::from(format!("tests/data/{name}.bam"));
        for (i, (flags, tracks)) in BIGWIG_RUNS.iter().chain(extra_runs).enumerate() {
            for threads in ["1", "4"] {
                let label = format!("{name}-{i}-t{threads}");
                let mut args = flags.to_vec();
                args.extend(["-t", threads]);
                let out = run_bigwig(&root, &label, &bam, gtf, &args);
                for (suffix, case) in *tracks {
                    let expected = read_bedgraph(Path::new(&format!(
                        "tests/expected/bigwig/{name}.{case}.bedGraph"
                    )));
                    let path = out.join(format!("bigwig/{name}{suffix}.bigWig"));
                    let context = format!("{label} {flags:?} {name}{suffix} vs {case}");
                    if expected.is_empty() {
                        assert!(!path.exists(), "{context}: empty track was written");
                    } else {
                        assert_eq!(read_bigwig(&path), expected, "{context}");
                    }
                }
            }
        }
    }

    let _ = fs::remove_dir_all(root);
}

/// Enough chromosomes and intervals for multi-level B+ and R-trees, written
/// through the library and read back unchanged.
#[test]
fn test_bigwig_writer_multi_level_trees() {
    let root = unique_test_dir("bigwig-writer");
    let path = root.join("many.bigWig");
    let chroms: Vec<(String, u64)> = (0..300).map(|i| (format!("chr{i}"), 1_000_000)).collect();
    // Skip a few chromosomes, which the file then leaves out.
    let intervals: Vec<(usize, u32, u32, f32)> = (0..300)
        .filter(|c| c % 7 != 3)
        .flat_map(|c| {
            (0..1500u32).map(move |i| (c, i * 100, i * 100 + 1 + c as u32 % 90, i as f32 * 0.5))
        })
        .collect();
    let written =
        rustqc::rna::bigwig::writer::write_bigwig(&path, &chroms, intervals.iter().copied())
            .unwrap();
    assert!(written);
    let expected: BedGraph = intervals
        .iter()
        .map(|&(c, s, e, v)| (chroms[c].0.clone(), s, e, v))
        .collect();
    assert_eq!(read_bigwig(&path), expected);

    let none = root.join("none.bigWig");
    assert!(
        !rustqc::rna::bigwig::writer::write_bigwig(&none, &chroms, std::iter::empty()).unwrap()
    );
    assert!(!none.exists());

    let _ = fs::remove_dir_all(root);
}

/// An empty per-strand track is skipped with a warning rather than failing
/// the run, and unstranded libraries get only the combined track.
#[test]
fn test_bigwig_per_strand_track_presence() {
    let root = unique_test_dir("bigwig-presence");
    let bam = root.join("fwdonly.bam");
    let gtf = root.join("fwdonly.gtf");
    write_bam_fixture(
        &bam,
        &[("chrP", 1000)],
        &[
            "f1\t0\tchrP\t11\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII",
            "f2\t0\tchrP\t101\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII",
        ],
    );
    write_test_gtf(&gtf, &["chrP"]);

    let unstranded = run_bigwig(&root, "unstranded", &bam, &gtf, &[]);
    let forward = run_bigwig(&root, "forward", &bam, &gtf, &["-s", "forward"]);
    let skipped = run_bigwig(&root, "skipped", &bam, &gtf, &["--skip-bigwig"]);
    let has = |dir: &Path, name: &str| dir.join("bigwig").join(name).exists();

    assert!(has(&unstranded, "fwdonly.bigWig"));
    assert!(!has(&unstranded, "fwdonly.forward.bigWig"));
    assert!(!has(&unstranded, "fwdonly.reverse.bigWig"));
    assert!(has(&forward, "fwdonly.bigWig"));
    assert!(has(&forward, "fwdonly.forward.bigWig"));
    assert!(!has(&forward, "fwdonly.reverse.bigWig"));
    assert!(!skipped.join("bigwig").exists());

    let _ = fs::remove_dir_all(root);
}

// ============================================================================
// Gene body coverage / read GC (RSeQC geneBody_coverage.py / read_GC.py)
// ============================================================================

/// Reference gene body coverage profile for `tests/data/test.bam`.
///
/// Produced by RSeQC 5.05 (`geneBody_coverage.py`) using a BED12 file built
/// from `tests/data/test.gtf` with the same representative-transcript choice
/// RustQC makes (the transcript with the most exonic bases per gene).
const EXPECTED_GENE_BODY_COVERAGE: [u64; 100] = [
    4, 10, 15, 15, 14, 17, 14, 13, 17, 16, //
    15, 19, 20, 19, 24, 24, 32, 35, 35, 29, //
    29, 30, 34, 35, 40, 35, 30, 29, 29, 30, //
    32, 34, 33, 31, 29, 29, 31, 37, 38, 35, //
    33, 37, 44, 49, 50, 52, 52, 48, 47, 53, //
    53, 52, 49, 44, 43, 43, 45, 50, 48, 50, //
    52, 56, 52, 48, 45, 43, 40, 38, 38, 37, //
    38, 38, 34, 28, 35, 34, 35, 35, 32, 32, //
    33, 28, 29, 27, 25, 19, 22, 20, 22, 21, //
    25, 27, 26, 21, 21, 17, 16, 13, 10, 1, //
];

#[test]
fn test_gene_body_coverage_matches_rseqc() {
    let root = unique_test_dir("genebody");
    let outdir = root.display().to_string();
    let output = run_rustqc(&outdir);
    assert!(
        output.status.success(),
        "rustqc failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let path = format!("{outdir}/rseqc/gene_body_coverage/test.geneBodyCoverage.txt");
    let contents = fs::read_to_string(&path).expect("geneBodyCoverage.txt not written");
    let mut lines = contents.lines();

    let header = lines.next().expect("missing header line");
    let expected_header: String = std::iter::once("Percentile".to_string())
        .chain((1..=100).map(|i| i.to_string()))
        .collect::<Vec<_>>()
        .join("\t");
    assert_eq!(header, expected_header, "header must match RSeQC format");

    let data = lines.next().expect("missing sample line");
    let mut fields = data.split('\t');
    assert_eq!(
        fields.next(),
        Some("test"),
        "first column is the sample name"
    );

    let values: Vec<f64> = fields
        .map(|v| v.parse::<f64>().expect("coverage value must parse"))
        .collect();
    assert_eq!(values.len(), 100, "expected 100 percentile bins");

    for (i, (&got, &want)) in values
        .iter()
        .zip(EXPECTED_GENE_BODY_COVERAGE.iter())
        .enumerate()
    {
        assert_eq!(
            got,
            want as f64,
            "bin {} differs from the RSeQC reference",
            i + 1
        );
    }

    let _ = fs::remove_dir_all(&root);
}

/// geneBody_coverage and TIN on `tests/data/gene_body_pileup/` must equal the
/// RSeQC 5.0.4 outputs byte for byte, whatever the thread count. The fixture
/// exercises pysam's pileup rules (overlapping mates, bases below Q13, reads
/// without qualities, orphans, flagged reads, the 8000-read depth cap), which
/// both tools apply. Regenerate it with `tests/create_gene_body_pileup_test_data.sh`.
#[test]
fn test_gene_body_coverage_and_tin_match_rseqc_pileup() {
    let data = Path::new("tests/data/gene_body_pileup");
    let expected = Path::new("tests/expected/rseqc/gene_body_pileup");
    for threads in [1, 4] {
        let root = unique_test_dir(&format!("genebody-pileup-{threads}"));
        let output = Command::new(rustqc_binary())
            .arg("rna")
            .arg(data.join("gene_body_pileup.bam"))
            .arg("--gtf")
            .arg(data.join("gene_body_pileup.gtf"))
            .args(["--tools", "gene_body_coverage,tin"])
            .args(["--threads", &threads.to_string()])
            .arg("--outdir")
            .arg(&root)
            .output()
            .expect("Failed to execute rustqc");
        assert!(
            output.status.success(),
            "rustqc failed:\n{}",
            String::from_utf8_lossy(&output.stderr)
        );

        for (dir, file) in [
            (
                "gene_body_coverage",
                "gene_body_pileup.geneBodyCoverage.txt",
            ),
            ("tin", "gene_body_pileup.tin.xls"),
            ("tin", "gene_body_pileup.summary.txt"),
        ] {
            let got = fs::read_to_string(root.join("rseqc").join(dir).join(file))
                .unwrap_or_else(|e| panic!("{file} not written: {e}"));
            let want = fs::read_to_string(expected.join(file)).unwrap();
            assert_eq!(got, want, "{file} differs from RSeQC (--threads {threads})");
        }
        let _ = fs::remove_dir_all(&root);
    }
}

/// Reads stored without qualities (`*`) used to panic samtools stats. htslib
/// gives them 0xFF for every base, so samtools counts quality 255 and
/// includes the 0xFF bytes in the CHK checksum. Values from `samtools stats`
/// 1.24 and 1.25 on `tests/data/gene_body_pileup` (three 50 bp reads without
/// qualities: one unpaired read and one pair).
#[test]
fn test_reads_without_qualities_match_samtools_stats() {
    let (dir, out) = run_tools(
        "no-quals",
        "tests/data/gene_body_pileup/gene_body_pileup.bam",
        &[
            "--gtf",
            "tests/data/gene_body_pileup/gene_body_pileup.gtf",
            "-p",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stats = fs::read_to_string(dir.join("samtools/gene_body_pileup.stats")).unwrap();
    assert!(stats.contains("\nCHK\tc0b37eec\t10fa52d7\t1a00fadc\n"));
    assert!(stats.contains("\nSN\taverage quality:\t28.8\n"));
    let q255 = |prefix: &str| -> u64 {
        stats
            .lines()
            .filter(|l| l.starts_with(prefix))
            .map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                assert_eq!(cols.len(), 258, "{prefix} row must have cycle + Q0..=Q255");
                cols[257].parse::<u64>().unwrap()
            })
            .sum()
    };
    assert_eq!(q255("FFQ\t"), 100);
    assert_eq!(q255("LFQ\t"), 50);
    fs::remove_dir_all(dir).unwrap();
}

/// A SAM record whose QUAL is shorter than its SEQ (but not `*`) is an error
/// naming the record, as in htslib, not an index panic in samtools stats.
#[test]
fn test_sam_record_with_short_qual_is_an_error() {
    let src = fs::read_to_string("tests/data/test.sam").unwrap();
    let mut sam = String::new();
    let mut truncated = None;
    for line in src.lines() {
        let mut cols: Vec<&str> = line.split('\t').collect();
        if truncated.is_none() && !line.starts_with('@') && cols[10] != "*" {
            cols[10] = &cols[10][..4];
            truncated = Some(cols[0].to_string());
        }
        sam.push_str(&cols.join("\t"));
        sam.push('\n');
    }
    let name = truncated.expect("test.sam has a record with qualities");
    let input_dir = unique_test_dir("short-qual-input");
    let input = input_dir.join("short_qual.sam");
    fs::write(&input, sam).unwrap();

    let (dir, out) = run_tools(
        "short-qual",
        input.to_str().unwrap(),
        &["--gtf", "tests/data/test.gtf"],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success(),
        "a malformed record must fail the run"
    );
    assert!(
        stderr.contains(&format!("SAM record {name} has")) && stderr.contains("but 4 in QUAL"),
        "{stderr}"
    );
    assert!(!stderr.contains("panicked"), "{stderr}");
    let _ = fs::remove_dir_all(dir);
    fs::remove_dir_all(input_dir).unwrap();
}

#[test]
fn test_read_gc_table_matches_rseqc() {
    let root = unique_test_dir("readgc");
    let outdir = root.display().to_string();
    let output = run_rustqc(&outdir);
    assert!(
        output.status.success(),
        "rustqc failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );

    let path = format!("{outdir}/rseqc/read_gc/test.GC.xls");
    let contents = fs::read_to_string(&path).expect("GC.xls not written");

    // Every read in tests/data/test.bam is poly-A, so RSeQC 5.05 reports a
    // single 0.00% bucket holding all 483 reads that pass its filters.
    assert_eq!(
        contents.trim(),
        "GC%\tread_count\n0.00\t483",
        "GC table must match the RSeQC reference"
    );

    let _ = fs::remove_dir_all(&root);
}

/// read_GC on a BAM with real read sequences must equal RSeQC 5.0.4's
/// `read_GC.py` output bin for bin. The RNA fixture's reads are all `A`, so
/// only this fixture exercises the binning (including `%4.2f` ties).
///
/// `tests/data/read_gc/test.dna.bam` is a duplicate-marked human chr22 slice
/// from nf-core/test-datasets; the reference is `read_GC.py -q 30` on it.
#[test]
fn test_read_gc_matches_rseqc_on_real_sequences() {
    use rustqc::rna::bam::Read;
    use rustqc::rna::rseqc::read_gc::ReadGcAccum;
    use std::collections::BTreeMap;

    let mut reader = bam::Reader::from_path("tests/data/read_gc/test.dna.bam").unwrap();
    let mut accum = ReadGcAccum::new(30);
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result.unwrap();
        accum.process_read(&record);
    }
    let got: BTreeMap<String, u64> = accum.into_result().as_map().into_iter().collect();

    // Upstream writes its rows in Python dict order, so compare as maps.
    let expected: BTreeMap<String, u64> = fs::read_to_string("tests/expected/rseqc/read_gc.GC.xls")
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let (pct, count) = line.split_once('\t').unwrap();
            (pct.trim().to_string(), count.parse().unwrap())
        })
        .collect();

    assert_eq!(got.len(), expected.len(), "number of distinct GC values");
    let diffs: Vec<_> = expected
        .iter()
        .filter(|(k, v)| got.get(*k) != Some(*v))
        .map(|(k, v)| format!("{k}: expected {v}, got {:?}", got.get(k)))
        .collect();
    assert!(
        diffs.is_empty(),
        "GC bins differ from RSeQC:\n{}",
        diffs.join("\n")
    );
}

// ===================================================================
// Names with quotes or markup, the report date, output directories
// ===================================================================

/// Whether every quote and backtick on each line of an R script is closed.
fn r_lines_balanced(script: &str) -> bool {
    script.lines().all(|line| {
        let mut open: Option<char> = None;
        let mut chars = line.chars();
        while let Some(c) = chars.next() {
            match open {
                None if c == '#' => break,
                None if matches!(c, '\'' | '"' | '`') => open = Some(c),
                None => {}
                Some(_) if c == '\\' => {
                    chars.next();
                }
                Some(q) if c == q => open = None,
                Some(_) => {}
            }
        }
        open.is_none()
    })
}

/// A BAM whose name holds quotes and HTML markup still yields well-formed R
/// scripts and a well-formed Qualimap report.
#[test]
fn test_quotes_and_markup_in_names_are_escaped() {
    let root = unique_test_dir("odd-names");
    let bam = root.join(r#"o'b "a<b&c".bam"#);
    fs::copy("tests/data/test.bam", &bam).unwrap();
    fs::copy("tests/data/test.bam.bai", format!("{}.bai", bam.display())).unwrap();
    let (outdir, out) = run_tools(
        "odd-names-out",
        bam.to_str().unwrap(),
        &["--gtf", "tests/data/test.gtf", "--skip-dup-check"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    let scripts: Vec<PathBuf> = relative_files(&outdir)
        .into_iter()
        .filter(|f| f.extension().is_some_and(|e| e == "r"))
        .collect();
    assert!(scripts.len() >= 4, "R scripts: {scripts:?}");
    for script in &scripts {
        let text = fs::read_to_string(outdir.join(script)).unwrap();
        assert!(r_lines_balanced(&text), "{}:\n{text}", script.display());
    }

    let html = fs::read_to_string(outdir.join("qualimap/qualimapReport.html")).unwrap();
    assert!(html.contains("o&#39;b &quot;a&lt;b&amp;c&quot;"), "{html}");
    assert!(!html.contains("a<b&c"));
    fs::remove_dir_all(root).unwrap();
    fs::remove_dir_all(outdir).unwrap();
}

/// `--sample-name` must be a single file-name component.
#[test]
fn test_sample_name_with_path_components_is_rejected() {
    for name in ["a/b", r"a\b", "..", ""] {
        let (dir, out) = run_tools(
            "bad-sample-name",
            "tests/data/test.bam",
            &["--tools", "flagstat", "--sample-name", name],
        );
        assert!(!out.status.success(), "--sample-name {name:?} was accepted");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains("Invalid sample name"), "{stderr}");
        assert!(!dir.join("samtools").exists());
        fs::remove_dir_all(dir).unwrap();
    }
}

/// The Qualimap report shows local time (here UTC+14 from `TZ`) without
/// running a `date` binary from `PATH`.
#[test]
fn test_qualimap_report_date_is_local_time_without_date_binary() {
    let root = unique_test_dir("qm-date");
    let empty_path = root.join("empty-path");
    fs::create_dir_all(&empty_path).unwrap();
    let outdir = root.join("out");
    let utc_plus_14 = jiff::tz::TimeZone::fixed(jiff::tz::offset(14));
    let local_minute = || {
        jiff::Timestamp::now()
            .to_zoned_datetime(utc_plus_14.clone())
            .strftime("%Y/%m/%d %H:%M")
            .to_string()
    };
    let before = local_minute();
    let out = Command::new(rustqc_binary())
        .args(["rna", "tests/data/test.bam", "--gtf", "tests/data/test.gtf"])
        .args(["--tools", "qualimap", "--outdir"])
        .arg(&outdir)
        .env("PATH", &empty_path)
        .env("TZ", "RQC-14")
        .output()
        .expect("Failed to execute rustqc");
    let after = local_minute();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let html = fs::read_to_string(outdir.join("qualimap/qualimapReport.html")).unwrap();
    let label = "Analysis date: </td><td class=\"column2\">";
    let start = html.find(label).expect("no analysis date") + label.len();
    let date = &html[start..start + 16];
    assert!(
        date == before || date == after,
        "report date {date}, expected {before} (UTC+14)"
    );
    fs::remove_dir_all(root).unwrap();
}

/// An output directory that cannot be created is named in the error.
#[test]
fn test_unwritable_output_directory_is_named() {
    let outdir = unique_test_dir("blocked-rseqc");
    fs::write(outdir.join("rseqc"), b"not a directory").unwrap();
    let out = Command::new(rustqc_binary())
        .args([
            "rna",
            "tests/data/test.bam",
            "--tools",
            "bam_stat",
            "--outdir",
        ])
        .arg(&outdir)
        .output()
        .expect("Failed to execute rustqc");
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    let expected = outdir.join("rseqc").join("bam_stat");
    assert!(
        stderr.contains(&format!(
            "Failed to create output directory: {}",
            expected.display()
        )),
        "{stderr}"
    );
    fs::remove_dir_all(outdir).unwrap();
}

// ===================================================================
// No-genic-reads diagnostic
// ===================================================================

/// Run `rustqc rna` on one mapped read at `bam_chrom:11`, outside the only
/// gene (`gtf_chrom:900-3000`), with optional YAML config. Returns the output.
fn run_no_genic_reads(
    label: &str,
    bam_chrom: &str,
    gtf_chrom: &str,
    config: Option<&str>,
) -> std::process::Output {
    let root = unique_test_dir(label);
    let bam_path = root.join("s.bam");
    let gtf_path = root.join("a.gtf");
    let outdir = root.join("out");
    fs::create_dir_all(&outdir).unwrap();
    fs::write(
        &gtf_path,
        format!(
            "{gtf_chrom}\tt\tgene\t900\t3000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
             {gtf_chrom}\tt\texon\t900\t3000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n"
        ),
    )
    .unwrap();
    let read = format!(
        "r0\t0\t{bam_chrom}\t11\t60\t50M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC\t??????????????????????????????????????????????????"
    );
    write_bam_fixture(&bam_path, &[(bam_chrom, 100_000)], &[&read]);

    let mut cmd = Command::new(rustqc_binary());
    cmd.args(["rna", "--skip-dup-check", "--gtf"])
        .arg(&gtf_path)
        .arg("--outdir")
        .arg(&outdir)
        .arg(&bam_path);
    if let Some(yaml) = config {
        let config_path = root.join("config.yaml");
        fs::write(&config_path, yaml).unwrap();
        cmd.arg("--config").arg(&config_path);
    }
    let output = cmd.output().expect("Failed to execute rustqc");
    let _ = fs::remove_dir_all(root);
    output
}

/// When BAM and GTF share chromosome names but no read lands in a gene,
/// the error must not claim a naming mismatch. It still fails.
#[test]
fn test_no_genic_reads_with_shared_names_is_not_a_name_mismatch() {
    let output = run_no_genic_reads("no-genic-shared", "chr1", "chr1", None);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success(),
        "rustqc should still fail:\n{stderr}"
    );
    assert!(
        !stderr.contains("Chromosome name mismatch"),
        "BAM and GTF both name chr1, so this is not a name mismatch:\n{stderr}"
    );
    assert!(
        stderr.contains("No reads could be assigned to any gene"),
        "missing no-assigned-reads diagnostic:\n{stderr}"
    );
}

/// Names that only match after `chromosome_prefix` are not a mismatch either.
#[test]
fn test_no_genic_reads_with_prefix_mapped_names_is_not_a_name_mismatch() {
    let output = run_no_genic_reads(
        "no-genic-prefix",
        "1",
        "chr1",
        Some("rna:\n  chromosome_prefix: \"chr\"\n"),
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success(),
        "rustqc should still fail:\n{stderr}"
    );
    assert!(
        !stderr.contains("Chromosome name mismatch"),
        "chromosome_prefix maps 1 to chr1, so this is not a name mismatch:\n{stderr}"
    );
    assert!(
        stderr.contains("No reads could be assigned to any gene"),
        "missing no-assigned-reads diagnostic:\n{stderr}"
    );
}

/// A real naming mismatch (BAM `1`, GTF `chr1`) keeps the mismatch diagnostic.
#[test]
fn test_no_genic_reads_with_disjoint_names_is_a_name_mismatch() {
    let output = run_no_genic_reads("no-genic-disjoint", "1", "chr1", None);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "rustqc should fail:\n{stderr}");
    assert!(
        stderr.contains("Chromosome name mismatch"),
        "missing chromosome-name diagnostic:\n{stderr}"
    );
}

/// A physical gene overlap rejected by strandedness is an assignment failure.
#[test]
fn test_no_genic_reads_with_wrong_strand_is_assignment_failure() {
    let root = unique_test_dir("no-genic-wrong-strand");
    let bam_path = root.join("s.bam");
    let gtf_path = root.join("a.gtf");
    fs::write(
        &gtf_path,
        "chr1\tt\tgene\t900\t3000\t.\t+\t.\tgene_id \"g1\"; gene_name \"g1\";\n\
         chr1\tt\texon\t900\t3000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; exon_number \"1\";\n",
    )
    .unwrap();
    let read = format!(
        "r0\t16\tchr1\t1001\t60\t50M\t*\t0\t0\t{}\t{}",
        "A".repeat(50),
        "I".repeat(50)
    );
    write_bam_fixture(&bam_path, &[("chr1", 100_000)], &[&read]);
    let run = |stranded: &str| {
        Command::new(env!("CARGO_BIN_EXE_rustqc"))
            .args(["rna", "--skip-dup-check", "--skip-preseq", "--gtf"])
            .arg(&gtf_path)
            .args(["--stranded", stranded, "--outdir"])
            .arg(root.join(stranded))
            .arg(&bam_path)
            .output()
            .expect("Failed to execute rustqc")
    };
    let control = run("unstranded");
    assert!(
        control.status.success(),
        "the overlapping read must be assigned in the unstranded control:\n{}",
        String::from_utf8_lossy(&control.stderr)
    );
    let output = run("forward");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success(),
        "assignment failure must remain fatal:\n{stderr}"
    );
    assert!(
        !stderr.contains("Chromosome name mismatch"),
        "chromosome names match:\n{stderr}"
    );
    assert!(
        !stderr.contains("overlaps a gene"),
        "the read overlaps chr1:1001-1050 within g1 at chr1:900-3000; the unstranded control passed:\n{stderr}"
    );
    assert!(
        stderr.contains("configured gene-assignment rules"),
        "missing assignment-rule diagnostic:\n{stderr}"
    );
    assert!(
        stderr.contains("annotation")
            && stderr.contains("genome assembly")
            && stderr.contains("strandedness"),
        "missing diagnostic guidance:\n{stderr}"
    );
    fs::remove_dir_all(root).unwrap();
}

// ===================================================================
// Thread invariance: output must not depend on --threads
// ===================================================================

/// Replace the output directory echoed in some files with `OUT`, and blank the
/// parts that legitimately differ between the two runs: the `--threads N` echoed in the
/// featureCounts `# Program:` command line, and the two Qualimap HTML lines
/// holding the analysis date (`Analysis date:` row and the footer).
/// Binary files (PDFs) are compared byte for byte, untouched.
fn normalise_for_thread_compare(bytes: &[u8], dir: &Path) -> Vec<u8> {
    let Ok(text) = std::str::from_utf8(bytes) else {
        return bytes.to_vec();
    };
    let text = text.replace(&*dir.to_string_lossy(), "OUT");
    text.split('\n')
        .map(|l| {
            if l.starts_with("# Program:featureCounts") {
                l.replace(" --threads 3", "").replace(" --threads 1", "")
            } else if l.contains("Analysis date: ") || l.contains("class=\"footer\"") {
                String::new()
            } else {
                l.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        .into_bytes()
}

/// Run the default tool set at `--threads 1` and `--threads 3` and require every
/// output file to be byte-identical (after `normalise_for_thread_compare`).
fn assert_thread_invariant(label: &str, input: &str, gtf: &str, extra: &[&str]) {
    let mut args = vec!["--gtf", gtf];
    args.extend_from_slice(extra);
    let mut dirs = Vec::new();
    for t in ["1", "3"] {
        let mut a = args.clone();
        a.extend_from_slice(&["--threads", t]);
        let (dir, out) = run_tools(&format!("{label}-t{t}"), input, &a);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        dirs.push(dir);
    }
    let files = relative_files(&dirs[0]);
    assert!(
        files.len() > 30,
        "suspiciously few outputs: {}",
        files.len()
    );
    assert_eq!(files, relative_files(&dirs[1]), "{label}: file sets differ");
    for rel in &files {
        let [a, b] = [0, 1]
            .map(|i| normalise_for_thread_compare(&fs::read(dirs[i].join(rel)).unwrap(), &dirs[i]));
        assert!(
            a == b,
            "{label}: {} differs between -t 1 and -t 3",
            rel.display()
        );
    }
    for d in dirs {
        fs::remove_dir_all(d).unwrap();
    }
}

#[test]
fn test_all_outputs_identical_across_thread_counts() {
    let gtf = "tests/data/test.gtf";
    assert_thread_invariant("thr-single", "tests/data/test.bam", gtf, &[]);
    // Unmarked BAM: dupRadar sees no duplicates, so the check is skipped.
    assert_thread_invariant(
        "thr-nodup",
        "tests/data/test_nodup.bam",
        gtf,
        &["--skip-dup-check"],
    );
    // Reads without qualities (#259), overlapping mates and the shared TIN/geneBody pileup
    // (#246, #250): the paths most likely to depend on how chromosomes are split between workers.
    assert_thread_invariant(
        "thr-genebody",
        "tests/data/gene_body_pileup/gene_body_pileup.bam",
        "tests/data/gene_body_pileup/gene_body_pileup.gtf",
        &["-p", "--skip-dup-check"],
    );
}

/// Paired-end records without a mapped mate in every placement, next to chimeric
/// pairs, HI-tagged multi-mappers and duplicates.
#[test]
fn test_paired_outputs_identical_across_thread_counts() {
    let root = unique_test_dir("thr-paired");
    let bam_path = root.join("pe.bam");
    let gtf_path = root.join("pe.gtf");
    write_test_gtf(&gtf_path, &["chr1", "chr2", "chr3"]);
    let r = "\t60\t10M\t";
    let u = "\t0\t*\t";
    let sq = "\t0\tACGTACGTAC\tIIIIIIIIII";
    let lines = [
        format!("a\t1097\tchr1\t5{r}=\t5{sq}\tNH:i:1"),
        format!("a\t133\tchr1\t5{u}=\t5{sq}"),
        format!("b\t73\tchr1\t20{r}chr3\t30{sq}\tNH:i:1"),
        format!("c\t97\tchr1\t40{r}chr2\t40{sq}\tNH:i:1"),
        format!("d\t77\tchr1\t50{u}=\t50{sq}"),
        format!("d\t141\tchr1\t50{u}=\t50{sq}"),
        format!("e\t65\tchr1\t60{r}chr2\t500{sq}\tNH:i:1"),
        format!("m\t73\tchr1\t70{r}=\t70{sq}\tNH:i:2\tHI:i:1"),
        format!("m\t133\tchr1\t70{u}=\t70{sq}\tHI:i:1"),
        format!("p\t1123\tchr1\t80{r}=\t90{sq}\tNH:i:1"),
        format!("p\t1171\tchr1\t90{r}=\t80{sq}\tNH:i:1"),
        format!("f\t89\tchr1\t95{r}*\t0{sq}\tNH:i:1"),
        format!("c\t145\tchr2\t40{r}chr1\t40{sq}\tNH:i:1"),
        format!("m\t329\tchr2\t60{r}=\t60{sq}\tNH:i:2\tHI:i:2"),
        format!("m\t389\tchr2\t60{u}=\t60{sq}\tHI:i:2"),
        format!("g\t99\tchr2\t150{r}=\t160{sq}\tNH:i:1"),
        format!("g\t147\tchr2\t160{r}=\t150{sq}\tNH:i:1"),
        format!("b\t133\tchr3\t30{u}chr1\t20{sq}"),
        format!("f\t165\t*\t0{u}chr1\t95{sq}"),
        format!("z\t77\t*\t0{u}*\t0{sq}"),
        format!("z\t141\t*\t0{u}*\t0{sq}"),
    ];
    let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
    write_bam_fixture(
        &bam_path,
        &[("chr1", 1000), ("chr2", 1000), ("chr3", 1000)],
        &lines,
    );
    assert_thread_invariant(
        "thr-paired",
        bam_path.to_str().unwrap(),
        gtf_path.to_str().unwrap(),
        &["--paired", "--skip-dup-check"],
    );
    fs::remove_dir_all(root).unwrap();
}

// ===================================================================
// --tools: run only the selected tools (issue #173)
// ===================================================================

/// Run `rustqc rna <input>` into a fresh directory with extra args.
fn run_tools(label: &str, input: &str, extra: &[&str]) -> (PathBuf, std::process::Output) {
    let outdir = unique_test_dir(label);
    let output = Command::new(rustqc_binary())
        .args(["rna", input, "--outdir"])
        .arg(&outdir)
        .args(extra)
        .output()
        .expect("Failed to execute rustqc");
    (outdir, output)
}

/// All files under `dir`, relative to it.
fn relative_files(dir: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        for entry in fs::read_dir(d).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                stack.push(path);
            } else {
                out.push(path.strip_prefix(dir).unwrap().to_path_buf());
            }
        }
    }
    out.sort();
    out
}

/// Every file the `subset` run wrote (except CITATIONS.md) must be
/// byte-identical to the same file from the `full` run, once the command line
/// echoed in the featureCounts header is masked.
fn assert_subset_matches_full(full: &Path, subset: &Path) {
    for rel in relative_files(subset) {
        if rel == Path::new("CITATIONS.md") {
            continue;
        }
        let a = fs::read(full.join(&rel))
            .unwrap_or_else(|e| panic!("{} missing from full run: {e}", rel.display()));
        let b = fs::read(subset.join(&rel)).unwrap();
        let mask = |bytes: Vec<u8>, dir: &Path| {
            String::from_utf8_lossy(&bytes)
                .replace(&*dir.to_string_lossy(), "OUT")
                .split('\n')
                .map(|l| match l.split_once("; Command:") {
                    Some((program, _)) if l.starts_with("# Program:featureCounts") => program,
                    _ => l,
                })
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert!(
            mask(a, full) == mask(b, subset),
            "{} differs from the full run",
            rel.display()
        );
    }
}

#[test]
fn test_tools_subset_outputs_match_full_run() {
    let input = "tests/data/test.bam";
    let (full, out) = run_tools("tools-full", input, &["--gtf", "tests/data/test.gtf"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );

    // No --gtf: samtools tools need no annotation. Comma list and repeated flag.
    let (sub, out) = run_tools(
        "tools-samtools",
        input,
        &["--tools", "samtools_stats", "--tools", "flagstat"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        relative_files(&sub),
        vec![
            PathBuf::from("CITATIONS.md"),
            PathBuf::from("samtools/test.flagstat"),
            PathBuf::from("samtools/test.stats"),
        ]
    );
    assert_subset_matches_full(&full, &sub);
    let citations = fs::read_to_string(sub.join("CITATIONS.md")).unwrap();
    assert!(citations.contains("## Samtools") && !citations.contains("## dupRadar"));

    let (gtf_sub, out) = run_tools(
        "tools-gtf",
        input,
        &[
            "--gtf",
            "tests/data/test.gtf",
            "--tools",
            "featurecounts,read_distribution",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let files = relative_files(&gtf_sub);
    assert!(files.contains(&PathBuf::from("featurecounts/test.featureCounts.tsv")));
    assert!(files.contains(&PathBuf::from(
        "rseqc/read_distribution/test.read_distribution.txt"
    )));
    assert!(!files
        .iter()
        .any(|f| f.starts_with("dupradar") || f.starts_with("samtools")));
    assert_subset_matches_full(&full, &gtf_sub);

    for d in [full, sub, gtf_sub] {
        fs::remove_dir_all(d).unwrap();
    }
}

#[test]
fn test_tools_needing_gtf_without_gtf_errors() {
    let input = "tests/data/test.bam";
    let (dir, out) = run_tools("tools-no-gtf", input, &["--tools", "flagstat,tin"]);
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(stderr.contains("--gtf is required by: tin."), "{stderr}");
    assert!(
        stderr.contains("samtools_stats"),
        "should list GTF-free tools: {stderr}"
    );
    assert!(!dir.join("samtools").exists(), "nothing should run");

    let (dir2, out) = run_tools("tools-default-no-gtf", input, &[]);
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("--gtf is required by: dupradar"),
        "{stderr}"
    );
    fs::remove_dir_all(dir).unwrap();
    fs::remove_dir_all(dir2).unwrap();
}

/// Only dupRadar needs duplicate-marked input, so the duplicate check runs
/// only when dupRadar is selected.
#[test]
fn test_tools_dup_check_only_for_dupradar() {
    let nodup = "tests/data/test_nodup.bam";
    let gtf = "tests/data/test.gtf";
    let (a, out) = run_tools(
        "tools-nodup-fc",
        nodup,
        &["--gtf", gtf, "--tools", "featurecounts,flagstat"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let (b, out) = run_tools(
        "tools-nodup-dr",
        nodup,
        &["--gtf", gtf, "--tools", "dupradar"],
    );
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("No duplicate-flagged reads found"),
        "{stderr}"
    );
    fs::remove_dir_all(a).unwrap();
    fs::remove_dir_all(b).unwrap();
}

/// The config `tools:` list selects tools over their `enabled` toggles,
/// `--tools` replaces it, and `--skip-*` flags still remove tools.
#[test]
fn test_tools_config_list_and_precedence() {
    let input = "tests/data/test.bam";
    let root = unique_test_dir("tools-config");
    let config = root.join("tools.yaml");
    fs::write(
        &config,
        "rna:\n  tools: [idxstats, read_gc]\n  idxstats:\n    enabled: false\n",
    )
    .unwrap();
    let cfg = config.to_string_lossy().to_string();

    let (a, out) = run_tools("tools-config-a", input, &["-c", &cfg]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let files = relative_files(&a);
    assert!(files.contains(&PathBuf::from("samtools/test.idxstats")));
    assert!(files.iter().any(|f| f.starts_with("rseqc/read_gc")));

    let (b, out) = run_tools(
        "tools-config-b",
        input,
        &["-c", &cfg, "--tools", "flagstat,read_gc", "--skip-read-gc"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        relative_files(&b),
        vec![
            PathBuf::from("CITATIONS.md"),
            PathBuf::from("samtools/test.flagstat"),
        ]
    );

    let (c, out) = run_tools(
        "tools-config-c",
        input,
        &["--tools", "read_gc", "--skip-read-gc"],
    );
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("No tools left to run"));

    for d in [root, a, b, c] {
        fs::remove_dir_all(d).unwrap();
    }
}

// ===================================================================
// Up-front parameter validation and paired-end sanity warning
// ===================================================================

/// A bad tool parameter fails before the BAM pass, so no output is written,
/// and a CLI flag that fixes a bad config value wins.
#[test]
fn test_bad_tool_parameter_fails_before_bam_pass() {
    let input = "tests/data/test.bam";
    let gtf = "tests/data/test.gtf";
    let (dir, out) = run_tools(
        "bad-inner-distance-step",
        input,
        &["--gtf", gtf, "--inner-distance-step", "0"],
    );
    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("inner_distance step must be positive"),
        "{stderr}"
    );
    assert!(
        !dir.join("samtools").exists() && !dir.join("rseqc").exists(),
        "nothing should run: {:?}",
        relative_files(&dir)
    );

    let root = unique_test_dir("bad-preseq-config");
    let config = root.join("preseq.yaml");
    fs::write(&config, "rna:\n  preseq:\n    step_size: 0\n").unwrap();
    let cfg = config.to_string_lossy().to_string();
    let (dir2, out) = run_tools(
        "preseq-cli-override",
        input,
        &["-c", &cfg, "--tools", "preseq", "--preseq-step-size", "1e6"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    for d in [dir, dir2, root] {
        fs::remove_dir_all(d).unwrap();
    }
}

/// `--paired` on single-end data warns with the number of skipped records.
#[test]
fn test_paired_mode_on_single_end_bam_warns() {
    let (dir, out) = run_tools(
        "paired-on-se",
        "tests/data/test.bam",
        &[
            "--gtf",
            "tests/data/test.gtf",
            "--tools",
            "featurecounts",
            "--paired",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("records lack the paired flag (FLAG 0x1)"),
        "{stderr}"
    );
    fs::remove_dir_all(dir).unwrap();
}

/// A sample with no reads on any gene (empty BAM, unmapped reads only, or
/// `--paired` on single-end data) skips the dupRadar plots but still succeeds
/// and writes every other tool's output.
#[test]
fn test_no_counted_reads_skips_dupradar_plots() {
    let root = unique_test_dir("no-counted-reads");
    let chroms = [("chr1", 20000), ("chr2", 20000)];
    let empty = root.join("empty.bam");
    write_bam_fixture(&empty, &chroms, &[]);
    let unmapped = root.join("unmapped.bam");
    write_bam_fixture(
        &unmapped,
        &chroms,
        &["u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII"],
    );

    let cases = [
        (
            empty.display().to_string(),
            "empty",
            vec!["--skip-dup-check"],
        ),
        (
            unmapped.display().to_string(),
            "unmapped",
            vec!["--skip-dup-check"],
        ),
        ("tests/data/test.bam".to_string(), "test", vec!["--paired"]),
    ];
    for (input, stem, extra) in &cases {
        for threads in ["1", "2"] {
            let summary = root.join(format!("{stem}-{threads}.json"));
            let mut args = vec![
                "--gtf".to_string(),
                "tests/data/test.gtf".to_string(),
                "--threads".to_string(),
                threads.to_string(),
                format!("--json-summary={}", summary.display()),
            ];
            args.extend(extra.iter().map(|s| s.to_string()));
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let (dir, out) = run_tools(&format!("no-reads-{stem}"), input, &args);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(out.status.success(), "{input} -t {threads}: {stderr}");
            assert!(stderr.contains("Skipping dupRadar plots"), "{stderr}");

            let json: serde_json::Value =
                serde_json::from_str(&fs::read_to_string(&summary).unwrap()).unwrap();
            assert_eq!(json["inputs"][0]["status"], "success", "{json}");

            for f in [
                format!("dupradar/{stem}_dupMatrix.txt"),
                format!("featurecounts/{stem}.featureCounts.tsv"),
                format!("samtools/{stem}.flagstat"),
                format!("samtools/{stem}.stats"),
                format!("rseqc/bam_stat/{stem}.bam_stat.txt"),
                format!("rseqc/tin/{stem}.tin.xls"),
                "qualimap/rnaseq_qc_results.txt".to_string(),
            ] {
                assert!(dir.join(&f).exists(), "{input}: missing {f}");
            }
            for f in ["duprateExpDens", "duprateExpBoxplot", "expressionHist"] {
                assert!(
                    !dir.join(format!("dupradar/{stem}_{f}.png")).exists(),
                    "{input}: {f} should be skipped"
                );
            }
            fs::remove_dir_all(dir).unwrap();
        }
    }
    fs::remove_dir_all(root).unwrap();
}

/// Biotype outputs are written even when the featureCounts counts and
/// summary files are turned off.
#[test]
fn test_biotype_outputs_without_featurecounts_files() {
    let root = unique_test_dir("biotype-only");
    let gtf = root.join("biotype.gtf");
    let gtf_text: String = fs::read_to_string("tests/data/test.gtf")
        .unwrap()
        .lines()
        .map(|l| format!("{l} gene_biotype \"protein_coding\";\n"))
        .collect();
    fs::write(&gtf, gtf_text).unwrap();
    let config = root.join("config.yaml");
    fs::write(
        &config,
        "rna:\n  featurecounts:\n    counts_file: false\n    summary_file: false\n",
    )
    .unwrap();
    let summary = root.join("summary.json");

    let (dir, out) = run_tools(
        "biotype-only-out",
        "tests/data/test.bam",
        &[
            "--gtf",
            gtf.to_str().unwrap(),
            "--config",
            config.to_str().unwrap(),
            "--tools",
            "featurecounts",
            &format!("--json-summary={}", summary.display()),
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let fc = dir.join("featurecounts");
    for f in [
        "test.featureCounts.biotype.tsv.summary",
        "test.biotype_counts.tsv",
        "test.biotype_counts_mqc.tsv",
        "test.biotype_counts_rrna_mqc.tsv",
    ] {
        assert!(fc.join(f).exists(), "missing {f}");
    }
    assert!(!fc.join("test.featureCounts.tsv").exists());
    assert!(!fc.join("test.featureCounts.tsv.summary").exists());

    let json: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&summary).unwrap()).unwrap();
    assert_eq!(
        json["inputs"][0]["outputs"].as_array().unwrap().len(),
        4,
        "{json}"
    );
    fs::remove_dir_all(dir).unwrap();
    fs::remove_dir_all(root).unwrap();
}

// ===================================================================
// junction_annotation names junctions after the BAM reference, like RSeQC
// (`samfile.get_reference_name(read.tid).upper()`), even when
// chromosome_mapping renames the contig for GTF lookups.
// ===================================================================

/// Run junction_annotation on a fixture whose BAM contig is `bam_chrom` and
/// whose GTF contig is `chr6`. Returns the junction_annotation output dir.
fn run_junction_annotation_fixture(
    label: &str,
    bam_chrom: &str,
    mapping: bool,
    threads: usize,
) -> PathBuf {
    let root = unique_test_dir(label);
    let gtf_path = root.join("a.gtf");
    write_test_gtf_two_exon(&gtf_path, "chr6");
    let bam_path = root.join("s.bam");
    let seq = "ACGT".repeat(10);
    let qual = "I".repeat(40);
    let lines: Vec<String> = [
        // known junction (exon 1 end -> exon 2 start), twice
        ("k1", 81, "20M100N20M"),
        ("k2", 81, "20M100N20M"),
        // partial novel: known donor, novel acceptor
        ("p1", 81, "20M150N20M"),
        // complete novel
        ("n1", 11, "20M120N20M"),
    ]
    .iter()
    .map(|(name, pos, cigar)| {
        format!("{name}\t0\t{bam_chrom}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}")
    })
    .collect();
    let line_refs: Vec<&str> = lines.iter().map(String::as_str).collect();
    // Coordinate order: pos 11 first.
    let mut sorted = line_refs.clone();
    sorted.sort_by_key(|l| l.split('\t').nth(3).unwrap().parse::<u64>().unwrap());
    write_bam_fixture(&bam_path, &[(bam_chrom, 1000)], &sorted);

    let outdir = root.join("out");
    let mut cmd = Command::new(rustqc_binary());
    cmd.args(["rna", "--skip-dup-check", "--threads", &threads.to_string()])
        .arg("--gtf")
        .arg(&gtf_path)
        .arg("--outdir")
        .arg(&outdir);
    if mapping {
        let config_path = root.join("rustqc.yml");
        fs::write(
            &config_path,
            format!("rna:\n  chromosome_mapping:\n    chr6: \"{bam_chrom}\"\n"),
        )
        .unwrap();
        cmd.arg("-c").arg(&config_path);
    }
    let output = cmd
        .arg(&bam_path)
        .output()
        .expect("Failed to execute rustqc");
    assert!(
        output.status.success(),
        "rustqc failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    outdir.join("rseqc").join("junction_annotation")
}

/// A gene with two exons (1-100 and 201-300), so 101-200 is a known intron.
fn write_test_gtf_two_exon(path: &Path, chrom: &str) {
    let attrs = "gene_id \"G1\"; gene_name \"G1\";";
    fs::write(
        path,
        format!(
            "{chrom}\ttest\tgene\t1\t300\t.\t+\t.\t{attrs}\n\
             {chrom}\ttest\texon\t1\t100\t.\t+\t.\t{attrs} exon_number \"1\";\n\
             {chrom}\ttest\texon\t201\t300\t.\t+\t.\t{attrs} exon_number \"2\";\n"
        ),
    )
    .unwrap();
}

/// Junction rows (start, end, count, class) of the .junction.xls, without the
/// chromosome column, plus the chromosome names seen.
fn junction_xls_rows(dir: &Path) -> (Vec<String>, Vec<String>) {
    let text = fs::read_to_string(dir.join("s.junction.xls")).unwrap();
    let mut rows = Vec::new();
    let mut chroms = Vec::new();
    for line in text.lines().skip(1).filter(|l| !l.is_empty()) {
        let (chrom, rest) = line.split_once('\t').unwrap();
        chroms.push(chrom.to_string());
        rows.push(rest.to_string());
    }
    (rows, chroms)
}

#[test]
fn test_junction_annotation_uses_bam_chromosome_name() {
    // Baseline: BAM and GTF both say chr6, no mapping.
    let plain = run_junction_annotation_fixture("junc-plain", "chr6", false, 1);
    let (plain_rows, plain_chroms) = junction_xls_rows(&plain);
    assert_eq!(plain_rows.len(), 3, "expected 3 junctions: {plain_rows:?}");
    assert!(plain_chroms.iter().all(|c| c == "chr6"));
    let plain_bed = fs::read_to_string(plain.join("s.junction.bed")).unwrap();
    assert!(plain_bed.lines().all(|l| l.starts_with("chr6\t")));

    // Renamed: BAM contig "6", GTF contig chr6, mapped in the config.
    for threads in [1, 4] {
        let renamed = run_junction_annotation_fixture("junc-renamed", "6", true, threads);
        let (rows, chroms) = junction_xls_rows(&renamed);
        // Same classification (annotation column) and counts as without the rename.
        assert_eq!(rows, plain_rows, "threads={threads}");
        assert!(chroms.iter().all(|c| c == "6"), "xls chroms: {chroms:?}");
        let classes: Vec<&str> = rows
            .iter()
            .map(|r| r.rsplit('\t').next().unwrap().trim())
            .collect();
        for class in ["annotated", "partial_novel", "complete_novel"] {
            assert!(classes.contains(&class), "missing {class}: {classes:?}");
        }

        let bed = fs::read_to_string(renamed.join("s.junction.bed")).unwrap();
        assert!(bed.lines().all(|l| l.starts_with("6\t")), "bed:\n{bed}");
        for file in [
            "s.junction.bed",
            "s.junction.Interact.bed",
            "s.junction.xls",
        ] {
            let text = fs::read_to_string(renamed.join(file)).unwrap();
            assert!(!text.contains("chr6"), "{file} leaks the GTF name:\n{text}");
        }
        // The classification summary does not depend on the chromosome name.
        let log = |d: &Path| fs::read_to_string(d.join("s.junction_annotation.log")).unwrap();
        assert_eq!(log(&renamed), log(&plain), "threads={threads}");
    }
}

// ===================================================================
// CLI and config usability (issue #280)
// ===================================================================

/// `run_tools` with no user or system config files, so only `-c` is read.
fn run_isolated(label: &str, extra: &[&str]) -> (PathBuf, std::process::Output) {
    let root = unique_test_dir(label);
    let outdir = root.join("out");
    let output = Command::new(rustqc_binary())
        .args(["rna", "tests/data/test.bam", "--outdir"])
        .arg(&outdir)
        .args(extra)
        .env("HOME", &root)
        .env("XDG_CONFIG_HOME", &root)
        .env("XDG_CONFIG_DIRS", &root)
        .env_remove("RUSTQC_CONFIG")
        .env_remove("RUSTQC_PAIRED")
        .env_remove("RUSTQC_FLAT_OUTPUT")
        .env_remove("RUSTQC_STRANDED")
        .output()
        .expect("Failed to execute rustqc");
    (root, output)
}

#[test]
fn test_unknown_config_keys_warn_with_full_path() {
    let root = unique_test_dir("unknown-keys");
    let config = root.join("c.yaml");
    fs::write(
        &config,
        "rna:\n  tin:\n    enabeld: false\n  featurecounts:\n    biotype_atribute: x\nrnaa: {}\n",
    )
    .unwrap();
    let (dir, out) = run_isolated(
        "unknown-keys-run",
        &["-c", config.to_str().unwrap(), "--tools", "flagstat"],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    for key in [
        "rna.tin.enabeld",
        "rna.featurecounts.biotype_atribute",
        "rnaa",
    ] {
        assert!(
            stderr.contains(&format!("Ignoring unknown config key '{key}'")),
            "no warning for {key}:\n{stderr}"
        );
    }
    assert!(!stderr.contains("chromosome_mapping"), "{stderr}");
    fs::remove_dir_all(root).unwrap();
    fs::remove_dir_all(dir).unwrap();
}

/// `--paired=false` and `--flat-output=false` turn off `true` from the config.
#[test]
fn test_cli_switches_off_config_paired_and_flat_output() {
    let root = unique_test_dir("cli-off");
    let config = root.join("c.yaml");
    fs::write(&config, "rna:\n  paired: true\n  flat_output: true\n").unwrap();
    let cfg = config.to_str().unwrap();

    let (on, out) = run_isolated("cli-off-on", &["-c", cfg, "--tools", "flagstat"]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("Paired:      true"), "{stderr}");
    assert!(on.join("out/test.flagstat").is_file());

    let (off, out) = run_isolated(
        "cli-off-off",
        &[
            "-c",
            cfg,
            "--tools",
            "flagstat",
            "--paired=false",
            "--flat-output=false",
        ],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("Paired:      false"), "{stderr}");
    assert!(off.join("out/samtools/test.flagstat").is_file());

    for d in [root, on, off] {
        fs::remove_dir_all(d).unwrap();
    }
}

/// The strandedness warning names `--stranded` only when it was given.
#[test]
fn test_strandedness_warning_names_only_given_flag() {
    let (default, out) = run_isolated(
        "strand-default",
        &[
            "--gtf",
            "tests/data/test.gtf",
            "--tools",
            "infer_experiment",
        ],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr.contains(
            "test.bam - ran as unstranded (the default) but infer_experiment suggests 'forward'"
        ),
        "{stderr}"
    );
    assert!(!stderr.contains("you specified"), "{stderr}");

    let (given, out) = run_isolated(
        "strand-given",
        &[
            "--gtf",
            "tests/data/test.gtf",
            "--tools",
            "infer_experiment",
            "-s",
            "reverse",
        ],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(
        stderr
            .contains("you specified '--stranded reverse' but infer_experiment suggests 'forward'"),
        "{stderr}"
    );
    fs::remove_dir_all(default).unwrap();
    fs::remove_dir_all(given).unwrap();
}

/// The featureCounts header records the command line exactly as run.
#[test]
fn test_featurecounts_header_records_full_command_line() {
    let (dir, out) = run_isolated(
        "fc-cmdline",
        &[
            "--gtf",
            "tests/data/test.gtf",
            "--tools",
            "featurecounts",
            "-Q",
            "10",
            "--sample-name",
            "my sample",
            "--bigwig-bga=false",
        ],
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    let counts =
        fs::read_to_string(dir.join("out/featurecounts/my sample.featureCounts.tsv")).unwrap();
    let header = counts.lines().next().unwrap();
    let expected = format!(
        "; Command:\"{} rna tests/data/test.bam --outdir {} --gtf tests/data/test.gtf \
         --tools featurecounts -Q 10 --sample-name 'my sample' --bigwig-bga=false\"",
        rustqc_binary(),
        dir.join("out").display()
    );
    assert!(header.ends_with(&expected), "{header}\n{expected}");
    fs::remove_dir_all(dir).unwrap();
}
