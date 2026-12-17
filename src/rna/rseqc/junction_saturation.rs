//! Junction saturation analysis for RNA-seq data.
//!
//! Reimplements RSeQC's `junction_saturation.py`: subsamples splice junction
//! observations at increasing percentages of total reads and reports how many
//! known / novel / total unique junctions are detected at each level.

use anyhow::{Context, Result};
use log::info;
use std::io::Write;

// ============================= Saturation result =============================

/// Results from junction saturation analysis at each sampling percentage.
#[derive(Debug)]
pub struct SaturationResult {
    /// Sampling percentages (e.g., 5, 10, ..., 100).
    pub percentages: Vec<u32>,
    /// Number of known junctions detected at each percentage.
    pub known_counts: Vec<usize>,
    /// Number of novel junctions detected at each percentage.
    pub novel_counts: Vec<usize>,
    /// Number of all unique junctions detected at each percentage.
    pub all_counts: Vec<usize>,
}

// ============================= Output formatting =============================

/// Write the junction saturation R script.
///
/// Produces an R script matching RSeQC's `junctionSaturation_plot.r` format.
///
/// The `pdf()` call names the PDF by the file name of `prefix` only (no
/// directory), as RSeQC writes it when run with `-o <sample>` in the output
/// directory. The script is then byte-identical to RSeQC's and does not
/// depend on `--outdir`; running it from its own directory puts the PDF next
/// to it.
pub fn write_r_script(result: &SaturationResult, prefix: &str) -> Result<()> {
    let r_path = format!("{prefix}.junctionSaturation_plot.r");
    let f =
        crate::fs::File::create(&r_path).with_context(|| format!("creating R script: {r_path}"))?;
    let mut f = std::io::BufWriter::new(f);

    let stem = std::path::Path::new(prefix)
        .file_name()
        .map_or_else(|| prefix.into(), |s| s.to_string_lossy());
    let pdf_path = format!("{stem}.junctionSaturation_plot.pdf");

    // x values
    let x_str: Vec<String> = result.percentages.iter().map(|p| p.to_string()).collect();

    // y = known, z = all, w = novel
    let y_str: Vec<String> = result.known_counts.iter().map(|c| c.to_string()).collect();
    let z_str: Vec<String> = result.all_counts.iter().map(|c| c.to_string()).collect();
    let w_str: Vec<String> = result.novel_counts.iter().map(|c| c.to_string()).collect();

    // m = max of last values / 1000, n = min of first values / 1000
    // R's max()/min() computes the result — we emit known, all, novel in that order
    // to match RSeQC's output format.
    let known_last_k = *result.known_counts.last().unwrap_or(&0) as i64 / 1000;
    let all_last_k = *result.all_counts.last().unwrap_or(&0) as i64 / 1000;
    let novel_last_k = *result.novel_counts.last().unwrap_or(&0) as i64 / 1000;
    let known_first_k = *result.known_counts.first().unwrap_or(&0) as i64 / 1000;
    let all_first_k = *result.all_counts.first().unwrap_or(&0) as i64 / 1000;
    let novel_first_k = *result.novel_counts.first().unwrap_or(&0) as i64 / 1000;

    writeln!(f, "pdf('{}')", super::common::r_string(&pdf_path))?;
    writeln!(f, "x=c({})", x_str.join(","))?;
    writeln!(f, "y=c({})", y_str.join(","))?;
    writeln!(f, "z=c({})", z_str.join(","))?;
    writeln!(f, "w=c({})", w_str.join(","))?;
    writeln!(f, "m=max({known_last_k},{all_last_k},{novel_last_k})")?;
    writeln!(f, "n=min({known_first_k},{all_first_k},{novel_first_k})")?;
    writeln!(
        f,
        "plot(x,z/1000,xlab='percent of total reads',ylab='Number of splicing junctions (x1000)',type='o',col='blue',ylim=c(n,m))"
    )?;
    writeln!(f, "points(x,y/1000,type='o',col='red')")?;
    writeln!(f, "points(x,w/1000,type='o',col='green')")?;
    writeln!(
        f,
        "legend(5,{}, legend=c(\"All junctions\",\"known junctions\", \"novel junctions\"),col=c(\"blue\",\"red\",\"green\"),lwd=1,pch=1)",
        all_last_k
    )?;
    writeln!(f, "dev.off()")?;

    info!("Wrote R script: {r_path}");
    f.flush()?;
    Ok(())
}

/// Write a summary text file with junction saturation statistics.
pub fn write_summary(result: &SaturationResult, path: &str) -> Result<()> {
    let f = crate::fs::File::create(path).with_context(|| format!("creating summary: {path}"))?;
    let mut f = std::io::BufWriter::new(f);

    writeln!(
        f,
        "Percent\tAll_Junctions\tKnown_Junctions\tNovel_Junctions"
    )?;
    for i in 0..result.percentages.len() {
        writeln!(
            f,
            "{}\t{}\t{}\t{}",
            result.percentages[i],
            result.all_counts[i],
            result.known_counts[i],
            result.novel_counts[i],
        )?;
    }

    info!("Wrote summary: {path}");
    f.flush()?;
    Ok(())
}

// ============================= Tests =============================

// Note: CIGAR intron extraction tests are in the common module
// (rseqc::common::tests). Tests here focus on saturation-specific logic.

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_r_script_matches_rseqc_format() {
        let dir = std::env::temp_dir().join(format!("rustqc_junc_sat_r_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let prefix = dir.join("sample").to_string_lossy().to_string();
        let result = SaturationResult {
            percentages: vec![50, 100],
            known_counts: vec![1500, 2944],
            novel_counts: vec![200, 317],
            all_counts: vec![1700, 3261],
        };
        write_r_script(&result, &prefix).unwrap();
        let script =
            std::fs::read_to_string(format!("{prefix}.junctionSaturation_plot.r")).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        let lines: Vec<&str> = script.lines().collect();
        // The PDF is named without the output directory, as in RSeQC run with -o sample.
        assert_eq!(lines[0], "pdf('sample.junctionSaturation_plot.pdf')");
        assert_eq!(lines[1], "x=c(50,100)");
        assert_eq!(lines[2], "y=c(1500,2944)");
        assert_eq!(lines[3], "z=c(1700,3261)");
        assert_eq!(lines[4], "w=c(200,317)");
        assert_eq!(lines[5], "m=max(2,3,0)");
        assert_eq!(lines[6], "n=min(1,1,0)");
        assert_eq!(lines.len(), 12);
        assert!(script.ends_with("dev.off()\n"));
    }
}
