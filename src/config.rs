//! Configuration file support for RustQC.
//!
//! Supports an optional YAML configuration file that can provide settings
//! like chromosome name mappings between alignment file and GTF references,
//! per-tool output configuration, and tool enable/disable toggles.

use crate::rna::bam::CramTags;
use crate::Strandedness;
use anyhow::{ensure, Context, Result};
use clap::ValueEnum;
use serde::Deserialize;
use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Deserialize a config section, treating an explicit `null` (a bare `rna:` or
/// `dupradar: ~`) as the section's defaults, as a section with no keys.
fn null_as_default<'de, D, T>(deserializer: D) -> Result<T, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de> + Default,
{
    Ok(Option::<T>::deserialize(deserializer)?.unwrap_or_default())
}

/// Top-level configuration structure.
///
/// Mirrors the CLI hierarchy: each subcommand (e.g. `rna`) has its own
/// configuration section. This allows the config file to grow naturally
/// as new subcommands are added.
///
/// Example:
/// ```yaml
/// rna:
///   chromosome_prefix: "chr"
///   bam_stat:
///     enabled: true
/// ```
#[derive(Debug, Deserialize, Default)]
#[serde(default)]
#[non_exhaustive]
pub struct Config {
    /// RNA-Seq QC configuration (matches the `rna` subcommand).
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub rna: RnaConfig,
}

/// RNA-Seq QC configuration.
///
/// Contains all settings for the `rustqc rna` subcommand. Tool-specific
/// settings are nested under their tool name (e.g. `dupradar:`,
/// `featurecounts:`, `bam_stat:`).
///
/// Designed to be extensible — new sections can be added as optional fields
/// without breaking existing config files.
#[derive(Debug, Deserialize, Default)]
#[serde(default)]
#[non_exhaustive]
pub struct RnaConfig {
    /// Prefix to prepend to alignment file chromosome names before matching to GTF names.
    ///
    /// Applied before explicit chromosome_mapping lookups. For example, if the
    /// alignment file has "1", "2", "X" and the GTF has "chr1", "chr2", "chrX", set:
    /// ```yaml
    /// chromosome_prefix: "chr"
    /// ```
    #[serde(default)]
    pub chromosome_prefix: Option<String>,

    /// Chromosome name mapping from GTF names to alignment file names.
    ///
    /// Keys are chromosome names as they appear in the GTF file,
    /// values are the corresponding names in the alignment file (SAM/BAM/CRAM).
    /// Applied after chromosome_prefix (so explicit mappings can override
    /// the prefix for specific chromosomes like chrM -> MT).
    ///
    /// Example:
    /// ```yaml
    /// chromosome_mapping:
    ///   chr1: "1"
    ///   chr2: "2"
    ///   chrX: "X"
    /// ```
    pub chromosome_mapping: HashMap<String, String>,

    /// Library strandedness for strand-aware read counting.
    ///
    /// - `unstranded` = count reads on either strand
    /// - `forward` = forward stranded (read 1 maps to the transcript strand)
    /// - `reverse` = reverse stranded (read 2 maps to the transcript strand)
    ///
    /// The CLI `-s` / `--stranded` flag takes precedence over this setting.
    /// **Default:** `unstranded`.
    #[serde(default)]
    pub stranded: Option<Strandedness>,

    /// Enable paired-end mode.
    ///
    /// When `true`, read pairs are counted as a single fragment.
    /// The CLI `-p` / `--paired[=BOOL]` flag takes precedence over this setting,
    /// so `--paired=false` turns it off.
    /// **Default:** `false` (single-end mode).
    #[serde(default)]
    pub paired: Option<bool>,

    /// Override sample name for output filenames.
    ///
    /// By default, the sample name is derived from the BAM file stem. When set,
    /// this value is used instead for all output filenames.
    /// The CLI `--sample-name` flag takes precedence over this setting.
    #[serde(default)]
    pub sample_name: Option<String>,

    /// Write all output files to a flat directory (no subdirectories).
    ///
    /// By default (`false`), output files are organised into subdirectories by
    /// tool: `dupradar/`, `featurecounts/`, and `rseqc/{tool}/`. When `true`,
    /// all files are written directly to the output directory (legacy behaviour).
    /// The CLI `--flat-output[=BOOL]` flag takes precedence over this setting.
    #[serde(default)]
    pub flat_output: bool,

    /// Run only these tools. Every other tool is off, whatever its `enabled`
    /// toggle says. The CLI `--tools` flag replaces this list.
    #[serde(default)]
    pub tools: Option<Vec<Tool>>,

    /// dupRadar-specific output configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub dupradar: DupradarConfig,

    /// featureCounts-compatible output configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub featurecounts: FeatureCountsConfig,

    /// bam_stat tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub bam_stat: BamStatConfig,

    /// infer_experiment tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub infer_experiment: InferExperimentConfig,

    /// read_duplication tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub read_duplication: ReadDuplicationConfig,

    /// read_distribution tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub read_distribution: ReadDistributionConfig,

    /// junction_annotation tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub junction_annotation: JunctionAnnotationConfig,

    /// junction_saturation tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub junction_saturation: JunctionSaturationConfig,

    /// inner_distance tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub inner_distance: InnerDistanceConfig,

    /// samtools flagstat-compatible output configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub flagstat: FlagstatConfig,

    /// samtools idxstats-compatible output configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub idxstats: IdxstatsConfig,

    /// TIN (Transcript Integrity Number) tool configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub tin: TinConfig,

    /// samtools stats-compatible output configuration (SN section).
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub samtools_stats: SamtoolsStatsConfig,

    /// preseq lc_extrap library complexity extrapolation configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub preseq: PreseqConfig,

    /// Qualimap RNA-Seq QC configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub qualimap: QualimapConfig,

    /// bigWig genome coverage track configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub bigwig: BigwigConfig,

    /// split_bam (RSeQC `split_bam.py`) BED region classification configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub split_bam: SplitBamConfig,

    /// CRAM input handling.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub cram: CramConfig,

    /// Gene body coverage (RSeQC geneBody_coverage) configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub gene_body_coverage: GeneBodyCoverageConfig,

    /// Read GC distribution (RSeQC read_GC) configuration.
    #[serde(default)]
    #[serde(deserialize_with = "null_as_default")]
    pub read_gc: ReadGcConfig,
}

impl RnaConfig {
    /// `NM`/`MD` to regenerate for the main counting pass over a CRAM file.
    ///
    /// Only samtools `stats` reads a tag here (`NM`, for its mismatch count).
    #[doc(hidden)]
    pub fn cram_tags_for_counting(&self) -> CramTags {
        match self.cram.decode_md {
            CramDecodeMd::Never => CramTags::NONE,
            CramDecodeMd::Always => CramTags::BOTH,
            CramDecodeMd::Auto if self.samtools_stats.enabled => CramTags::NM,
            CramDecodeMd::Auto => CramTags::NONE,
        }
    }

    /// `NM`/`MD` to regenerate for the split_bam BAM-writing pass over a CRAM
    /// file, which copies records (tags included) into the output BAMs.
    #[doc(hidden)]
    pub fn cram_tags_for_split_bam(&self) -> CramTags {
        match self.cram.decode_md {
            CramDecodeMd::Never => CramTags::NONE,
            CramDecodeMd::Always | CramDecodeMd::Auto => CramTags::BOTH,
        }
    }
}

// ============================================================================
// Tool selection
// ============================================================================

/// An analysis that `--tools` (or `rna.tools` in the config) can select.
/// Each name is the tool's config section name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Deserialize)]
#[serde(rename_all = "snake_case")]
#[value(rename_all = "snake_case")]
#[non_exhaustive]
pub enum Tool {
    Dupradar,
    Featurecounts,
    Qualimap,
    BamStat,
    InferExperiment,
    ReadDuplication,
    ReadDistribution,
    JunctionAnnotation,
    JunctionSaturation,
    InnerDistance,
    Tin,
    GeneBodyCoverage,
    ReadGc,
    SplitBam,
    Preseq,
    Flagstat,
    Idxstats,
    SamtoolsStats,
    Bigwig,
}

impl Tool {
    /// Whether the tool reads the GTF annotation.
    pub fn needs_gtf(self) -> bool {
        !matches!(
            self,
            Tool::BamStat
                | Tool::ReadDuplication
                | Tool::ReadGc
                | Tool::SplitBam
                | Tool::Preseq
                | Tool::Flagstat
                | Tool::Idxstats
                | Tool::SamtoolsStats
                | Tool::Bigwig
        )
    }
}

impl std::fmt::Display for Tool {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.to_possible_value() {
            Some(v) => f.write_str(v.get_name()),
            None => write!(f, "{self:?}"),
        }
    }
}

// ============================================================================
// CRAM configuration
// ============================================================================

/// Whether to regenerate `NM`/`MD` tags on CRAM input (htslib's `decode_md`).
///
/// CRAM does not normally store these tags. htslib rebuilds them from the
/// reference while decoding, noodles does not, so RustQC does it itself.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, ValueEnum, Deserialize)]
#[serde(rename_all = "lowercase")]
#[non_exhaustive]
pub enum CramDecodeMd {
    /// Regenerate only the tags an enabled tool needs: `NM` for samtools
    /// `stats`, `NM` and `MD` for the split_bam output BAMs.
    #[default]
    Auto,
    /// Regenerate `NM` and `MD` on every CRAM record that lacks them.
    Always,
    /// Never regenerate them. samtools `stats` then reports 0 mismatches and
    /// the split_bam BAMs carry no `NM`/`MD`.
    Never,
}

impl std::fmt::Display for CramDecodeMd {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Auto => "auto",
            Self::Always => "always",
            Self::Never => "never",
        })
    }
}

/// CRAM input configuration.
///
/// Example:
/// ```yaml
/// cram:
///   decode_md: auto   # auto | always | never
/// ```
#[derive(Debug, Deserialize, Default)]
#[serde(default)]
#[non_exhaustive]
pub struct CramConfig {
    /// Regenerate `NM`/`MD` tags on CRAM input. The CLI `--cram-decode-md`
    /// flag takes precedence. **Default:** `auto`.
    pub decode_md: CramDecodeMd,
}

// ============================================================================
// dupRadar configuration
// ============================================================================

/// Configuration for dupRadar outputs.
///
/// Controls which dupRadar output files are generated.
/// All outputs are enabled by default.
///
/// Example:
/// ```yaml
/// dupradar:
///   dup_matrix: true
///   intercept_slope: true
///   density_scatter_plot: true
///   boxplot: true
///   expression_histogram: true
///   multiqc_intercept: true
///   multiqc_curve: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct DupradarConfig {
    /// Write the duplication matrix TSV file.
    pub dup_matrix: bool,

    /// Write the intercept/slope fit results file.
    pub intercept_slope: bool,

    /// Generate the density scatter plot (PNG + SVG).
    pub density_scatter_plot: bool,

    /// Generate the duplication rate boxplot (PNG + SVG).
    pub boxplot: bool,

    /// Generate the expression histogram (PNG + SVG).
    pub expression_histogram: bool,

    /// Write the MultiQC intercept file.
    pub multiqc_intercept: bool,

    /// Write the MultiQC curve file.
    pub multiqc_curve: bool,
}

impl Default for DupradarConfig {
    fn default() -> Self {
        Self {
            dup_matrix: true,
            intercept_slope: true,
            density_scatter_plot: true,
            boxplot: true,
            expression_histogram: true,
            multiqc_intercept: true,
            multiqc_curve: true,
        }
    }
}

// ============================================================================
// featureCounts configuration
// ============================================================================

/// Configuration for featureCounts-compatible outputs.
///
/// Controls which featureCounts output files are generated and the
/// biotype counting behaviour.
///
/// Example:
/// ```yaml
/// featurecounts:
///   counts_file: true
///   summary_file: true
///   biotype_summary_file: true
///   biotype_counts: true
///   biotype_counts_mqc: true
///   biotype_rrna_mqc: true
///   biotype_attribute: "gene_biotype"
///   count_multi_mapping: false
///   count_multi_overlapping: false
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct FeatureCountsConfig {
    /// Write the featureCounts-compatible counts file.
    pub counts_file: bool,

    /// Write the featureCounts summary file (.summary).
    pub summary_file: bool,

    /// Write the biotype-level featureCounts summary file.
    ///
    /// Uses biotype-level assignment stats (matching `featureCounts -g gene_biotype`),
    /// where reads overlapping multiple genes of the same biotype are Assigned.
    pub biotype_summary_file: bool,

    /// Write the biotype counts TSV file.
    pub biotype_counts: bool,

    /// Write the biotype counts MultiQC bargraph file.
    pub biotype_counts_mqc: bool,

    /// Write the biotype rRNA percentage MultiQC file.
    pub biotype_rrna_mqc: bool,

    /// GTF attribute name to use for biotype grouping.
    ///
    /// Defaults to `"gene_biotype"` (Ensembl convention).
    /// Use `"gene_type"` for GENCODE GTF files.
    pub biotype_attribute: String,

    /// Count multi-mapping reads, like `featureCounts -M`.
    ///
    /// By default reads with `NH` > 1 are reported as `Unassigned_MultiMapping`.
    /// When enabled, every reported alignment of a multi-mapping read is
    /// counted. Applies to gene- and biotype-level counts, not dupRadar.
    /// The CLI `-M` flag enables it regardless of this setting.
    /// **Default:** `false`.
    pub count_multi_mapping: bool,

    /// Assign reads to every overlapping feature, like `featureCounts -O`.
    ///
    /// By default a read overlapping several genes (or biotypes) is reported
    /// as `Unassigned_Ambiguity`. When enabled it is Assigned and counted once
    /// for every overlapping feature.
    /// The CLI `-O` flag enables it regardless of this setting.
    /// **Default:** `false`.
    pub count_multi_overlapping: bool,
}

impl Default for FeatureCountsConfig {
    fn default() -> Self {
        Self {
            counts_file: true,
            summary_file: true,
            biotype_summary_file: true,
            biotype_counts: true,
            biotype_counts_mqc: true,
            biotype_rrna_mqc: true,
            biotype_attribute: "gene_biotype".to_string(),
            count_multi_mapping: false,
            count_multi_overlapping: false,
        }
    }
}

// ============================================================================
// RSeQC tool configurations
// ============================================================================

/// Configuration for bam_stat output.
///
/// Example:
/// ```yaml
/// bam_stat:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct BamStatConfig {
    /// Whether to run bam_stat analysis. Defaults to true.
    pub enabled: bool,
}

impl Default for BamStatConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for infer_experiment output.
///
/// Example:
/// ```yaml
/// infer_experiment:
///   enabled: true
///   sample_size: 200000
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct InferExperimentConfig {
    /// Whether to run infer_experiment analysis. Defaults to true.
    pub enabled: bool,

    /// Maximum number of usable reads to sample for strandedness inference.
    /// When unset, processes all reads.
    /// Can be overridden by `--infer-experiment-sample-size` CLI flag.
    pub sample_size: Option<u64>,
}

impl Default for InferExperimentConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            sample_size: None,
        }
    }
}

/// Configuration for read_duplication output.
///
/// Example:
/// ```yaml
/// read_duplication:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct ReadDuplicationConfig {
    /// Whether to run read_duplication analysis. Defaults to true.
    pub enabled: bool,
}

impl Default for ReadDuplicationConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for read_distribution output.
///
/// Example:
/// ```yaml
/// read_distribution:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct ReadDistributionConfig {
    /// Whether to run read_distribution analysis. Defaults to true.
    pub enabled: bool,
}

impl Default for ReadDistributionConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for junction_annotation output.
///
/// Example:
/// ```yaml
/// junction_annotation:
///   enabled: true
///   min_intron: 50
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct JunctionAnnotationConfig {
    /// Whether to run junction_annotation analysis. Defaults to true.
    pub enabled: bool,

    /// Minimum intron size for junction filtering.
    /// Can be overridden by `--min-intron` CLI flag.
    pub min_intron: Option<u64>,
}

impl Default for JunctionAnnotationConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            min_intron: None,
        }
    }
}

/// Configuration for junction_saturation output.
///
/// Example:
/// ```yaml
/// junction_saturation:
///   enabled: true
///   min_coverage: 1
///   percentile_floor: 5
///   percentile_ceiling: 100
///   percentile_step: 5
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct JunctionSaturationConfig {
    /// Whether to run junction_saturation analysis. Defaults to true.
    pub enabled: bool,

    /// Minimum read coverage to count a known junction.
    /// Can be overridden by `--junction-saturation-min-coverage` CLI flag.
    pub min_coverage: Option<u64>,

    /// Sampling start percentage.
    /// Can be overridden by `--junction-saturation-percentile-floor` CLI flag.
    pub percentile_floor: Option<u64>,

    /// Sampling end percentage.
    /// Can be overridden by `--junction-saturation-percentile-ceiling` CLI flag.
    pub percentile_ceiling: Option<u64>,

    /// Sampling step percentage.
    /// Can be overridden by `--junction-saturation-percentile-step` CLI flag.
    pub percentile_step: Option<u64>,

    /// Random seed for the observation shuffle in saturation sampling.
    /// When set via `--junction-saturation-seed`, replaces the default hard-coded seed (42).
    pub seed: Option<u64>,
}

impl Default for JunctionSaturationConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            min_coverage: None,
            percentile_floor: None,
            percentile_ceiling: None,
            percentile_step: None,
            seed: None,
        }
    }
}

/// Configuration for inner_distance output.
///
/// Example:
/// ```yaml
/// inner_distance:
///   enabled: true
///   sample_size: 1000000
///   lower_bound: -250
///   upper_bound: 250
///   step: 5
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct InnerDistanceConfig {
    /// Whether to run inner_distance analysis. Defaults to true.
    pub enabled: bool,

    /// Maximum number of read pairs to sample.
    /// Can be overridden by `--inner-distance-sample-size` CLI flag.
    pub sample_size: Option<u64>,

    /// Lower bound of the inner distance histogram.
    /// Can be overridden by `--inner-distance-lower-bound` CLI flag.
    pub lower_bound: Option<i64>,

    /// Upper bound of the inner distance histogram.
    /// Can be overridden by `--inner-distance-upper-bound` CLI flag.
    pub upper_bound: Option<i64>,

    /// Bin width for the inner distance histogram.
    /// Can be overridden by `--inner-distance-step` CLI flag.
    pub step: Option<i64>,
}

impl Default for InnerDistanceConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            sample_size: None,
            lower_bound: None,
            upper_bound: None,
            step: None,
        }
    }
}

// ============================================================================
// samtools-compatible output configurations
// ============================================================================

/// Configuration for samtools flagstat-compatible output.
///
/// When enabled, produces a file matching `samtools flagstat` output format,
/// which is parseable by MultiQC.
///
/// Example:
/// ```yaml
/// flagstat:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct FlagstatConfig {
    /// Whether to generate flagstat output. Defaults to true.
    pub enabled: bool,
}

impl Default for FlagstatConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for TIN (Transcript Integrity Number) analysis.
///
/// TIN measures per-transcript coverage uniformity using Shannon entropy.
/// Values range from 0 (completely degraded) to 100 (perfectly uniform).
///
/// Example:
/// ```yaml
/// tin:
///   enabled: true
///   sample_size: 100
///   min_coverage: 10
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct TinConfig {
    /// Whether to run TIN analysis. Defaults to true.
    pub enabled: bool,
    /// Number of equally-spaced positions to sample per transcript.
    pub sample_size: Option<u32>,
    /// Minimum number of reads covering a transcript to compute TIN.
    pub min_coverage: Option<u32>,
    /// Accepted for compatibility; has no effect. TIN output is deterministic:
    /// the seed only seeds the hasher of the per-transcript read-start sets, and
    /// the result depends only on the number of distinct starts, never on hash
    /// order.
    pub seed: Option<u64>,
}

impl Default for TinConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            sample_size: None,
            min_coverage: None,
            seed: None,
        }
    }
}

/// Configuration for split_bam (RSeQC `split_bam.py`) BED region classification.
///
/// Classifies every alignment as inside (`in`) or outside (`ex`) the regions of
/// a BED12 file, or as `junk` (QC-failed / unmapped). Typically used with an
/// rRNA BED file to quantify rRNA contamination. Only runs when a BED file is
/// given, here or via `--split-bam-bed`.
///
/// Example:
/// ```yaml
/// split_bam:
///   enabled: true
///   bed: /refs/hg38_rRNA.bed
///   write_bams: false
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct SplitBamConfig {
    /// Whether to run split_bam when a BED file is set. Defaults to true.
    pub enabled: bool,
    /// BED file of regions (BED12, plain or gzip-compressed).
    ///
    /// The CLI `--split-bam-bed` flag takes precedence over this setting.
    pub bed: Option<String>,
    /// Also write `<sample>.in.bam`, `<sample>.ex.bam` and `<sample>.junk.bam`.
    ///
    /// Requires one extra sequential read of each alignment file.
    /// **Default:** `false`.
    pub write_bams: bool,
}

impl Default for SplitBamConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            bed: None,
            write_bams: false,
        }
    }
}

impl SplitBamConfig {
    /// The BED path to use, or `None` when split_bam should not run.
    pub fn active_bed(&self) -> Option<&str> {
        self.bed.as_deref().filter(|_| self.enabled)
    }
}

/// Configuration for Qualimap RNA-Seq QC.
///
/// When enabled, produces Qualimap-compatible output files including
/// `rnaseq_qc_results.txt`, coverage profiles (total/high/low), plots,
/// and an HTML report. Uses Qualimap-compatible counting logic:
/// enclosure-based gene assignment with M-only CIGAR parsing.
///
/// Example:
/// ```yaml
/// qualimap:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct QualimapConfig {
    /// Whether to produce Qualimap RNA-Seq QC output. Defaults to true.
    pub enabled: bool,
}

impl Default for QualimapConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// A bigWig coverage track. `forward`/`reverse` name the transcript strand, so
/// for a reverse-stranded library `forward` counts reads on the `-` strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Deserialize)]
#[serde(rename_all = "lowercase")]
#[non_exhaustive]
pub enum BigwigTrack {
    /// All reads (`{sample}.bigWig`).
    Combined,
    /// Forward-strand transcripts (`{sample}.forward.bigWig`).
    Forward,
    /// Reverse-strand transcripts (`{sample}.reverse.bigWig`).
    Reverse,
}

impl std::fmt::Display for BigwigTrack {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Combined => "combined",
            Self::Forward => "forward",
            Self::Reverse => "reverse",
        })
    }
}

/// Count only one end of each read (bedtools genomecov `-5` / `-3`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum, Deserialize)]
#[non_exhaustive]
pub enum ReadEnd {
    /// The 5' end (`-5`).
    #[value(name = "5p")]
    #[serde(rename = "5p")]
    FivePrime,
    /// The 3' end (`-3`).
    #[value(name = "3p")]
    #[serde(rename = "3p")]
    ThreePrime,
}

/// Configuration for bigWig genome coverage tracks (`bedtools genomecov` +
/// `bedClip` + `bedGraphToBigWig`).
///
/// The defaults reproduce nf-core/rnaseq: a combined `-split -bg` track, plus
/// `-split -du -strand +/- -bg` forward/reverse tracks for stranded libraries.
///
/// Example:
/// ```yaml
/// bigwig:
///   enabled: true
///   tracks: [combined, forward, reverse]
///   split: true
///   du: true
///   scale: 1.0
///   bga: false
///   read_end: 5p
///   fragment_size: 200
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct BigwigConfig {
    /// Whether to generate bigWig coverage tracks. Defaults to true.
    pub enabled: bool,
    /// Tracks to write. Unset: `combined`, plus `forward` and `reverse` for
    /// stranded libraries.
    pub tracks: Option<Vec<BigwigTrack>>,
    /// Split reads at `N` CIGAR operations (`-split`). Defaults to true.
    pub split: bool,
    /// Flip the strand of read 2 for strand filtering (`-du`). Defaults to true.
    pub du: bool,
    /// Multiply every depth by this factor (`-scale`). Defaults to 1.0.
    pub scale: f32,
    /// Also write zero-coverage spans (`-bga`). Defaults to false.
    pub bga: bool,
    /// Count only the 5' or 3' end of each read (`-5` / `-3`).
    pub read_end: Option<ReadEnd>,
    /// Extend each read to this fragment size (`-fs`).
    pub fragment_size: Option<u32>,
}

impl Default for BigwigConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            tracks: None,
            split: true,
            du: true,
            scale: 1.0,
            bga: false,
            read_end: None,
            fragment_size: None,
        }
    }
}

impl BigwigConfig {
    /// The tracks to write for a library of the given strandedness.
    pub fn tracks_for(&self, stranded: Strandedness) -> Vec<BigwigTrack> {
        match &self.tracks {
            Some(tracks) => tracks.clone(),
            None if stranded == Strandedness::Unstranded => vec![BigwigTrack::Combined],
            None => vec![
                BigwigTrack::Combined,
                BigwigTrack::Forward,
                BigwigTrack::Reverse,
            ],
        }
    }
}

/// Configuration for gene body coverage profiling (RSeQC `geneBody_coverage.py`).
///
/// Profiles read coverage along the gene body from 5' to 3' in 100 percentile
/// bins — the standard signal for RNA degradation and 3'-end bias.
///
/// Example:
/// ```yaml
/// gene_body_coverage:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct GeneBodyCoverageConfig {
    /// Whether to profile gene body coverage. Defaults to true.
    pub enabled: bool,
}

impl Default for GeneBodyCoverageConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for the read GC distribution (RSeQC `read_GC.py`).
///
/// Example:
/// ```yaml
/// read_gc:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct ReadGcConfig {
    /// Whether to compute the read GC distribution. Defaults to true.
    pub enabled: bool,
}

impl Default for ReadGcConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for samtools idxstats-compatible output.
///
/// When enabled, produces a file matching `samtools idxstats` output format,
/// which is parseable by MultiQC.
///
/// Example:
/// ```yaml
/// idxstats:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct IdxstatsConfig {
    /// Whether to generate idxstats output. Defaults to true.
    pub enabled: bool,
}

impl Default for IdxstatsConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

/// Configuration for samtools stats-compatible output (SN summary numbers section).
///
/// When enabled, produces a file matching the `SN` (Summary Numbers) section
/// of `samtools stats` output, which is parseable by MultiQC.
///
/// Example:
/// ```yaml
/// samtools_stats:
///   enabled: true
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct SamtoolsStatsConfig {
    /// Whether to generate samtools stats SN output. Defaults to true.
    pub enabled: bool,
}

impl Default for SamtoolsStatsConfig {
    fn default() -> Self {
        Self { enabled: true }
    }
}

// ============================================================================
// preseq lc_extrap configuration
// ============================================================================

/// Configuration for preseq lc_extrap library complexity extrapolation.
///
/// Estimates the expected number of distinct molecules as a function of
/// sequencing depth using Good-Toulmin rational function extrapolation
/// with bootstrap confidence intervals.
///
/// Example:
/// ```yaml
/// preseq:
///   enabled: true
///   max_extrap: 10000000000
///   step_size: 1000000
///   n_bootstraps: 100
///   confidence_level: 0.95
///   seed: 1
///   max_terms: 100
///   max_segment_length: 100000000
///   defects: false
/// ```
#[derive(Debug, Deserialize)]
#[serde(default)]
#[non_exhaustive]
pub struct PreseqConfig {
    /// Whether to run preseq lc_extrap analysis. Defaults to true.
    pub enabled: bool,

    /// Maximum extrapolation depth in total reads. Defaults to 1e10.
    pub max_extrap: f64,

    /// Step size between extrapolation points (in reads). Defaults to 1e6.
    pub step_size: f64,

    /// Number of bootstrap replicates for confidence intervals. Defaults to 100.
    ///
    /// With 0, the curve comes from the observed histogram alone (preseq's `-Q`)
    /// and the confidence interval columns are `-`.
    pub n_bootstraps: u32,

    /// Confidence level for bootstrap intervals (e.g. 0.95 for 95%). Defaults to 0.95.
    pub confidence_level: f64,

    /// Random seed for bootstrap reproducibility. Defaults to 408
    /// (matching upstream preseq v3.2.0). At most `u32::MAX`, since the
    /// 32-bit Mersenne Twister would fold a larger seed onto a smaller one.
    pub seed: u32,

    /// Maximum number of terms in the power series / continued fraction. Defaults to 100.
    pub max_terms: usize,

    /// Maximum merged PE fragment length (bp). Defaults to 100000000 (effectively
    /// unlimited). Merged PE fragments longer than this are split back into
    /// individual reads. Corresponds to preseq's `-seg_len` option.
    pub max_segment_length: i64,

    /// Extrapolate without testing for defects, like preseq's `-D`. Defaults to false.
    ///
    /// When true, the continued fraction uses all usable terms instead of searching
    /// for a stable degree, and bootstrap curves are kept without the stability
    /// check. Samples otherwise skipped for an unstable extrapolation then still
    /// give a curve, which may be unreliable.
    pub defects: bool,
}

impl Default for PreseqConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            max_extrap: 1e10,
            step_size: 1e6,
            n_bootstraps: 100,
            confidence_level: 0.95,
            seed: 408,
            max_terms: 100,
            max_segment_length: 100_000_000,
            defects: false,
        }
    }
}

// ============================================================================
// Config implementation
// ============================================================================

impl Config {
    /// Load configuration from a single YAML file.
    ///
    /// For multi-source loading with XDG discovery and merging, use
    /// [`load_merged_config`] instead.
    #[allow(dead_code)]
    pub fn from_file(path: &Path) -> Result<Self> {
        let layer = read_yaml_layer(path)?;
        config_from_merged(layer).map(|(config, _)| config)
    }
}

// ============================================================================
// YAML parsing
// ============================================================================

/// serde-saphyr options chosen so that valid configs are read exactly as they
/// were with the previous parser (`serde_yaml_ng`).
///
/// - Booleans are YAML 1.2 only: `yes`/`no`/`on`/`off`/`y`/`n` stay strings
///   (so `chrY: Y` in `chromosome_mapping` is the string `Y`, not `true`).
/// - Integers with redundant leading zeros (`007`), underscore separators
///   (`1_000`) and upper-case radix prefixes (`0X1F`) stay strings.
/// - Plain `null`/`~`/empty scalars are accepted for string targets as their text.
/// - Merge keys (`<<`) are ordinary keys, as before.
/// - Duplicate keys remain an error.
fn yaml_options() -> serde_saphyr::Options {
    let mut options = serde_saphyr::Options::default();
    options.strict_booleans = true;
    options.leading_zero_numbers_as_strings = true;
    options.allow_numeric_underscores = false;
    options.lowercase_radix_prefixes_only = true;
    options.null_as_string = true;
    options.merge_keys = serde_saphyr::options::MergeKeyPolicy::AsOrdinary;
    options
}

/// Parse a YAML string into `T` with [`yaml_options`].
pub(crate) fn parse_yaml<T: serde::de::DeserializeOwned>(
    input: &str,
) -> Result<T, serde_saphyr::Error> {
    serde_saphyr::from_str_with_options(input, yaml_options())
}

/// Read one config file into a generic value (one merge layer).
fn read_yaml_layer(path: &Path) -> Result<Value> {
    let contents = std::fs::read_to_string(path)
        .with_context(|| format!("Failed to read config file: {}", path.display()))?;
    parse_yaml(&contents)
        .with_context(|| format!("Failed to parse config file: {}", path.display()))
}

/// Turn a merged layer value into a [`Config`]; an empty document (null) means defaults.
///
/// Also returns the dotted paths of keys that matched no setting (such as
/// `rna.tin.enabeld`), which are ignored so the caller can warn.
fn config_from_merged(merged: Value) -> Result<(Config, Vec<String>)> {
    let merged = if merged.is_null() {
        Value::Object(serde_json::Map::new())
    } else {
        merged
    };
    let mut unknown_keys = Vec::new();
    let config = serde_ignored::deserialize(merged, |path| unknown_keys.push(dotted_path(&path)))
        .context("Failed to deserialize merged configuration")?;
    Ok((config, unknown_keys))
}

/// The dotted path of an ignored key, such as `rna.tin.enabeld`.
///
/// `serde_ignored` prints each `Option` level as `?`, and every section goes
/// through one in [`null_as_default`], so those levels are skipped here.
fn dotted_path(path: &serde_ignored::Path) -> String {
    use serde_ignored::Path;
    let (parent, segment) = match path {
        Path::Root => return String::new(),
        Path::Seq { parent, index } => (*parent, index.to_string()),
        Path::Map { parent, key } => (*parent, key.clone()),
        Path::Some { parent }
        | Path::NewtypeStruct { parent }
        | Path::NewtypeVariant { parent } => return dotted_path(parent),
    };
    match dotted_path(parent) {
        prefix if prefix.is_empty() => segment,
        prefix => format!("{prefix}.{segment}"),
    }
}

// ============================================================================
// Config file discovery and merging
// ============================================================================

/// Recursively merge `overlay` into `base` at the leaf level.
///
/// Mapping keys in `overlay` are merged recursively into `base`; all other
/// value types (scalars, sequences, nulls) in `overlay` replace the
/// corresponding value in `base`.
fn deep_merge(base: &mut Value, overlay: Value) {
    match (base, overlay) {
        (Value::Object(base_map), Value::Object(overlay_map)) => {
            for (key, overlay_val) in overlay_map {
                if let Some(base_val) = base_map.get_mut(&key) {
                    deep_merge(base_val, overlay_val);
                } else {
                    base_map.insert(key, overlay_val);
                }
            }
        }
        // An empty file or section parses as null and must not erase lower layers.
        (_, Value::Null) => {}
        (base, overlay) => {
            *base = overlay;
        }
    }
}

/// Collect config file paths in merge order (lowest priority first).
///
/// Search order:
/// 1. XDG system config: first match in `$XDG_CONFIG_DIRS` (fallback `/etc/xdg/`)
/// 2. XDG user config: `$XDG_CONFIG_HOME/rustqc/rustqc.yml` (fallback `~/.config/`),
///    on every platform. Just below it, the platform config directory from
///    [`dirs::config_dir`] where that differs (macOS:
///    `~/Library/Application Support/rustqc/rustqc.yml`), which earlier
///    versions read instead.
/// 3. `RUSTQC_CONFIG` environment variable
/// 4. Explicit `-c` / `--config` CLI flag (highest file-level priority)
///
/// Returns `(path, source_label)` pairs for UI logging.
pub fn collect_config_paths(cli_config: Option<&str>) -> Vec<(PathBuf, &'static str)> {
    let mut paths = Vec::new();

    // 1. XDG system config (lowest priority)
    let xdg_dirs = std::env::var("XDG_CONFIG_DIRS").unwrap_or_else(|_| "/etc/xdg".to_string());
    for dir in xdg_dirs.split(':').filter(|s| !s.is_empty()) {
        let p = Path::new(dir).join("rustqc").join("rustqc.yml");
        if p.is_file() {
            paths.push((p, "system"));
            break; // XDG spec: first match in the directory list wins
        }
    }

    // 2. XDG user config
    let user_paths = user_config_candidates(
        std::env::var_os("XDG_CONFIG_HOME"),
        dirs::home_dir(),
        dirs::config_dir(),
    );
    paths.extend(user_paths.into_iter().filter(|(p, _)| p.is_file()));

    // 3. RUSTQC_CONFIG env var
    if let Ok(env_path) = std::env::var("RUSTQC_CONFIG") {
        if !env_path.is_empty() {
            paths.push((PathBuf::from(env_path), "RUSTQC_CONFIG"));
        }
    }

    // 4. Explicit -c flag (highest priority)
    if let Some(cli_path) = cli_config {
        paths.push((PathBuf::from(cli_path), "-c flag"));
    }

    paths
}

/// User config file candidates, lowest priority first.
///
/// The XDG location is `$XDG_CONFIG_HOME` (ignored when empty or relative, as
/// the spec says), else `~/.config`, on every platform. `dirs::config_dir()`
/// ignores `$XDG_CONFIG_HOME` on macOS and returns `~/Library/Application
/// Support`, so that platform directory is kept as a lower-priority location
/// for configs written there by earlier versions.
fn user_config_candidates(
    xdg_config_home: Option<std::ffi::OsString>,
    home: Option<PathBuf>,
    platform_config_dir: Option<PathBuf>,
) -> Vec<(PathBuf, &'static str)> {
    let config_file = |dir: PathBuf| dir.join("rustqc").join("rustqc.yml");
    let xdg = xdg_config_home
        .map(PathBuf::from)
        .filter(|p| p.is_absolute())
        .or_else(|| home.map(|h| h.join(".config")))
        .map(config_file);
    let mut candidates = Vec::new();
    if let Some(platform) = platform_config_dir.map(config_file) {
        if xdg.as_ref() != Some(&platform) {
            candidates.push((platform, "user, platform config dir"));
        }
    }
    if let Some(xdg) = xdg {
        candidates.push((xdg, "user"));
    }
    candidates
}

/// Load and deep-merge all discovered config files, returning the final [`Config`].
///
/// Files are merged in priority order (lowest first): each subsequent file
/// overrides only the leaf fields it explicitly sets, preserving sibling
/// fields from lower-priority files.
///
/// Returns the merged config, the list of files that were loaded (for
/// diagnostic logging), and the dotted paths of keys that matched no setting
/// (such as `rna.tin.enabeld`), which are ignored so the caller can warn.
#[allow(clippy::type_complexity)]
pub fn load_merged_config(
    cli_config: Option<&str>,
) -> Result<(Config, Vec<(PathBuf, &'static str)>, Vec<String>)> {
    let paths = collect_config_paths(cli_config);
    if paths.is_empty() {
        return Ok((Config::default(), vec![], vec![]));
    }

    let mut merged = Value::Object(serde_json::Map::new());
    for (path, _source) in &paths {
        deep_merge(&mut merged, read_yaml_layer(path)?);
    }

    let (config, unknown_keys) = config_from_merged(merged)?;
    config.rna.validate_chromosome_mapping().with_context(|| {
        let files: Vec<String> = paths.iter().map(|(p, _)| p.display().to_string()).collect();
        format!("Invalid configuration (from {})", files.join(", "))
    })?;
    Ok((config, paths, unknown_keys))
}

/// Most points (preseq) or bins (inner_distance) a parameter range may ask for.
///
/// The defaults ask for 10,000 and 100. The cap turns a typo such as a tiny
/// step into an error up front, instead of a hang and an out-of-memory abort
/// after the whole BAM pass.
const MAX_GRID_POINTS: f64 = 1_000_000.0;

impl RnaConfig {
    /// Check settings that deserialization alone cannot catch.
    ///
    /// Call this after CLI overrides and tool selection, before any GTF or BAM
    /// work. It checks:
    /// - `chromosome_mapping` must not map two GTF chromosomes to the same
    ///   alignment chromosome. Reads are looked up by their alignment name, so
    ///   such a mapping has no single answer.
    /// - the parameters of each enabled tool are in range, so a bad value fails
    ///   at once rather than hanging, panicking or failing after the BAM pass.
    pub fn validate(&self) -> Result<()> {
        self.validate_chromosome_mapping()?;
        self.validate_tool_parameters()
    }

    fn validate_tool_parameters(&self) -> Result<()> {
        if self.preseq.enabled {
            let p = &self.preseq;
            ensure!(
                p.step_size.is_finite() && p.step_size > 0.0,
                "preseq step size must be a positive number (got {}): \
                 check --preseq-step-size or preseq.step_size",
                p.step_size
            );
            ensure!(
                p.max_extrap.is_finite(),
                "preseq max_extrap must be a finite number (got {}): \
                 check --preseq-max-extrap or preseq.max_extrap",
                p.max_extrap
            );
            ensure!(
                p.max_extrap / p.step_size <= MAX_GRID_POINTS,
                "preseq max_extrap / step_size asks for {:.0} extrapolation points \
                 (at most {MAX_GRID_POINTS} allowed): raise the step size or lower max_extrap",
                p.max_extrap / p.step_size
            );
            ensure!(
                p.confidence_level > 0.0 && p.confidence_level < 1.0,
                "preseq.confidence_level must be between 0 and 1, exclusive (got {})",
                p.confidence_level
            );
        }

        if self.tin.enabled {
            ensure!(
                self.tin.sample_size != Some(0),
                "tin.sample_size must be at least 1"
            );
        }

        if self.inner_distance.enabled {
            let d = &self.inner_distance;
            let (lower, upper, step) = (
                d.lower_bound.unwrap_or(-250),
                d.upper_bound.unwrap_or(250),
                d.step.unwrap_or(5),
            );
            ensure!(
                step > 0,
                "inner_distance step must be positive (got {step}): \
                 check --inner-distance-step or inner_distance.step"
            );
            ensure!(
                lower < upper,
                "inner_distance lower bound ({lower}) must be less than its upper bound \
                 ({upper}): check --inner-distance-lower-bound / --inner-distance-upper-bound"
            );
            let bins = (i128::from(upper) - i128::from(lower)) / i128::from(step);
            ensure!(
                upper.checked_add(step).is_some() && bins as f64 <= MAX_GRID_POINTS,
                "inner_distance bounds {lower}..{upper} with step {step} ask for {bins} bins \
                 (at most {MAX_GRID_POINTS} allowed)"
            );
        }

        if self.junction_saturation.enabled {
            let j = &self.junction_saturation;
            for (name, value) in [
                ("percentile_floor", j.percentile_floor),
                ("percentile_ceiling", j.percentile_ceiling),
            ] {
                if let Some(v) = value.filter(|&v| v > 100) {
                    anyhow::bail!(
                        "junction_saturation.{name} (--junction-saturation-{}) must be a \
                         percentage from 0 to 100 (got {v})",
                        name.replace('_', "-")
                    );
                }
            }
            for (name, value) in [
                ("percentile_step", j.percentile_step),
                ("min_coverage", j.min_coverage),
            ] {
                if let Some(v) = value.filter(|&v| u32::try_from(v).is_err()) {
                    anyhow::bail!(
                        "junction_saturation.{name} (--junction-saturation-{}) must be at \
                         most {} (got {v})",
                        name.replace('_', "-"),
                        u32::MAX
                    );
                }
            }
        }
        Ok(())
    }

    /// `chromosome_mapping` must not map two GTF chromosomes to the same
    /// alignment chromosome.
    fn validate_chromosome_mapping(&self) -> Result<()> {
        let mut by_aln: HashMap<&str, Vec<&str>> = HashMap::new();
        for (gtf_name, aln_name) in &self.chromosome_mapping {
            by_aln.entry(aln_name).or_default().push(gtf_name);
        }
        let mut clashes: Vec<String> = by_aln
            .into_iter()
            .filter(|(_, gtf_names)| gtf_names.len() > 1)
            .map(|(aln_name, mut gtf_names)| {
                gtf_names.sort_unstable();
                format!("'{}' <- {}", aln_name, gtf_names.join(", "))
            })
            .collect();
        if !clashes.is_empty() {
            clashes.sort_unstable();
            anyhow::bail!(
                "chromosome_mapping maps several GTF chromosomes to the same alignment \
                 chromosome: {}. Each alignment chromosome may appear only once as a value.",
                clashes.join("; ")
            );
        }
        Ok(())
    }

    /// Build a reverse mapping: alignment chromosome name -> GTF chromosome name.
    ///
    /// The config file maps GTF -> alignment, but at lookup time we need
    /// alignment -> GTF (since the index is keyed by GTF names).
    /// Explicit chromosome_mapping entries take priority over the prefix.
    ///
    /// The mapping should have passed [`RnaConfig::validate`]. If it maps two
    /// GTF names to one alignment name anyway, the GTF name that sorts first
    /// wins, so the result never depends on hash order.
    pub fn alignment_to_gtf_mapping(&self) -> HashMap<String, String> {
        let mut pairs: Vec<(&String, &String)> = self.chromosome_mapping.iter().collect();
        pairs.sort_unstable();
        let mut reverse = HashMap::with_capacity(pairs.len());
        for (gtf_name, aln_name) in pairs {
            reverse
                .entry(aln_name.clone())
                .or_insert_with(|| gtf_name.clone());
        }
        reverse
    }

    /// Returns the chromosome prefix if configured.
    pub fn chromosome_prefix(&self) -> Option<&str> {
        self.chromosome_prefix.as_deref()
    }

    /// Returns true if there is any chromosome name remapping configured
    /// (either an explicit mapping or a prefix).
    pub fn has_chromosome_mapping(&self) -> bool {
        !self.chromosome_mapping.is_empty() || self.chromosome_prefix.is_some()
    }

    /// Returns true if any featureCounts output is enabled.
    pub fn any_featurecounts_output(&self) -> bool {
        let fc = &self.featurecounts;
        fc.counts_file || fc.summary_file
    }

    /// Returns true if any biotype output is enabled.
    pub fn any_biotype_output(&self) -> bool {
        let fc = &self.featurecounts;
        fc.biotype_summary_file || fc.biotype_counts || fc.biotype_counts_mqc || fc.biotype_rrna_mqc
    }

    /// Returns true if any dupRadar output is enabled.
    pub fn any_dupradar_output(&self) -> bool {
        let dr = &self.dupradar;
        dr.dup_matrix
            || dr.intercept_slope
            || dr.density_scatter_plot
            || dr.boxplot
            || dr.expression_histogram
            || dr.multiqc_intercept
            || dr.multiqc_curve
    }

    /// Returns true if any RSeQC tool is enabled.
    pub fn any_rseqc_output(&self) -> bool {
        self.bam_stat.enabled
            || self.infer_experiment.enabled
            || self.read_duplication.enabled
            || self.read_distribution.enabled
            || self.junction_annotation.enabled
            || self.junction_saturation.enabled
            || self.inner_distance.enabled
            || self.tin.enabled
            || self.split_bam.active_bed().is_some()
            || self.gene_body_coverage.enabled
            || self.read_gc.enabled
    }

    /// Returns true if any samtools-compatible output is enabled.
    pub fn any_samtools_output(&self) -> bool {
        self.flagstat.enabled || self.idxstats.enabled || self.samtools_stats.enabled
    }

    /// Returns true if the dupRadar / featureCounts gene counting pass has
    /// any output to feed.
    pub fn any_gene_counting_output(&self) -> bool {
        self.any_dupradar_output() || self.any_featurecounts_output() || self.any_biotype_output()
    }

    /// Turn on exactly the tools in `tools` and turn off every other one.
    ///
    /// dupRadar and featureCounts have no `enabled` toggle: when deselected,
    /// all their output files are switched off; when selected, their
    /// per-file toggles are kept.
    pub fn select_tools(&mut self, tools: &[Tool]) {
        let on = |t: Tool| tools.contains(&t);
        if !on(Tool::Dupradar) {
            self.dupradar = DupradarConfig {
                dup_matrix: false,
                intercept_slope: false,
                density_scatter_plot: false,
                boxplot: false,
                expression_histogram: false,
                multiqc_intercept: false,
                multiqc_curve: false,
            };
        }
        if !on(Tool::Featurecounts) {
            let fc = &mut self.featurecounts;
            fc.counts_file = false;
            fc.summary_file = false;
            fc.biotype_summary_file = false;
            fc.biotype_counts = false;
            fc.biotype_counts_mqc = false;
            fc.biotype_rrna_mqc = false;
        }
        self.qualimap.enabled = on(Tool::Qualimap);
        self.bam_stat.enabled = on(Tool::BamStat);
        self.infer_experiment.enabled = on(Tool::InferExperiment);
        self.read_duplication.enabled = on(Tool::ReadDuplication);
        self.read_distribution.enabled = on(Tool::ReadDistribution);
        self.junction_annotation.enabled = on(Tool::JunctionAnnotation);
        self.junction_saturation.enabled = on(Tool::JunctionSaturation);
        self.inner_distance.enabled = on(Tool::InnerDistance);
        self.tin.enabled = on(Tool::Tin);
        self.gene_body_coverage.enabled = on(Tool::GeneBodyCoverage);
        self.read_gc.enabled = on(Tool::ReadGc);
        self.split_bam.enabled = on(Tool::SplitBam);
        self.preseq.enabled = on(Tool::Preseq);
        self.flagstat.enabled = on(Tool::Flagstat);
        self.idxstats.enabled = on(Tool::Idxstats);
        self.samtools_stats.enabled = on(Tool::SamtoolsStats);
        self.bigwig.enabled = on(Tool::Bigwig);
    }

    /// The tools that will run with this configuration.
    pub fn enabled_tools(&self) -> Vec<Tool> {
        Tool::value_variants()
            .iter()
            .copied()
            .filter(|&t| match t {
                Tool::Dupradar => self.any_dupradar_output(),
                Tool::Featurecounts => self.any_featurecounts_output() || self.any_biotype_output(),
                Tool::Qualimap => self.qualimap.enabled,
                Tool::BamStat => self.bam_stat.enabled,
                Tool::InferExperiment => self.infer_experiment.enabled,
                Tool::ReadDuplication => self.read_duplication.enabled,
                Tool::ReadDistribution => self.read_distribution.enabled,
                Tool::JunctionAnnotation => self.junction_annotation.enabled,
                Tool::JunctionSaturation => self.junction_saturation.enabled,
                Tool::InnerDistance => self.inner_distance.enabled,
                Tool::Tin => self.tin.enabled,
                Tool::GeneBodyCoverage => self.gene_body_coverage.enabled,
                Tool::ReadGc => self.read_gc.enabled,
                Tool::SplitBam => self.split_bam.active_bed().is_some(),
                Tool::Preseq => self.preseq.enabled,
                Tool::Flagstat => self.flagstat.enabled,
                Tool::Idxstats => self.idxstats.enabled,
                Tool::SamtoolsStats => self.samtools_stats.enabled,
                Tool::Bigwig => self.bigwig.enabled,
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // --- Tests for the top-level Config (rna: wrapper) ---

    #[test]
    fn test_split_bam_config() {
        let default = RnaConfig::default();
        assert!(default.split_bam.enabled);
        assert!(!default.split_bam.write_bams);
        assert_eq!(default.split_bam.active_bed(), None);

        let yaml = "rna:\n  split_bam:\n    bed: rrna.bed\n    write_bams: true\n";
        let config: Config = parse_yaml(yaml).unwrap();
        assert_eq!(config.rna.split_bam.active_bed(), Some("rrna.bed"));
        assert!(config.rna.split_bam.write_bams);
        assert!(config.rna.any_rseqc_output());

        let yaml = "rna:\n  split_bam:\n    enabled: false\n    bed: rrna.bed\n";
        let config: Config = parse_yaml(yaml).unwrap();
        assert_eq!(config.rna.split_bam.active_bed(), None);
    }

    #[test]
    fn test_chromosome_mapping_rejects_shared_alignment_name() {
        let yaml = r#"
chromosome_mapping:
  chrM: "MT"
  chrMT: "MT"
  chr1: "1"
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        let err = config.validate().unwrap_err().to_string();
        assert!(err.contains("'MT' <- chrM, chrMT"), "{err}");

        // The reverse mapping is still deterministic: the GTF name that sorts first wins.
        let reverse = config.alignment_to_gtf_mapping();
        assert_eq!(reverse.get("MT").map(String::as_str), Some("chrM"));
        assert_eq!(reverse.get("1").map(String::as_str), Some("chr1"));
    }

    /// Parameters that would hang, panic or fail after the BAM pass are
    /// rejected up front; disabled tools are not checked.
    #[test]
    fn test_validate_rejects_bad_tool_parameters() {
        let check = |yaml: &str| {
            let config: RnaConfig = parse_yaml(yaml).unwrap();
            config.validate().map_err(|e| e.to_string())
        };
        let bad = [
            ("preseq:\n  step_size: 0", "preseq step size"),
            ("preseq:\n  step_size: -1", "preseq step size"),
            ("preseq:\n  step_size: .nan", "preseq step size"),
            ("preseq:\n  max_extrap: .inf", "max_extrap must be a finite"),
            ("preseq:\n  step_size: 0.001", "extrapolation points"),
            ("preseq:\n  confidence_level: 1.0", "confidence_level"),
            ("preseq:\n  confidence_level: 0", "confidence_level"),
            ("tin:\n  sample_size: 0", "tin.sample_size"),
            ("inner_distance:\n  step: 0", "inner_distance step"),
            ("inner_distance:\n  step: -5", "inner_distance step"),
            (
                "inner_distance:\n  lower_bound: 10\n  upper_bound: 10",
                "lower bound (10)",
            ),
            (
                "inner_distance:\n  lower_bound: -9000000000\n  step: 1",
                "bins",
            ),
            (
                "inner_distance:\n  upper_bound: 9223372036854775807",
                "bins",
            ),
            (
                "junction_saturation:\n  percentile_step: 4294967296",
                "percentile_step",
            ),
            (
                "junction_saturation:\n  min_coverage: 4294967296",
                "min_coverage",
            ),
            (
                "junction_saturation:\n  percentile_ceiling: 101",
                "percentile_ceiling",
            ),
            (
                "junction_saturation:\n  percentile_floor: 4294967301",
                "percentile_floor",
            ),
        ];
        for (yaml, expected) in bad {
            let err = check(yaml).expect_err(yaml);
            assert!(err.contains(expected), "{yaml}: {err}");
        }

        let good = [
            "{}",
            "preseq:\n  step_size: 1e4\n  max_extrap: 1e10\n  confidence_level: 0.99",
            "tin:\n  sample_size: 1",
            "inner_distance:\n  lower_bound: -1000\n  upper_bound: 1000\n  step: 1",
            "junction_saturation:\n  percentile_floor: 0\n  percentile_ceiling: 100\n  percentile_step: 0",
            // Disabled tools are not checked.
            "preseq:\n  enabled: false\n  step_size: 0",
            "tin:\n  enabled: false\n  sample_size: 0",
        ];
        for yaml in good {
            check(yaml).unwrap_or_else(|e| panic!("{yaml}: {e}"));
        }
    }

    #[test]
    fn test_chromosome_mapping_one_to_one_is_valid() {
        let yaml = r#"
chromosome_mapping:
  chrM: "MT"
  chr1: "1"
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        config.validate().unwrap();
        assert_eq!(config.alignment_to_gtf_mapping().len(), 2);
    }

    #[test]
    fn test_load_merged_config_rejects_shared_alignment_name() {
        let dir = std::env::temp_dir().join(format!("rustqc_cfg_dup_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("config.yaml");
        std::fs::write(
            &path,
            "rna:\n  chromosome_mapping:\n    chrM: MT\n    chrMT: MT\n",
        )
        .unwrap();
        let err = load_merged_config(Some(path.to_str().unwrap())).unwrap_err();
        let msg = format!("{err:#}");
        std::fs::remove_dir_all(&dir).ok();
        assert!(msg.contains("'MT' <- chrM, chrMT"), "{msg}");
    }

    #[test]
    fn test_top_level_rna_wrapper() {
        let yaml = r#"
rna:
  chromosome_prefix: "chr"
  stranded: reverse
  paired: true
  bam_stat:
    enabled: false
"#;
        let config: Config = parse_yaml(yaml).unwrap();
        assert_eq!(config.rna.chromosome_prefix, Some("chr".to_string()));
        assert_eq!(config.rna.stranded, Some(Strandedness::Reverse));
        assert_eq!(config.rna.paired, Some(true));
        assert!(!config.rna.bam_stat.enabled);
    }

    #[test]
    fn test_empty_top_level_config() {
        let config: Config = parse_yaml("").unwrap();
        // rna section defaults to RnaConfig::default()
        assert!(config.rna.chromosome_mapping.is_empty());
        assert!(config.rna.bam_stat.enabled);
        assert!(config.rna.preseq.enabled);
    }

    #[test]
    fn test_unknown_top_level_fields_ignored() {
        let yaml = r#"
rna:
  chromosome_prefix: "chr"
future_subcommand:
  key: value
"#;
        let config: Config = parse_yaml(yaml).unwrap();
        assert_eq!(config.rna.chromosome_prefix, Some("chr".to_string()));
    }

    // --- Tests for RnaConfig (inner struct) ---

    #[test]
    fn test_empty_rna_config() {
        let config: RnaConfig = parse_yaml("").unwrap();
        assert!(config.chromosome_mapping.is_empty());
        assert!(!config.has_chromosome_mapping());
        // stranded/paired default to None (defer to CLI)
        assert_eq!(config.stranded, None);
        assert_eq!(config.paired, None);
        // flat_output defaults to false (nested subdirectories)
        assert!(!config.flat_output);
        // Defaults: all outputs enabled
        assert!(config.dupradar.dup_matrix);
        assert!(config.featurecounts.counts_file);
        assert_eq!(config.featurecounts.biotype_attribute, "gene_biotype");
        // RSeQC tools all enabled by default
        assert!(config.bam_stat.enabled);
        assert!(config.infer_experiment.enabled);
        assert!(config.read_duplication.enabled);
        assert!(config.read_distribution.enabled);
        assert!(config.junction_annotation.enabled);
        assert!(config.junction_saturation.enabled);
        assert!(config.inner_distance.enabled);
        // samtools-compatible outputs all enabled by default
        assert!(config.flagstat.enabled);
        assert!(config.idxstats.enabled);
        assert!(config.samtools_stats.enabled);
        // preseq enabled by default with standard defaults
        assert!(config.preseq.enabled);
        assert!((config.preseq.max_extrap - 1e10).abs() < 1.0);
        assert!((config.preseq.step_size - 1e6).abs() < 1.0);
        assert_eq!(config.preseq.n_bootstraps, 100);
        assert!((config.preseq.confidence_level - 0.95).abs() < 1e-10);
        assert_eq!(config.preseq.seed, 408);
        assert_eq!(config.preseq.max_terms, 100);
        assert!(!config.preseq.defects);
    }

    #[test]
    fn test_stranded_paired_config() {
        // Defaults: None (defer to CLI)
        let config: RnaConfig = parse_yaml("").unwrap();
        assert_eq!(config.stranded, None);
        assert_eq!(config.paired, None);

        // Explicit values
        let yaml = "stranded: reverse\npaired: true\n";
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.stranded, Some(Strandedness::Reverse));
        assert_eq!(config.paired, Some(true));

        // Unstranded is a valid explicit value
        let yaml = "stranded: unstranded\npaired: false\n";
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.stranded, Some(Strandedness::Unstranded));
        assert_eq!(config.paired, Some(false));

        // Forward stranded
        let yaml = "stranded: forward\n";
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.stranded, Some(Strandedness::Forward));
    }

    #[test]
    fn test_flat_output_config() {
        let yaml = "flat_output: true\n";
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(config.flat_output);

        let yaml = "flat_output: false\n";
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(!config.flat_output);
    }

    #[test]
    fn test_chromosome_mapping() {
        let yaml = r#"
chromosome_mapping:
  chr1: "1"
  chr2: "2"
  chrX: "X"
  chrM: "MT"
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.chromosome_mapping.len(), 4);
        assert_eq!(config.chromosome_mapping.get("chr1").unwrap(), "1");
        assert_eq!(config.chromosome_mapping.get("chrM").unwrap(), "MT");

        let reverse = config.alignment_to_gtf_mapping();
        assert_eq!(reverse.get("1").unwrap(), "chr1");
        assert_eq!(reverse.get("MT").unwrap(), "chrM");
    }

    #[test]
    fn test_unknown_rna_fields_ignored() {
        let yaml = r#"
chromosome_mapping:
  chr1: "1"
future_setting: true
another_section:
  key: value
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.chromosome_mapping.len(), 1);
    }

    #[test]
    fn test_nested_tool_config() {
        let yaml = r#"
dupradar:
  dup_matrix: true
  boxplot: false
featurecounts:
  counts_file: true
  summary_file: false
  biotype_attribute: "gene_type"
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(config.dupradar.dup_matrix);
        assert!(!config.dupradar.boxplot);
        assert!(config.featurecounts.counts_file);
        assert!(!config.featurecounts.summary_file);
        assert_eq!(config.featurecounts.biotype_attribute, "gene_type");
    }

    #[test]
    fn test_disable_all_dupradar() {
        let yaml = r#"
dupradar:
  dup_matrix: false
  intercept_slope: false
  density_scatter_plot: false
  boxplot: false
  expression_histogram: false
  multiqc_intercept: false
  multiqc_curve: false
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(!config.any_dupradar_output());
    }

    #[test]
    fn test_disable_rseqc_tools() {
        let yaml = r#"
bam_stat:
  enabled: false
infer_experiment:
  enabled: false
read_duplication:
  enabled: false
read_distribution:
  enabled: false
junction_annotation:
  enabled: false
junction_saturation:
  enabled: false
inner_distance:
  enabled: false
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(!config.bam_stat.enabled);
        assert!(!config.infer_experiment.enabled);
        assert!(!config.read_duplication.enabled);
        assert!(!config.read_distribution.enabled);
        assert!(!config.junction_annotation.enabled);
        assert!(!config.junction_saturation.enabled);
        assert!(!config.inner_distance.enabled);
    }

    #[test]
    fn test_rseqc_tool_params() {
        let yaml = r#"
infer_experiment:
  enabled: true
  sample_size: 500000
junction_saturation:
  enabled: true
  min_coverage: 5
  percentile_floor: 10
  percentile_ceiling: 95
  percentile_step: 10
inner_distance:
  enabled: true
  sample_size: 2000000
  lower_bound: -500
  upper_bound: 500
  step: 10
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert_eq!(config.infer_experiment.sample_size, Some(500_000));
        assert_eq!(config.junction_saturation.min_coverage, Some(5));
        assert_eq!(config.junction_saturation.percentile_floor, Some(10));
        assert_eq!(config.junction_saturation.percentile_ceiling, Some(95));
        assert_eq!(config.junction_saturation.percentile_step, Some(10));
        assert_eq!(config.inner_distance.sample_size, Some(2_000_000));
        assert_eq!(config.inner_distance.lower_bound, Some(-500));
        assert_eq!(config.inner_distance.upper_bound, Some(500));
        assert_eq!(config.inner_distance.step, Some(10));
    }

    #[test]
    fn test_preseq_config() {
        let yaml = r#"
preseq:
  enabled: true
  seed: 1
  max_segment_length: 500000
  max_extrap: 5000000000
  step_size: 500000
  n_bootstraps: 50
  confidence_level: 0.99
  max_terms: 50
  defects: true
"#;
        let config: RnaConfig = parse_yaml(yaml).unwrap();
        assert!(config.preseq.enabled);
        assert_eq!(config.preseq.seed, 1);
        assert_eq!(config.preseq.max_segment_length, 500_000);
        assert_eq!(config.preseq.max_extrap, 5_000_000_000.0);
        assert_eq!(config.preseq.step_size, 500_000.0);
        assert_eq!(config.preseq.n_bootstraps, 50);
        assert_eq!(config.preseq.confidence_level, 0.99);
        assert_eq!(config.preseq.max_terms, 50);
        assert!(config.preseq.defects);
    }

    // --- Tests for YAML parsing behaviour (must match the previous serde_yaml_ng reading) ---

    /// Parse a YAML document through the same path as one config layer.
    fn config_from_yaml(yaml: &str) -> Result<Config> {
        config_from_merged(parse_yaml::<Value>(yaml)?).map(|(config, _)| config)
    }

    #[test]
    fn test_yaml_1_1_booleans_stay_strings() {
        // `Y`/`N`/`yes`/`on` must not turn into booleans: chrY is a real chromosome.
        let config = config_from_yaml(
            "rna:\n  sample_name: yes\n  chromosome_mapping:\n    chrY: Y\n    chrN: N\n    chrOn: on\n",
        )
        .unwrap();
        assert_eq!(config.rna.sample_name.as_deref(), Some("yes"));
        assert_eq!(config.rna.chromosome_mapping["chrY"], "Y");
        assert_eq!(config.rna.chromosome_mapping["chrN"], "N");
        assert_eq!(config.rna.chromosome_mapping["chrOn"], "on");
        // ... and are still rejected for real boolean fields.
        assert!(config_from_yaml("rna:\n  dupradar:\n    dup_matrix: yes\n").is_err());
    }

    #[test]
    fn test_yaml_odd_numeric_spellings_stay_strings() {
        let config = config_from_yaml(
            "rna:\n  chromosome_mapping:\n    chr1: 007\n    chr2: 1_000\n    chr3: 0X1F\n",
        );
        // Strings in a string-typed map are fine; they are not read as numbers.
        let config = config.unwrap();
        assert_eq!(config.rna.chromosome_mapping["chr1"], "007");
        assert_eq!(config.rna.chromosome_mapping["chr2"], "1_000");
        assert_eq!(config.rna.chromosome_mapping["chr3"], "0X1F");
        // Integer fields do not accept them either.
        assert!(config_from_yaml("rna:\n  preseq:\n    seed: 1_000\n").is_err());
        assert!(config_from_yaml("rna:\n  preseq:\n    seed: 0X1F\n").is_err());
        assert_eq!(
            config_from_yaml("rna:\n  preseq:\n    seed: 0x1F\n")
                .unwrap()
                .rna
                .preseq
                .seed,
            31
        );
    }

    #[test]
    fn test_yaml_numeric_chromosome_keys() {
        let config =
            config_from_yaml("rna:\n  chromosome_mapping:\n    1: chr1\n    2: chr2\n").unwrap();
        assert_eq!(config.rna.chromosome_mapping["1"], "chr1");
        assert_eq!(config.rna.chromosome_mapping["2"], "chr2");
    }

    #[test]
    fn test_yaml_empty_and_null_documents_give_defaults() {
        for yaml in [
            "",
            "# only a comment\n",
            "---\n",
            "~\n",
            "rna:\n",
            "rna: ~\n",
        ] {
            let config = config_from_yaml(yaml).unwrap_or_else(|e| panic!("{yaml:?}: {e:#}"));
            assert!(config.rna.chromosome_mapping.is_empty(), "{yaml:?}");
        }
        let config = config_from_yaml("rna:\n  dupradar: ~\n  preseq:\n").unwrap();
        assert!(config.rna.preseq.enabled);
    }

    #[test]
    fn test_yaml_duplicate_keys_are_rejected() {
        assert!(config_from_yaml("rna:\n  sample_name: a\n  sample_name: b\n").is_err());
        assert!(config_from_yaml("rna:\n  sample_name: a\nrna:\n  sample_name: b\n").is_err());
    }

    #[test]
    fn test_yaml_merge_key_is_an_ordinary_key() {
        // `<<` is not expanded (as before): the anchor's keys are not merged in.
        let config = config_from_yaml(
            "base: &b\n  seed: 7\nrna:\n  preseq:\n    <<: *b\n    max_terms: 9\n",
        )
        .unwrap();
        assert_eq!(config.rna.preseq.max_terms, 9);
        assert_ne!(config.rna.preseq.seed, 7);
    }

    #[test]
    fn test_yaml_multiple_documents_are_rejected() {
        assert!(config_from_yaml("rna:\n  sample_name: a\n---\nrna:\n  sample_name: b\n").is_err());
    }

    // --- Tests for deep_merge ---

    #[test]
    fn test_deep_merge_leaf_override() {
        let mut base: Value = parse_yaml("a: 1\nb: 2").unwrap();
        let overlay: Value = parse_yaml("b: 99").unwrap();
        deep_merge(&mut base, overlay);
        let result: std::collections::HashMap<String, i64> = serde_json::from_value(base).unwrap();
        assert_eq!(result["a"], 1);
        assert_eq!(result["b"], 99);
    }

    #[test]
    fn test_deep_merge_nested_preserves_siblings() {
        let mut base: Value = parse_yaml(
            "rna:\n  preseq:\n    seed: 1\n    n_bootstraps: 200\n  tin:\n    enabled: false",
        )
        .unwrap();
        let overlay: Value = parse_yaml("rna:\n  preseq:\n    seed: 42").unwrap();
        deep_merge(&mut base, overlay);
        let config: Config = serde_json::from_value(base).unwrap();
        assert_eq!(config.rna.preseq.seed, 42);
        assert_eq!(config.rna.preseq.n_bootstraps, 200);
        assert!(!config.rna.tin.enabled);
    }

    #[test]
    fn test_deep_merge_sequence_replaces() {
        let mut base: Value = parse_yaml("items:\n  - a\n  - b").unwrap();
        let overlay: Value = parse_yaml("items:\n  - x").unwrap();
        deep_merge(&mut base, overlay);
        let m = base.as_object().unwrap();
        let items = m.get("items").unwrap().as_array().unwrap();
        assert_eq!(items.len(), 1);
        assert_eq!(items[0].as_str().unwrap(), "x");
    }

    #[test]
    fn test_deep_merge_empty_overlay() {
        let mut base: Value = parse_yaml("a: 1\nb: 2").unwrap();
        let overlay = Value::Object(serde_json::Map::new());
        deep_merge(&mut base, overlay);
        let result: std::collections::HashMap<String, i64> = serde_json::from_value(base).unwrap();
        assert_eq!(result["a"], 1);
        assert_eq!(result["b"], 2);
    }

    #[test]
    fn test_unknown_keys_have_dotted_paths() {
        let yaml = "rna:\n  tin:\n    enabeld: false\nrnaa: {}\n";
        let (_, unknown) = config_from_merged(parse_yaml(yaml).unwrap()).unwrap();
        assert_eq!(unknown, ["rna.tin.enabeld", "rnaa"]);
    }

    #[test]
    fn test_deep_merge_null_overlay_keeps_base() {
        let mut base: Value = parse_yaml("rna:\n  paired: true").unwrap();
        deep_merge(&mut base, parse_yaml("# all commented out").unwrap());
        deep_merge(&mut base, parse_yaml("rna:").unwrap());
        let (config, _) = config_from_merged(base).unwrap();
        assert_eq!(config.rna.paired, Some(true));
    }

    #[test]
    fn test_deep_merge_adds_new_keys() {
        let mut base: Value = parse_yaml("a: 1").unwrap();
        let overlay: Value = parse_yaml("b: 2").unwrap();
        deep_merge(&mut base, overlay);
        let result: std::collections::HashMap<String, i64> = serde_json::from_value(base).unwrap();
        assert_eq!(result["a"], 1);
        assert_eq!(result["b"], 2);
    }

    #[test]
    fn test_deep_merge_three_layers() {
        let mut base: Value =
            parse_yaml("rna:\n  preseq:\n    seed: 1\n    n_bootstraps: 100\n    max_terms: 50")
                .unwrap();
        let layer2: Value =
            parse_yaml("rna:\n  preseq:\n    seed: 2\n    n_bootstraps: 200").unwrap();
        let layer3: Value = parse_yaml("rna:\n  preseq:\n    seed: 3").unwrap();
        deep_merge(&mut base, layer2);
        deep_merge(&mut base, layer3);
        let config: Config = serde_json::from_value(base).unwrap();
        assert_eq!(config.rna.preseq.seed, 3);
        assert_eq!(config.rna.preseq.n_bootstraps, 200);
        assert_eq!(config.rna.preseq.max_terms, 50);
    }

    #[test]
    fn test_collect_config_paths_explicit_only() {
        // Temporarily clear RUSTQC_CONFIG so it doesn't interfere
        let saved = std::env::var("RUSTQC_CONFIG").ok();
        std::env::remove_var("RUSTQC_CONFIG");

        let paths = collect_config_paths(Some("/tmp/nonexistent.yml"));
        // The -c flag should always be last
        assert!(paths.last().unwrap().0 == Path::new("/tmp/nonexistent.yml"));
        assert_eq!(paths.last().unwrap().1, "-c flag");

        // Restore
        if let Some(val) = saved {
            std::env::set_var("RUSTQC_CONFIG", val);
        }
    }

    #[test]
    fn test_user_config_candidates_follow_xdg_on_every_platform() {
        let home = || Some(PathBuf::from("/home/u"));
        let file = |dir: &str| Path::new(dir).join("rustqc").join("rustqc.yml");
        let mac_dir = || Some(PathBuf::from("/home/u/Library/Application Support"));

        // $XDG_CONFIG_HOME wins over ~/.config; the macOS directory stays below it.
        assert_eq!(
            user_config_candidates(Some("/xdg".into()), home(), mac_dir()),
            vec![
                (
                    file("/home/u/Library/Application Support"),
                    "user, platform config dir"
                ),
                (file("/xdg"), "user"),
            ]
        );
        // Unset, empty or relative $XDG_CONFIG_HOME falls back to ~/.config.
        for xdg in [None, Some("".into()), Some("relative/dir".into())] {
            let got = user_config_candidates(xdg, home(), mac_dir());
            assert_eq!(got.last(), Some(&(file("/home/u/.config"), "user")));
        }
        // On Linux the platform directory is the XDG one: listed once.
        assert_eq!(
            user_config_candidates(None, home(), Some(PathBuf::from("/home/u/.config"))),
            vec![(file("/home/u/.config"), "user")]
        );
        assert!(user_config_candidates(None, None, None).is_empty());
    }

    #[test]
    fn test_collect_config_paths_none() {
        // Temporarily clear RUSTQC_CONFIG so it doesn't interfere
        let saved = std::env::var("RUSTQC_CONFIG").ok();
        std::env::remove_var("RUSTQC_CONFIG");

        let paths = collect_config_paths(None);
        // Without explicit config, only auto-discovered XDG paths appear
        for (_path, source) in &paths {
            assert!(matches!(
                *source,
                "system" | "user" | "user, platform config dir"
            ));
        }

        // Restore
        if let Some(val) = saved {
            std::env::set_var("RUSTQC_CONFIG", val);
        }
    }

    fn rna(yaml: &str) -> RnaConfig {
        parse_yaml(yaml).unwrap()
    }

    #[test]
    fn test_bigwig_config() {
        let cfg: RnaConfig = parse_yaml("bigwig: {}").unwrap();
        assert!(cfg.bigwig.enabled);
        assert!(cfg.bigwig.split && cfg.bigwig.du && !cfg.bigwig.bga);
        assert_eq!(
            cfg.bigwig.tracks_for(Strandedness::Unstranded),
            vec![BigwigTrack::Combined]
        );
        assert_eq!(cfg.bigwig.tracks_for(Strandedness::Reverse).len(), 3);

        let yaml = "bigwig:\n  tracks: [forward]\n  split: false\n  du: false\n  scale: 0.5\n  bga: true\n  read_end: 3p\n  fragment_size: 150\n";
        let cfg: RnaConfig = parse_yaml(yaml).unwrap();
        let bw = &cfg.bigwig;
        assert_eq!(
            bw.tracks_for(Strandedness::Unstranded),
            vec![BigwigTrack::Forward]
        );
        assert!(!bw.split && !bw.du && bw.bga);
        assert_eq!(bw.scale, 0.5);
        assert_eq!(bw.read_end, Some(ReadEnd::ThreePrime));
        assert_eq!(bw.fragment_size, Some(150));
    }

    #[test]
    fn test_cram_decode_md_default_is_auto() {
        assert_eq!(RnaConfig::default().cram.decode_md, CramDecodeMd::Auto);
        assert_eq!(rna("{}").cram.decode_md, CramDecodeMd::Auto);
    }

    #[test]
    fn test_cram_decode_md_parses() {
        for (v, want) in [
            ("auto", CramDecodeMd::Auto),
            ("always", CramDecodeMd::Always),
            ("never", CramDecodeMd::Never),
        ] {
            assert_eq!(
                rna(&format!("cram:\n  decode_md: {v}")).cram.decode_md,
                want
            );
        }
        assert!(parse_yaml::<RnaConfig>("cram:\n  decode_md: sometimes").is_err());
    }

    #[test]
    fn test_cram_tags_auto_follows_enabled_tools() {
        let mut c = RnaConfig::default();
        assert!(c.samtools_stats.enabled);
        assert_eq!(c.cram_tags_for_counting(), CramTags::NM);
        assert_eq!(c.cram_tags_for_split_bam(), CramTags::BOTH);
        c.samtools_stats.enabled = false;
        assert_eq!(c.cram_tags_for_counting(), CramTags::NONE);
        // split_bam's writing pass is only run when needed, so it always asks
        assert_eq!(c.cram_tags_for_split_bam(), CramTags::BOTH);
    }

    #[test]
    fn test_cram_tags_always_and_never_ignore_tools() {
        let mut c = RnaConfig::default();
        c.samtools_stats.enabled = false;
        c.cram.decode_md = CramDecodeMd::Always;
        assert_eq!(c.cram_tags_for_counting(), CramTags::BOTH);
        c.samtools_stats.enabled = true;
        c.cram.decode_md = CramDecodeMd::Never;
        assert_eq!(c.cram_tags_for_counting(), CramTags::NONE);
        assert_eq!(c.cram_tags_for_split_bam(), CramTags::NONE);
    }

    #[test]
    fn test_default_enables_every_tool_but_split_bam() {
        let enabled = RnaConfig::default().enabled_tools();
        for &t in Tool::value_variants() {
            assert_eq!(enabled.contains(&t), t != Tool::SplitBam, "{t}");
        }
    }

    #[test]
    fn test_select_tools_overrides_enabled_toggles() {
        let mut c = rna("tin:\n  enabled: false\nflagstat:\n  enabled: false\n");
        c.select_tools(&[Tool::Tin, Tool::SamtoolsStats]);
        assert_eq!(c.enabled_tools(), vec![Tool::Tin, Tool::SamtoolsStats]);
        assert!(!c.any_gene_counting_output());
        assert_eq!(c.cram_tags_for_counting(), CramTags::NM);

        c.select_tools(&[Tool::Flagstat]);
        assert_eq!(c.enabled_tools(), vec![Tool::Flagstat]);
        assert_eq!(c.cram_tags_for_counting(), CramTags::NONE);
    }

    #[test]
    fn test_select_tools_keeps_selected_per_file_toggles() {
        let mut c = rna("dupradar:\n  boxplot: false\n");
        c.select_tools(&[Tool::Dupradar]);
        assert_eq!(c.enabled_tools(), vec![Tool::Dupradar]);
        assert!(!c.dupradar.boxplot);
        assert!(c.dupradar.dup_matrix);
        assert!(!c.any_featurecounts_output() && !c.any_biotype_output());
        assert!(c.any_gene_counting_output());
    }

    #[test]
    fn test_tools_needing_gtf() {
        let no_gtf = [
            Tool::BamStat,
            Tool::ReadDuplication,
            Tool::ReadGc,
            Tool::SplitBam,
            Tool::Preseq,
            Tool::Flagstat,
            Tool::Idxstats,
            Tool::SamtoolsStats,
            Tool::Bigwig,
        ];
        for &t in Tool::value_variants() {
            assert_eq!(t.needs_gtf(), !no_gtf.contains(&t), "{t}");
        }
    }

    #[test]
    fn test_tools_config_list() {
        let c = rna("tools: [samtools_stats, read_gc]\n");
        assert_eq!(c.tools, Some(vec![Tool::SamtoolsStats, Tool::ReadGc]));
        let err = parse_yaml::<RnaConfig>("tools: [samtools-stats]")
            .unwrap_err()
            .to_string();
        assert!(err.contains("samtools_stats"), "{err}");
        assert_eq!(Tool::GeneBodyCoverage.to_string(), "gene_body_coverage");
    }
}
