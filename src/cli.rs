//! Command-line interface definition for RustQC.
//!
//! Provides a subcommand-based CLI. The `rna` subcommand runs all RNA-Seq QC
//! analyses in a single pass: dupRadar duplication rate analysis, featureCounts-
//! compatible output, RSeQC-equivalent metrics (bam_stat, infer_experiment,
//! read_duplication, read_distribution, junction_annotation, junction_saturation,
//! inner_distance), TIN (Transcript Integrity Number), preseq library complexity
//! extrapolation, samtools-compatible outputs (flagstat, idxstats, stats),
//! Qualimap RNA-seq QC, and nf-core/rnaseq-compatible bigWig coverage tracks.
//! `--tools` runs only the named analyses; tools can also be disabled via the
//! YAML config file. The GTF annotation is needed only by the tools that use it.

use clap::{CommandFactory, Parser, Subcommand};

use rustqc::config::{BigwigTrack, CramDecodeMd, ReadEnd, Tool};
use rustqc::Strandedness;

/// Fast quality control tools for sequencing data, written in Rust.
#[derive(Parser, Debug)]
#[command(name = "rustqc", version, about, long_about = None)]
pub struct Cli {
    /// The analysis subcommand to run.
    #[command(subcommand)]
    pub command: Commands,
}

/// Available analysis subcommands.
#[derive(Subcommand, Debug)]
pub enum Commands {
    /// RNA-Seq QC — single-pass analysis of BAM/SAM/CRAM files.
    ///
    /// Runs featureCounts, dupRadar, Qualimap, bigWig coverage tracks, samtools stats, and RSeQC
    /// analyses in one pass. Requires duplicate-marked (not removed) alignments,
    /// and a GTF annotation for the annotation-based tools.
    Rna(RnaArgs),
}

/// Arguments for the `rna` subcommand.
#[derive(Parser, Debug)]
#[command(
    next_line_help = false,
    term_width = 120,
    help_template = "\
{about-with-newline}
{usage-heading} {usage}

{all-args}"
)]
pub struct RnaArgs {
    // ── Input / Output ──────────────────────────────────────────────────
    /// Duplicate-marked alignment file(s)
    #[arg(value_name = "INPUT", num_args = 1.., required = true, help_heading = "Input / Output")]
    pub input: Vec<String>,

    /// GTF gene annotation (plain or .gz); needed by annotation-based tools
    #[arg(
        short,
        long,
        value_name = "GTF",
        env = "RUSTQC_GTF",
        help_heading = "Input / Output"
    )]
    pub gtf: Option<String>,

    /// Reference FASTA (required for CRAM)
    #[arg(
        short,
        long,
        value_name = "FASTA",
        env = "RUSTQC_REFERENCE",
        help_heading = "Input / Output"
    )]
    pub reference: Option<String>,

    /// Output directory [default: .]
    #[arg(
        short,
        long,
        default_value = ".",
        hide_default_value = true,
        env = "RUSTQC_OUTDIR",
        help_heading = "Input / Output"
    )]
    pub outdir: String,

    /// Override sample name for output filenames (default: derived from BAM filename)
    #[arg(
        long,
        value_name = "NAME",
        env = "RUSTQC_SAMPLE_NAME",
        help_heading = "Input / Output"
    )]
    pub sample_name: Option<String>,

    /// Skip tool subdirectories (multi-input Qualimap reports still use sample directories)
    #[arg(
        long,
        value_name = "BOOL",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "true",
        env = "RUSTQC_FLAT_OUTPUT",
        help_heading = "Input / Output"
    )]
    pub flat_output: Option<bool>,

    /// YAML configuration file (see also: RUSTQC_CONFIG env var)
    #[arg(short, long, value_name = "CONFIG", help_heading = "Input / Output")]
    pub config: Option<String>,

    /// JSON summary path (use "-" for stdout)
    #[arg(short = 'j', long = "json-summary", value_name = "PATH", num_args = 0..=1, require_equals = true, default_missing_value = "", env = "RUSTQC_JSON_SUMMARY", help_heading = "Input / Output")]
    pub json_summary: Option<String>,

    // ── Library ─────────────────────────────────────────────────────────
    /// Strandedness: unstranded, forward, reverse
    #[arg(
        short,
        long,
        value_enum,
        env = "RUSTQC_STRANDED",
        help_heading = "Library"
    )]
    pub stranded: Option<Strandedness>,

    /// Paired-end reads
    #[arg(
        short,
        long,
        value_name = "BOOL",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "true",
        env = "RUSTQC_PAIRED",
        help_heading = "Library"
    )]
    pub paired: Option<bool>,

    // ── General ─────────────────────────────────────────────────────────
    /// Run only these tools (comma-separated or repeated) [default: all]
    #[arg(
        long,
        value_enum,
        value_delimiter = ',',
        value_name = "TOOLS",
        env = "RUSTQC_TOOLS",
        help_heading = "General"
    )]
    pub tools: Option<Vec<Tool>>,

    /// Number of threads [default: 1]
    #[arg(
        short,
        long,
        default_value_t = 1,
        hide_default_value = true,
        env = "RUSTQC_THREADS",
        help_heading = "General"
    )]
    pub threads: usize,

    /// MAPQ cutoff for quality filtering [default: 30]
    #[arg(
        short = 'Q',
        long = "mapq",
        default_value_t = 30,
        hide_default_value = true,
        env = "RUSTQC_MAPQ",
        help_heading = "General"
    )]
    pub mapq_cut: u8,

    /// GTF attribute for biotype grouping
    #[arg(
        long,
        value_name = "ATTR",
        env = "RUSTQC_BIOTYPE_ATTRIBUTE",
        help_heading = "General"
    )]
    pub biotype_attribute: Option<String>,

    /// featureCounts: count multi-mapping reads (like featureCounts -M)
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_COUNT_MULTI_MAPPING",
        help_heading = "General"
    )]
    pub count_multi_mapping: bool,

    /// featureCounts: count reads for every overlapping feature (like -O)
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_COUNT_MULTI_OVERLAPPING",
        help_heading = "General"
    )]
    pub count_multi_overlapping: bool,

    /// Skip duplicate-marking check
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_DUP_CHECK",
        help_heading = "General"
    )]
    pub skip_dup_check: bool,

    /// Suppress output except warnings/errors
    #[arg(
        short = 'q',
        long,
        conflicts_with = "verbose",
        env = "RUSTQC_QUIET",
        help_heading = "General"
    )]
    pub quiet: bool,

    /// Show additional detail
    #[arg(
        short = 'v',
        long,
        conflicts_with = "quiet",
        env = "RUSTQC_VERBOSE",
        help_heading = "General"
    )]
    pub verbose: bool,

    // ── Tool parameters ─────────────────────────────────────────────────
    /// infer_experiment: maximum usable reads [default: all reads]
    #[arg(
        long = "infer-experiment-sample-size",
        value_name = "N",
        env = "RUSTQC_INFER_EXPERIMENT_SAMPLE_SIZE",
        help_heading = "Tool parameters"
    )]
    pub infer_experiment_sample_size: Option<u64>,

    /// junction_annotation: min intron size [default: 50]
    #[arg(
        long = "min-intron",
        value_name = "N",
        env = "RUSTQC_MIN_INTRON",
        help_heading = "Tool parameters"
    )]
    pub min_intron: Option<u64>,

    /// junction_saturation: random seed for reproducible results
    #[arg(
        long = "junction-saturation-seed",
        value_name = "N",
        env = "RUSTQC_JUNCTION_SATURATION_SEED",
        help_heading = "Tool parameters"
    )]
    pub junction_saturation_seed: Option<u64>,

    /// junction_saturation: min coverage [default: 1]
    #[arg(
        long = "junction-saturation-min-coverage",
        value_name = "N",
        env = "RUSTQC_JUNCTION_SATURATION_MIN_COVERAGE",
        help_heading = "Tool parameters"
    )]
    pub junction_saturation_min_coverage: Option<u64>,

    /// junction_saturation: start % [default: 5]
    #[arg(
        long = "junction-saturation-percentile-floor",
        value_name = "N",
        env = "RUSTQC_JUNCTION_SATURATION_PERCENTILE_FLOOR",
        help_heading = "Tool parameters"
    )]
    pub junction_saturation_percentile_floor: Option<u64>,

    /// junction_saturation: end % [default: 100]
    #[arg(
        long = "junction-saturation-percentile-ceiling",
        value_name = "N",
        env = "RUSTQC_JUNCTION_SATURATION_PERCENTILE_CEILING",
        help_heading = "Tool parameters"
    )]
    pub junction_saturation_percentile_ceiling: Option<u64>,

    /// junction_saturation: step % [default: 5]
    #[arg(
        long = "junction-saturation-percentile-step",
        value_name = "N",
        env = "RUSTQC_JUNCTION_SATURATION_PERCENTILE_STEP",
        help_heading = "Tool parameters"
    )]
    pub junction_saturation_percentile_step: Option<u64>,

    /// inner_distance: sample size [default: 1000000]
    #[arg(
        long = "inner-distance-sample-size",
        value_name = "N",
        env = "RUSTQC_INNER_DISTANCE_SAMPLE_SIZE",
        help_heading = "Tool parameters"
    )]
    pub inner_distance_sample_size: Option<u64>,

    /// inner_distance: lower bound [default: -250]
    #[arg(
        long = "inner-distance-lower-bound",
        value_name = "N",
        allow_hyphen_values = true,
        env = "RUSTQC_INNER_DISTANCE_LOWER_BOUND",
        help_heading = "Tool parameters"
    )]
    pub inner_distance_lower_bound: Option<i64>,

    /// inner_distance: upper bound [default: 250]
    #[arg(
        long = "inner-distance-upper-bound",
        value_name = "N",
        allow_hyphen_values = true,
        env = "RUSTQC_INNER_DISTANCE_UPPER_BOUND",
        help_heading = "Tool parameters"
    )]
    pub inner_distance_upper_bound: Option<i64>,

    /// inner_distance: bin width [default: 5]
    #[arg(
        long = "inner-distance-step",
        value_name = "N",
        allow_hyphen_values = true,
        env = "RUSTQC_INNER_DISTANCE_STEP",
        help_heading = "Tool parameters"
    )]
    pub inner_distance_step: Option<i64>,

    /// TIN: no effect (TIN output is deterministic); kept for compatibility
    #[arg(
        long = "tin-seed",
        hide = true,
        value_name = "N",
        env = "RUSTQC_TIN_SEED",
        help_heading = "Tool parameters"
    )]
    pub tin_seed: Option<u64>,

    /// Skip TIN analysis
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_TIN",
        help_heading = "Tool parameters"
    )]
    pub skip_tin: bool,

    /// Skip gene body coverage profiling
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_GENE_BODY_COVERAGE",
        help_heading = "Tool parameters"
    )]
    pub skip_gene_body_coverage: bool,

    /// Skip read GC distribution
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_READ_GC",
        help_heading = "Tool parameters"
    )]
    pub skip_read_gc: bool,

    /// Skip read duplication analysis
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_READ_DUPLICATION",
        help_heading = "Tool parameters"
    )]
    pub skip_read_duplication: bool,

    /// Skip preseq library complexity analysis
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_PRESEQ",
        help_heading = "Tool parameters"
    )]
    pub skip_preseq: bool,

    /// preseq: random seed for bootstrap CIs
    #[arg(
        long = "preseq-seed",
        value_name = "N",
        env = "RUSTQC_PRESEQ_SEED",
        help_heading = "Tool parameters"
    )]
    pub preseq_seed: Option<u32>,

    /// preseq: max extrapolation depth
    #[arg(
        long = "preseq-max-extrap",
        value_name = "N",
        env = "RUSTQC_PRESEQ_MAX_EXTRAP",
        help_heading = "Tool parameters"
    )]
    pub preseq_max_extrap: Option<f64>,

    /// preseq: step size between points
    #[arg(
        long = "preseq-step-size",
        value_name = "N",
        env = "RUSTQC_PRESEQ_STEP_SIZE",
        help_heading = "Tool parameters"
    )]
    pub preseq_step_size: Option<f64>,

    /// preseq: bootstrap replicates for CIs
    #[arg(
        long = "preseq-n-bootstraps",
        value_name = "N",
        env = "RUSTQC_PRESEQ_N_BOOTSTRAPS",
        help_heading = "Tool parameters"
    )]
    pub preseq_n_bootstraps: Option<u32>,

    /// preseq: max segment length for PE merging
    #[arg(
        long = "preseq-seg-len",
        value_name = "N",
        env = "RUSTQC_PRESEQ_SEG_LEN",
        help_heading = "Tool parameters"
    )]
    pub preseq_seg_len: Option<i64>,

    /// split_bam: BED12 of regions (e.g. rRNA) to classify reads against
    #[arg(
        long = "split-bam-bed",
        value_name = "BED",
        env = "RUSTQC_SPLIT_BAM_BED",
        help_heading = "Tool parameters"
    )]
    pub split_bam_bed: Option<String>,

    /// CRAM: regenerate NM/MD tags (auto = only those a tool needs)
    #[arg(
        long = "cram-decode-md",
        value_enum,
        value_name = "MODE",
        env = "RUSTQC_CRAM_DECODE_MD",
        help_heading = "Input / Output"
    )]
    pub cram_decode_md: Option<CramDecodeMd>,

    /// split_bam: also write .in/.ex/.junk BAMs (extra pass)
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SPLIT_BAM_WRITE_BAMS",
        help_heading = "Tool parameters"
    )]
    pub split_bam_write_bams: bool,

    /// Skip bigWig coverage tracks
    #[arg(
        long,
        default_value_t = false,
        env = "RUSTQC_SKIP_BIGWIG",
        help_heading = "bigWig coverage tracks"
    )]
    pub skip_bigwig: bool,

    /// Tracks to write [default: combined, plus forward,reverse if stranded]
    #[arg(
        long = "bigwig-tracks",
        value_enum,
        value_delimiter = ',',
        value_name = "TRACKS",
        env = "RUSTQC_BIGWIG_TRACKS",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_tracks: Option<Vec<BigwigTrack>>,

    /// Split reads at introns, genomecov -split [default: true]
    #[arg(
        long = "bigwig-split",
        value_name = "BOOL",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "true",
        env = "RUSTQC_BIGWIG_SPLIT",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_split: Option<bool>,

    /// Flip read 2 strand for stranded tracks, genomecov -du [default: true]
    #[arg(
        long = "bigwig-du",
        value_name = "BOOL",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "true",
        env = "RUSTQC_BIGWIG_DU",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_du: Option<bool>,

    /// Multiply depths by a factor, genomecov -scale [default: 1]
    #[arg(
        long = "bigwig-scale",
        value_name = "FLOAT",
        env = "RUSTQC_BIGWIG_SCALE",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_scale: Option<f32>,

    /// Also write zero-coverage spans, genomecov -bga [default: false]
    #[arg(
        long = "bigwig-bga",
        value_name = "BOOL",
        num_args = 0..=1,
        require_equals = true,
        default_missing_value = "true",
        env = "RUSTQC_BIGWIG_BGA",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_bga: Option<bool>,

    /// Count only one read end, genomecov -5 / -3
    #[arg(
        long = "bigwig-read-end",
        value_enum,
        value_name = "END",
        env = "RUSTQC_BIGWIG_READ_END",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_read_end: Option<ReadEnd>,

    /// Extend reads to a fixed fragment size, genomecov -fs
    #[arg(
        long = "bigwig-fragment-size",
        value_name = "N",
        env = "RUSTQC_BIGWIG_FRAGMENT_SIZE",
        help_heading = "bigWig coverage tracks"
    )]
    pub bigwig_fragment_size: Option<u32>,
}

/// The `rustqc` command, with a `long_version` that includes the git commit,
/// build timestamp, and CPU info line, shown when the user runs `rustqc --version`.
pub fn command() -> clap::Command {
    let long_version: &'static str = Box::leak(
        format!(
            "{} ({}, built {})\n{}",
            env!("CARGO_PKG_VERSION"),
            env!("GIT_SHORT_HASH"),
            env!("BUILD_TIMESTAMP"),
            rustqc::cpu::cpu_info_line(),
        )
        .into_boxed_str(),
    );
    Cli::command().long_version(long_version)
}

/// Parse command-line arguments and return the Cli struct.
#[cfg(not(target_family = "wasm"))]
pub fn parse_args() -> Cli {
    use clap::FromArgMatches;

    let matches = command().get_matches();
    Cli::from_arg_matches(&matches).expect("clap arg matching failed")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_rna_default_args_gtf() {
        // Test that defaults are sensible with a GTF annotation
        let cli = Cli::parse_from(["rustqc", "rna", "test.bam", "--gtf", "genes.gtf"]);
        match cli.command {
            Commands::Rna(args) => {
                assert_eq!(args.input, vec!["test.bam"]);
                assert_eq!(args.gtf.as_deref(), Some("genes.gtf"));
                assert_eq!(args.tools, None);
                assert_eq!(args.stranded, None);
                assert_eq!(args.paired, None);
                assert_eq!(args.flat_output, None);
                assert_eq!(args.threads, 1);
                assert_eq!(args.outdir, ".");
                assert!(args.biotype_attribute.is_none());
                assert_eq!(args.mapq_cut, 30);
                assert_eq!(args.infer_experiment_sample_size, None);
                assert_eq!(args.min_intron, None);
                assert_eq!(args.inner_distance_step, None);
                assert_eq!(args.split_bam_bed, None);
                assert!(!args.count_multi_mapping);
                assert!(!args.count_multi_overlapping);
                assert!(!args.split_bam_write_bams);
                assert_eq!(args.cram_decode_md, None);
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_rna_multiple_bams() {
        // Test that multiple BAM files are accepted
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "a.bam",
            "b.bam",
            "c.bam",
            "--gtf",
            "genes.gtf",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert_eq!(args.input, vec!["a.bam", "b.bam", "c.bam"]);
                assert_eq!(args.gtf.as_deref(), Some("genes.gtf"));
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_rna_paired_and_flat_output_can_be_switched_off() {
        let parse = |flags: &[&str]| {
            let argv = ["rustqc", "rna", "t.bam", "-o", "out"].iter().chain(flags);
            let Commands::Rna(args) = Cli::try_parse_from(argv).unwrap().command;
            (args.paired, args.flat_output)
        };
        assert_eq!(parse(&[]), (None, None));
        assert_eq!(parse(&["-p", "--flat-output"]), (Some(true), Some(true)));
        assert_eq!(parse(&["--paired", "t2.bam"]).0, Some(true));
        assert_eq!(
            parse(&["--paired=false", "--flat-output=false"]),
            (Some(false), Some(false))
        );
        assert_eq!(parse(&["-p=false"]).0, Some(false));
    }

    #[test]
    fn test_rna_gtf_all_args() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "test.bam",
            "--gtf",
            "genes.gtf",
            "--stranded",
            "reverse",
            "--paired",
            "--threads",
            "4",
            "--outdir",
            "/tmp/out",
            "--reference",
            "genome.fa",
            "-Q",
            "20",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert_eq!(args.gtf.as_deref(), Some("genes.gtf"));
                assert_eq!(args.stranded, Some(Strandedness::Reverse));
                assert_eq!(args.paired, Some(true));
                assert_eq!(args.threads, 4);
                assert_eq!(args.outdir, "/tmp/out");
                assert_eq!(args.reference, Some("genome.fa".to_string()));
                assert_eq!(args.mapq_cut, 20);
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_rna_cram_decode_md() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "t.bam",
            "--gtf",
            "g.gtf",
            "--cram-decode-md",
            "always",
        ]);
        match cli.command {
            Commands::Rna(args) => assert_eq!(args.cram_decode_md, Some(CramDecodeMd::Always)),
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
        assert!(Cli::try_parse_from([
            "rustqc",
            "rna",
            "t.bam",
            "--gtf",
            "g.gtf",
            "--cram-decode-md",
            "bogus",
        ])
        .is_err());
    }

    /// `--gtf` is optional at parse time; `run_rna` checks it against the
    /// selected tools.
    #[test]
    fn test_rna_gtf_optional() {
        let Commands::Rna(args) = Cli::parse_from(["rustqc", "rna", "test.bam"]).command;
        assert_eq!(args.gtf, None);
    }

    fn parse_tools(flags: &[&str]) -> Result<Option<Vec<Tool>>, clap::Error> {
        let argv = ["rustqc", "rna", "t.bam"].iter().chain(flags);
        Cli::try_parse_from(argv).map(|cli| {
            let Commands::Rna(args) = cli.command;
            args.tools
        })
    }

    #[test]
    fn test_rna_tools_comma_separated_and_repeated() {
        assert_eq!(
            parse_tools(&["--tools", "samtools_stats,flagstat", "--tools", "read_gc"]).unwrap(),
            Some(vec![Tool::SamtoolsStats, Tool::Flagstat, Tool::ReadGc])
        );
        assert_eq!(
            parse_tools(&["--tools=gene_body_coverage"]).unwrap(),
            Some(vec![Tool::GeneBodyCoverage])
        );
    }

    #[test]
    fn test_rna_tools_accepts_every_config_section_name() {
        for name in [
            "dupradar",
            "featurecounts",
            "qualimap",
            "bam_stat",
            "infer_experiment",
            "read_duplication",
            "read_distribution",
            "junction_annotation",
            "junction_saturation",
            "inner_distance",
            "tin",
            "gene_body_coverage",
            "read_gc",
            "split_bam",
            "preseq",
            "flagstat",
            "idxstats",
            "samtools_stats",
            "bigwig",
        ] {
            let tools = parse_tools(&["--tools", name]).unwrap().unwrap();
            assert_eq!(tools.len(), 1);
            assert_eq!(tools[0].to_string(), name);
        }
    }

    #[test]
    fn test_rna_tools_unknown_name_lists_valid_names() {
        let err = parse_tools(&["--tools", "flagstat,samtools-stats"])
            .unwrap_err()
            .to_string();
        assert!(err.contains("samtools-stats"), "{err}");
        assert!(err.contains("samtools_stats"), "{err}");
        assert!(err.contains("gene_body_coverage"), "{err}");
    }

    #[test]
    fn test_rna_rseqc_params() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "test.bam",
            "--gtf",
            "genes.gtf",
            "--infer-experiment-sample-size",
            "500000",
            "--min-intron",
            "100",
            "--junction-saturation-min-coverage",
            "5",
            "--inner-distance-lower-bound",
            "-500",
            "--inner-distance-upper-bound",
            "500",
            "--inner-distance-step",
            "10",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert_eq!(args.infer_experiment_sample_size, Some(500_000));
                assert_eq!(args.min_intron, Some(100));
                assert_eq!(args.junction_saturation_min_coverage, Some(5));
                assert_eq!(args.inner_distance_lower_bound, Some(-500));
                assert_eq!(args.inner_distance_upper_bound, Some(500));
                assert_eq!(args.inner_distance_step, Some(10));
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_rna_preseq_params() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "test.bam",
            "--gtf",
            "genes.gtf",
            "--preseq-max-extrap",
            "5000000000",
            "--preseq-step-size",
            "500000",
            "--preseq-n-bootstraps",
            "200",
            "--preseq-seg-len",
            "100000000",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert!(!args.skip_preseq);
                assert_eq!(args.preseq_max_extrap, Some(5_000_000_000.0));
                assert_eq!(args.preseq_step_size, Some(500_000.0));
                assert_eq!(args.preseq_n_bootstraps, Some(200));
                assert_eq!(args.preseq_seg_len, Some(100_000_000));
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_tin_seed_is_hidden_but_accepted() {
        let cmd = Cli::command();
        let rna = cmd.find_subcommand("rna").unwrap();
        let arg = rna.get_arguments().find(|a| a.get_id() == "tin_seed");
        assert!(arg.expect("--tin-seed must still exist").is_hide_set());
    }

    #[test]
    fn test_rna_tool_seeds() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "test.bam",
            "--gtf",
            "genes.gtf",
            "--preseq-seed",
            "1",
            "--tin-seed",
            "2",
            "--junction-saturation-seed",
            "3",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert_eq!(args.preseq_seed, Some(1));
                assert_eq!(args.tin_seed, Some(2));
                assert_eq!(args.junction_saturation_seed, Some(3));
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }

    #[test]
    fn test_rna_skip_preseq() {
        let cli = Cli::parse_from([
            "rustqc",
            "rna",
            "test.bam",
            "--gtf",
            "genes.gtf",
            "--skip-preseq",
        ]);
        match cli.command {
            Commands::Rna(args) => {
                assert!(args.skip_preseq);
            }
            #[allow(unreachable_patterns)]
            _ => panic!("Expected Rna subcommand"),
        }
    }
}
