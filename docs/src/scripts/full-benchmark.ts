// Whole-workflow benchmark (scripts/benchmark_all.py on one AWS instance), from
// src/data/full-benchmark.json: the upstream tools as nf-core/rnaseq runs them,
// and RustQC's default run.
import data from "../data/full-benchmark.json";

export type Step = { wall_s: number; cpu_s: number; rss_gb: number; threads: number };
export const bench = data;
export const upstream = data.upstream as Record<string, Step>;

export const LABELS: Record<string, string> = {
  samtools_index: "samtools index",
  gtf2bed: "GTF to BED12 (for RSeQC)",
  samtools_idxstats: "samtools idxstats",
  samtools_flagstat: "samtools flagstat",
  samtools_stats: "samtools stats",
  featurecounts: "featureCounts",
  bam_stat: "RSeQC bam_stat",
  infer_experiment: "RSeQC infer_experiment",
  inner_distance: "RSeQC inner_distance",
  junction_annotation: "RSeQC junction_annotation",
  junction_saturation: "RSeQC junction_saturation",
  read_distribution: "RSeQC read_distribution",
  read_duplication: "RSeQC read_duplication",
  read_gc: "RSeQC read_GC",
  split_bam: "RSeQC split_bam",
  preseq: "preseq lc_extrap",
  bigwig: "bigWig (bedtools genomecov + UCSC)",
  samtools_sort_n: "samtools sort -n (for Qualimap)",
  qualimap: "Qualimap rnaseq",
  dupradar: "dupRadar",
  tin: "RSeQC tin.py",
  genebody_coverage: "RSeQC geneBody_coverage",
};

// RustQC needs an index too, and runs split_bam only when given a BED file, so
// neither counts towards the comparison with its default run.
export const NOT_COMPARED = ["samtools_index", "split_bam"];
const compared = Object.entries(upstream).filter(([name]) => !NOT_COMPARED.includes(name));

export const traditional = {
  wall_s: compared.reduce((t, [, s]) => t + s.wall_s, 0),
  cpu_s: compared.reduce((t, [, s]) => t + s.cpu_s, 0),
};
export const rustqc = data.scaling.find((s) => s.threads === data.rustqc.threads)!;
export type Run = { wall_s: number; cpu_s: number; cores: number; rss_gb: number };
const perTool = data.per_tool as Record<string, Record<string, Run>>;
/** RustQC with only this tool selected (`--tools <tool>`), same machine and threads. */
export const rustqcTool = (tool: string) => perTool[data.rustqc.version][tool];

/** Memory as "90 MB" below 0.1 GB, else "1.6 GB". */
export const gb = (v: number) => (v < 0.1 ? `${Math.max(1, Math.round(v * 1000))} MB` : `${v.toFixed(1)} GB`);

/** Duration as "11h 16m", "5m 34s" or "4s". */
export const dur = (s: number) => {
  const t = Math.round(s);
  if (t >= 3600) {
    const m = Math.round(t / 60);
    return `${Math.floor(m / 60)}h ${m % 60}m`;
  }
  if (t >= 60) return `${Math.floor(t / 60)}m ${t % 60}s`;
  return t < 1 ? "<1s" : `${t}s`;
};
