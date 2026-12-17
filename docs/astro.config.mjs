// @ts-check
import { defineConfig } from "astro/config";
import starlight from "@astrojs/starlight";
import catppuccin from "@catppuccin/starlight";
import starlightImageZoom from "starlight-image-zoom";

// https://astro.build/config
const site = process.env.SITE_URL || "https://seqeralabs.github.io/RustQC";
const base = process.env.BASE_PATH || "/RustQC/";

export default defineConfig({
  site,
  base,
  integrations: [
    starlight({
      expressiveCode: {
        defaultProps: {
          frame: "none",
        },
      },
      title: "RustQC",
      head: [
        {
          tag: "meta",
          attrs: {
            property: "og:image",
            content: `${site}/og-image.png`,
          },
        },
      ],
      logo: {
        src: "./src/assets/RustQC-icon.svg",
      },
      favicon: "/favicon.svg",
      social: [
        {
          icon: "github",
          label: "GitHub",
          href: "https://github.com/seqeralabs/RustQC",
        },
      ],
      sidebar: [
        {
          label: "Getting Started",
          items: [
            { label: "Introduction", slug: "getting-started/introduction" },
            { label: "Installation", slug: "getting-started/installation" },
            { label: "Quick Start", slug: "getting-started/quickstart" },
            { label: "Run in Your Browser", slug: "run" },
          ],
        },
        {
          label: "Usage",
          items: [
            { label: "CLI Reference", slug: "usage/cli-reference" },
            {
              label: "Configuration File",
              slug: "usage/configuration",
            },
            { label: "Output Accuracy", slug: "usage/accuracy" },
            { label: "Performance & Tuning", slug: "usage/performance" },
            { label: "Rust Library", slug: "usage/library" },
          ],
        },
        {
          label: "RNA",
          items: [
            { label: "Benchmark Details", slug: "rna/benchmark-details" },
            { label: "dupRadar", slug: "rna/dupradar" },
            { label: "featureCounts", slug: "rna/featurecounts" },
            { label: "RSeQC", slug: "rna/rseqc" },
            { label: "Qualimap", slug: "rna/qualimap" },
            { label: "bigWig", slug: "rna/bigwig" },
            { label: "Preseq", slug: "rna/preseq" },
            { label: "Samtools", slug: "rna/samtools" },
          ],
        },
        {
          label: "Changelog",
          items: [
            { label: "RustQC 1.0", slug: "changelog/v1-0" },
            { label: "RustQC 0.1", slug: "changelog/v0-1" },
          ],
        },
        {
          label: "About",
          items: [
            {
              label: "Credits & Citation",
              slug: "about/credits",
            },
            {
              label: "AI & Provenance",
              slug: "about/ai-statement",
            },
            {
              label: "Contributing",
              slug: "about/contributing",
            },
          ],
        },
      ],
      components: {
        Footer: "./src/components/Footer.astro",
      },
      customCss: ["./src/styles/custom.css"],
      plugins: [
        catppuccin({
          dark: { flavor: "mocha", accent: "peach" },
          light: { flavor: "latte", accent: "peach" },
        }),
        starlightImageZoom(),
      ],
    }),
  ],
});
