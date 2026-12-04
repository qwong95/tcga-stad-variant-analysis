# Somatic Mutation Landscape of TCGA Gastric Adenocarcinoma

Scala 3.3.7 / sbt 1.10.7. No Spark or external library dependencies. Install JDK 17 and sbt, then open PowerShell in the extracted project directory.

## Quick start

```powershell
java -version
sbt compile
sbt "Test / runMain PipelineSmokeTest"
sbt "runMain pipeline.MainPipeline examples/maf data/processed/smoke"
```

Synthetic example: four input rows, three observed patients, two distinct non-silent TP53 events, and one patient with only a silent call. Coordinates and identifiers are fictional.

Copy your 434 extracted MAF files into `data/raw/tcga_maf/` (nested folders are supported). Alternatively copy the compressed originals instead; do not mix both copies. Run:

```powershell
sbt "runMain pipeline.MainPipeline data/raw/tcga_maf data/processed"
```

## Outputs

- `gene_recurrence_by_patient.tsv`: distinct patients per gene.
- `variant_counts_by_gene.tsv`: distinct patient/gene/genomic allele events.
- `mutation_burden_by_patient.tsv`: distinct non-silent genomic allele events per observed patient, including zero for patients with only excluded calls.

## Methods and limitations

Uses existing GDC masked somatic MAF annotations; no de novo variant calling or consequence prediction. Retains nine specified protein-altering/splice classes (see GeneRecurrence). Patient IDs are derived from the first 12 characters of validated TCGA barcodes. Duplicate events across aliquots are collapsed; this is a union across samples, not a primary-tumor selection strategy. Input files are assumed to share genome build and appropriate GDC provenance; verify these and sample types with metadata before research interpretation. Counts are not mutations per megabase (TMB). Files with no mutation rows cannot establish patient identity; the observed patient count is not a validated cohort denominator. Malformed required values fail with file/line context where possible. Input lines are streamed but parsed records are retained in memory. No pathway enrichment, clinical interpretation or Spark implementation yet. Preserve the GDC manifest and metadata separately. Do not commit downloaded data to Git.

The synthetic smoke test is provided for local execution; compilation and real-cohort analysis were not executed in the generation environment.

## v0.3.0 upgrade
Run `sbt clean compile`, then `sbt "Test / runMain PipelineSmokeTest"`.
Run `sbt "runMain pipeline.MainPipeline data/raw/tcga_maf data/processed/v0.3.0"`.
The original three tables retain v0.2 filtering and deduplication. Contrary to earlier descriptions, v0.2 already uses a nine-class allowlist. New focused outputs require explicit Somatic status and primary tumor sample type 01; the same nine-class allowlist includes splice-site variants. Counts are not TMB. Annotation deduplication uses patient, coordinates, alleles, gene and classification; focused event counts omit gene and classification. First record in sorted file order supplies annotations/VAF for duplicate records; no cross-aliquot VAF averaging. Missing VAF is NA. Matrix includes top 30 genes; long oncoplot data includes all genes. Threshold 1000 is exploratory. Malformed required fields fail fast; file QC includes files with parsed rows only. No external metadata or raw MAFs bundled. Do not mix compressed and extracted copies. Synthetic legacy fixture lacks status and therefore is not eligible for new focused analysis.

## v0.4.0
Run `sbt clean compile`, then `sbt "Test / runMain PipelineSmokeTest"`, then `sbt "runMain pipeline.MainPipeline data/raw/tcga_maf data/processed/v0.4.0"`.
File QC now includes header-only files and aliquot metadata. Malformed/unreadable inputs fail fast rather than silently skipping them. The observed denominator remains unchanged; resolve empty-file aliquots separately using GDC metadata.
New tables: input_reconciliation, mutation_count_groups, gene_group_comparison, sensitivity_analysis, cooccurrence, mutation_spectrum (all TSV). Fisher two-sided tests and BH correction are separate for genes (at least five mutated patients) and top-30 gene pairs. Groups use the exploratory 1000-event threshold; associations are descriptive and confounded by mutation count, not driver or subtype evidence. Six-class substitutions are not mutational signatures. Counts are not TMB.
Install plotting dependencies with `python -m pip install -r requirements.txt`, then `python visualize.py data/processed/v0.4.0 results/figures/v0.4.0`. PNG and SVG outputs are produced. Oncoplot multiple classifications are represented by a separate color.
