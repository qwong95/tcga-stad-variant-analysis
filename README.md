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
