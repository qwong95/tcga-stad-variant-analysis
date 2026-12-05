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

## v0.5.0 advanced analysis (additive)
Keep v0.4.0 outputs and raw MAF files. Existing MainPipeline defaults intentionally remain v0.4.0. Run from project root:

```powershell
sbt clean compile
sbt "Test / runMain PipelineSmokeTest"
sbt "Test / runMain AdvancedSmokeTest"
sbt "runMain pipeline.AdvancedPipeline data/processed/v0.4.0 data/processed/v0.5.0"
python -m pip install -r requirements.txt
python scripts/reference_analysis.py --gdc
python scripts/plot_advanced.py data/processed/v0.5.0 results/figures/v0.5.0
```
The advanced Scala entry point fits unpenalized logistic models using log1p of unique focused events excluding the target gene (and both genes for pair models). Gene OR is per unit of log1p background count; pair OR is for presence of gene A predicting gene B. Pair direction is fixed by recurrence ranking. Wald intervals and approximate normal p-values; failed fits are flagged and counted as p=1 for BH. No causal or driver inference; sparse models and residual confounding remain. The gene model tests association with background count, not an independent high-count group effect.

Reference inputs (not bundled): obtain a versioned curated cancer gene list from NCG (https://network-cancer-genes.org/) and save a TSV with unique HGNC symbols in column `Gene` at `data/reference/cancer_genes/cancer_genes.tsv`. Additional annotation columns are retained. Obtain a human Reactome HGNC-symbol GMT from Reactome or a documented Reactome gene-set distribution, save at `data/reference/reactome/reactome.gmt` (pathway ID/name, description, then gene symbols, tab-separated). Record release, URL, retrieval date and symbol mapping in your research notes. Rerun reference_analysis.py after adding both files. It hashes inputs. GDC lookup is optional, preserves raw responses and does not change the 431 observed-patient denominator. Inspect sample type and project before eligibility decisions. No zero-mutation inference from empty MAFs.

Pathway ORA is conditional on observed mutated genes and asks whether curated cancer genes are overrepresented in pathway sets, not whether pathways are significantly mutated relative to the exome. It uses hypergeometric tests and BH across pathways of 10–500 observed genes. Pathway profiles mean at least one qualifying mutation, not biochemical activity. No gene-length or callable-region correction. Reference acquisition/normalization is manual; no external datasets are bundled. Existing v0.4 figures remain available via visualize.py.

## v0.5.1 validation and refinement (supersedes v0.5.0 advanced instructions)

Keep v0.4.0 processed inputs and raw MAFs unchanged. Copy this release over the project root; preserve local `.jvmopts`. The included corrected NCG and Reactome references and cached GDC responses allow offline reference analysis. The results archive contains the independently validated outputs; extract it separately or into the project root to reproduce figures.

```powershell
python -m pip install -r requirements.txt
sbt clean compile
sbt "Test / runMain PipelineSmokeTest"
sbt "Test / runMain AdvancedSmokeTest"
sbt "runMain pipeline.AdvancedPipeline data/processed/v0.4.0 data/processed/v0.5.1"
python scripts/reference_analysis.py --gdc
python scripts/validate_models.py
python scripts/plot_advanced.py data/processed/v0.5.1 results/figures/v0.5.1
```

Optional reference reconstruction: `python scripts/normalize_ncg.py <original-workbook.xlsx> data/reference/cancer_genes/cancer_genes.tsv`.

NCG 6.0 (2019, supplementary workbook 13059_2018_1612_MOESM3_ESM.xlsx): classification by Entrez ID, known list cross-checked against literature annotations. Four date-corrupted entries repaired by ID (5413 SEPTIN5, 23157 SEPTIN6, 10801 SEPTIN9, 124404 SEPTIN12). Original symbols retained. This is targeted alias repair, not comprehensive HGNC harmonization. Reactome subset from MSigDB v2026.2.Hs C2 collection. Reference hashes generated by reference_analysis.py.

434 identified patients; 431 with observed mutations and three with empty masked MAFs. Empty files do not establish biological absence of mutations; all models retain 431 patients. Background counts exclude unique genomic events in the target gene or pair. Independent SciPy trust-region maximum likelihood refits use the same event definition and exact normal survival probabilities. Failed fits are assigned p=1 for BH family size and remain NA in Scala reporting. Validation tables retain original Scala estimates alongside refits; successful fits agree to numerical tolerance. 9,746/9,749 gene fits and 435/435 pair fits reproduced; 9,307 and 1 significant respectively. Three unstable gene models are not interpreted. Scala compilation of this patch is not verified in the authoring environment.

Corrected reference: 711 known, 1,661 candidate, 2,246 with observed mutations. Conditional ORA: 1,435 pathways tested, 575 FDR <0.05. Pathway matrix 618,485 observations. ORA measures curated cancer gene overlap within observed mutated genes, not gastric-specific driver discovery. Binary pathway mutation does not measure activation; pathway size, gene length, callable regions, subtype and mutation opportunity remain confounders. Wald intervals are nominal, not simultaneous. TP53–ARID1A negative association is conditional on background count, not proof of functional mutual exclusivity. External cohort validation remains pending.

## v0.6.0 initial subtype implementation

Run from the project root. Keep the existing v0.4.0 and v0.5.1 data. No MAF reprocessing needed.

1. `python scripts/download_subtypes.py` downloads actual Git LFS objects and checks against the supplied pointer hashes. A changed upstream object is rejected.
2. `python scripts/normalize_subtypes.py --inspect` lists actual columns and label counts. Select only verified molecular subtype columns with `--column filename=column` (repeat for each source). Unknown labels and conflicting canonical labels are excluded from primary analysis; raw evidence is retained. Do not select histology or immune subtype columns.
3. `sbt clean compile` and `sbt "Test / runMain SubtypeSmokeTest"`.
4. `sbt "runMain pipeline.SubtypePipeline data/processed/v0.4.0 data/processed/v0.6.0"`.
5. `python scripts/validate_subtype_models.py` independently refits the three primary models, produces stratified Fisher tests and three figures.

All primary models use the same annotated mutation-observed patients. Background counts exclude both tested genes by union of variant coordinates and alleles. CIN is the reference if present, otherwise the first available canonical category. This is an exploratory association, not causal evidence; missing metadata and separation may bias results. The primary hypothesis was selected from the same cohort, not independently confirmed. The current implementation is an initial release: pathway subtype analysis, genome-wide subtype tests, full sensitivity analyses, likelihood-ratio tests and remaining figures are not implemented. Real subtype metadata was not available (uploaded files were LFS pointers); Scala compilation and end-to-end validation remain pending.

## v0.6.0 completion update (supersedes initial subtype instructions)

Preserve local raw MAFs, `.jvmopts`, processed v0.4.0/v0.5.1 and downloaded subtype references. Extract the release into the project root. From PowerShell:

```powershell
python -m pip install -r requirements.txt
python scripts/normalize_subtypes.py
sbt clean compile
sbt "Test / runMain SubtypeSmokeTest"
sbt "runMain pipeline.SubtypePipeline data/processed/v0.4.0 data/processed/v0.6.0"
sbt "runMain pipeline.SubtypePairPipeline data/processed/v0.4.0 data/processed/v0.6.0 data/processed/v0.5.1"
python scripts/validate_subtype_models.py
python scripts/complete_subtypes.py
```

The completion script requires v0.4.0 protein_altering_mutations.tsv, v0.5.1 adjusted_cooccurrence.tsv, pathway_patient_matrix.tsv and cancer_gene_recurrence.tsv, and v0.6.0 patient_subtype_matrix.tsv. It uses the reconciled subtype metadata. Primary cohort is PanCancer Atlas four-class (368); POLE separate (375), original fallback (397), concordant (230), full baseline (431, no subtype model). All nested comparisons use identical patients within each cohort. Pair direction and family are inherited from v0.5.1; Python independently refits all 435 and applies BH with failed fits p=1. Scala uses its existing approximate Wald p-values and convergence criteria; Python adds stricter conditioning and LP separation diagnostics. Disagreements are flagged, not suppressed. The Python output is the diagnostic analysis; Scala comparison is generated only if Scala output exists. No external biological validation. Gene and pathway omnibus tests are unadjusted for mutation burden, with separate BH families, minimum five mutated and five unmutated patients, Pearson when all expected cells >=5 and 999 seeded permutations otherwise. Permutation p-value resolution is 0.001; results are exploratory. Pathway mutation is not pathway activation. CMH and heterogeneity tests do not adjust for mutation counts. Exact conditional stratum ORs may be zero/infinite. Sensitivity models are not independent replication. Missingness comparison is descriptive. Wald CIs are nominal. The TP53–ARID1A hypothesis was selected from this cohort. Ten figures are generated; run completion script last to retain refined figures.

Python completion executed against uploaded inputs; Scala compilation and cross-language validation of expanded pair models remain pending. 337 Python pair fits passed strict diagnostics, 98 unstable fits were withheld. No raw MAF reprocessing required.
