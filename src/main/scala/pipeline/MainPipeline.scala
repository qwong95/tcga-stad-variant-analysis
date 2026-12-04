package pipeline
import analysis.*
import io.{MafParser, TsvWriter}
import model.MafRecord
import util.TcgaBarcode.patientId
import java.nio.file.{Files, Paths}
import java.nio.charset.StandardCharsets
object MainPipeline:
  def main(args: Array[String]): Unit =
    val input = args.headOption.getOrElse("data/raw/tcga_maf")
    val out = args.lift(1).getOrElse("data/processed/v0.4.0")
    val files = MafParser.discover(input).map(p => MafParser.inspect(p.toString))
    val raw = files.flatMap(_.rows)
    require(raw.nonEmpty, "No mutation rows found")
    def write(name: String, header: Seq[String], rows: IterableOnce[Seq[Any]]): Unit = TsvWriter.write(out, name, header, rows)
    def pairs(name: String, header: Seq[String], rows: List[(String, Int)]): Unit = write(name, header, rows.map { case (k,n) => Seq(k,n) })
    val observed = raw.map(r => patientId(r.tumorSampleBarcode)).distinct.sorted
    println(s"Observed patients: ${observed.size}")
    // Preserve v0.2 semantics for comparison.
    pairs("gene_recurrence_by_patient.tsv", Seq("Hugo_Symbol","Patients_Mutated"), GeneRecurrence.patientsPerGene(raw))
    pairs("variant_counts_by_gene.tsv", Seq("Hugo_Symbol","Variant_Count"), GeneRecurrence.variantsPerGene(raw))
    pairs("mutation_burden_by_patient.tsv", Seq("Patient_ID","NonSilent_Mutation_Count"), MutationBurden.perPatient(raw))
    val eligible = raw.filter(r => MutationFilter.somatic(r) && MutationFilter.primary(r))
    val valid = MutationFilter.validated(raw)
    val focused = MutationFilter.proteinAltering(valid)
    val patients = eligible.map(r => patientId(r.tumorSampleBarcode)).distinct.sorted
    val counts = focused.distinctBy(MutationFilter.event).groupBy(r => patientId(r.tumorSampleBarcode)).view.mapValues(_.size).toMap
    val burden = patients.map(p => p -> counts.getOrElse(p,0))
    val recurrence = GeneRecurrence.patientsPerGene(focused)
    val extra = Seq("Mutation_Status","NCBI_Build","Variant_Type","HGVSc","HGVSp_Short","Transcript_ID","t_depth","t_ref_count","t_alt_count","SIFT","PolyPhen","IMPACT","COSMIC","hotspot","callers","case_id")
    val header = Seq("Patient_ID","Tumor_Sample_Barcode","Hugo_Symbol","Chromosome","Start_Position","End_Position","Reference_Allele","Tumor_Seq_Allele2","Variant_Classification","Source","Line") ++ extra
    def record(r: MafRecord): Seq[Any] = Seq(patientId(r.tumorSampleBarcode),r.tumorSampleBarcode,r.gene,r.chromosome,r.startPosition,r.endPosition,r.referenceAllele,r.tumorAllele,r.variantClassificationRaw,r.source,r.lineNumber) ++ extra.map(k => r.annotations.getOrElse(k,""))
    write("validated_mutations.tsv",header,valid.iterator.map(record))
    write("protein_altering_mutations.tsv",header,focused.iterator.map(record))
    write("quality_control_summary.tsv",Seq("Metric","Value"),QualityControl.summary(raw,valid))
    write("file_level_qc.tsv",Seq("Source","Rows","Patients","Eligible_rows","Status","Tumor_aliquot","Normal_aliquot","Annotation_spec"),files.map(f => Seq(f.source,f.rows.size,f.rows.map(r => patientId(r.tumorSampleBarcode)).distinct.size,f.rows.count(r => MutationFilter.somatic(r) && MutationFilter.primary(r)),f.status,f.tumorAliquot,f.normalAliquot,f.annotationSpec)))
    write("input_reconciliation.tsv",Seq("Metric","Value"),Seq(Seq("discovered_files",files.size),Seq("nonempty_files",files.count(_.rows.nonEmpty)),Seq("empty_files",files.count(_.rows.isEmpty)),Seq("unaccounted_files",0)))
    write("cohort_summary.tsv",Seq("Metric","Value"),Seq(Seq("observed_patients",observed.size),Seq("eligible_patients",patients.size),Seq("observed_aliquots",raw.map(_.tumorSampleBarcode).distinct.size),Seq("focused_unique_events",counts.values.sum)))
    def distribution(name: String, key: MafRecord => String): Unit = write(name,Seq("Category","Raw_rows","Validated_annotations"),(raw.map(key) ++ valid.map(key)).distinct.sorted.map(k => Seq(k,raw.count(r => key(r)==k),valid.count(r => key(r)==k))))
    distribution("mutation_classification.tsv", _.variantClassificationRaw)
    distribution("mutation_type_distribution.tsv", _.annotations.getOrElse("Variant_Type",""))
    write("gene_mutation_frequency.tsv",Seq("Hugo_Symbol","Patients_Mutated","Observed_Eligible_Patients","Percent"),recurrence.map { case (g,n) => Seq(g,n,patients.size,100.0*n/patients.size) })
    pairs("focused_patient_counts.tsv",Seq("Patient_ID","Mutation_Count"),burden)
    write("patient_mutation_statistics.tsv",Seq("Metric","Value"),DescriptiveStatistics.summarize(burden.map(_._2)))
    pairs("hypermutation_candidates.tsv",Seq("Patient_ID","Mutation_Count"),burden.filter(_._2 >= 1000).sortBy(x => -x._2))
    val cells = OncoplotGenerator.cells(focused)
    write("oncoplot_data.tsv",Seq("Patient_ID","Hugo_Symbol","Classifications"),cells.toSeq.sortBy(_._1).map { case ((p,g),c) => Seq(p,g,c) })
    val genes = recurrence.take(30).map(_._1)
    write("patient_gene_matrix.tsv",Seq("Patient_ID") ++ genes,patients.map(p => Seq(p) ++ genes.map(g => if cells.contains((p,g)) then "1" else "0")))
    write("variant_allele_frequency.tsv",header :+ "VAF",valid.iterator.map(r => record(r) :+ AlleleFrequency.vaf(r).map(_.toString).getOrElse("NA")))
    Files.writeString(Paths.get(out,"research_summary.md"),s"# TCGA-STAD exploratory analysis\n\nObserved patients: ${observed.size}\n\nEligible primary-tumor patients: ${patients.size}\n\nFocused unique events: ${counts.values.sum}\n\nDiscovered files: ${files.size}; empty files: ${files.count(_.rows.isEmpty)}.\n\nCounts are not TMB. The 1000-event cutoff is exploratory. Cohort denominator is observed eligible patients, not a metadata-validated cohort.\n",StandardCharsets.UTF_8)
    StatisticalAnalysis.run(out, burden, cells, valid, genes)
    println(s"Wrote results to $out")
