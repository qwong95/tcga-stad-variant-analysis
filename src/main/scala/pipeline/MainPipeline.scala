package pipeline

import analysis.{GeneRecurrence, MutationBurden}
import io.MafParser

import java.nio.charset.StandardCharsets
import java.nio.file.{Files, Paths}

object MainPipeline {
  def main(args: Array[String]): Unit = {
  val mafDir = args.headOption.getOrElse("data/raw/tcga_maf")
  val outDir = if (args.length > 1) args(1) else "data/processed"

  val records = MafParser.parseAll(mafDir)
  println(s"Loaded ${records.size} total MAF records")

  require(records.nonEmpty, "No mutation rows found")
  println(s"Observed patients: ${records.map(r => util.TcgaBarcode.patientId(r.tumorSampleBarcode)).distinct.size}")
  val nonSilent = GeneRecurrence.nonSilent(records)
  println(s"Retained ${nonSilent.size} non-silent mutation records")

  val recurrence = GeneRecurrence.patientsPerGene(records)
  writeTsv(
    s"$outDir/gene_recurrence_by_patient.tsv",
    "Hugo_Symbol\tPatients_Mutated",
    recurrence.map { case (gene, count) => s"$gene\t$count" }
  )

  val variantCounts = GeneRecurrence.variantsPerGene(records)
  writeTsv(
    s"$outDir/variant_counts_by_gene.tsv",
    "Hugo_Symbol\tVariant_Count",
    variantCounts.map { case (gene, count) => s"$gene\t$count" }
  )

  val burden = MutationBurden.perPatient(records)
  writeTsv(
    s"$outDir/mutation_burden_by_patient.tsv",
    "Patient_ID\tNonSilent_Mutation_Count",
    burden.map { case (patient, count) => s"$patient\t$count" }
  )

  println("\nTop 20 recurrent genes by patient count:")
  recurrence.take(20).foreach { case (gene, count) => println(s"$gene\t$count") }
  }

private def writeTsv(path: String, header: String, rows: Seq[String]): Unit = {
  val p = Paths.get(path)
  Files.createDirectories(p.getParent)
  val content = (header +: rows).mkString("\n") + "\n"
  Files.write(p, content.getBytes(StandardCharsets.UTF_8))
}

}
