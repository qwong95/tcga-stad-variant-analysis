package analysis

import model.MafRecord
import util.TcgaBarcode

object GeneRecurrence {
  private val NonSilentClasses = Set(
    "Missense_Mutation",
    "Nonsense_Mutation",
    "Frame_Shift_Ins",
    "Frame_Shift_Del",
    "Splice_Site",
    "In_Frame_Ins",
    "In_Frame_Del",
    "Translation_Start_Site",
    "Nonstop_Mutation"
  )

  def nonSilent(records: List[MafRecord]): List[MafRecord] =
    records.filter(r => NonSilentClasses.contains(r.variantClassificationRaw))
      .distinctBy(r => (TcgaBarcode.patientId(r.tumorSampleBarcode), r.gene, r.chromosome, r.startPosition, r.endPosition, r.referenceAllele, r.tumorAllele))

  def patientsPerGene(records: List[MafRecord]): List[(String, Int)] = {
    nonSilent(records)
      .map(r => (TcgaBarcode.patientId(r.tumorSampleBarcode), r.gene))
      .distinct
      .groupBy(_._2)
      .view.mapValues(_.size)
      .toList
      .sortBy { case (key, n) => (-n, key) }
  }

  def variantsPerGene(records: List[MafRecord]): List[(String, Int)] = {
    nonSilent(records)
      .groupBy(_.gene)
      .view.mapValues(_.size)
      .toList
      .sortBy { case (key, n) => (-n, key) }
  }
}
