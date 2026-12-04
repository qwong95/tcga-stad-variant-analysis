package analysis
import model.MafRecord
import util.TcgaBarcode
object MutationBurden:
  def perPatient(records: List[MafRecord]): List[(String, Int)] =
    val counts = GeneRecurrence.nonSilent(records)
      .distinctBy(r => (TcgaBarcode.patientId(r.tumorSampleBarcode), r.chromosome, r.startPosition, r.endPosition, r.referenceAllele, r.tumorAllele))
      .groupBy(r => TcgaBarcode.patientId(r.tumorSampleBarcode)).view.mapValues(_.size).toMap
    records.map(r => TcgaBarcode.patientId(r.tumorSampleBarcode)).distinct
      .map(p => p -> counts.getOrElse(p, 0)).sortBy { case (p, n) => (-n, p) }
