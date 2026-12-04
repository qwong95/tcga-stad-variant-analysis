package analysis
import model.MafRecord
import util.TcgaBarcode.patientId
object OncoplotGenerator:
  def cells(rows: List[MafRecord]): Map[(String, String), String] =
    rows.groupBy(r => (patientId(r.tumorSampleBarcode), r.gene)).map { case (key, rs) => key -> rs.map(_.variantClassificationRaw).distinct.sorted.mkString(";") }
