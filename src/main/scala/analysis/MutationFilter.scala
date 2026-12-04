package analysis
import model.MafRecord
import util.TcgaBarcode.patientId
object MutationFilter:
  def event(r: MafRecord) = (patientId(r.tumorSampleBarcode), r.chromosome, r.startPosition, r.endPosition, r.referenceAllele, r.tumorAllele)
  def annotation(r: MafRecord) = (event(r), r.gene, r.variantClassificationRaw)
  def somatic(r: MafRecord): Boolean = r.annotations.getOrElse("Mutation_Status", "").equalsIgnoreCase("Somatic")
  def primary(r: MafRecord): Boolean = r.tumorSampleBarcode.split("-").lift(3).exists(_.startsWith("01"))
  def validated(rows: List[MafRecord]): List[MafRecord] = rows.filter(r => somatic(r) && primary(r)).distinctBy(annotation)
  def proteinAltering(rows: List[MafRecord]): List[MafRecord] = GeneRecurrence.nonSilent(rows)
