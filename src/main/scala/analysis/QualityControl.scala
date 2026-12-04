package analysis
import model.MafRecord
import util.TcgaBarcode.patientId
object QualityControl:
  def summary(raw: List[MafRecord], valid: List[MafRecord]): Seq[Seq[Any]] = Seq(
    Seq("raw_rows", raw.size), Seq("observed_patients", raw.map(r => patientId(r.tumorSampleBarcode)).distinct.size),
    Seq("non_somatic_or_missing_status", raw.count(r => !MutationFilter.somatic(r))),
    Seq("non_primary_rows", raw.count(r => !MutationFilter.primary(r))),
    Seq("eligible_rows", raw.count(r => MutationFilter.somatic(r) && MutationFilter.primary(r))),
    Seq("validated_annotation_rows", valid.size), Seq("duplicate_eligible_annotations", raw.count(r => MutationFilter.somatic(r) && MutationFilter.primary(r)) - valid.size),
    Seq("missing_or_invalid_vaf", valid.count(r => AlleleFrequency.vaf(r).isEmpty)))
