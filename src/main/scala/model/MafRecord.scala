package model

case class MafRecord(
  tumorSampleBarcode: String,
  gene: String,
  chromosome: String,
  startPosition: Long,
  endPosition: Long,
  referenceAllele: String,
  tumorAllele: String,
  variantClassificationRaw: String,
  consequence: ConsequenceType
)
