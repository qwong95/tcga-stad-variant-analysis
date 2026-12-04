package model
case class MafFileMetadata(source: String, tumorAliquot: String, normalAliquot: String, annotationSpec: String, rows: List[MafRecord]):
  def status: String = if rows.isEmpty then "empty" else "nonempty"
