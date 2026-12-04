package util
object TcgaBarcode:
  def patientId(sampleBarcode: String): String =
    require(sampleBarcode.matches("TCGA-[A-Za-z0-9]{2}-[A-Za-z0-9]{4}(-.*)?"), s"Invalid TCGA barcode: $sampleBarcode")
    sampleBarcode.take(12)
