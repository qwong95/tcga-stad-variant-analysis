import io.MafParser
import analysis.{GeneRecurrence, MutationBurden}
object PipelineSmokeTest:
  def main(args: Array[String]): Unit =
    val rows = MafParser.parseAll("examples/maf")
    assert(rows.size == 4)
    assert(GeneRecurrence.patientsPerGene(rows) == List("TP53" -> 2))
    assert(GeneRecurrence.variantsPerGene(rows) == List("TP53" -> 2))
    assert(MutationBurden.perPatient(rows).toMap == Map("TCGA-ZZ-0001" -> 1, "TCGA-ZZ-0002" -> 0, "TCGA-ZZ-0003" -> 1))
    println("Smoke test passed")
