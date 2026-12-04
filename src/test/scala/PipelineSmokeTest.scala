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
    assert(math.abs(analysis.StatisticalAnalysis.fisher(1,9,11,3)-0.00275945618522) < 1e-9)
    assert(analysis.StatisticalAnalysis.bh(Seq(0.01,0.04,0.03)).zip(Seq(0.03,0.04,0.04)).forall((a,b) => math.abs(a-b)<1e-9))
    val empty = MafParser.inspect("examples/empty.maf")
    assert(empty.rows.isEmpty && empty.tumorAliquot == "synthetic-tumor")
