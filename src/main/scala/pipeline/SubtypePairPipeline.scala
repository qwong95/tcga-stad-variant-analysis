package pipeline
import analysis.{LogisticRegression, StatisticalAnalysis}
import io.TsvWriter
import scala.collection.mutable
object SubtypePairPipeline:
  def main(args: Array[String]): Unit =
    val in = args.headOption.getOrElse("data/processed/v0.4.0")
    val out = args.lift(1).getOrElse("data/processed/v0.6.0")
    val prior = args.lift(2).getOrElse("data/processed/v0.5.1")
    val pairs = mutable.ArrayBuffer.empty[(String,String)]
    AdvancedPipeline.read(s"$prior/adjusted_cooccurrence.tsv")(r => pairs += ((r("Gene_A"),r("Gene_B"))))
    require(pairs.size == 435 && pairs.distinct.size == 435)
    val genes = pairs.flatMap((a,b) => Seq(a,b)).toSet
    val patients = mutable.ArrayBuffer.empty[(String,String,Int)]
    val levels = Vector("CIN","EBV","MSI","GS")
    AdvancedPipeline.read(s"$out/patient_subtype_matrix.tsv") { r =>
      if levels.contains(r("Subtype")) then patients += ((r("Patient_ID"),r("Subtype"),r("Mutation_Count").toInt))
    }
    require(patients.nonEmpty && patients.map(_._1).distinct.size == patients.size)
    val ids = patients.map(_._1).toSet
    val events = mutable.Map.empty[(String,String),mutable.Set[String]]
    AdvancedPipeline.read(s"$in/protein_altering_mutations.tsv") { r =>
      val p = r("Patient_ID"); val g = r("Hugo_Symbol")
      if ids(p) && genes(g) then
        val key = Seq("Chromosome","Start_Position","End_Position","Reference_Allele","Tumor_Seq_Allele2").map(r).mkString(":")
        events.getOrElseUpdate((p,g),mutable.Set.empty[String]) += key
    }
    def ev(p: String,g: String) = events.get((p,g)).map(_.toSet).getOrElse(Set.empty[String])
    def mut(p: String,g: String) = if events.contains((p,g)) then 1.0 else 0.0
    val fits = pairs.toVector.map { (a,b) =>
      val y = patients.map((p,s,n) => mut(p,b)).toArray
      val x = patients.map { (p,s,n) =>
        val bg = n-(ev(p,a) ++ ev(p,b)).size
        require(bg >= 0)
        Array(1.0,mut(p,a),math.log1p(bg.toDouble)) ++ levels.tail.map(t => if s == t then 1.0 else 0.0)
      }.toArray
      LogisticRegression.fit(y,x,1)
    }
    val q = StatisticalAnalysis.bh(fits.map(f => if f.status == "ok" then f.p else 1.0))
    TsvWriter.write(out,"subtype_adjusted_cooccurrence.tsv",Seq("Gene_A","Gene_B","N","Beta","SE","P_value","FDR","Status"),pairs.toVector.zip(fits).zip(q).map { case (((a,b),f),v) => Seq(a,b,patients.size,f.beta,f.se,f.p,v,f.status) })
