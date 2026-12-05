package pipeline
import analysis.{LogisticRegression, StatisticalAnalysis}
import io.TsvWriter
import scala.io.Source
import scala.util.Using
import scala.collection.mutable
object AdvancedPipeline:
  def read(path: String)(f: Map[String,String] => Unit): Unit =
    Using.resource(Source.fromFile(path,"UTF-8")) { s =>
      val it = s.getLines(); val h = it.next().split("\t",-1)
      it.foreach { l => val v = l.split("\t",-1); require(v.length == h.length,s"Malformed row: $path"); f(h.zip(v).toMap) }
    }
  def main(args: Array[String]): Unit =
    val in = args.headOption.getOrElse("data/processed/v0.4.0")
    val out = args.lift(1).getOrElse("data/processed/v0.5.1")
    val counts = mutable.Map.empty[String,Int]
    read(s"$in/focused_patient_counts.tsv")(r => counts(r("Patient_ID")) = r("Mutation_Count").toInt)
    val patients = counts.keys.toVector.sorted
    val events = mutable.Map.empty[(String,String),mutable.Set[String]]
    read(s"$in/protein_altering_mutations.tsv") { r =>
      val p = r("Patient_ID"); require(counts.contains(p))
      val key = Seq("Chromosome","Start_Position","End_Position","Reference_Allele","Tumor_Seq_Allele2").map(r).mkString(":")
      events.getOrElseUpdate((p,r("Hugo_Symbol")),mutable.Set.empty[String]) += key
    }
    val genes = events.keys.toVector.groupMap(_._2)(_._1).toVector.sortBy((g,ps) => (-ps.size,g))
    def ev(p: String,g: String): Set[String] = events.get((p,g)).map(_.toSet).getOrElse(Set.empty[String])
    def mutated(p: String,g: String): Double = if events.contains((p,g)) then 1.0 else 0.0
    def fit(g: String, other: Option[String]) =
      val y = patients.map(p => mutated(p,g)).toArray
      val x = patients.map { p =>
        val excluded = ev(p,g) ++ other.map(h => ev(p,h)).getOrElse(Set.empty[String])
        val background = counts(p)-excluded.size; require(background>=0)
        val base = Array(1.0,math.log1p(background.toDouble))
        other.map(h => base :+ mutated(p,h)).getOrElse(base)
      }.toArray
      LogisticRegression.fit(y,x,if other.isDefined then 2 else 1)
    def output(name: String, ids: Seq[Seq[Any]], fits: Seq[LogisticRegression.Fit], prefix: Seq[String]): Unit =
      val q = StatisticalAnalysis.bh(fits.map(f => if f.status == "ok" then f.p else 1.0))
      TsvWriter.write(out,name,prefix ++ Seq("Beta","SE","OR","CI_low","CI_high","P_value","FDR","Status"),ids.zip(fits).zip(q).map { case ((id,f),adj) =>
        if f.status == "ok" then id ++ Seq(f.beta,f.se,math.exp(f.beta),math.exp(f.beta-1.96*f.se),math.exp(f.beta+1.96*f.se),f.p,adj,f.status)
        else id ++ Seq("NA","NA","NA","NA","NA","NA","NA",f.status)
      })
    val tested = genes.filter((g,ps) => ps.size>=5 && patients.size-ps.size>=5)
    output("adjusted_gene_analysis.tsv",tested.map((g,ps) => Seq(g,ps.size)),tested.map((g,ps) => fit(g,None)),Seq("Gene","Patients_mutated"))
    val top = genes.take(30).map(_._1)
    val pairs = for i <- top.indices; j <- i+1 until top.size yield (top(i),top(j))
    output("adjusted_cooccurrence.tsv",pairs.map((a,b) => Seq(a,b)),pairs.map((a,b) => fit(b,Some(a))),Seq("Gene_A","Gene_B"))
    println(s"Advanced models written: ${tested.size} genes, ${pairs.size} pairs; ${patients.size} patients")
