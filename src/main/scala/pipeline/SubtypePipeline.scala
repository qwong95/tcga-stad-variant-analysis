package pipeline
import analysis.LogisticRegression
import io.TsvWriter
import scala.collection.mutable
object SubtypePipeline:
  val subtypes = Vector("CIN","EBV","MSI","GS")
  def main(args: Array[String]): Unit =
    val in = args.headOption.getOrElse("data/processed/v0.4.0")
    val out = args.lift(1).getOrElse("data/processed/v0.6.0")
    val meta = mutable.Map.empty[String,String]
    AdvancedPipeline.read("data/reference/subtypes/subtype_metadata.tsv") { r =>
      require(!meta.contains(r("Patient_ID")), "Duplicate subtype patient")
      meta(r("Patient_ID")) = r("Subtype")
    }
    val counts = mutable.Map.empty[String,Int]
    AdvancedPipeline.read(s"$in/focused_patient_counts.tsv")(r => counts(r("Patient_ID")) = r("Mutation_Count").toInt)
    val all = counts.keys.toVector.sorted
    def subtype(p: String) = meta.getOrElse(p,"UNMATCHED")
    val patients = all.filter(p => subtypes.contains(subtype(p)))
    TsvWriter.write(out,"subtype_coverage.tsv",Seq("Subtype","Patients"),all.groupBy(subtype).toVector.sortBy(_._1).map((s,ps) => Seq(s,ps.size)))
    require(patients.nonEmpty,"No matched subtype patients")
    val events = mutable.Map.empty[(String,String),mutable.Set[String]]
    AdvancedPipeline.read(s"$in/protein_altering_mutations.tsv") { r =>
      val p = r("Patient_ID"); require(counts.contains(p))
      val key = Seq("Chromosome","Start_Position","End_Position","Reference_Allele","Tumor_Seq_Allele2").map(r).mkString(":")
      events.getOrElseUpdate((p,r("Hugo_Symbol")),mutable.Set.empty[String]) += key
    }
    def mut(p: String,g: String) = if events.contains((p,g)) then 1.0 else 0.0
    def ev(p: String,g: String) = events.get((p,g)).map(_.toSet).getOrElse(Set.empty[String])
    def bg(p: String,a: String,b: String) =
      val n = counts(p)-(ev(p,a) ++ ev(p,b)).size
      require(n>=0); math.log1p(n.toDouble)
    TsvWriter.write(out,"patient_subtype_matrix.tsv",Seq("Patient_ID","Subtype","Mutation_Count","TP53","ARID1A","Log_background"),all.map(p => Seq(p,subtype(p),counts(p),mut(p,"TP53"),mut(p,"ARID1A"),bg(p,"TP53","ARID1A"))))
    val groups = subtypes.map(s => s -> patients.filter(p => subtype(p)==s)).filter(_._2.nonEmpty)
    val genes = events.keysIterator.map(_._2).toSet.toVector.sorted
    TsvWriter.write(out,"subtype_gene_recurrence.tsv",Seq("Gene","Subtype","Mutated","Patients"),for g <- genes; (s,ps) <- groups yield Seq(g,s,ps.count(p => mut(p,g)==1),ps.size))
    val y = patients.map(p => mut(p,"ARID1A")).toArray
    val levels = groups.map(_._1)
    val fits = (1 to 3).map { m =>
      val x = patients.map { p =>
        val base = Array(1.0,mut(p,"TP53"))
        val adjusted = if m>=2 then base :+ bg(p,"TP53","ARID1A") else base
        if m==3 then adjusted ++ levels.tail.map(s => if subtype(p)==s then 1.0 else 0.0) else adjusted
      }.toArray
      val f = LogisticRegression.fit(y,x,1)
      Seq(m,patients.size,levels.head,f.beta,f.se,math.exp(f.beta),math.exp(f.beta-1.96*f.se),math.exp(f.beta+1.96*f.se),f.p,f.status)
    }
    TsvWriter.write(out,"tp53_arid1a_model_comparison.tsv",Seq("Model","N","Reference","Beta","SE","OR","CI_low","CI_high","P_value","Status"),fits)
    println(s"Subtype analysis: ${patients.size}/${all.size} matched patients")
