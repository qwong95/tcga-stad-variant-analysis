package analysis
import model.MafRecord
import io.TsvWriter
import util.TcgaBarcode.patientId
object StatisticalAnalysis:
  def fisher(a: Int,b: Int,c: Int,d: Int): Double =
    val n = a+b+c+d
    val lf = Array.fill(n+1)(0.0)
    for i <- 1 to n do lf(i) = lf(i-1)+math.log(i.toDouble)
    def choose(n: Int,k: Int): Double = lf(n)-lf(k)-lf(n-k)
    def logp(x: Int): Double = choose(a+b,x)+choose(c+d,a+c-x)-choose(n,a+c)
    val observed = logp(a)
    math.min(1.0,(math.max(0,a+c-c-d) to math.min(a+b,a+c)).iterator.map(logp).filter(_ <= observed+1e-10).map(math.exp).sum)
  def bh(ps: Seq[Double]): Seq[Double] =
    val sorted = ps.zipWithIndex.sortBy(_._1)
    val result = Array.fill(ps.size)(1.0)
    var running = 1.0
    for i <- sorted.indices.reverse do
      running = math.min(running, sorted(i)._1*ps.size/(i+1))
      result(sorted(i)._2) = running
    result.toSeq
  def run(out: String, burden: List[(String,Int)], cells: Map[(String,String),String], valid: List[MafRecord], top: List[String]): Unit =
    def write(name: String,h: Seq[String],r: IterableOnce[Seq[Any]]): Unit = TsvWriter.write(out,name,h,r)
    val high = burden.filter(_._2 >= 1000).map(_._1).toSet
    val low = burden.map(_._1).toSet -- high
    val byGene = cells.keysIterator.toList.groupMap(_._2)(_._1).view.mapValues(_.toSet).toMap
    write("mutation_count_groups.tsv",Seq("Group","Patients","Events"),Seq(Seq("high",high.size,burden.filter(x => high(x._1)).map(_._2).sum),Seq("lower",low.size,burden.filter(x => low(x._1)).map(_._2).sum)))
    val tests = byGene.toList.sortBy(_._1).filter(_._2.size >= 5).filter(_ => high.nonEmpty && low.nonEmpty).map { case (g,ps) =>
      val a = ps.intersect(high).size; val c = ps.intersect(low).size
      (g,a,c,fisher(a,high.size-a,c,low.size-c))
    }
    val qs = bh(tests.map(_._4))
    write("gene_group_comparison.tsv",Seq("Gene","High_mutated","High_total","Lower_mutated","Lower_total","P_value","FDR"),tests.zip(qs).map { case ((g,a,c,p),q) => Seq(g,a,high.size,c,low.size,p,q) })
    write("sensitivity_analysis.tsv",Seq("Gene","All_mutated","All_total","Lower_mutated","Lower_total"),byGene.toList.sortBy(_._1).map { case (g,ps) => Seq(g,ps.size,burden.size,ps.intersect(low).size,low.size) })
    val pairs = for i <- top.indices.toList; j <- (i+1 until top.size).toList yield
      val x = byGene(top(i)); val y = byGene(top(j)); val a = x.intersect(y).size
      val b = x.size-a; val c = y.size-a; val d = burden.size-a-b-c
      (top(i),top(j),a,b,c,d,fisher(a,b,c,d))
    write("cooccurrence.tsv",Seq("Gene_A","Gene_B","Both","A_only","B_only","Neither","P_value","FDR"),pairs.zip(bh(pairs.map(_._7))).map { case ((g,h,a,b,c,d,p),q) => Seq(g,h,a,b,c,d,p,q) })
    val complement = Map('A' -> 'T','T' -> 'A','C' -> 'G','G' -> 'C')
    val spectrum = valid.distinctBy(MutationFilter.event).flatMap { r =>
      val ref = r.referenceAllele.toUpperCase; val alt = r.tumorAllele.toUpperCase
      if ref.length == 1 && alt.length == 1 && ref != alt && complement.contains(ref.head) && complement.contains(alt.head) then
        val (a,b) = if ref == "A" || ref == "G" then (complement(ref.head),complement(alt.head)) else (ref.head,alt.head)
        Some(s"$a>$b")
      else None
    }.groupBy(identity).view.mapValues(_.size).toMap
    write("mutation_spectrum.tsv",Seq("Substitution","Count"),List("C>A","C>G","C>T","T>A","T>C","T>G").map(k => Seq(k,spectrum.getOrElse(k,0))))
