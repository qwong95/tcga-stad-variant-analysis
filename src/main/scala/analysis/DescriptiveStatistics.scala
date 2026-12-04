package analysis
object DescriptiveStatistics:
  def summarize(values: Seq[Int]): Seq[Seq[Any]] =
    if values.isEmpty then Seq(Seq("n", 0))
    else
      val x = values.sorted
      val mean = x.map(_.toDouble).sum / x.size
      def q(p: Double): Double =
        val i = p * (x.size - 1)
        val lo = i.toInt
        x(lo) + (i - lo) * (x(math.ceil(i).toInt) - x(lo))
      Seq(Seq("n", x.size), Seq("total", x.map(_.toLong).sum), Seq("mean", mean), Seq("min", x.head), Seq("q25", q(.25)), Seq("median", q(.5)), Seq("q75", q(.75)), Seq("max", x.last), Seq("sample_sd", if x.size > 1 then math.sqrt(x.map(v => math.pow(v - mean, 2)).sum / (x.size - 1)) else 0.0))
