package analysis
object LogisticRegression:
  case class Fit(beta: Double, se: Double, p: Double, status: String)
  def fit(y: Array[Double], x: Array[Array[Double]], target: Int): Fit =
    val k = x(0).length
    def fail(s: String) = Fit(Double.NaN, Double.NaN, 1.0, s)
    if y.distinct.length < 2 then return fail("constant_outcome")
    def solve(a: Array[Array[Double]], b: Array[Double]): Option[Array[Double]] =
      val m = Array.tabulate(k)(i => a(i).clone() :+ b(i))
      var j = 0
      while j < k do
        val pivot = (j until k).maxBy(i => math.abs(m(i)(j)))
        if math.abs(m(pivot)(j)) < 1e-10 then return None
        val tmp = m(j); m(j) = m(pivot); m(pivot) = tmp
        val d = m(j)(j)
        for l <- j to k do m(j)(l) /= d
        for i <- 0 until k if i != j do
          val f = m(i)(j)
          for l <- j to k do m(i)(l) -= f*m(j)(l)
        j += 1
      Some(m.map(_(k)))
    val b = Array.fill(k)(0.0)
    def stats() =
      val h = Array.fill(k,k)(0.0); val g = Array.fill(k)(0.0)
      for i <- y.indices do
        val z = math.max(-35.0,math.min(35.0,x(i).zip(b).map((a,c) => a*c).sum))
        val p = 1.0/(1.0+math.exp(-z)); val w = p*(1-p)
        for j <- 0 until k do
          g(j) += x(i)(j)*(y(i)-p)
          for l <- 0 until k do h(j)(l) += w*x(i)(j)*x(i)(l)
      (h,g)
    var iter = 0; var converged = false
    while iter < 60 && !converged do
      val (h,g) = stats()
      solve(h,g) match
        case None => return fail("singular")
        case Some(step) =>
          val scale = math.max(1.0,step.map(math.abs).max/2.0)
          for j <- 0 until k do b(j) += step(j)/scale
          if b.exists(v => !v.isFinite || math.abs(v)>30) then return fail("possible_separation")
          converged = step.map(math.abs).max < 1e-7
      iter += 1
    if !converged then return fail("nonconverged")
    val unit = Array.tabulate(k)(i => if i == target then 1.0 else 0.0)
    solve(stats()._1,unit) match
      case Some(v) if v(target)>0 =>
        val se = math.sqrt(v(target)); val z = math.abs(b(target)/se)
        // Normal survival approximation (Abramowitz-Stegun 26.2.17).
        val t = 1.0/(1.0+0.2316419*z)
        val tail = math.exp(-z*z/2)/math.sqrt(2*math.Pi)*t*(0.319381530+t*(-0.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))))
        Fit(b(target),se,math.min(1.0,2*tail),"ok")
      case _ => fail("invalid_variance")
