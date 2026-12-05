object SubtypeSmokeTest:
  def main(args: Array[String]): Unit =
    val y = Array(0.0,1.0,0.0,1.0,1.0,1.0,0.0,1.0)
    val x = Array.tabulate(8)(i => Array(1.0,if i<4 then 0.0 else 1.0))
    val f = analysis.LogisticRegression.fit(y,x,1)
    assert(f.status == "ok")
    assert(math.abs(f.beta-math.log(3.0))<1e-6)
    println("Subtype regression smoke test passed")
