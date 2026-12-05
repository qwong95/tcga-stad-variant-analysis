import analysis.LogisticRegression
object AdvancedSmokeTest:
  def main(args: Array[String]): Unit =
    val y = Array(0.0,0.0,0.0,1.0,0.0,1.0,1.0,1.0)
    val x = Array.tabulate(8)(i => Array(1.0,if i<4 then 0.0 else 1.0))
    val f = LogisticRegression.fit(y,x,1)
    assert(f.status == "ok" && math.abs(f.beta-math.log(9.0))<1e-6)
    assert(LogisticRegression.fit(Array.fill(8)(0.0),x,1).status != "ok")
    println("Advanced smoke test passed")
