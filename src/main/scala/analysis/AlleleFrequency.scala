package analysis
import model.MafRecord
object AlleleFrequency:
  def vaf(r: MafRecord): Option[Double] =
    for
      depth <- r.annotations.getOrElse("t_depth", "").toLongOption if depth > 0
      alt <- r.annotations.getOrElse("t_alt_count", "").toLongOption if alt >= 0 && alt <= depth
    yield alt.toDouble / depth
