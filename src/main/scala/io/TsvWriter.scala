package io
import java.nio.file.{Files, Paths}
import java.nio.charset.StandardCharsets
import scala.util.Using
object TsvWriter:
  def write(dir: String, name: String, header: Seq[String], rows: IterableOnce[Seq[Any]]): Unit =
    val path = Paths.get(dir, name)
    Files.createDirectories(path.getParent)
    Using.resource(Files.newBufferedWriter(path, StandardCharsets.UTF_8)) { out =>
      def emit(row: Seq[Any]): Unit =
        out.write(row.map(_.toString.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ')).mkString("\t"))
        out.newLine()
      emit(header)
      rows.iterator.foreach(emit)
    }
