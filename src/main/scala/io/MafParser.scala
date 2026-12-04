package io

import model.{ConsequenceType, MafRecord}
import java.nio.file.{Files, Paths}
import java.util.zip.GZIPInputStream
import scala.io.Source
import scala.jdk.CollectionConverters.*
import scala.util.Using

object MafParser:
  private val required = Seq("Tumor_Sample_Barcode", "Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2", "Variant_Classification")

  def discover(dir: String): List[java.nio.file.Path] =
    val paths = Using.resource(Files.walk(Paths.get(dir))) { stream =>
      stream.iterator().asScala.filter(p => Files.isRegularFile(p)).filter { p =>
        val n = p.toString.toLowerCase(java.util.Locale.ROOT)
        n.endsWith(".maf") || n.endsWith(".maf.gz")
      }.toList.sortBy(_.toString)
    }
    require(paths.nonEmpty, s"No MAF files found in $dir")
    println(s"Found ${paths.size} MAF files")
    paths

  def parseAll(dir: String): List[MafRecord] = discover(dir).flatMap(p => parse(p.toString))

  def inspect(path: String): model.MafFileMetadata =
    val comments = Using.resource(Files.newInputStream(Paths.get(path))) { raw =>
      val input = if path.toLowerCase(java.util.Locale.ROOT).endsWith(".gz") then new GZIPInputStream(raw) else raw
      Using.resource(Source.fromInputStream(input, "UTF-8"))(_.getLines().takeWhile(l => l.trim.startsWith("#") || l.trim.isEmpty).toList)
    }
    def value(key: String): String = comments.find(_.startsWith(key + " ")).map(_.drop(key.length).trim).getOrElse("")
    model.MafFileMetadata(path, value("#tumor.aliquot"), value("#normal.aliquot"), value("#annotation.spec"), parse(path))

  def parse(path: String): List[MafRecord] =
    Using.resource(Files.newInputStream(Paths.get(path))) { raw =>
      val input = if path.toLowerCase(java.util.Locale.ROOT).endsWith(".gz") then new GZIPInputStream(raw) else raw
      Using.resource(Source.fromInputStream(input, "UTF-8")) { src =>
        val lines = src.getLines().zipWithIndex.filter { case (line, _) => line.trim.nonEmpty && !line.trim.startsWith("#") }
        require(lines.hasNext, s"Missing header: $path")
        val header = lines.next()._1.stripPrefix("\uFEFF").split("\t", -1).map(_.trim)
        val index = header.zipWithIndex.toMap
        require(required.forall(index.contains), s"Missing columns in $path: ${required.filterNot(index.contains).mkString(", ")}")
        lines.map { case (line, i) =>
          val cols = line.split("\t", -1)
          def get(key: String): String = index.get(key).flatMap(cols.lift).getOrElse("").trim
          def fail(message: String): Nothing = throw new IllegalArgumentException(s"$path:${i + 1}: $message")
          if required.exists(k => get(k).isEmpty) then fail("Missing required value")
          val start = get("Start_Position").toLongOption.getOrElse(fail("Invalid start"))
          val end = get("End_Position").toLongOption.getOrElse(fail("Invalid end"))
          if start < 1 || end < 1 then fail("Nonpositive coordinate")
          val chr = get("Chromosome").stripPrefix("chr")
          val barcode = get("Tumor_Sample_Barcode")
          util.TcgaBarcode.patientId(barcode)
          val vc = get("Variant_Classification")
          MafRecord(barcode, get("Hugo_Symbol"), s"chr$chr", start, end, get("Reference_Allele"), get("Tumor_Seq_Allele2"), vc, ConsequenceType.fromMafClassification(vc),
            Seq("Mutation_Status", "NCBI_Build", "Variant_Type", "HGVSc", "HGVSp_Short", "Transcript_ID", "t_depth", "t_ref_count", "t_alt_count", "SIFT", "PolyPhen", "IMPACT", "COSMIC", "hotspot", "callers", "case_id").map(k => k -> get(k)).toMap, path, i + 1)
        }.toList
      }
    }
