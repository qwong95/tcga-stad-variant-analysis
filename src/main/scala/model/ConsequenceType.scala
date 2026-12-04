package model

enum ConsequenceType:
  case Missense, Nonsense, Frameshift, SpliceSite, InFrameIndel, Silent, Other

object ConsequenceType:
  def fromMafClassification(vc: String): ConsequenceType = vc match
    case "Missense_Mutation" => Missense
    case "Nonsense_Mutation" => Nonsense
    case "Frame_Shift_Ins" | "Frame_Shift_Del" => Frameshift
    case "Splice_Site" => SpliceSite
    case "In_Frame_Ins" | "In_Frame_Del" => InFrameIndel
    case "Silent" => Silent
    case _ => Other
