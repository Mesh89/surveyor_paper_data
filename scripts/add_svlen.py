#!/usr/bin/env python3
import sys, pysam

inp = pysam.VariantFile(sys.argv[1])
out = pysam.VariantFile(sys.argv[2], "w", header=inp.header)

def get_info_str(rec, key):
    if key in rec.info:
        if isinstance(rec.info[key], list):
            return ",".join(str(x) for x in rec.info[key])
        else:
            return str(rec.info[key])
    else:
        return "."

for rec in inp:
    if rec.info.get("SVTYPE") == "INS" and "SVLEN" not in rec.info:
        if "SVINSSEQ" in rec.info:
            rec.info["SVLEN"] = len(rec.info["SVINSSEQ"])
        elif "LEFT_SVINSSEQ" in rec.info and "RIGHT_SVINSSEQ" in rec.info:
            rec.info["SVLEN"] = len(get_info_str(rec, "LEFT_SVINSSEQ") + get_info_str(rec, "RIGHT_SVINSSEQ"))

    # convert symbolic INS to explicit sequence if possible
    if rec.info.get("SVTYPE") == "INS" and rec.alts and rec.alts[0] and rec.alts[0].startswith("<"):
        if "SVINSSEQ" in rec.info:
            rec.alts = (rec.info["SVINSSEQ"].replace("-", ""),)
        elif "LEFT_SVINSSEQ" in rec.info and "RIGHT_SVINSSEQ" in rec.info:
            rec.alts = (get_info_str(rec, "LEFT_SVINSSEQ") + get_info_str(rec, "RIGHT_SVINSSEQ"),)
    out.write(rec)
