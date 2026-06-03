#!/usr/bin/env python3
"""
Reconcile HSDFinder and P-GRe outputs into a coordinate-aware,
gene-centric report aligned with the NLR death-and-birth analysis
framework used by the lab.

Outputs (written to --outdir)
-----------------------------
  genes.tsv               One row per genomic feature (an HSD duplicate copy
                          OR a P-GRe pseudogene) with parsed chromosome,
                          start, end, strand, exon count, plus all HSD- and
                          P-GRe-specific fields and derived spatial features
                          (nearest paralog, tandem class, NLR call).
  hsd_groups.tsv          One row per HSD cluster, with parsed coordinates
                          for every member and group-level aggregates
                          (chromosomes spanned, pure-tandem cluster flag).
  pseudogenes.tsv         One row per P-GRe pseudogene with coords, type
                          heuristic, and link-back to HSD parent group.
  chromosome_summary.tsv  Per-chromosome rollup matching the layout the PI
                          uses in her slide-16 table (#genes expanded,
                          same-chr vs different-chr, tandem<1Mb).

Usage
-----
  python3 reconcile_hsd_pgre.py \\
    --hsd  HSDFinder/Salinas_v15_HSDFinder_90_output.txt \\
    --pgre PGRe_PlantPseudo/PGRe_20_04_2026_17h_10m_27s/PGRe_all_genes_Salinas.gff \\
    --nlr-gff PGRe_PlantPseudo/PGRe_PlantPseudo/Salinas_v15_NLRs_helixer.gff3 \\
    --outdir reconcile_out --tag salinas_90
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

# ---------- ID normalization ----------

_STRAND_RE = re.compile(r"_\([+-]?\d*\)\s*$")
_CDS_MIDDLE_RE = re.compile(r"_Lsat_v15_Final_Chr[^_]*_CDS_.*$")


def normalize_id(raw):
    """Return ordered list of fallback match keys for a gene ID."""
    if not raw:
        return []
    s = raw.strip()
    keys = []
    keys.append(s.lower())
    no_strand = _STRAND_RE.sub("", s)
    keys.append(no_strand.lower())
    short = _CDS_MIDDLE_RE.sub("", no_strand)
    keys.append(short.lower())
    out, seen = [], set()
    for k in keys:
        if k and k not in seen:
            seen.add(k); out.append(k)
    return out


# ---------- Coordinate parsing from HSDFinder gene IDs ----------

_CHR_RE = re.compile(r"_Chr(\d+)_CDS_")
_INTERVAL_RE = re.compile(r"(\d+)\.\.(\d+)")
_SINGLE_POS_RE = re.compile(r"^\d+$")


def parse_hsd_coords(gene_id):
    """Extract chrom/start/end/strand/num_exons/cds_length from an HSDFinder gene ID.

    HSDFinder copy IDs look like:
      Lsativa_..._Chr2_000019_Lsat_v15_Final_Chr2_CDS_join(5445638..5448337,5448413..5448952,...)_(+1)
      Lsativa_..._Chr2_003152_Lsat_v15_Final_Chr2_CDS_complement(67355547..67358708)_(+1)
      Lsativa_..._Chr_002543.1.CDS.2_Lsat_v15_Final_Chr1_CDS_complement(join(...))_(+1)

    Returns dict (all fields empty string if unparseable).
    """
    out = {"chromosome": "", "start": "", "end": "", "strand": "",
           "num_exons": "", "cds_total_length": ""}
    if not gene_id:
        return out

    # Chromosome: the Chr<N> token immediately preceding _CDS_ is the physical chromosome
    m = _CHR_RE.search(gene_id)
    if m:
        out["chromosome"] = f"Chr{m.group(1)}"

    # Locate the coordinate payload between the last "_CDS_" and the trailing strand marker
    cds_split = gene_id.rsplit("_CDS_", 1)
    if len(cds_split) != 2:
        return out
    payload = cds_split[1]
    # Strip trailing "_(+1)" / "_(-1)" tag
    payload = _STRAND_RE.sub("", payload)

    # Strand: '-' if outer complement(...) wrapper present, else '+'
    strand = "-" if payload.lstrip().startswith("complement(") else "+"
    out["strand"] = strand
    # Unwrap complement(...) if present
    if payload.startswith("complement(") and payload.endswith(")"):
        payload = payload[len("complement("):-1]
    # Unwrap join(...) if present
    if payload.startswith("join(") and payload.endswith(")"):
        payload = payload[len("join("):-1]

    # Parse exon intervals
    exons = []
    for chunk in payload.split(","):
        chunk = chunk.strip()
        if not chunk:
            continue
        m = _INTERVAL_RE.fullmatch(chunk)
        if m:
            a, b = int(m.group(1)), int(m.group(2))
            exons.append((min(a, b), max(a, b)))
        elif _SINGLE_POS_RE.match(chunk):
            p = int(chunk)
            exons.append((p, p))
    if exons:
        out["start"] = min(s for s, _ in exons)
        out["end"] = max(e for _, e in exons)
        out["num_exons"] = len(exons)
        out["cds_total_length"] = sum(e - s + 1 for s, e in exons)
    return out


# ---------- Parsers ----------

def parse_hsd(path):
    """Yield per-copy dicts from an HSDFinder output file."""
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for line_no, row in enumerate(reader, start=1):
            if not row or all(not c.strip() for c in row):
                continue
            row = (row + [""] * 8)[:8]
            hsd_id = row[0].strip()
            copies = [c.strip() for c in row[1].split(";") if c.strip()]
            lengths = [c.strip() for c in row[2].split(";")]
            analysis = row[3].strip()
            pfam_ids = [c.strip() for c in row[4].split(";")]
            pfam_desc = [c.strip() for c in row[5].split(";")]
            ipr_ids = [c.strip() for c in row[6].split(";")]
            ipr_desc = [c.strip() for c in row[7].split(";")]

            def at(lst, i):
                if not lst:
                    return ""
                if i < len(lst):
                    return lst[i]
                return lst[0] if len(lst) == 1 else ""

            for i, copy_id in enumerate(copies):
                yield {
                    "hsd_group_id": hsd_id,
                    "group_size": len(copies),
                    "copy_id": copy_id,
                    "aa_length": at(lengths, i),
                    "analysis": analysis,
                    "pfam_id": at(pfam_ids, i),
                    "pfam_desc": at(pfam_desc, i),
                    "ipr_id": at(ipr_ids, i),
                    "ipr_desc": at(ipr_desc, i),
                    "_source_line": line_no,
                }


def parse_pgre(path):
    """Return (by_key, records). Each pseudogene also gets num_cds_segments."""
    by_key = defaultdict(list)
    child_counts = defaultdict(int)
    records = []
    with open(path) as fh:
        for line_no, line in enumerate(fh, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs = parts[:9]
            attr_dict = {}
            for kv in attrs.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attr_dict[k.strip()] = v.strip()
            if ftype == "pseudogenic_CDS":
                parent = attr_dict.get("Parent", "")
                if parent:
                    child_counts[parent] += 1
                continue
            if ftype != "pseudogene":
                continue
            rec = {
                "pgre_id": attr_dict.get("ID", ""),
                "parent_gene": attr_dict.get("parent_gene", ""),
                "seqid": seqid,
                "chromosome": _seqid_to_chrom(seqid),
                "start": _to_int(start),
                "end": _to_int(end),
                "strand": strand,
                "identity": _to_float(attr_dict.get("identity")),
                "positive": _to_float(attr_dict.get("positive")),
                "frameshift": _to_int(attr_dict.get("frameshift")),
                "stop_codon": _to_int(attr_dict.get("StopCodon")),
            }
            records.append(rec)
            for key in normalize_id(rec["parent_gene"]):
                by_key[key].append(rec)
    for rec in records:
        rec["num_cds_segments"] = child_counts.get(rec["pgre_id"], 0)
    return by_key, records


def parse_nlr_gff(path):
    """Return set of normalized keys belonging to NLR genes."""
    keys = set()
    if not path:
        return keys
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            for kv in parts[8].split(";"):
                if kv.startswith("ID="):
                    gid = kv[3:].strip()
                    for k in normalize_id(gid):
                        keys.add(k)
    return keys


_SEQID_CHR_RE = re.compile(r"Chr(\d+)")


def _seqid_to_chrom(seqid):
    m = _SEQID_CHR_RE.search(seqid or "")
    return f"Chr{m.group(1)}" if m else (seqid or "")


def _to_float(s):
    try:
        return float(s) if s not in (None, "", ".") else None
    except ValueError:
        return None


def _to_int(s):
    try:
        return int(s) if s not in (None, "", ".") else None
    except ValueError:
        return None


# ---------- NLR classification (Pfam-based, used when no NLR list supplied or as supplement) ----------

NB_ARC_PFAMS = {"PF00931"}
TIR_PFAMS = {"PF01582"}
LRR_PFAMS = {"PF00560", "PF13855", "PF12799", "PF13516", "PF07725", "PF08263"}
RPW8_PFAMS = {"PF05659"}


def nlr_subclass_from_pfam(pfam_str):
    """Best-effort subclass call from a (possibly multi-domain) Pfam string."""
    if not pfam_str:
        return ""
    domains = {d.strip() for d in re.split(r"[;,\s]+", pfam_str) if d.strip()}
    has_nbarc = bool(domains & NB_ARC_PFAMS)
    has_tir = bool(domains & TIR_PFAMS)
    has_lrr = bool(domains & LRR_PFAMS)
    has_rpw8 = bool(domains & RPW8_PFAMS)
    if not has_nbarc:
        return ""
    if has_rpw8:
        return "RNL"
    if has_tir and has_lrr:
        return "TNL"
    if has_tir and not has_lrr:
        return "TN"
    if has_lrr:
        return "CNL"  # assumed (CC not detectable via Pfam)
    return "NL"


# ---------- Pseudogene type heuristic ----------

def classify_pgre_type(rec, hsd_parent_in_group_size):
    """Coarse approximation of P-GRe's duplicated/retro/unitary call.

    - retro: parent has paralogs (group_size >= 2) AND pseudogene has only 1
             CDS segment (intron loss).
    - duplicated: parent has paralogs AND pseudogene has multiple CDS
             segments (intron structure preserved).
    - unitary: parent has no paralog in HSD (group_size < 2 or absent).
    - unknown: insufficient info.
    """
    n_cds = rec.get("num_cds_segments", 0) or 0
    if hsd_parent_in_group_size is None or hsd_parent_in_group_size < 2:
        return "unitary" if hsd_parent_in_group_size is not None else "unknown_no_parent_in_hsd"
    if n_cds <= 1:
        return "retro"
    return "duplicated"


# ---------- Main pipeline ----------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hsd", required=True)
    ap.add_argument("--pgre", required=True)
    ap.add_argument("--nlr-gff", default="", help="Optional NLR GFF3 with gene IDs to tag is_nlr")
    ap.add_argument("--outdir", default="reconcile_out")
    ap.add_argument("--tag", default="")
    ap.add_argument("--tandem-bp", type=int, default=1_000_000,
                    help="Distance cutoff (bp) for tandem same-chr duplication (default 1e6)")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    suffix = f".{args.tag}" if args.tag else ""

    sys.stderr.write(f"[reconcile] parsing P-GRe: {args.pgre}\n")
    pgre_by_key, pgre_records = parse_pgre(args.pgre)
    sys.stderr.write(f"[reconcile]   {len(pgre_records)} pseudogene records\n")

    nlr_keys = parse_nlr_gff(args.nlr_gff)
    if args.nlr_gff:
        sys.stderr.write(f"[reconcile] loaded {len(nlr_keys)} NLR id-keys from {args.nlr_gff}\n")

    sys.stderr.write(f"[reconcile] parsing HSDFinder: {args.hsd}\n")
    hsd_copies = list(parse_hsd(args.hsd))
    sys.stderr.write(f"[reconcile]   {len(hsd_copies)} copies\n")

    # Decorate every HSD copy with parsed coords
    for rec in hsd_copies:
        rec.update(parse_hsd_coords(rec["copy_id"]))

    # Build per-group lists keyed by hsd_group_id
    groups = defaultdict(list)
    for rec in hsd_copies:
        groups[rec["hsd_group_id"]].append(rec)

    # Build per-gene HSD index for later parent_gene lookups (group_size)
    hsd_keys_to_group_size = {}
    hsd_keys_to_copy = {}
    for rec in hsd_copies:
        for k in normalize_id(rec["copy_id"]):
            hsd_keys_to_group_size[k] = max(hsd_keys_to_group_size.get(k, 0), rec["group_size"])
            hsd_keys_to_copy.setdefault(k, rec)

    # ---- Spatial features per copy: same-chr/diff-chr paralog counts + nearest distance + tandem class
    for gid, members in groups.items():
        for i, rec in enumerate(members):
            same_chr = []
            diff_chr = 0
            for j, other in enumerate(members):
                if i == j:
                    continue
                if rec["chromosome"] and other["chromosome"] and rec["chromosome"] == other["chromosome"]:
                    same_chr.append(other)
                else:
                    diff_chr += 1
            rec["n_paralogs_same_chr"] = len(same_chr)
            rec["n_paralogs_diff_chr"] = diff_chr
            # Nearest paralog distance (gene-to-gene, edge-to-edge)
            nearest = ""
            if same_chr and rec["start"] != "" and rec["end"] != "":
                rs, re_ = rec["start"], rec["end"]
                best = None
                for o in same_chr:
                    if o["start"] == "" or o["end"] == "":
                        continue
                    # edge distance (0 if overlapping)
                    d = max(0, max(rs, o["start"]) - min(re_, o["end"]))
                    if best is None or d < best:
                        best = d
                if best is not None:
                    nearest = best
            rec["nearest_paralog_distance_bp"] = nearest
            # Tandem class
            if rec["group_size"] <= 1:
                rec["tandem_class"] = "singleton"
            elif len(same_chr) == 0:
                rec["tandem_class"] = "dispersed_trans"
            elif isinstance(nearest, int) and nearest <= args.tandem_bp:
                rec["tandem_class"] = "tandem"
            else:
                rec["tandem_class"] = "proximal_same_chr"

    # ---- NLR call ----
    def is_nlr(rec):
        if nlr_keys:
            for k in normalize_id(rec["copy_id"] if "copy_id" in rec else rec.get("parent_gene", "")):
                if k in nlr_keys:
                    return True
        return False

    for rec in hsd_copies:
        rec["is_nlr"] = "yes" if is_nlr(rec) else ("yes_pfam" if nlr_subclass_from_pfam(rec.get("pfam_id", "")) else "")
        rec["nlr_subclass"] = nlr_subclass_from_pfam(rec.get("pfam_id", ""))

    # ---- Outputs ----
    genes_path = os.path.join(args.outdir, f"genes{suffix}.tsv")
    groups_path = os.path.join(args.outdir, f"hsd_groups{suffix}.tsv")
    pseudo_path = os.path.join(args.outdir, f"pseudogenes{suffix}.tsv")
    chrom_path = os.path.join(args.outdir, f"chromosome_summary{suffix}.tsv")

    # 1) genes.tsv - one row per HSD copy AND one row per P-GRe pseudogene
    gene_cols = [
        "source", "chromosome", "start", "end", "strand", "length_bp",
        "num_exons", "cds_total_length",
        "gene_id",
        # HSD-specific
        "hsd_group_id", "hsd_group_size", "aa_length",
        "pfam_id", "pfam_desc", "ipr_id", "ipr_desc",
        "n_paralogs_same_chr", "n_paralogs_diff_chr",
        "nearest_paralog_distance_bp", "tandem_class",
        # P-GRe-specific
        "pgre_id", "parent_gene", "pgre_identity", "pgre_positive",
        "pgre_frameshift", "pgre_stop_codon", "pgre_num_cds_segments",
        "pgre_type", "parent_hsd_group_id", "parent_hsd_group_size",
        # Annotation
        "is_nlr", "nlr_subclass", "within_mrc",
    ]
    with open(genes_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=gene_cols, delimiter="\t")
        w.writeheader()
        # HSD copies
        for rec in hsd_copies:
            length_bp = ""
            if rec["start"] != "" and rec["end"] != "":
                length_bp = rec["end"] - rec["start"] + 1
            w.writerow({
                "source": "HSD",
                "chromosome": rec["chromosome"],
                "start": rec["start"],
                "end": rec["end"],
                "strand": rec["strand"],
                "length_bp": length_bp,
                "num_exons": rec["num_exons"],
                "cds_total_length": rec["cds_total_length"],
                "gene_id": rec["copy_id"],
                "hsd_group_id": rec["hsd_group_id"],
                "hsd_group_size": rec["group_size"],
                "aa_length": rec["aa_length"],
                "pfam_id": rec["pfam_id"],
                "pfam_desc": rec["pfam_desc"],
                "ipr_id": rec["ipr_id"],
                "ipr_desc": rec["ipr_desc"],
                "n_paralogs_same_chr": rec["n_paralogs_same_chr"],
                "n_paralogs_diff_chr": rec["n_paralogs_diff_chr"],
                "nearest_paralog_distance_bp": rec["nearest_paralog_distance_bp"],
                "tandem_class": rec["tandem_class"],
                "pgre_id": "", "parent_gene": "", "pgre_identity": "",
                "pgre_positive": "", "pgre_frameshift": "",
                "pgre_stop_codon": "", "pgre_num_cds_segments": "",
                "pgre_type": "", "parent_hsd_group_id": "", "parent_hsd_group_size": "",
                "is_nlr": rec["is_nlr"], "nlr_subclass": rec["nlr_subclass"],
                "within_mrc": "",
            })
        # P-GRe pseudogenes
        for rec in pgre_records:
            # link back: does parent_gene appear in any HSD copy?
            parent_keys = normalize_id(rec["parent_gene"])
            parent_group_size = None
            parent_hsd_group_id = ""
            for k in parent_keys:
                if k in hsd_keys_to_group_size:
                    parent_group_size = hsd_keys_to_group_size[k]
                    parent_hsd_group_id = hsd_keys_to_copy[k]["hsd_group_id"]
                    break
            pgre_type = classify_pgre_type(rec, parent_group_size)
            nlr_flag = ""
            if nlr_keys and any(k in nlr_keys for k in parent_keys):
                nlr_flag = "yes"
            length_bp = ""
            if rec["start"] is not None and rec["end"] is not None:
                length_bp = rec["end"] - rec["start"] + 1
            w.writerow({
                "source": "PGRe",
                "chromosome": rec["chromosome"],
                "start": rec["start"] if rec["start"] is not None else "",
                "end": rec["end"] if rec["end"] is not None else "",
                "strand": rec["strand"],
                "length_bp": length_bp,
                "num_exons": rec["num_cds_segments"],
                "cds_total_length": "",
                "gene_id": rec["pgre_id"],
                "hsd_group_id": "", "hsd_group_size": "", "aa_length": "",
                "pfam_id": "", "pfam_desc": "", "ipr_id": "", "ipr_desc": "",
                "n_paralogs_same_chr": "", "n_paralogs_diff_chr": "",
                "nearest_paralog_distance_bp": "", "tandem_class": "",
                "pgre_id": rec["pgre_id"],
                "parent_gene": rec["parent_gene"],
                "pgre_identity": rec["identity"] if rec["identity"] is not None else "",
                "pgre_positive": rec["positive"] if rec["positive"] is not None else "",
                "pgre_frameshift": rec["frameshift"] if rec["frameshift"] is not None else "",
                "pgre_stop_codon": rec["stop_codon"] if rec["stop_codon"] is not None else "",
                "pgre_num_cds_segments": rec["num_cds_segments"],
                "pgre_type": pgre_type,
                "parent_hsd_group_id": parent_hsd_group_id,
                "parent_hsd_group_size": parent_group_size if parent_group_size is not None else "",
                "is_nlr": nlr_flag, "nlr_subclass": "",
                "within_mrc": "",
            })
    sys.stderr.write(f"[reconcile] wrote {genes_path}\n")

    # 2) hsd_groups.tsv - one row per cluster with parsed member coords
    group_cols = [
        "hsd_group_short_id", "hsd_group_id", "group_size",
        "chromosomes_spanned", "n_chromosomes",
        "n_tandem_members", "n_proximal_same_chr_members", "n_dispersed_trans_members",
        "cluster_classification",
        "member_coords", "member_ids",
        "any_pfam", "any_nlr_subclass",
    ]
    with open(groups_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=group_cols, delimiter="\t")
        w.writeheader()
        for idx, (gid, members) in enumerate(sorted(groups.items()), start=1):
            chroms = sorted({m["chromosome"] for m in members if m["chromosome"]})
            n_tandem = sum(1 for m in members if m["tandem_class"] == "tandem")
            n_prox = sum(1 for m in members if m["tandem_class"] == "proximal_same_chr")
            n_disp = sum(1 for m in members if m["tandem_class"] == "dispersed_trans")
            if len(chroms) == 1 and n_tandem == len(members):
                cluster_cls = "pure_tandem_array"
            elif len(chroms) == 1:
                cluster_cls = "same_chr_mixed"
            elif n_disp == len(members):
                cluster_cls = "purely_dispersed"
            else:
                cluster_cls = "mixed_chr"
            member_coords = ";".join(
                f"{m['chromosome'] or '?'}:{m['start']}-{m['end']}({m['strand'] or '?'})"
                for m in members
            )
            pfams = sorted({m["pfam_id"] for m in members if m["pfam_id"]})
            subclasses = sorted({m["nlr_subclass"] for m in members if m["nlr_subclass"]})
            w.writerow({
                "hsd_group_short_id": f"HSD{idx:05d}",
                "hsd_group_id": gid,
                "group_size": len(members),
                "chromosomes_spanned": ",".join(chroms),
                "n_chromosomes": len(chroms),
                "n_tandem_members": n_tandem,
                "n_proximal_same_chr_members": n_prox,
                "n_dispersed_trans_members": n_disp,
                "cluster_classification": cluster_cls,
                "member_coords": member_coords,
                "member_ids": ";".join(m["copy_id"] for m in members),
                "any_pfam": ";".join(pfams),
                "any_nlr_subclass": ";".join(subclasses),
            })
    sys.stderr.write(f"[reconcile] wrote {groups_path}\n")

    # 3) pseudogenes.tsv - pseudogene-centric
    pseudo_cols = [
        "pgre_id", "chromosome", "start", "end", "strand", "length_bp",
        "parent_gene", "parent_hsd_group_id", "parent_hsd_group_size",
        "identity", "positive", "frameshift", "stop_codon",
        "num_cds_segments", "pgre_type", "is_nlr",
    ]
    with open(pseudo_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pseudo_cols, delimiter="\t")
        w.writeheader()
        for rec in pgre_records:
            parent_keys = normalize_id(rec["parent_gene"])
            parent_group_size = None
            parent_hsd_group_id = ""
            for k in parent_keys:
                if k in hsd_keys_to_group_size:
                    parent_group_size = hsd_keys_to_group_size[k]
                    parent_hsd_group_id = hsd_keys_to_copy[k]["hsd_group_id"]
                    break
            pgre_type = classify_pgre_type(rec, parent_group_size)
            nlr_flag = "yes" if (nlr_keys and any(k in nlr_keys for k in parent_keys)) else ""
            length_bp = ""
            if rec["start"] is not None and rec["end"] is not None:
                length_bp = rec["end"] - rec["start"] + 1
            w.writerow({
                "pgre_id": rec["pgre_id"], "chromosome": rec["chromosome"],
                "start": rec["start"] if rec["start"] is not None else "",
                "end": rec["end"] if rec["end"] is not None else "",
                "strand": rec["strand"], "length_bp": length_bp,
                "parent_gene": rec["parent_gene"],
                "parent_hsd_group_id": parent_hsd_group_id,
                "parent_hsd_group_size": parent_group_size if parent_group_size is not None else "",
                "identity": rec["identity"] if rec["identity"] is not None else "",
                "positive": rec["positive"] if rec["positive"] is not None else "",
                "frameshift": rec["frameshift"] if rec["frameshift"] is not None else "",
                "stop_codon": rec["stop_codon"] if rec["stop_codon"] is not None else "",
                "num_cds_segments": rec["num_cds_segments"],
                "pgre_type": pgre_type, "is_nlr": nlr_flag,
            })
    sys.stderr.write(f"[reconcile] wrote {pseudo_path}\n")

    # 4) chromosome_summary.tsv - matches the layout from her slide-16 table
    chrom_stats = defaultdict(lambda: {
        "n_hsd_genes": 0,
        "n_with_duplication": 0,
        "n_same_chr_expansion": 0,
        "n_diff_chr_expansion": 0,
        "n_tandem": 0,
        "n_proximal_same_chr": 0,
        "n_pseudogenes": 0,
        "n_nlr_pseudogenes": 0,
        "n_nlr_genes": 0,
    })
    for rec in hsd_copies:
        c = rec["chromosome"] or "unknown"
        s = chrom_stats[c]
        s["n_hsd_genes"] += 1
        if rec["group_size"] >= 2:
            s["n_with_duplication"] += 1
        if rec["n_paralogs_same_chr"] > 0:
            s["n_same_chr_expansion"] += 1
        if rec["n_paralogs_diff_chr"] > 0:
            s["n_diff_chr_expansion"] += 1
        if rec["tandem_class"] == "tandem":
            s["n_tandem"] += 1
        if rec["tandem_class"] == "proximal_same_chr":
            s["n_proximal_same_chr"] += 1
        if rec["is_nlr"]:
            s["n_nlr_genes"] += 1
    for rec in pgre_records:
        c = rec["chromosome"] or "unknown"
        chrom_stats[c]["n_pseudogenes"] += 1
        if nlr_keys and any(k in nlr_keys for k in normalize_id(rec["parent_gene"])):
            chrom_stats[c]["n_nlr_pseudogenes"] += 1

    chrom_cols = ["chromosome"] + list(next(iter(chrom_stats.values())).keys()) if chrom_stats else ["chromosome"]
    with open(chrom_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(chrom_cols)
        # Stable chromosome ordering: numeric Chr first, then others
        def chrom_sort_key(c):
            m = re.match(r"Chr(\d+)$", c)
            return (0, int(m.group(1))) if m else (1, c)
        for c in sorted(chrom_stats.keys(), key=chrom_sort_key):
            s = chrom_stats[c]
            w.writerow([c] + [s[k] for k in chrom_cols[1:]])
    sys.stderr.write(f"[reconcile] wrote {chrom_path}\n")
    sys.stderr.write("[reconcile] done.\n")


if __name__ == "__main__":
    main()
