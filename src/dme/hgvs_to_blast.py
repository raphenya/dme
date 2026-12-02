#!/usr/bin/env python3
"""
hgvs_to_blast.py - Convert HGVS protein substitutions (e.g. p.Arg506Ser) into
short one-letter mutations (R506S) and, optionally, check each one against a
BLAST protein alignment.

Examples
--------
  # Just convert
  python hgvs_to_blast.py p.Arg506Ser p.Ser500Cys
  python hgvs_to_blast.py --file mutations.txt

  # Check against BLAST pairwise text output (default -outfmt 0)
  python hgvs_to_blast.py p.Arg506Ser p.Ser500Cys --blast result.txt

  # Check against tabular BLAST output. Run BLAST with exactly:
  #   -outfmt "6 qseqid sseqid qstart qend sstart send qseq sseq"
  python hgvs_to_blast.py --file muts.txt --blast hits.tsv

  # By default the *subject* (database hit) is treated as the reference protein
  # whose numbering the HGVS positions use. If your reference is the query:
  python hgvs_to_blast.py p.Arg506Ser --blast result.txt --ref query

Accepted input forms: p.Arg506Ser, p.(Arg506Ser), Arg506Ser, p.R506S, R506S,
NP_000537.3:p.Arg506Ser, nonsense (p.Arg506Ter / p.Arg506* / R506X) and
synonymous (p.Arg506=). Indels, frameshifts and extensions are reported as
unsupported.
"""

import argparse
import csv
import re
import sys
from dataclasses import dataclass

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Sec": "U", "Pyl": "O", "Ter": "*", "Xaa": "X",
}
ONE_LETTERS = set(THREE_TO_ONE.values()) - {"X"}

_AA3 = "|".join(THREE_TO_ONE)
RE_THREE = re.compile(rf"^({_AA3})(\d+)({_AA3}|=|\*)$", re.IGNORECASE)
RE_ONE = re.compile(r"^([A-Z*])(\d+)([A-Z*=])$")


@dataclass
class Mutation:
    original: str
    ref: str          # one-letter reference residue
    pos: int          # 1-based position on the reference protein
    alt: str          # one-letter alternate residue ('*' = stop)

    @property
    def short(self) -> str:
        return f"{self.ref}{self.pos}{self.alt}"


def _aa3(code: str) -> str:
    """Case-insensitive three-letter lookup."""
    for k, v in THREE_TO_ONE.items():
        if k.lower() == code.lower():
            return v
    raise KeyError(code)


def parse_hgvs(text: str) -> Mutation:
    s = text.strip()
    if ":" in s:                       # drop accession prefix (NP_xxx:p.)
        s = s.split(":", 1)[1]
    if s.startswith("p."):
        s = s[2:]
    s = s.strip("()")                  # predicted-consequence parentheses

    m = RE_THREE.match(s)
    if m:
        ref = _aa3(m.group(1))
        alt_raw = m.group(3)
        alt = ref if alt_raw == "=" else ("*" if alt_raw == "*" else _aa3(alt_raw))
        return Mutation(text, ref, int(m.group(2)), alt)

    m = RE_ONE.match(s.upper())
    if m and m.group(1) in ONE_LETTERS | {"*"}:
        ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        alt = {"=": ref, "X": "*"}.get(alt, alt)   # R506X is conventionally a stop
        return Mutation(text, ref, pos, alt)

    raise ValueError(f"unsupported or unrecognised HGVS protein change: {text!r}")


# ----------------------------------------------------------------------------
# BLAST parsing
# ----------------------------------------------------------------------------
@dataclass
class HSP:
    hit: str
    qstart: int
    qseq: str
    sstart: int
    sseq: str


def parse_blast_text(lines):
    """Parse default pairwise BLAST output (-outfmt 0) into HSPs."""
    hsps, hit = [], "unknown"
    cur = None

    def flush():
        if cur and cur["q"]:
            hsps.append(HSP(cur["hit"], cur["qstart"], "".join(cur["q"]),
                            cur["sstart"], "".join(cur["s"])))

    for line in lines:
        if line.startswith(">"):
            flush(); cur = None
            hit = line[1:].strip().split()[0] if line[1:].strip() else "unknown"
        elif line.lstrip().startswith("Score ="):
            flush()
            cur = {"hit": hit, "qstart": None, "sstart": None, "q": [], "s": []}
        elif cur is not None and (line.startswith("Query") or line.startswith("Sbjct")):
            parts = line.split()
            if len(parts) < 4:
                continue
            start, seq = int(parts[1]), parts[2]
            if parts[0].startswith("Query"):
                if cur["qstart"] is None:
                    cur["qstart"] = start
                cur["q"].append(seq)
            else:
                if cur["sstart"] is None:
                    cur["sstart"] = start
                cur["s"].append(seq)
    flush()
    return hsps


def parse_blast_tabular(lines):
    """Parse -outfmt '6 qseqid sseqid qstart qend sstart send qseq sseq'."""
    hsps = []
    for row in csv.reader(lines, delimiter="\t"):
        if not row or row[0].startswith("#"):
            continue
        if len(row) < 8:
            raise ValueError(
                "tabular BLAST must be: -outfmt \"6 qseqid sseqid qstart qend "
                "sstart send qseq sseq\"")
        hsps.append(HSP(row[1], int(row[2]), row[6], int(row[4]), row[7]))
    return hsps


def load_blast(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    first = next((l for l in lines if l.strip() and not l.startswith("#")), "")
    if "\t" in first:
        return parse_blast_tabular(lines)
    return parse_blast_text(lines)


# ----------------------------------------------------------------------------
# Checking
# ----------------------------------------------------------------------------
def residue_at(hsp: HSP, pos: int, ref_side: str):
    """Return (ref_residue, other_residue) at reference position `pos`, or None
    if the HSP does not cover it."""
    if ref_side == "subject":
        ref_seq, ref_start, other_seq = hsp.sseq, hsp.sstart, hsp.qseq
    else:
        ref_seq, ref_start, other_seq = hsp.qseq, hsp.qstart, hsp.sseq

    p = ref_start - 1
    for r, o in zip(ref_seq, other_seq):
        if r != "-":
            p += 1
            if p == pos:
                return r.upper(), o.upper()
            if p > pos:
                break
    return None


def check(mut: Mutation, hsps, ref_side):
    """Yield (hit, ref_seen, sample_seen, status, note) for each covering HSP."""
    found = False
    for hsp in hsps:
        res = residue_at(hsp, mut.pos, ref_side)
        if res is None:
            continue
        found = True
        ref_seen, other = res
        note = ""
        if ref_seen != mut.ref:
            note = (f"reference has {ref_seen} at {mut.pos}, HGVS expects "
                    f"{mut.ref} - check isoform/numbering")
        if other == "-":
            status = "GAP"
        elif mut.alt == mut.ref:          # synonymous
            status = "WT" if other == mut.ref else "OTHER"
        elif other == mut.alt:
            status = "MUTANT"
        elif other == mut.ref:
            status = "WT"
        else:
            status = "OTHER"
        yield hsp.hit, ref_seen, other, status, note
    if not found:
        yield "-", "-", "-", "NOT_COVERED", "no HSP spans this position"


# ----------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Convert HGVS protein changes to one-letter form and "
                    "optionally check them against a BLAST alignment.")
    ap.add_argument("mutations", nargs="*", help="e.g. p.Arg506Ser p.Ser500Cys")
    ap.add_argument("-f", "--file", help="file with one HGVS change per line")
    ap.add_argument("-b", "--blast", help="BLAST output (pairwise text or tabular)")
    ap.add_argument("--ref", choices=["subject", "query"], default="subject",
                    help="which side of the alignment is the reference protein "
                         "(default: subject)")
    ap.add_argument("-o", "--out", help="write TSV here instead of stdout")
    args = ap.parse_args(argv)

    raw = list(args.mutations)
    if args.file:
        with open(args.file) as fh:
            raw += [l.strip() for l in fh if l.strip() and not l.startswith("#")]
    if not raw:
        ap.error("give mutations on the command line or with --file")

    muts = []
    for r in raw:
        try:
            muts.append(parse_hgvs(r))
        except ValueError as e:
            print(f"WARNING: {e}", file=sys.stderr)

    out = open(args.out, "w", newline="") if args.out else sys.stdout
    w = csv.writer(out, delimiter="\t", lineterminator="\n")

    if not args.blast:
        w.writerow(["hgvs", "short", "ref", "pos", "alt"])
        for m in muts:
            w.writerow([m.original, m.short, m.ref, m.pos, m.alt])
    else:
        hsps = load_blast(args.blast)
        if not hsps:
            sys.exit(f"no alignments found in {args.blast}")
        w.writerow(["hgvs", "short", "hit", "ref_in_alignment",
                    "sample_residue", "status", "note"])
        for m in muts:
            for row in check(m, hsps, args.ref):
                w.writerow([m.original, m.short, *row])

    if args.out:
        out.close()


if __name__ == "__main__":
    main()
