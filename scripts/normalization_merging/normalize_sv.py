#!/usr/bin/env python3
# Normalise one family's SV or CNV calls from one caller into a Talos-ready VCF. See README.md.
from __future__ import annotations

import argparse
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

CALLERS = ("pbsv", "dragen-sv", "dragen-cnv", "hificnv", "sawfish")
CNV_CALLERS = ("dragen-cnv", "hificnv")
# callers whose FORMAT/CN is Float and is rewritten as Integer (the merge needs one CN type across callers)
CN_TO_INTEGER = ("hificnv", "sawfish")
CANONICAL = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
MIN_SV_LENGTH = 50

# truvari executable: $TRUVARI if set, else "truvari" on PATH. On HPF the truvari module only prints a
# "source activate" hint, so set TRUVARI=/hpf/tools/alma8/truvari/5.1.1/bin/truvari instead.
TRUVARI = os.environ.get("TRUVARI", "truvari")

# crg2-pacbio cnvreport.smk settings for merging per-sample HiFiCNV calls into one family VCF
HIFICNV_COLLAPSE = ["--sizemin", "50", "--sizemax", "5000000000", "--refdist", "4000",
                    "--pctsize", "0.5", "--pctovl", "0.5", "--pctseq", "0", "-k", "common"]

# BND ALTs: t[p[  t]p]  ]p]t  [p[t   with p = chrom:pos
BND_PARTNER = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")

# INFO fields this script defines; any existing definition is replaced
OUR_INFO = {
    "SVLEN": "Number=1,Type=Integer,Description=\"Absolute SV length in bp (normalised: positive for every type, "
             "END-POS for CNVs, absent for BND)\"",
    "CHR2": "Number=1,Type=String,Description=\"BND partner chromosome, from the bracket ALT\"",
    "END2": "Number=1,Type=Integer,Description=\"BND partner position, from the bracket ALT\"",
    "SVLEN_LOWER_BOUND": "Number=0,Type=Flag,Description=\"SVLEN is a lower bound: insertion without a full "
                         "length, set from LEFT_SVINSSEQ + RIGHT_SVINSSEQ\"",
    "SV_CALLER": "Number=1,Type=String,Description=\"Caller of the original record (normalize_sv.py --caller)\"",
}


class Drop(Exception):
    """Raised by the record rules to drop a record; the message is the QC reason."""



class Record:
    """One VCF data line. INFO is an ordered dict; flags have the value None."""

    def __init__(self, line: str):
        self.fields = line.rstrip("\n").split("\t")
        self.info: dict[str, str | None] = {}
        if self.fields[7] not in ("", "."):
            for item in self.fields[7].split(";"):
                key, has_value, value = item.partition("=")
                self.info[key] = value if has_value else None

    chrom = property(lambda self: self.fields[0])
    pos = property(lambda self: int(self.fields[1]))
    alt = property(lambda self: self.fields[4])

    def line(self) -> str:
        self.fields[7] = ";".join(k if v is None else f"{k}={v}" for k, v in self.info.items()) or "."
        return "\t".join(self.fields) + "\n"


def run(cmd: list[str]) -> str:
    """Run a command, fail loudly, return stdout."""
    return subprocess.run(cmd, check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout


def count_records(vcf: Path) -> int:
    """Record count from the index; counted by reading the file if there is no index, or if the index reports 0
    (older .tbi / .csi files without record stats report 0 instead of failing)."""
    try:
        n = int(run(["bcftools", "index", "-n", str(vcf)]).strip())
        if n > 0:
            return n
    except (subprocess.CalledProcessError, ValueError):
        pass
    return sum(1 for _ in run(["bcftools", "view", "-H", str(vcf)]).splitlines())


def stream(upstream: list[list[str]], downstream: list[str], transform) -> None:
    """Pipe: upstream[0] | upstream[1] | ... | transform(text lines) | downstream."""
    procs, pipe = [], None
    for cmd in upstream:
        p = subprocess.Popen(cmd, stdin=pipe, stdout=subprocess.PIPE)
        if pipe is not None:
            pipe.close()
        procs.append(p)
        pipe = p.stdout
    sink = subprocess.Popen(downstream, stdin=subprocess.PIPE, universal_newlines=True)
    try:
        for line in transform(io.TextIOWrapper(pipe)):
            sink.stdin.write(line)
        sink.stdin.close()
    except BaseException:
        for p in procs + [sink]:
            p.kill()
        raise
    failed = [" ".join(p.args) for p in procs + [sink] if p.wait() != 0]
    if failed:
        raise RuntimeError("command failed: " + " | ".join(failed))



def svtype_of(rec: Record, caller: str) -> str:
    if caller == "dragen-cnv":
        # DRAGEN writes SVTYPE=CNV for every record; gain/loss is only in the ALT. SVAnnotate gives PREDICTED_LOF
        # to DEL only, so with SVTYPE=CNV Talos would drop every DRAGEN CNV loss. CPHI-DRAGEN-anno does the same.
        svtype = {"<DEL>": "DEL", "<DUP>": "DUP"}.get(rec.alt)
        if svtype is None:
            raise Drop("cnv_unexpected_alt_" + rec.alt)
        rec.info["SVTYPE"] = svtype
        return svtype
    svtype = rec.info.get("SVTYPE")
    if not svtype:
        raise Drop("no_svtype")
    if caller == "sawfish" and svtype == "CNV":
        # <CNV>: a depth-only interval where some samples gain and others lose; no single type, so dropped
        raise Drop("sawfish_cnv_gain_and_loss")
    return svtype


def record_caller(rec: Record, caller: str) -> str:
    """SV_CALLER for the record. Sawfish depth-only calls (SVCLAIM=D) are CNV calls with bin-level boundaries, so
    they get their own label (and a lower priority in the cohort merge); J and DJ records have breakpoint support."""
    if caller == "sawfish" and rec.info.get("SVCLAIM") == "D":
        return "sawfish-cnv"
    return caller


def set_svlen(rec: Record, caller: str, svtype: str, changed: Counter) -> None:
    """One positive SVLEN per record (Talos reads info.svlen directly; truvari and SVAFotate need it too)."""
    if svtype == "BND":
        rec.info.pop("SVLEN", None)      # a breakend has no length; Talos labels it CHR2:END2 instead
        return

    lower_bound = False
    if caller in CNV_CALLERS:
        # END - POS (POS is the base before the event). HiFiCNV writes END-POS+1, and a split DRAGEN site's SVLEN
        # belonged to the multi-ALT record, so recompute for both.
        if "END" not in rec.info:
            raise Drop("cnv_no_end")
        length = int(rec.info["END"]) - rec.pos
    else:
        value = rec.info.get("SVLEN")
        if value and "," in value:
            # one ALT per record, so this should never happen - stop rather than guess
            raise ValueError(f"SVLEN with several values at {rec.chrom}:{rec.pos} ({value})")
        if value not in (None, "", "."):
            length = abs(int(value))     # pbsv / DRAGEN write deletions negative
        elif caller == "dragen-sv" and svtype == "INS":
            # DRAGEN could not assemble the whole insertion and only reports the flanks: use their total length as
            # a lower bound. CPHI-DRAGEN-anno leaves SVLEN missing (then it never matches a population SV).
            length = len(rec.info.get("LEFT_SVINSSEQ") or "") + len(rec.info.get("RIGHT_SVINSSEQ") or "")
            lower_bound = True
            changed["ins_svlen_from_flanks"] += 1
            if length == 0:
                changed["ins_svlen_from_flanks_but_no_flank_seq"] += 1
        else:
            raise Drop("no_svlen_" + svtype)

    # < 50 bp events are small indels and belong to the small-variant VCF (CPHI-DRAGEN-anno and crg2-pacbio
    # filter_length do the same, and also keep the unknown-length ones)
    if length < MIN_SV_LENGTH and not lower_bound:
        raise Drop("under_50bp_" + svtype)
    rec.info["SVLEN"] = str(length)
    if lower_bound:
        rec.info["SVLEN_LOWER_BOUND"] = None


def clamp_cipos(rec: Record, changed: Counter) -> None:
    """HiFiCNV's +-2000 bp CIPOS at a chromosome start points before position 1 (crg2-pacbio fix_hifi_cnv_CI.py)."""
    ci = rec.info.get("CIPOS")
    if not ci or "," not in ci:
        return
    low, high = ci.split(",", 1)
    if low.lstrip("-").isdigit() and rec.pos + int(low) < 1:
        rec.info["CIPOS"] = f"{1 - rec.pos},{high}"
        changed["cipos_clamped"] += 1


def add_bnd_partner(rec: Record, changed: Counter) -> None:
    """CHR2/END2 from the ALT: Talos labels a BND by CHR2:END2, and SVAnnotate's BND convention uses them."""
    match = BND_PARTNER.search(rec.alt)
    if not match:
        changed["bnd_alt_without_partner"] += 1
        return
    chr2, end2 = match.groups()
    if chr2 not in CANONICAL:
        raise Drop("bnd_partner_non_canonical")
    rec.info["CHR2"] = chr2
    rec.info["END2"] = end2


def new_genotype(gt: str, cn: str, caller: str) -> str:
    alleles = re.split(r"[/|]", gt)
    missing = all(a == "." for a in alleles)

    if caller == "hificnv":
        # HiFiCNV GTs are placeholders (always 0/1). Rebuild from the absolute copy number, as crg2-pacbio's report
        # does: no copies left -> 1/1, any other call -> 0/1. After the family merge ./. means "called in another
        # sample, not this one" -> 0/0 (HiFiCNV is genome-wide, so no call = reference).
        if missing:
            return "0/0"
        return "1/1" if cn not in (".", "") and float(cn) == 0 else "0/1"

    if caller == "dragen-cnv" and missing and cn == "2":
        return "0/0"         # copy-neutral in this sample

    if caller == "sawfish-cnv" and missing:
        # depth-only call, ./. with no CN: no copy-number change called in this sample. Sawfish re-segments depth in
        # every sample when joint calling, so treated as reference, as for HiFiCNV
        return "0/0"

    if len(alleles) == 2 and alleles.count(".") == 1:
        # half-missing (./1 for DRAGEN CNV and Sawfish gains, ./0): Hail cannot hold partial calls and makes them fully missing,
        # which would lose those carriers
        known = alleles[0] if alleles[1] == "." else alleles[1]
        return "0/0" if known == "0" else "0/" + known
    return gt


def fix_genotypes(rec: Record, caller: str, changed: Counter) -> None:
    fmt = rec.fields[8].split(":")
    if "GT" not in fmt:
        raise Drop("no_format_gt")
    gt_i = fmt.index("GT")
    cn_i = fmt.index("CN") if "CN" in fmt else None
    for s in range(9, len(rec.fields)):
        values = rec.fields[s].split(":")
        values += ["."] * (len(fmt) - len(values))       # trailing fields may be left out
        gt, cn = values[gt_i], (values[cn_i] if cn_i is not None else ".")
        new = new_genotype(gt, cn, record_caller(rec, caller))
        if caller in CN_TO_INTEGER and cn_i is not None and cn not in (".", ""):
            values[cn_i] = str(int(float(cn)))           # CN header becomes Integer (values are whole numbers)
        if new != gt:
            changed[f"gt_{gt}_to_{new}"] += 1
            values[gt_i] = new
        rec.fields[s] = ":".join(values)


def fix_record(rec: Record, caller: str, changed: Counter) -> str:
    """All record rules in order. Returns the SVTYPE, or raises Drop."""
    svtype = svtype_of(rec, caller)
    set_svlen(rec, caller, svtype, changed)
    clamp_cipos(rec, changed)
    if svtype == "BND":
        add_bnd_partner(rec, changed)
    fix_genotypes(rec, caller, changed)
    rec.info["SV_CALLER"] = record_caller(rec, caller)
    return svtype


def fix_header_line(line: str, caller: str) -> list[str]:
    if line.startswith("##INFO=<ID="):
        if line[len("##INFO=<ID="):].split(",", 1)[0] in OUR_INFO:
            return []                       # re-added below with our definition
    if caller in CN_TO_INTEGER and line.startswith("##FORMAT=<ID=CN,"):
        return [line.replace("Type=Float", "Type=Integer")]
    if line.startswith("#CHROM"):
        return [f"##INFO=<ID={k},{v}>\n" for k, v in OUR_INFO.items()] + [f"##normalize_sv=<caller={caller}>\n", line]
    return [line]


def fix_records(lines, caller: str, qc: dict, dropped: Counter, changed: Counter, svtypes: Counter):
    """The transform for stream(): header fixes, then fix_record() on every record."""
    n_in = 0
    for line in lines:
        if line.startswith("#"):
            yield from fix_header_line(line, caller)
            continue
        n_in += 1
        rec = Record(line)
        try:
            svtypes[fix_record(rec, caller, changed)] += 1
        except Drop as reason:
            dropped[str(reason)] += 1
            continue
        yield rec.line()
    qc["records_in_record_fixes"] = n_in
    qc["records_out_record_fixes"] = sum(svtypes.values())



def normalise(args, work: Path) -> dict:
    out = Path(args.out)
    prefix = str(out)[: -len(".vcf.gz")]
    qc: dict = {"caller": args.caller, "inputs": ";".join(args.inputs)}

    qc["records_raw"] = sum(count_records(Path(v)) for v in args.inputs)

    # 1. hificnv with several inputs: one family VCF, exactly as crg2-pacbio cnvreport.smk (rules bcftools_merge and
    #    truvari_collapse, on the raw per-sample VCFs). Its output (cnv/{family}.cnv.truvari.merge[.fix.CIPOS].vcf)
    #    can instead be given here as the single input, which skips this step.
    stage = Path(args.inputs[0])
    if len(args.inputs) > 1:
        if shutil.which(TRUVARI) is None:
            sys.exit(f"truvari not found ({TRUVARI}); set TRUVARI to its path (needed to merge several hificnv VCFs)")
        merged = work / "merged.vcf.gz"
        # put the samples' VCFs side by side; -m none: records are only joined when CHROM, POS, REF and ALT match
        run(["bcftools", "merge", "-m", "none", "-Oz", "-o", str(merged)] + list(args.inputs))
        run(["bcftools", "index", "-t", str(merged)])
        stage = work / "collapsed.vcf"
        # collapse the same CNV called in several samples into one record (-k common keeps the call most samples have)
        run([TRUVARI, "collapse", "-i", str(merged), "-o", str(stage), "-c", str(work / "removed.vcf")]
            + HIFICNV_COLLAPSE + (["-f", args.ref] if args.ref else []))
        # keep the collapsed-away records for inspection
        run(["bcftools", "sort", "-T", str(work), "-Oz", "-o", f"{prefix}.truvari_removed.vcf.gz", str(work / "removed.vcf")])
        qc["records_after_bcftools_merge"] = count_records(merged)
        qc["records_after_truvari_collapse"] = sum(1 for line in stage.open() if not line.startswith("#"))

    # 2. PASS + canonical contigs (-t streams, so an unindexed or plain-text input works too)
    # keep PASS calls on chr1-22, X and Y (Talos drops non-PASS SVs anyway)
    passed = work / "pass.vcf.gz"
    run(["bcftools", "view", "-f", "PASS", "-t", ",".join(CANONICAL), "-Oz", "-o", str(passed), str(stage)])
    qc["records_pass_canonical"] = count_records(passed)

    # 3. sample subset, records with an ALT allele; dragen-cnv split; 4. record fixes (Python)
    # keep the requested samples (in that order); -m 2 removes records without an ALT allele
    # (DRAGEN CNV copy-neutral blocks, ALT ".")
    view = ["bcftools", "view"] + (["-s", args.samples] if args.samples else []) + ["-m", "2", "-Ou", str(passed)]
    # dragen-cnv: split <DEL>,<DUP> sites into one record per ALT; other callers pass through unchanged
    split = ["bcftools", "norm", "-m", "-any", "-Ov", "-"] if args.caller == "dragen-cnv" else ["bcftools", "view", "-Ov", "-"]
    fixed = work / "fixed.vcf.gz"
    dropped, changed, svtypes = Counter(), Counter(), Counter()
    # Python record fixes (fix_record): SVTYPE, SVLEN (drop < 50 bp), CIPOS clamp, BND partner, genotypes, SV_CALLER
    stream([view, split], ["bcftools", "view", "-Oz", "-o", str(fixed), "-"],
           lambda lines: fix_records(lines, args.caller, qc, dropped, changed, svtypes))

    # 5. carriers only; 6. sort
    carriers = work / "carriers.vcf.gz"
    # remove records where no kept sample carries the ALT (e.g. a joint VCF's call only in a sample not kept)
    run(["bcftools", "view", "-i", 'GT="alt"', "-Oz", "-o", str(carriers), str(fixed)])
    result = work / "out.vcf.gz"
    # sort and index
    run(["bcftools", "sort", "-T", str(work), "-Oz", "-o", str(result), str(carriers)])
    run(["bcftools", "index", "-t", str(result)])

    # checks: sample list as requested, records written
    samples = ",".join(run(["bcftools", "query", "-l", str(result)]).split())
    if args.samples and samples != args.samples:
        sys.exit(f"output samples ({samples}) differ from --samples ({args.samples})")
    n_out = count_records(result)
    if n_out == 0:
        sys.exit("no records left after normalisation")
    dropped["no_carrier"] = qc["records_out_record_fixes"] - n_out
    qc.update({f"out_svtype_{k}": v for k, v in sorted(svtypes.items())})
    qc.update({f"dropped_{k}": v for k, v in sorted(dropped.items())})
    qc.update({f"changed_{k}": v for k, v in sorted(changed.items())})
    qc["samples"] = samples
    qc["records_final"] = n_out

    # all checks passed: move to the final name, write the QC table
    shutil.move(str(result) + ".tbi", str(out) + ".tbi")
    shutil.move(str(result), str(out))
    Path(prefix + ".qc.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in qc.items()))
    return qc


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalise one family's SV or CNV calls from one caller into a Talos-ready VCF.")
    parser.add_argument("--caller", required=True, choices=CALLERS)
    parser.add_argument("--out", required=True)
    parser.add_argument("--samples", default="")
    parser.add_argument("--ref")
    parser.add_argument("inputs", nargs="+")
    args = parser.parse_args()

    if not args.out.endswith(".vcf.gz"):
        sys.exit("--out must end in .vcf.gz")
    if len(args.inputs) > 1 and args.caller != "hificnv":
        sys.exit("several inputs are only supported for hificnv")
    if Path(args.out).exists():
        sys.exit(f"output exists, not overwriting: {args.out}")
    for vcf in args.inputs:
        if not Path(vcf).is_file():
            sys.exit(f"input not found: {vcf}")
    if shutil.which("bcftools") is None:
        sys.exit("bcftools not on PATH")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=Path(args.out).name + ".work.", dir=Path(args.out).parent))
    try:
        qc = normalise(args, work)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print(f"{args.caller}: {qc['records_raw']} raw -> {qc['records_pass_canonical']} PASS/canonical -> "
          f"{qc['records_final']} written to {args.out}")


if __name__ == "__main__":
    main()
