#!/usr/bin/env python3
# Merge per-family normalised SV/CNV VCFs into one Talos-ready cohort VCF. See README.md.
from __future__ import annotations

import argparse
import csv
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

KEEP_INFO = ["SVTYPE", "SVLEN", "END", "CHR2", "END2", "CIPOS", "CIEND", "IMPRECISE", "MATEID",
             "SVLEN_LOWER_BOUND", "SV_CALLER"]
KEEP_FORMAT = ["GT", "CN"]

# truvari executable: $TRUVARI if set, else "truvari" on PATH (on HPF: /hpf/tools/alma8/truvari/5.1.1/bin/truvari)
TRUVARI = os.environ.get("TRUVARI", "truvari")

# truvari -k maxqual keeps the highest QUAL: long-read SV > short-read SV > long-read CNV > short-read CNV
# (sawfish-cnv: Sawfish depth-only calls, SVCLAIM=D, labelled by normalize_sv.py)
PRIORITY = {"pbsv": 40, "sawfish": 40, "dragen-sv": 30, "hificnv": 20, "sawfish-cnv": 20, "dragen-cnv": 10}

PASS1 = ["--sizemin", "0", "--sizemax", "1000000000", "--refdist", "500", "--pctsize", "0.7",
         "--pctovl", "0", "--pctseq", "0", "-k", "maxqual"]
PASS2_MIN_SIZE = 1000
PASS2 = ["--sizemin", str(PASS2_MIN_SIZE), "--sizemax", "1000000000", "--refdist", "4000", "--pctsize", "0.5",
         "--pctovl", "0.5", "--pctseq", "0", "-k", "maxqual"]

ADDED_INFO = {
    "ORIG_ID": "Number=1,Type=String,Description=\"Record ID before the cohort merge (; replaced by |)\"",
    "ORIG_QUAL": "Number=1,Type=String,Description=\"QUAL before the cohort merge (QUAL now holds the caller "
                 "priority used by truvari -k maxqual)\"",
}
# written by finalise(); AC/AN/AF and their _MALE / _FEMALE versions come from bcftools +fill-tags
COUNT_INFO = {
    "N_HET": "Number=1,Type=Integer,Description=\"Number of samples with a heterozygous genotype\"",
    "N_HOMALT": "Number=1,Type=Integer,Description=\"Number of samples with a homozygous (or hemizygous) ALT genotype\"",
}
# symbolic ALTs written for sequence-resolved records (finalise -> make_symbolic); keyed by SVTYPE
SYMBOLIC_HEADER = {"DEL": "Deletion", "INS": "Insertion", "DUP": "Duplication", "INV": "Inversion"}


# --------------------------------------------------------------------------------------------- plumbing
# (same helpers as normalize_sv.py; kept here so each script stands alone)

def run(cmd: list[str]) -> str:
    return subprocess.run([str(c) for c in cmd], check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout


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


def index(vcf: Path) -> Path:
    run(["bcftools", "index", "-f", "-t", vcf])
    return vcf


def stream(upstream: list[list], downstream: list, transform) -> None:
    """Pipe: upstream[0] | upstream[1] | ... | transform(text lines) | downstream."""
    procs, pipe = [], None
    for cmd in upstream:
        p = subprocess.Popen([str(c) for c in cmd], stdin=pipe, stdout=subprocess.PIPE)
        if pipe is not None:
            pipe.close()
        procs.append(p)
        pipe = p.stdout
    sink = subprocess.Popen([str(c) for c in downstream], stdin=subprocess.PIPE, universal_newlines=True)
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


def header_lines(info: dict[str, str]) -> list[str]:
    return [f"##INFO=<ID={k},{v}>\n" for k, v in info.items()]


def info_get(info_field: str, key: str) -> str | None:
    for item in info_field.split(";"):
        k, _, v = item.partition("=")
        if k == key:
            return v
    return None


def vcf_samples(vcf: Path) -> list[str]:
    return run(["bcftools", "query", "-l", vcf]).split()


# --------------------------------------------------------------------------------------------- inputs

def read_table(path: Path) -> list[dict]:
    """Families from the table, with their VCFs, VCF sample order and sex per sample."""
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    missing = {"family_id", "sv_vcf", "cnv_vcf", "ped"} - set(rows[0] if rows else {})
    if missing:
        sys.exit(f"{path}: missing columns {sorted(missing)}")

    families, seen = [], {}
    for row in rows:
        fam = row["family_id"]
        vcfs = [Path(row[c]) for c in ("sv_vcf", "cnv_vcf") if row[c]]
        if not vcfs:
            sys.exit(f"{fam}: neither sv_vcf nor cnv_vcf given")
        for f in vcfs + [Path(row["ped"])]:
            if not f.is_file():
                sys.exit(f"{fam}: file not found: {f}")

        # sex from the PED: column 2 sample, column 5 sex
        sex = {}
        for line in Path(row["ped"]).read_text().splitlines():
            fields = line.split()
            if len(fields) >= 5 and not line.startswith("#"):
                sex[fields[1]] = {"1": "male", "2": "female"}.get(fields[4], "unknown")

        # the family's VCFs must hold the same samples (they are concatenated), all in the PED, none in another family
        order = vcf_samples(vcfs[0])
        for v in vcfs[1:]:
            if sorted(vcf_samples(v)) != sorted(order):
                sys.exit(f"{fam}: {vcfs[0]} and {v} hold different samples")
        for s in order:
            if s not in sex:
                sys.exit(f"{fam}: VCF sample {s} is not in {row['ped']}")
            if s in seen:
                sys.exit(f"sample {s} is in both {seen[s]} and {fam}")
            seen[s] = fam
        families.append({"id": fam, "vcfs": vcfs, "samples": order, "sex": {s: sex[s] for s in order}})
    return families


# --------------------------------------------------------------------------------------------- steps

def unique_id_and_priority(lines, tag: int):
    """Python step of harmonise(): unique ID and QUAL := caller priority, originals kept in INFO."""
    n = 0
    for line in lines:
        if line.startswith("#CHROM"):
            yield from header_lines(ADDED_INFO)
        if line.startswith("#"):
            yield line
            continue
        f = line.rstrip("\n").split("\t")
        caller = info_get(f[7], "SV_CALLER")
        if caller not in PRIORITY:
            raise ValueError(f"SV_CALLER={caller} - not a normalize_sv.py output?")
        n += 1
        f[7] += f";ORIG_ID={f[2].replace(';', '|')};ORIG_QUAL={f[5]}"
        f[2], f[5] = f"{tag}:{n}", str(PRIORITY[caller])
        yield "\t".join(f) + "\n"


def harmonise(vcf: Path, tag: int, samples: list[str], out: Path) -> Path:
    """Shared fields only (bcftools annotate -x); unique ID and QUAL := caller priority. Samples in the family's order."""
    # fields to remove listed from the header: the keep-list form (-x ^FORMAT/...) fails if none of them is present
    header = run(["bcftools", "view", "-h", vcf])
    remove = [f"{kind}/{field}" for kind, field in re.findall(r"^##(INFO|FORMAT)=<ID=([^,>]+)", header, flags=re.M)
              if field not in (KEEP_INFO if kind == "INFO" else KEEP_FORMAT)]
    # samples in the family's order, so the family's SV and CNV VCFs can be concatenated
    upstream = [["bcftools", "view", "-s", ",".join(samples), "-Ou", vcf]]
    # remove every INFO / FORMAT field not in KEEP_INFO / KEEP_FORMAT (caller-specific fields would clash in the merge)
    if remove:
        upstream.append(["bcftools", "annotate", "-x", ",".join(remove), "-Ov", "-"])
    else:
        upstream.append(["bcftools", "view", "-Ov", "-"])
    # Python: unique ID, QUAL := caller priority (originals kept in ORIG_ID / ORIG_QUAL)
    stream(upstream, ["bcftools", "view", "-Oz", "-o", out], lambda lines: unique_id_and_priority(lines, tag))
    return index(out)


def collapse(vcf: Path, settings: list[str], kept: Path, removed: Path, work: Path) -> Path:
    """truvari collapse, then sort + index both outputs."""
    # collapse matching calls into one record (kept), the others go to the removed file
    run([TRUVARI, "collapse", "-i", vcf, "-o", work / "collapse.vcf", "-c", work / "removed.vcf"] + settings)
    run(["bcftools", "sort", "-T", work, "-Oz", "-o", kept, work / "collapse.vcf"])
    run(["bcftools", "sort", "-T", work, "-Oz", "-o", removed, work / "removed.vcf"])
    return index(kept)


def make_symbolic(f: list[str], converted: Counter) -> None:
    """Sequence-resolved record (REF/ALT spell out the bases) -> symbolic <SVTYPE>, as GATK SVAnnotate requires."""
    # REF becomes the anchor base; END added if missing (DEL: last deleted base, INS: POS); the sequence is not kept
    ref, alt = f[3], f[4]
    if alt.startswith("<") or "[" in alt or "]" in alt:
        return                                              # symbolic or breakend already
    svtype = info_get(f[7], "SVTYPE")
    if svtype not in SYMBOLIC_HEADER:
        raise ValueError(f"sequence-resolved {svtype} at {f[0]}:{f[1]} - no symbolic ALT for it")
    if info_get(f[7], "END") is None:
        end = int(f[1]) + len(ref) - 1 if svtype == "DEL" else int(f[1]) + (
            0 if svtype == "INS" else int(info_get(f[7], "SVLEN")))
        f[7] += f";END={end}"
    f[3], f[4] = ref[0], f"<{svtype}>"
    converted[svtype] += 1


def finalise(vcf: Path, out: Path, sex_of: dict[str, str], work: Path, qc: list[str]) -> None:
    """bcftools: missing -> 0/0, AC/AN/AF overall and per sex, drop AC = 0.
    Python: N_HET / N_HOMALT, sequence-resolved ALTs -> symbolic (make_symbolic), checks."""
    sex_file = work / "sex.txt"                             # unknown sex: not listed, so only in the overall values
    sex_file.write_text("".join(f"{s}\t{x.upper()}\n" for s, x in sex_of.items() if x in ("male", "female")))
    by_caller = Counter()
    converted = Counter()

    def tag(lines):
        for line in lines:
            if line.startswith("##ALT=<ID=") and line[10:].split(",", 1)[0] in SYMBOLIC_HEADER:
                continue                                    # replaced by ours, so each appears once
            if line.startswith("##"):
                yield line
                continue
            if line.startswith("#CHROM"):
                missing = [t for t in ("AF", "AF_MALE", "AF_FEMALE") if f"##INFO=<ID={t}," not in header]
                if missing:
                    raise ValueError(f"bcftools +fill-tags did not write {missing}")
                yield from header_lines(COUNT_INFO)
                yield from (f"##ALT=<ID={k},Description=\"{v}\">\n" for k, v in SYMBOLIC_HEADER.items())
                yield line
                continue

            f = line.rstrip("\n").split("\t")
            make_symbolic(f, converted)
            svlen = info_get(f[7], "SVLEN")
            if svlen and "," in svlen:
                raise ValueError(f"several SVLEN values at {f[0]}:{f[1]}")
            gt_i = f[8].split(":").index("GT")
            het = hom = 0
            for sample in f[9:]:
                alleles = re.split(r"[/|]", sample.split(":")[gt_i])
                if "." in alleles:
                    raise ValueError(f"missing or partial genotype at {f[0]}:{f[1]} after +setGT")
                n_alt = sum(a != "0" for a in alleles)
                if n_alt == len(alleles):
                    hom += 1                                 # includes haploid ALT calls (male X/Y)
                elif n_alt:
                    het += 1
            f[7] += f";N_HET={het};N_HOMALT={hom}"
            by_caller[(info_get(f[7], "SV_CALLER"), info_get(f[7], "SVTYPE"))] += 1
            yield "\t".join(f) + "\n"

    tagged = work / "tagged.vcf.gz"
    # remaining no-calls -> 0/0: after the collapse, a sample without a call has no matching event
    run(["bcftools", "+setGT", "-Ou", "-o", work / "filled.bcf", vcf, "--", "-t", ".", "-n", "0"])
    # cohort AC/AN/AF, plus _MALE / _FEMALE versions from the sex file (Talos reads AF_MALE / AF_FEMALE)
    run(["bcftools", "+fill-tags", "-Oz", "-o", tagged, work / "filled.bcf", "--", "-S", sex_file, "-t", "AC,AN,AF"])
    header = run(["bcftools", "view", "-h", tagged])
    n_before = count_records(index(tagged))
    # remove records no sample carries (AC = 0); Python tag(): N_HET / N_HOMALT, symbolic ALTs, checks
    stream([["bcftools", "view", "-i", "INFO/AC>0", "-Ov", tagged]], ["bcftools", "view", "-Oz", "-o", out], tag)
    index(out)
    qc.append(f"records dropped with no ALT allele after merging: {n_before - sum(by_caller.values())}")
    qc.append("sequence-resolved ALT -> symbolic: "
              + (", ".join(f"{t} {n}" for t, n in sorted(converted.items())) or "none"))
    qc.append(f"records final: {sum(by_caller.values())}")
    qc.append("records by caller and SVTYPE:")
    qc.extend(f"  {c}\t{t}\t{n}" for (c, t), n in sorted(by_caller.items()))


def main() -> None:
    parser = argparse.ArgumentParser(description="Merge per-family normalised SV/CNV VCFs into one Talos-ready cohort VCF.")
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--out", required=True, help="output prefix")
    args = parser.parse_args()
    out = args.out
    if Path(out + ".vcf.gz").exists():
        sys.exit(f"output exists, not overwriting: {out}.vcf.gz")
    for tool in ("bcftools", TRUVARI):
        if shutil.which(tool) is None:
            sys.exit(f"{tool} not on PATH")

    families = read_table(args.table)
    sex_of = {s: x for fam in families for s, x in fam["sex"].items()}
    qc = [f"families: {len(families)}, samples: {len(sex_of)} "
          f"(male {sum(x == 'male' for x in sex_of.values())}, female {sum(x == 'female' for x in sex_of.values())}, "
          f"unknown sex - in AF but not AF_MALE/AF_FEMALE: {sum(x == 'unknown' for x in sex_of.values())})",
          f"truvari pass 1: {' '.join(PASS1)}",
          f"truvari pass 2 (DEL/DUP >= {PASS2_MIN_SIZE} bp): {' '.join(PASS2)}"]
    print("\n".join(qc))

    Path(out).parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=Path(out).name + ".work.", dir=Path(out).parent))
    try:
        # 1 + 2. harmonise; one VCF per family
        family_vcfs, tag = [], 0
        for fam in families:
            parts = []
            for vcf in fam["vcfs"]:
                tag += 1
                parts.append(harmonise(vcf, tag, fam["samples"], work / f"h{tag}.vcf.gz"))
            if len(parts) == 1:
                family_vcfs.append(parts[0])
            else:
                # join the family's SV and CNV records into one VCF (same samples; -a: inputs may overlap)
                combined = work / f"{fam['id']}.vcf.gz"
                run(["bcftools", "concat", "-a", "-Oz", "-o", combined] + parts)
                family_vcfs.append(index(combined))

        # 3. merge families; missing genotypes stay ./.
        merged = work / "merged.vcf.gz"
        if len(family_vcfs) == 1:
            shutil.copy(family_vcfs[0], merged)
        else:
            # put families side by side; -m id: every ID is unique, so nothing is joined here (truvari does the
            # matching below). No -0: other families' samples stay ./. so truvari can fill in their genotypes
            run(["bcftools", "merge", "-m", "id", "-Oz", "-o", merged] + family_vcfs)
        index(merged)
        qc.append(f"records merged: {count_records(merged)}")

        # 4. truvari: pass 1 on everything, pass 2 on large DEL/DUP only
        p1 = collapse(merged, PASS1, work / "p1.vcf.gz", Path(out + ".truvari_removed.pass1.vcf.gz"), work)
        qc.append(f"records after truvari pass 1: {count_records(p1)}")
        # split pass 1's output into large DEL/DUP (pass 2) and everything else (kept as is)
        large = f'(INFO/SVTYPE="DEL" || INFO/SVTYPE="DUP") && INFO/SVLEN>={PASS2_MIN_SIZE}'
        run(["bcftools", "view", "-i", large, "-Oz", "-o", work / "large.vcf.gz", p1])
        run(["bcftools", "view", "-e", large, "-Oz", "-o", work / "rest.vcf.gz", p1])
        p2 = collapse(index(work / "large.vcf.gz"), PASS2, work / "p2.vcf.gz",
                      Path(out + ".truvari_removed.pass2.vcf.gz"), work)
        collapsed = Path(out + ".collapsed.vcf.gz")
        # join the two parts back together, then sort and index
        run(["bcftools", "concat", "-a", "-Oz", "-o", work / "joined.vcf.gz", p2, index(work / "rest.vcf.gz")])
        run(["bcftools", "sort", "-T", work, "-Oz", "-o", collapsed, work / "joined.vcf.gz"])
        index(collapsed)
        qc.append(f"records after truvari pass 2: {count_records(collapsed)}")

        # 5 + 6. final tags and checks
        final = work / "final.vcf.gz"
        finalise(collapsed, final, sex_of, work, qc)
        # all checks passed: move to the final name
        shutil.move(str(final) + ".tbi", out + ".vcf.gz.tbi")
        shutil.move(str(final), out + ".vcf.gz")
    finally:
        shutil.rmtree(work, ignore_errors=True)

    Path(out + ".qc.txt").write_text("\n".join(qc) + "\n")
    print("\n".join(qc[3:]))
    print(f"Wrote {out}.vcf.gz")


if __name__ == "__main__":
    main()
