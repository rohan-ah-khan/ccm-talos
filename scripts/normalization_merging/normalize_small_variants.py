#!/usr/bin/env python3
# Normalise one small-variant VCF for the cohort merge. See README.md.
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

REFERENCE = "/hpf/largeprojects/tgnode/sandbox/rkhan/talos/resources/reference/ref.fa"
CANONICAL = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
REQUIRED_FORMAT = ("GT", "AD", "DP", "GQ")


def run(cmd: list[str]) -> str:
    return subprocess.run([str(c) for c in cmd], check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout


def pipe(cmds: list[list[str]]) -> None:
    """cmds[0] | cmds[1] | ...; fails if any command fails."""
    procs, prev = [], None
    for cmd in cmds:
        p = subprocess.Popen([str(c) for c in cmd], stdin=prev, stdout=subprocess.PIPE if cmd is not cmds[-1] else None)
        if prev is not None:
            prev.close()
        procs.append(p)
        prev = p.stdout
    failed = [" ".join(p.args) for p in procs if p.wait() != 0]
    if failed:
        raise RuntimeError("command failed: " + " | ".join(failed))


def count_records(vcf: Path) -> int:
    """Record count from the index; counted by reading the file if there is no index, or if the index reports 0
    (older .tbi files without record stats report 0 instead of failing)."""
    try:
        n = int(run(["bcftools", "index", "-n", str(vcf)]).strip())
        if n > 0:
            return n
    except (subprocess.CalledProcessError, ValueError):
        pass
    return sum(1 for _ in run(["bcftools", "view", "-H", str(vcf)]).splitlines())


def is_partial(gt: str) -> bool:
    alleles = re.split(r"[/|]", gt)
    return "." in alleles and any(a != "." for a in alleles)


def count_genotypes(vcf) -> dict[str, int]:
    """Counts of each GT string over all samples and records (streamed)."""
    counts: dict[str, int] = {}
    query = subprocess.Popen(["bcftools", "query", "-f", "[%GT\n]", str(vcf)], stdout=subprocess.PIPE,
                             universal_newlines=True)
    for line in query.stdout:
        gt = line.rstrip("\n")
        counts[gt] = counts.get(gt, 0) + 1
    if query.wait() != 0:
        sys.exit(f"bcftools query failed on {vcf}")
    return counts


def check_input(vcf: str) -> bool:
    """Fails on missing FORMAT fields or gVCF / symbolic ALTs. Returns whether FORMAT/LOD is present."""
    header = run(["bcftools", "view", "-h", vcf])
    for field in REQUIRED_FORMAT:
        if not re.search(rf"^##FORMAT=<ID={field},", header, flags=re.M):
            sys.exit(f"FORMAT/{field} not defined in {vcf}")
    # stream the ALT column and stop at the first bad allele
    query = subprocess.Popen(["bcftools", "query", "-f", "%CHROM:%POS\t%ALT\n", vcf],
                             stdout=subprocess.PIPE, universal_newlines=True)
    for line in query.stdout:
        where, alts = line.rstrip("\n").split("\t")
        for alt in alts.split(","):
            if alt == "." or alt.startswith("<") or "[" in alt or "]" in alt:
                query.kill()
                sys.exit(f"gVCF / symbolic ALT in small-variant VCF at {where}: {alt}")
    if query.wait() != 0:
        sys.exit(f"bcftools query failed on {vcf}")
    return bool(re.search(r"^##FORMAT=<ID=LOD,", header, flags=re.M))


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalise one small-variant VCF for the cohort merge.")
    parser.add_argument("--out", required=True)
    parser.add_argument("--ref", default=REFERENCE)
    parser.add_argument("--samples", default="")
    parser.add_argument("input")
    args = parser.parse_args()

    out = Path(args.out)
    if not args.out.endswith(".vcf.gz"):
        sys.exit("--out must end in .vcf.gz")
    if out.exists():
        sys.exit(f"output exists, not overwriting: {out}")
    if not Path(args.input).is_file():
        sys.exit(f"input not found: {args.input}")
    if not (Path(args.ref).is_file() and Path(args.ref + ".fai").is_file()):
        sys.exit(f"reference or its .fai missing: {args.ref}")
    if shutil.which("bcftools") is None:
        sys.exit("bcftools not on PATH")

    # input checks (required FORMAT fields, no gVCF / symbolic ALTs) and the input record count for the QC
    has_lod = check_input(args.input)
    has_monoallelic = bool(re.search(r"^##FILTER=<ID=MONOALLELIC,", run(["bcftools", "view", "-h", args.input]),
                                     flags=re.M))
    records_in = count_records(Path(args.input))

    # write to a hidden temporary name, rename at the end
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.parent / f".{out.name}.partial.vcf.gz"
    try:
        # keep the requested samples (in that order) and canonical contigs only (chr1-22, X, Y)
        view = ["bcftools", "view"] + (["-s", args.samples] if args.samples else []) + \
               ["-t", ",".join(CANONICAL), "-Ou", args.input]
        steps = [view]
        # remove FORMAT/LOD: DRAGEN versions define it differently, which makes the cohort merge fail; unused downstream
        if has_lod:
            steps.append(["bcftools", "annotate", "-x", "FORMAT/LOD", "-Ou", "-"])
        # remove GLnexus's MONOALLELIC filter (an allele at an overlapping site that could not be joined into one
        # multi-allelic record, not a quality failure); Talos drops every non-PASS small variant. Records with no
        # other filter end up with FILTER "." (as all other GLnexus records already have), which Talos treats as PASS
        if has_monoallelic:
            steps.append(["bcftools", "annotate", "-x", "FILTER/MONOALLELIC", "-Ou", "-"])
        # left-align indels and split multi-allelic sites (one ALT per record); stop on a REF that disagrees with
        # the reference; overlapping alleles written as missing (.) instead of *
        steps.append(["bcftools", "norm", "-f", args.ref, "--check-ref", "e", "-m", "-any",
                      "--multi-overlaps", ".", "-Ou", "-"])
        # half-missing genotypes (./1, ./0; GLnexus writes them, and the split above makes more from e.g. ./2):
        # Hail cannot hold partial calls and makes them fully missing, which would lose those carriers. Set the
        # missing allele to reference: ./1 -> 0/1, ./0 -> 0/0 (same rule as normalize_sv.py)
        steps.append(["bcftools", "+setGT", "-Ou", "-", "--", "-t", "./x", "-n", "0"])
        # remove duplicate records (same CHROM, POS, REF and ALT)
        steps.append(["bcftools", "norm", "--rm-dup", "exact", "-Oz", "-o", tmp, "-"])
        pipe(steps)
        # index the output
        run(["bcftools", "index", "-f", "-t", tmp])

        # checks on the output
        samples = ",".join(run(["bcftools", "query", "-l", tmp]).split())
        if args.samples and samples != args.samples:
            sys.exit(f"output samples {samples} != --samples {args.samples}")
        records_out = count_records(tmp)
        if records_out == 0:
            sys.exit("no records after normalisation")
        contigs = {line.split("\t")[0] for line in run(["bcftools", "index", "-s", tmp]).splitlines()}
        if contigs - set(CANONICAL):
            sys.exit(f"non-canonical contigs remain: {sorted(contigs - set(CANONICAL))}")
        if re.search(r"^##FORMAT=<ID=LOD,", run(["bcftools", "view", "-h", tmp]), flags=re.M):
            sys.exit("FORMAT/LOD still present")
        # no half-missing genotypes left
        gts = count_genotypes(tmp)
        partial = sum(n for gt, n in gts.items() if is_partial(gt))
        if partial:
            sys.exit(f"{partial} half-missing genotypes remain after +setGT")

        # all checks passed: move to the final name
        shutil.move(str(tmp) + ".tbi", str(out) + ".tbi")
        shutil.move(str(tmp), str(out))
    finally:
        for leftover in (tmp, Path(str(tmp) + ".tbi")):
            if leftover.exists():
                leftover.unlink()

    qc = {"input": args.input, "reference": args.ref, "records_in": records_in, "records_out": records_out,
          "samples": samples, "lod_removed": int(has_lod), "monoallelic_filter_removed": int(has_monoallelic)}
    Path(args.out[: -len(".vcf.gz")] + ".qc.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in qc.items()))
    print(f"{records_in} records in -> {records_out} written to {out} (samples {samples})")


if __name__ == "__main__":
    main()
