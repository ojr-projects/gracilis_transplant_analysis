#!/usr/bin/env python3
"""Build the transfer archive handoff/ for the independent analysis (stdlib only).

The archive holds, per data type, the fixed starting files of our stages 11 and 12 at the top
level of each directory, background files under <dir>/run_details/, and README.md (from
docs/handoff/README_TEMPLATE.md), ANALYSIS_PLAN.md, MANIFEST.tsv, VERSION and sample_sheet.tsv.
It only copies files: nothing is computed from the data. Files from stages 11 and 12 are never
copied (asserted). The build goes to handoff.tmp/ and replaces handoff/ only when every check
passes.

Box files (annotation, salmon quant.sf, large stage 06 tables, per-gene methylome profiles)
are fetched with rsync over ssh from $AWS_BOX_HOST (user ubuntu, key ~/.ssh/motif-claude.pem);
on the box only listing and checksumming is done. --no-box (or no host) leaves them out and the
README lists them as not included.

Usage: extract_handoff.sh [--no-box] [--version v1-YYYYMMDD]
       extract_handoff.sh --self-test
"""
import argparse
import datetime
import fnmatch
import glob
import gzip
import hashlib
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = "docs/handoff/README_TEMPLATE.md"
PLAN = "docs/handoff/ANALYSIS_PLAN.md"
METHODS = "docs/handoff/METHODS.md"
DOCS = {"ANALYSIS_PLAN.md": PLAN, "METHODS.md": METHODS}
SSH_KEY = os.path.expanduser("~/.ssh/motif-claude.pem")
BOX_REPO = "gracilis_transplant_analysis"          # repo copy, relative to the box home
GENOME_ACCESSION = "GCA_056882515.1"
GENOME_BOX = ["data/genome/GCA_056882515.1_AgraXX_Gv1_190317_genomic.fna.gz"]  # provenance checksum only
STAGES = ["00_setup", "01_RNAseq_mapping", "02_gene_calling", "03_functional_annotation",
          "04_RNAseq_counts_isoforms", "05_miRNA_prediction", "06_miRNA_targets_network",
          "07_miRNA_counts", "08_MeDIP_mapping", "09_methylome_models", "10_MeDIP_counts"]
FORBIDDEN = re.compile(r"(^|/)(11_contrasts|12_[^/]*)(/|$)")
ELEMENTS = ("promoter", "exon", "intron", "genebody")
FEATURE_FILES = [f"{x}.bed" for x in ("promoter1k", "promoter34", "utr5", "cds1", "cds2", "cds3", "intron1",
                                       "intron2", "utr3", "flank3")] + ["elements.saf"]
DESC = re.compile(r"^- `([^`]+)` — \S")


class Refuse(Exception):
    pass


def warn(msg):
    print(f"[handoff] WARNING: {msg}", file=sys.stderr)


def log(msg):
    print(f"[handoff] {msg}", file=sys.stderr)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv_col(path, col=0, skip_comments=False):
    op = gzip.open if path.endswith(".gz") else open
    out = []
    with op(path, "rt") as fh:
        header = True
        for line in fh:
            if skip_comments and line.startswith("##"):
                continue
            if header:
                header = False
                continue
            out.append(line.rstrip("\n").split("\t")[col])
    return out


# ------------------------------------------------------------------------------------- spec
class Item:
    """One archive entry. origin 'repo' (src relative to the repo) or 'box' (relative to the
    box home). glob=True: src is a pattern and dst a directory; every match keeps its name."""

    def __init__(self, dst, origin, src, glob_=False, exclude=()):
        self.dst, self.origin, self.src, self.glob, self.exclude = dst, origin, src, glob_, set(exclude)


def R(dst, src):
    return Item(dst, "repo", src)


def B(dst, src):
    return Item(dst, "box", src)


def RG(dstdir, pattern, exclude=()):
    return Item(dstdir, "repo", pattern, True, exclude)


def BG(dstdir, pattern):
    return Item(dstdir, "box", pattern, True)


def spec(tag, rna_libs, salmon_decoy, medip_libs):
    """The archive. Top level of each directory = the starting files of our stages 11/12."""
    A = f"work/02/annotation/{tag}"
    S06 = "06_miRNA_targets_network/results"
    B06 = f"{BOX_REPO}/{S06}"
    S09 = "09_methylome_models/results"
    S10 = "10_MeDIP_counts/results"
    meth_details = {"expr_decile_settings.txt", "over_input_settings.txt", "library_depth_summary.tsv",
                    "variant_comparison.tsv"}
    items = [
        R("ANALYSIS_PLAN.md", PLAN),
        R("METHODS.md", METHODS),
        R("sample_sheet.tsv", "00_setup/sample_sheet.tsv"),
        # genome
        B("genome/genome.fa", "data/genome/genome.fa"),
        B("genome/genome.fa.fai", "data/genome/genome.fa.fai"),
        B("genome/genes.gtf", f"{A}/genes.gtf"),
        B("genome/gene_info.tsv", f"{A}/gene_info.tsv"),
        B("genome/tx2gene.tsv", f"{A}/tx2gene.tsv"),
        B("genome/proteins.faa", f"{A}/proteins.faa"),
        B("genome/cds.fa", f"{A}/cds.fa"),
        B("genome/transcripts.fa", f"{A}/transcripts.fa"),
        B("genome/utr3.fa", f"{A}/utr3.fa"),
        R("genome/eggnog_annotations.tsv.gz", "03_functional_annotation/results/AgraG.emapper.annotations.gz"),
        R("genome/rescued_genes.tsv", "02_gene_calling/results/rescued_genes.tsv"),
        B("genome/run_details/rep_transcripts.gtf", f"{A}/rep_transcripts.gtf"),
    ]
    items += [B(f"genome/run_details/features/{f}", f"{A}/features/{f}") for f in FEATURE_FILES]
    items += [
        R("genome/run_details/annotation_summary.tsv", "02_gene_calling/results/annotation_summary.tsv"),
        R("genome/run_details/final_stats.tsv", "02_gene_calling/results/final_stats.tsv"),
        R("genome/run_details/rescue_stats.tsv", "02_gene_calling/results/rescue_stats.tsv"),
        R("genome/run_details/attach_utrs_stats.tsv", "02_gene_calling/results/attach_utrs_stats.tsv"),
        R("genome/run_details/compare_old_models.tsv", "02_gene_calling/results/compare_old_models.tsv"),
        R("genome/run_details/busco_final.tsv", "02_gene_calling/results/busco_final.tsv"),
        R("genome/run_details/busco_final_short_summary.txt", "02_gene_calling/results/busco_final_short_summary.txt"),
        R("genome/run_details/braker_version.txt", "02_gene_calling/results/braker_version.txt"),
        R("genome/run_details/eggnog_run_metadata.tsv", "03_functional_annotation/results/run_metadata.tsv"),
        R("genome/run_details/eggnog_seed_orthologs.tsv.gz", "03_functional_annotation/results/AgraG.emapper.seed_orthologs.gz"),
        # rnaseq
        R("rnaseq/counts.tsv", "04_RNAseq_counts_isoforms/results/rna_counts.tsv"),
        R("rnaseq/run_details/count_summary.tsv", "04_RNAseq_counts_isoforms/results/rna_counts.summary.tsv"),
        R("rnaseq/run_details/versions.txt", "04_RNAseq_counts_isoforms/results/versions.txt"),
        R("rnaseq/run_details/star_mapping_summary.tsv", "01_RNAseq_mapping/results/mapping_summary.tsv"),
        R("rnaseq/run_details/star_run_metadata.txt", "01_RNAseq_mapping/results/run_metadata.txt"),
        R("rnaseq/run_details/trim_summary.tsv", "00_setup/results/trim_summary.tsv"),
        # isoforms
        R("isoforms/isoform_fractions.tsv", "04_RNAseq_counts_isoforms/results/isoform_fractions.tsv"),
        R("isoforms/isoform_summary.tsv", "04_RNAseq_counts_isoforms/results/isoform_summary.tsv"),
    ]
    for lib in rna_libs:
        items.append(B(f"isoforms/salmon/{lib}.quant.sf", f"work/04/{tag}/salmon/quant_decoy{salmon_decoy}/{lib}/quant.sf"))
    items += [
        R("isoforms/run_details/salmon_mapping_rates.tsv", "04_RNAseq_counts_isoforms/results/salmon_mapping_rates.tsv"),
        R("isoforms/run_details/versions.txt", "04_RNAseq_counts_isoforms/results/versions.txt"),
        # mirna
        R("mirna/mirnas.fa", "05_miRNA_prediction/results/mirnas.fa"),
        R("mirna/mirna_info.tsv", "05_miRNA_prediction/results/mirna_info.tsv"),
        R("mirna/counts.tsv", "07_miRNA_counts/results/mirna_counts.tsv"),
    ]
    for f in ("curation_summary.tsv", "score_table.tsv", "mature_precursor_map.tsv", "precursors.fa",
              "precursors_core.fa", "rfam_hits.tsv", "references_manifest.tsv", "collapse_tags.tsv",
              "mirdeep2_result.csv.gz", "split_vs_unsplit.tsv", "curate.log"):
        items.append(R(f"mirna/run_details/{f}", f"05_miRNA_prediction/results/{f}"))
    items += [
        R("mirna/run_details/assignment_summary.tsv", "07_miRNA_counts/results/assignment_summary.tsv"),
        R("mirna/run_details/unassigned_top.tsv", "07_miRNA_counts/results/unassigned_top.tsv"),
        R("mirna/run_details/counts_inputs.tsv", "07_miRNA_counts/results/inputs.tsv"),
        R("mirna/run_details/adapter_check.tsv", "00_setup/results/mirna_adapter_check.tsv"),
    ]
    # medip: primary = duplicates excluded, 1 kb promoter, unfiltered (stage 11 primary input)
    for e in ELEMENTS:
        items.append(R(f"medip/counts_{e}.tsv", f"{S10}/medip_counts_{e}.tsv"))
    items += [
        R("medip/run_details/assignment_summary.tsv", f"{S10}/medip_counts_assignment_summary.tsv"),
        R("medip/run_details/featurecounts_settings.tsv", f"{S10}/featurecounts_settings.tsv"),
        R("medip/run_details/featurecounts_version.txt", f"{S10}/featurecounts_version.txt"),
        R("medip/run_details/input_regions/input_region_flags.tsv", f"{S10}/input_region_flags.tsv"),
        R("medip/run_details/input_regions/input_bins.tsv.gz", f"{S10}/input_bins.tsv.gz"),
        R("medip/run_details/input_regions/input_bins_summary.tsv", f"{S10}/input_bins_summary.tsv"),
    ]
    for e in ELEMENTS:
        items.append(R(f"medip/run_details/sensitivity_duplicates_kept/counts_{e}.tsv", f"{S10}/dupkept/medip_counts_{e}.tsv"))
    items += [
        R("medip/run_details/sensitivity_duplicates_kept/assignment_summary.tsv", f"{S10}/dupkept/medip_counts_assignment_summary.tsv"),
        R("medip/run_details/sensitivity_duplicates_kept/input_region_flags.tsv", f"{S10}/dupkept/input_region_flags.tsv"),
        R("medip/run_details/sensitivity_duplicates_kept/input_bins_summary.tsv", f"{S10}/dupkept/input_bins_summary.tsv"),
    ]
    for f in ("fragment_length.tsv", "mapping_summary.tsv", "run_metadata.txt", "genotype_check_verdict.txt",
              "genotype_check_library_match.png", "genotype_check_origin.tsv", "genotype_check_metadata.txt"):
        items.append(R(f"medip/run_details/mapping/{f}", f"08_MeDIP_mapping/results/{f}"))
    # methylome: primary = duplicates excluded, 1 kb promoter (results/models/)
    items += [
        RG("methylome/", f"{S09}/models/*.tsv", exclude=meth_details),
        R("methylome/run_details/expr_decile_settings.txt", f"{S09}/models/expr_decile_settings.txt"),
        R("methylome/run_details/over_input_settings.txt", f"{S09}/models/over_input_settings.txt"),
        R("methylome/run_details/library_depth_summary.tsv", f"{S09}/models/library_depth_summary.tsv"),
        R("methylome/run_details/variant_comparison.tsv", f"{S09}/models/variant_comparison.tsv"),
        R("methylome/run_details/versions.txt", f"{S09}/versions.txt"),
        R("methylome/run_details/cpg_bin_sums.tsv", f"{S09}/cpg_bin_sums.tsv"),
        RG("methylome/run_details/figures/", f"{S09}/figures/*.pdf"),
        RG("methylome/run_details/variant_promoter34/", f"{S09}/models_promoter34/*"),
        RG("methylome/run_details/variant_duplicates_kept/", f"{S09}/dupkept/models/*"),
        RG("methylome/run_details/variant_duplicates_kept_promoter34/", f"{S09}/dupkept/models_promoter34/*"),
    ]
    for lib in medip_libs:  # 1 kb promoter, duplicates excluded (the primary profiles)
        for layer in ("depth", "occurrence"):
            items.append(B(f"methylome/run_details/per_gene_profiles/{lib}.{layer}.tsv.gz",
                           f"{BOX_REPO}/{S09}/profile_{lib}.{layer}.tsv.gz"))
    items += [
        R("methylome/run_details/per_gene_profiles/cpg_oe.tsv.gz", f"{S09}/cpg_oe.tsv.gz"),
        # network: the working network and its control networks
        R("network/edges.tsv.gz", f"{S06}/network_edges_working.tsv.gz"),
        R("network/nodes_mirna.tsv", f"{S06}/mirna_classes.tsv"),
        B("network/control_networks.tsv.gz", f"{B06}/control_networks.tsv.gz"),
        R("network/run_details/control_network_edge_counts.tsv", f"{S06}/control_network_edge_counts.tsv"),
        R("network/run_details/edges_8mer_all_mirnas.tsv.gz", f"{S06}/network_edges_primary.tsv.gz"),
        B("network/run_details/edges_all_rules.tsv.gz", f"{B06}/network_edges.tsv.gz"),
        B("network/run_details/sites.tsv.gz", f"{B06}/sites.tsv.gz"),
        R("network/run_details/sites_other_regions.tsv.gz", f"{S06}/sites_other_regions.tsv.gz"),
        R("network/run_details/control_seeds.tsv.gz", f"{S06}/null_shuffled_seed_controls.tsv.gz"),
        R("network/run_details/null_per_mirna.tsv", f"{S06}/null_shuffled_seed_counts.tsv"),
        R("network/run_details/null_by_rule.tsv", f"{S06}/null_shuffled_seed_by_rule.tsv"),
        R("network/run_details/null_by_rule_working.tsv", f"{S06}/null_shuffled_seed_by_rule_working.tsv"),
        R("network/run_details/network_summary.tsv", f"{S06}/network_summary.tsv"),
        R("network/run_details/network_summary_by_rule.tsv", f"{S06}/network_summary_by_rule.tsv"),
        R("network/run_details/network_summary_8mer_all_mirnas.tsv", f"{S06}/network_summary_primary.tsv"),
        R("network/run_details/network_summary_working.tsv", f"{S06}/network_summary_working.tsv"),
        R("network/run_details/enrichment_by_class.tsv", f"{S06}/network_enrichment_by_class.tsv"),
        R("network/run_details/enrichment_by_class.png", f"{S06}/network_enrichment_by_class.png"),
        R("network/run_details/enrichment_by_class.pdf", f"{S06}/network_enrichment_by_class.pdf"),
        R("network/run_details/degree_distribution_provisional.tsv", f"{S06}/network_degree_distribution.tsv"),
        R("network/run_details/degree_distribution_provisional.png", f"{S06}/network_degree_distribution.png"),
        R("network/run_details/inputs.tsv", f"{S06}/inputs.tsv"),
        R("network/run_details/run.log", f"{S06}/run.log"),
    ]
    return items


# ------------------------------------------------------------------------------------- box
class SSHBox:
    """Read-only access to the box: checksums and rsync. The host never appears in output."""

    def __init__(self, host):
        self.host = host
        self.ssh = ["ssh", "-i", SSH_KEY, "-o", "BatchMode=yes", "-o", "ConnectTimeout=20"]

    def _clean(self, s):
        return s.replace(self.host, "<box>")

    def stat(self, paths, patterns):
        """{relpath: (bytes, sha256)} for literal paths and glob patterns relative to home."""
        lines = ["cd ~ || exit 1", "shopt -s nullglob",
                 'h() { [ -f "$1" ] && printf "%s\\t%s\\t%s\\n" "$(stat -c %s "$1")" "$(sha256sum < "$1" | cut -c1-64)" "$1"; }']
        lines += [f"h {shlex.quote(p)}" for p in paths]
        lines += [f"for f in {p}; do h \"$f\"; done" for p in patterns]
        r = subprocess.run(self.ssh + [f"ubuntu@{self.host}", "bash", "-s"], input="\n".join(lines) + "\n",
                           capture_output=True, text=True)
        if r.returncode not in (0, 1):
            raise Refuse(f"box listing failed: {self._clean(r.stderr.strip())}")
        out = {}
        for ln in r.stdout.splitlines():
            size, h, p = ln.split("\t", 2)
            out[p] = (int(size), h)
        return out

    def fetch(self, relpaths, dest):
        with tempfile.NamedTemporaryFile("w", delete=False) as fh:
            fh.write("\n".join(relpaths) + "\n")
            lst = fh.name
        try:
            r = subprocess.run(["rsync", "-a", "--files-from", lst, "-e", " ".join(self.ssh),
                                f"ubuntu@{self.host}:", dest + "/"], capture_output=True, text=True)
        finally:
            os.unlink(lst)
        if r.returncode:
            raise Refuse(f"rsync from the box failed: {self._clean(r.stderr.strip())}")


class LocalBox:
    """A directory standing in for the box home (self-test)."""

    def __init__(self, root):
        self.root = root

    def stat(self, paths, patterns):
        out = {}
        for p in list(paths) + [os.path.relpath(x, self.root) for pat in patterns
                                for x in glob.glob(os.path.join(self.root, pat))]:
            f = os.path.join(self.root, p)
            if os.path.isfile(f):
                out[p] = (os.path.getsize(f), sha256(f))
        return out

    def fetch(self, relpaths, dest):
        for p in relpaths:
            os.makedirs(os.path.dirname(os.path.join(dest, p)), exist_ok=True)
            shutil.copyfile(os.path.join(self.root, p), os.path.join(dest, p))


# ------------------------------------------------------------------------------------- build
def tag_of(path):
    with open(path) as fh:
        return fh.read().strip()


def kv(path, key):
    with open(path) as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if p[0] == key and len(p) > 1:
                return p[1]
    return None


def audit_status(repo, stage):
    p = os.path.join(repo, stage, "CODE_AUDIT.md")
    if not os.path.exists(p):
        return "no CODE_AUDIT.md"
    with open(p) as fh:
        for ln in fh:
            if ln.startswith("**Status:"):
                return ln.strip()
    return "no Status line"


def git_info(repo):
    try:
        c = subprocess.run(["git", "-C", repo, "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
        st = subprocess.run(["git", "-C", repo, "status", "--porcelain", "--untracked-files=no"],
                            capture_output=True, text=True, check=True).stdout.splitlines()
        return c, (f"yes ({len(st)} modified tracked paths)" if st else "no")
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unknown (not a git checkout)", "unknown"


def preflight(repo):
    """Annotation tags must agree; returns (tag, rna_libs, salmon_decoy, medip_libs, statuses)."""
    tags = {
        "04 results/annotation_tag.txt": tag_of(os.path.join(repo, "04_RNAseq_counts_isoforms/results/annotation_tag.txt")),
        "09 results/annotation_tag.txt": tag_of(os.path.join(repo, "09_methylome_models/results/annotation_tag.txt")),
        "09 results/dupkept/annotation_tag.txt": tag_of(os.path.join(repo, "09_methylome_models/results/dupkept/annotation_tag.txt")),
        "10 results/annotation_tag.txt": tag_of(os.path.join(repo, "10_MeDIP_counts/results/annotation_tag.txt")),
        "10 results/dupkept/annotation_tag.txt": tag_of(os.path.join(repo, "10_MeDIP_counts/results/dupkept/annotation_tag.txt")),
        "06 results/inputs.tsv annotation_tag": kv(os.path.join(repo, "06_miRNA_targets_network/results/inputs.tsv"), "annotation_tag"),
    }
    if len(set(tags.values())) != 1:
        raise Refuse("annotation tags disagree: " + "; ".join(f"{k} = {v}" for k, v in tags.items()))
    tag = next(iter(tags.values()))
    libs = {"RNA": [], "MeDIP": []}
    with open(os.path.join(repo, "00_setup/sample_sheet.tsv")) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            r = dict(zip(h, ln.rstrip("\n").split("\t")))
            if r["assay"] in libs:
                libs[r["assay"]].append(r["library"])
    m = re.search(r"decoy=(\d)", open(os.path.join(repo, "04_RNAseq_counts_isoforms/results/versions.txt")).read())
    if not m:
        raise Refuse("04_RNAseq_counts_isoforms/results/versions.txt has no 'salmon index: decoy=' line")
    statuses = {s: audit_status(repo, s) for s in STAGES}
    return tag, libs["RNA"], m.group(1), libs["MeDIP"], statuses


def check_forbidden(items):
    for it in items:
        if FORBIDDEN.search(it.src.replace(BOX_REPO + "/", "", 1)) or FORBIDDEN.search(it.dst):
            raise Refuse(f"refusing to copy from a contrast/enrichment stage: {it.src}")


def resolve(repo, items, box, no_box):
    """-> (repo_plan [(dst, abs src, rel src)], box_plan [(dst, box relpath)], skipped [dst])."""
    rplan, bplan, skipped, missing = [], [], [], []
    for it in items:
        if it.origin != "repo":
            continue
        if it.glob:
            hits = sorted(x for x in glob.glob(os.path.join(repo, it.src)) if os.path.isfile(x)
                          and os.path.basename(x) not in it.exclude)
            if not hits:
                missing.append(it.src)
            rplan += [(it.dst + os.path.basename(x), x, os.path.relpath(x, repo)) for x in hits]
        else:
            x = os.path.join(repo, it.src)
            (rplan.append((it.dst, x, it.src)) if os.path.isfile(x) else missing.append(it.src))
    bitems = [it for it in items if it.origin == "box"]
    if no_box:
        skipped = [it.dst + os.path.basename(it.src) if it.glob else it.dst for it in bitems]
    else:
        st = box.stat([it.src for it in bitems if not it.glob], [it.src for it in bitems if it.glob])
        for it in bitems:
            if it.glob:
                hits = sorted(p for p in st if fnmatch.fnmatch(p, it.src))
                if not hits:
                    missing.append("box:" + it.src)
                bplan += [(it.dst + os.path.basename(p), p, st[p]) for p in hits]
            elif it.src in st:
                bplan.append((it.dst, it.src, st[it.src]))
            else:
                missing.append("box:" + it.src)
    if missing:
        raise Refuse("required files missing:\n  " + "\n  ".join(missing))
    dsts = [d for d, *_ in rplan + bplan]
    dup = {d for d in dsts if dsts.count(d) > 1}
    if dup:
        raise Refuse(f"two sources for one archive path: {sorted(dup)}")
    return rplan, bplan, skipped


def content_checks(tmp, have_box):
    """Identity checks between copied files (nothing is written from them)."""
    p = lambda x: os.path.join(tmp, x)  # noqa: E731
    counts = read_tsv_col(p("rnaseq/counts.tsv"))
    if len(set(counts)) != len(counts):
        raise Refuse("rnaseq/counts.tsv has duplicate gene ids")
    if not have_box:
        warn("--no-box: gene ids of the count tables not checked against genome/gene_info.tsv")
        return
    genes = read_tsv_col(p("genome/gene_info.tsv"))
    if set(counts) != set(genes):
        raise Refuse(f"gene ids differ between rnaseq/counts.tsv ({len(counts)}) and genome/gene_info.tsv ({len(genes)})")
    gs = set(genes)
    for f in [f"medip/counts_{e}.tsv" for e in ELEMENTS]:
        extra = set(read_tsv_col(p(f))) - gs
        if extra:
            raise Refuse(f"{f}: {len(extra)} gene ids not in genome/gene_info.tsv")
    for f, col, com in (("genome/eggnog_annotations.tsv.gz", 0, True), ("network/edges.tsv.gz", 1, False)):
        extra = set(read_tsv_col(p(f), col, com)) - gs
        if extra:
            raise Refuse(f"{f}: {len(extra)} gene ids not in genome/gene_info.tsv")


def described(text):
    return [m.group(1) for m in map(DESC.match, text.splitlines()) if m]


def check_readme(text, files, skipped):
    """Every archive file has a description line and every description matches a file (or a
    box file left out by --no-box)."""
    entries = described(text)
    undescribed = [f for f in files if not any(fnmatch.fnmatchcase(f, e) for e in entries)]
    absent = [e for e in entries if not any(fnmatch.fnmatchcase(f, e) for f in files)
              and not any(fnmatch.fnmatchcase(s, e) or s == e for s in skipped)]
    if undescribed or absent:
        msg = []
        if undescribed:
            msg.append("files without a README description:\n  " + "\n  ".join(undescribed))
        if absent:
            msg.append("README describes files not in the archive:\n  " + "\n  ".join(absent))
        raise Refuse("\n".join(msg))


def build(repo, out, box, no_box, version, items_hook=None, template=None, allow_missing_docs=False):
    tmp = out + ".tmp"
    if os.path.exists(tmp):
        shutil.rmtree(tmp)
    tag, libs, decoy, mlibs, statuses = preflight(repo)
    items = spec(tag, libs, decoy, mlibs)
    if items_hook:
        items = items_hook(items)
    check_forbidden(items)
    missing_docs = [d for d, src in DOCS.items() if not os.path.isfile(os.path.join(repo, src))]
    if missing_docs and allow_missing_docs:
        warn(f"--allow-missing-docs: building without {', '.join(missing_docs)} (not a complete archive)")
        items = [it for it in items if it.dst not in missing_docs]
    else:
        missing_docs = []
    for s, st in statuses.items():
        if not st.startswith("**Status: ALL CLEAR**"):
            warn(f"{s} audit status is not ALL CLEAR: {st}")
    rplan, bplan, skipped = resolve(repo, items, box, no_box)
    skipped = missing_docs + skipped
    os.makedirs(tmp)
    manifest = []  # (dst, source label)
    for dst, src, rel in rplan:
        assert not FORBIDDEN.search(rel), rel
        d = os.path.join(tmp, dst)
        os.makedirs(os.path.dirname(d), exist_ok=True)
        shutil.copyfile(src, d)
        if sha256(src) != sha256(d):
            raise Refuse(f"copy of {rel} does not match its source")
        manifest.append((dst, f"repo:{rel}"))
    if bplan:
        cache = os.path.join(tmp, ".box")
        log(f"fetching {len(bplan)} files from the box")
        box.fetch([p for _, p, _ in bplan], cache)
        for dst, p, (size, h) in bplan:
            assert not FORBIDDEN.search(p.replace(BOX_REPO + "/", "", 1)), p
            d = os.path.join(tmp, dst)
            os.makedirs(os.path.dirname(d), exist_ok=True)
            os.replace(os.path.join(cache, p), d)
            if os.path.getsize(d) != size or sha256(d) != h:
                raise Refuse(f"copy of box:{p} does not match its checksum on the box")
            manifest.append((dst, f"box:{p}"))
        shutil.rmtree(cache)
    content_checks(tmp, bool(bplan))

    # genome checksums (read-only on the box)
    if no_box:
        gsum = {p: None for p in GENOME_BOX}
    else:
        st = box.stat(GENOME_BOX, [])
        gsum = {p: st.get(p) for p in GENOME_BOX}
    commit, dirty = git_info(repo)
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")

    vlines = [f"archive_version\t{version}", f"built\t{now}", f"git_commit\t{commit}",
              f"git_tree_dirty\t{dirty}", f"annotation_tag\t{tag}",
              f"box_files\t{'not included (--no-box)' if no_box else 'included'}",
              f"missing_docs\t{', '.join(missing_docs) if missing_docs else 'none'}"]
    vlines += [f"audit_status\t{s}\t{st}" for s, st in statuses.items()]
    with open(os.path.join(tmp, "VERSION"), "w") as fh:
        fh.write("\n".join(vlines) + "\n")

    def gline(p):
        v = gsum[p]
        name = os.path.basename(p)
        if v is None:
            return f"  - `{name}`: checksum not computed (--no-box)"
        return f"  - `{name}` ({v[0]:,} bytes): sha256 `{v[1]}`"

    tpl = template if template is not None else open(os.path.join(repo, TEMPLATE)).read()
    repl = {
        "{{VERSION}}": version, "{{BUILT}}": now, "{{COMMIT}}": commit, "{{DIRTY}}": dirty, "{{TAG}}": tag,
        "{{ACCESSION}}": GENOME_ACCESSION, "{{GENOME_CHECKSUMS}}": "\n".join(gline(p) for p in GENOME_BOX),
        "{{STATUSES}}": "\n".join(f"| {s} | {st.replace('**', '').replace('Status: ', '')} |" for s, st in statuses.items()),
        "{{NOT_INCLUDED}}": ("\n".join(f"  - `{s}`" for s in skipped) if skipped else "  - none"),
    }
    text = tpl
    for k, v in repl.items():
        text = text.replace(k, v)
    if "{{" in text:
        raise Refuse(f"unfilled placeholder in {TEMPLATE}: {re.findall(r'{{[A-Z_]+}}', text)}")
    with open(os.path.join(tmp, "README.md"), "w") as fh:
        fh.write(text)
    manifest += [("README.md", "generated"), ("VERSION", "generated")]

    files = sorted(os.path.relpath(os.path.join(dp, f), tmp) for dp, _, fs in os.walk(tmp) for f in fs)
    check_readme(text, files + ["MANIFEST.tsv"], skipped)
    src = dict(manifest)
    if set(src) != set(files):
        raise Refuse(f"manifest and contents differ: {sorted(set(src) ^ set(files))}")
    with open(os.path.join(tmp, "MANIFEST.tsv"), "w") as fh:
        fh.write("path\tbytes\tsha256\tsource\n")
        for f in files:
            fp = os.path.join(tmp, f)
            fh.write(f"{f}\t{os.path.getsize(fp)}\t{sha256(fp)}\t{src[f]}\n")
    if os.path.exists(out):
        shutil.rmtree(out)
    os.replace(tmp, out)
    total = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(out) for f in fs)
    log(f"built {out}: {len(files) + 1} files, {total / 1e6:.1f} MB, version {version}, annotation {tag}")
    return out


# ------------------------------------------------------------------------------------- self-test
def _fake_tree(root, real_repo):
    """Tiny repo + box with every source of the spec; returns (repo, box_root)."""
    repo, boxr = os.path.join(root, "repo"), os.path.join(root, "box")

    def put(base, rel, text="x\n", gz=False):
        p = os.path.join(base, rel)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        if gz or p.endswith(".gz"):
            with gzip.open(p, "wt") as fh:
                fh.write(text)
        else:
            with open(p, "w") as fh:
                fh.write(text)

    libs = ["RNA_VV_1F", "RNA_MM_8M"]
    put(repo, "00_setup/sample_sheet.tsv", "library\tassay\tgroup\n" + "".join(f"{l}\tRNA\tg\n" for l in libs)
        + "MeDIP_Input\tMeDIP\tInput\n")
    for rel in (PLAN, TEMPLATE, METHODS):
        src = os.path.join(real_repo, rel)
        put(repo, rel, open(src).read() if os.path.exists(src) else "# Methods\n")
    for t in ("04_RNAseq_counts_isoforms/results/annotation_tag.txt", "09_methylome_models/results/annotation_tag.txt",
              "09_methylome_models/results/dupkept/annotation_tag.txt", "10_MeDIP_counts/results/annotation_tag.txt",
              "10_MeDIP_counts/results/dupkept/annotation_tag.txt"):
        put(repo, t, "final\n")
    put(repo, "06_miRNA_targets_network/results/inputs.tsv", "key\tvalue\nannotation_tag\tfinal\n")
    put(repo, "04_RNAseq_counts_isoforms/results/versions.txt", "salmon index: decoy=1\n")
    for s in STAGES:
        put(repo, f"{s}/CODE_AUDIT.md", "# x\n\n**Status: ALL CLEAR** (test)\n")
    genes = "gene_id\tchrom\nG1\tc\nG2\tc\n"
    tag, _, decoy, mlibs, _ = preflight(repo)
    box_names = ()
    srcs = []
    for it in spec(tag, libs, decoy, mlibs):
        base = repo if it.origin == "repo" else boxr
        if not it.glob:
            srcs.append((base, it.src))
        elif it.origin == "repo":  # the real file names, so the real README template applies
            real = [os.path.relpath(x, real_repo) for x in glob.glob(os.path.join(real_repo, it.src))
                    if os.path.basename(x) not in it.exclude]
            srcs += [(base, x) for x in real] or [(base, it.src.replace("*", "a"))]
        else:
            tok = next(t for k, t in box_names if k in it.src)
            srcs.append((base, it.src.replace("*", tok)))
    for base, src in srcs:
        if os.path.exists(os.path.join(base, src)):
            continue
        txt = "id\tv\nG1\t1\n"
        if src.endswith("rna_counts.tsv"):
            txt = "gene_id\tRNA_VV_1F\nG1\t1\nG2\t2\n"
        elif src.endswith("gene_info.tsv"):
            txt = genes
        elif src.endswith("emapper.annotations.gz"):
            txt = "## comment\n#query\tx\nG1\ta\n"
        elif src.endswith("network_edges_working.tsv.gz"):
            txt = "mirna\tgene_id\nm1\tG2\n"
        put(base, src, txt)
    return repo, boxr


def self_test():
    import unittest

    class T(unittest.TestCase):
        def setUp(self):
            self.d = tempfile.mkdtemp()
            self.repo, self.boxr = _fake_tree(self.d, REPO)
            self.out = os.path.join(self.d, "repo", "handoff")

        def tearDown(self):
            shutil.rmtree(self.d)

        def run_build(self, **kw):
            return build(self.repo, self.out, LocalBox(self.boxr), kw.pop("no_box", False), "vtest", **kw)

        def test_layout_and_manifest(self):
            self.run_build()
            for d in ("genome", "medip", "mirna", "rnaseq", "methylome", "network", "isoforms"):
                self.assertTrue(os.path.isdir(os.path.join(self.out, d, "run_details")), d)
            for f in ("README.md", "ANALYSIS_PLAN.md", "METHODS.md", "MANIFEST.tsv", "VERSION", "sample_sheet.tsv",
                      "rnaseq/counts.tsv", "network/edges.tsv.gz", "network/control_networks.tsv.gz", "genome/genome.fa",
                      "isoforms/salmon/RNA_MM_8M.quant.sf", "medip/counts_promoter.tsv"):
                self.assertTrue(os.path.isfile(os.path.join(self.out, f)), f)
            rows = [ln.rstrip("\n").split("\t") for ln in open(os.path.join(self.out, "MANIFEST.tsv"))][1:]
            files = sorted(os.path.relpath(os.path.join(dp, f), self.out) for dp, _, fs in os.walk(self.out) for f in fs)
            self.assertEqual(sorted(r[0] for r in rows), [f for f in files if f != "MANIFEST.tsv"])
            for path, size, h, src in rows:
                fp = os.path.join(self.out, path)
                self.assertEqual((int(size), h), (os.path.getsize(fp), sha256(fp)), path)
                if src.startswith("repo:"):
                    self.assertEqual(h, sha256(os.path.join(self.repo, src[5:])))
                elif src.startswith("box:"):
                    self.assertEqual(h, sha256(os.path.join(self.boxr, src[4:])))
            self.assertFalse(os.path.exists(self.out + ".tmp"))
            self.assertFalse(any(FORBIDDEN.search(r[3]) for r in rows))

        def test_no_box(self):
            self.run_build(no_box=True)
            self.assertFalse(os.path.exists(os.path.join(self.out, "genome/genes.gtf")))
            self.assertIn("`genome/genes.gtf`", open(os.path.join(self.out, "README.md")).read().split("Not included in this build")[1].split("## ")[0])

        def test_stage11_guard(self):
            def hook(items):
                return items + [R("rnaseq/de.tsv", "11_contrasts/results/rna_SvC.tsv")]
            os.makedirs(os.path.join(self.repo, "11_contrasts/results"))
            open(os.path.join(self.repo, "11_contrasts/results/rna_SvC.tsv"), "w").write("x\n")
            with self.assertRaisesRegex(Refuse, "contrast/enrichment"):
                self.run_build(items_hook=hook)
            with self.assertRaisesRegex(Refuse, "contrast/enrichment"):
                self.run_build(items_hook=lambda it: it + [R("x/y.tsv", "12_functional_enrichment/results/a.tsv")])

        def test_readme_contents_check(self):
            tpl = open(os.path.join(self.repo, TEMPLATE)).read()
            line = next(ln for ln in tpl.splitlines() if ln.startswith("- `rnaseq/counts.tsv`"))
            with self.assertRaisesRegex(Refuse, "without a README description"):
                self.run_build(template=tpl.replace(line + "\n", ""))
            with self.assertRaisesRegex(Refuse, "not in the archive"):
                self.run_build(template=tpl + "\n- `rnaseq/extra.tsv` — not there\n")

        def test_missing_docs(self):
            os.remove(os.path.join(self.repo, METHODS))
            with self.assertRaisesRegex(Refuse, "required files missing"):
                self.run_build()
            self.run_build(allow_missing_docs=True)
            self.assertFalse(os.path.exists(os.path.join(self.out, "METHODS.md")))
            self.assertIn("`METHODS.md`", open(os.path.join(self.out, "README.md")).read().split("Not included in this build")[1].split("## ")[0])

        def test_refusals(self):
            open(os.path.join(self.repo, "10_MeDIP_counts/results/annotation_tag.txt"), "w").write("provisional\n")
            with self.assertRaisesRegex(Refuse, "annotation tags disagree"):
                self.run_build()
            open(os.path.join(self.repo, "10_MeDIP_counts/results/annotation_tag.txt"), "w").write("final\n")
            open(os.path.join(self.repo, "04_RNAseq_counts_isoforms/results/rna_counts.tsv"), "w").write("gene_id\tL\nG1\t1\nG9\t1\n")
            with self.assertRaisesRegex(Refuse, "gene ids differ"):
                self.run_build()
            os.remove(os.path.join(self.repo, "04_RNAseq_counts_isoforms/results/rna_counts.tsv"))
            with self.assertRaisesRegex(Refuse, "required files missing"):
                self.run_build()

    r = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(T))
    return 0 if r.wasSuccessful() else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--no-box", action="store_true", help="leave out files held on the box")
    ap.add_argument("--version", default="v1-" + datetime.date.today().strftime("%Y%m%d"))
    ap.add_argument("--out", default=os.path.join(REPO, "handoff"))
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--allow-missing-docs", action="store_true",
                    help="trial builds only: build even if docs/handoff/METHODS.md or ANALYSIS_PLAN.md is missing "
                         "(listed as not included)")
    a = ap.parse_args(argv)
    if a.self_test:
        return self_test()
    host = os.environ.get("AWS_BOX_HOST", "").strip()
    no_box = a.no_box
    if not no_box and not host:
        warn("AWS_BOX_HOST is not set: building as --no-box")
        no_box = True
    try:
        build(REPO, os.path.abspath(a.out), None if no_box else SSHBox(host), no_box, a.version,
              allow_missing_docs=a.allow_missing_docs)
    except Refuse as e:
        print(f"[handoff] REFUSED: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
