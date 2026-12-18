#!/usr/bin/env python3

import argparse
import os
import re
from typing import Dict, Tuple, List, Optional


# ============================================================
# Coordinates
# Must match Step 2 mapping / target definitions
# ============================================================

RRS_START, RRS_END = 1462398, 1463901
RRL_START, RRL_END = 1464208, 1467319
ERM41_START, ERM41_END = 2345955, 2346476

GENE_STARTS = {
    "rrs": RRS_START,
    "rrl": RRL_START,
    "erm41": ERM41_START,
}


# ============================================================
# Target sites
# Gene-relative, 1-based coordinates
# ============================================================

RRL_SITES = [
    2269,
    2270,
    2271,
    2281,
    2293,
]

RRS_SITES = [
    1373,
    1375,
    1376,
    1458,
]

ERM_SITES = [
    19,
    28,
]

ERM39_SITE = 1

ALL_SITES = (
    [("rrl", p) for p in RRL_SITES]
    + [("erm41", p) for p in ERM_SITES]
    + [("rrs", p) for p in RRS_SITES]
)


# ============================================================
# Interpretation thresholds
# ============================================================

TRUNC_RATIO_CUTOFF = 0.10


# ============================================================
# Notes for erm gene detection
# ============================================================

ERM39_NOTE = (
    "erm39 detected; may confer macrolide resistance "
    "in M. fortuitum"
)

ERM55_NOTE = (
    "erm55 detected; may confer macrolide resistance "
    "in M. chelonae"
)


# ============================================================
# General helper functions
# ============================================================

def safe_float(x: str) -> float:
    try:
        return float(x)
    except Exception:
        return float("nan")


def safe_int(x: str) -> int:
    try:
        return int(x)
    except Exception:
        return -1


def read_tsv(path: str) -> List[List[str]]:
    rows: List[List[str]] = []

    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return rows

    with open(path, "r") as f:
        for line in f:
            line = line.rstrip("\n")

            if not line:
                continue

            rows.append(line.split("\t"))

    return rows


def read_isolates_from_linelist(path: str) -> List[str]:
    """
    Accept CSV or TSV.

    Header is optional.
    The first column is interpreted as the isolate name.
    """

    isolates: List[str] = []

    with open(path, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if "\t" in line:
                parts = line.split("\t")
            else:
                parts = line.split(",")

            iso = parts[0].strip()

            if iso.lower() in ("isolate", "#isolate"):
                continue

            isolates.append(iso)

    return isolates


def display_isolate_name(iso: str) -> str:
    """
    Rename ATCC19977 reference simulation datasets only in the
    interpretation output.

    Internal paths, filenames, and pipeline processing continue
    to use the original isolate names.
    """

    if iso == "WT":
        return "reference"

    if iso == "WT_lowcov":
        return "reference_lowcov"

    return iso

# ============================================================
# Depth parsing
# ============================================================

def read_depth_tsv(
    depth_tsv: str,
    ref_contig: str,
) -> Dict[int, int]:

    d: Dict[int, int] = {}

    if (
        not os.path.exists(depth_tsv)
        or os.path.getsize(depth_tsv) == 0
    ):
        return d

    with open(depth_tsv, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            parts = line.split("\t")

            if len(parts) < 3:
                continue

            chrom = parts[0]

            if chrom != ref_contig:
                continue

            pos = safe_int(parts[1])
            dep = safe_int(parts[2])

            if pos >= 1:
                d[pos] = dep if dep >= 0 else 0

    return d


# ============================================================
# Reference FASTA helpers
# ============================================================

def fasta_load_first_contig(
    path: str,
) -> Tuple[str, str]:

    name: Optional[str] = None
    seq_parts: List[str] = []

    with open(path, "r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if name is None:
                    name = line[1:].split()[0]
                else:
                    break

            else:
                if name is not None:
                    seq_parts.append(line)

    if name is None:
        raise RuntimeError(
            f"Could not parse FASTA header from {path}"
        )

    seq = "".join(seq_parts).upper()

    return name, seq


def ref_base(
    seq: str,
    ref_pos_1based: int,
) -> str:

    i = ref_pos_1based - 1

    if i < 0 or i >= len(seq):
        return "N"

    b = seq[i].upper()

    if b in ("A", "C", "G", "T"):
        return b

    return "N"


def site_ref_pos(
    gene: str,
    pos_gene: int,
) -> int:

    return GENE_STARTS[gene] + (pos_gene - 1)


def first_alt_base(alt: str) -> str:
    """
    Return the first single-nucleotide ALT allele.

    Returns N if the ALT field cannot be represented as a
    single A/C/G/T nucleotide.
    """

    alt = (alt or "").strip().upper()

    if not alt:
        return "N"

    alt1 = re.split(r"[,\s]+", alt)[0]

    if alt1 in ("A", "C", "G", "T"):
        return alt1

    return "N"


# ============================================================
# Parse site evidence
# ============================================================

def parse_sites_evidence(
    path: str,
) -> Dict[Tuple[str, str, int], dict]:

    out: Dict[Tuple[str, str, int], dict] = {}

    rows = read_tsv(path)

    if not rows:
        return out

    header = rows[0]
    idx = {h: i for i, h in enumerate(header)}

    for r in rows[1:]:

        if len(r) < len(header):
            r += [""] * (len(header) - len(r))

        iso = r[idx["Isolate"]]
        gene = r[idx["Gene"]]
        pos = safe_int(r[idx["position"]])

        out[(iso, gene, pos)] = {

            "Depth": (
                safe_int(r[idx["Depth"]])
                if "Depth" in idx
                else -1
            ),

            "REF": (
                r[idx["REF"]]
                if "REF" in idx
                else ""
            ),

            "ALT": (
                r[idx["ALT"]]
                if "ALT" in idx
                else ""
            ),

            "DP": (
                r[idx["DP"]]
                if "DP" in idx
                else ""
            ),

            "AD": (
                r[idx["AD"]]
                if "AD" in idx
                else ""
            ),

            "AF": (
                safe_float(r[idx["AF"]])
                if "AF" in idx
                else float("nan")
            ),
        }

    return out


# ============================================================
# Parse erm41 truncation metrics
# ============================================================

def parse_trunc_metrics(
    path: str,
) -> Dict[str, dict]:

    out: Dict[str, dict] = {}

    rows = read_tsv(path)

    if not rows:
        return out

    header = rows[0]
    idx = {h: i for i, h in enumerate(header)}

    for r in rows[1:]:

        if len(r) < len(header):
            r += [""] * (len(header) - len(r))

        iso = r[idx["Isolate"]]

        ratio = (
            safe_float(
                r[idx["del_to_flank_ratio"]]
            )
            if "del_to_flank_ratio" in idx
            else float("nan")
        )

        callable_str = (
            r[idx["erm41_callable"]]
            if "erm41_callable" in idx
            else "FALSE"
        )

        callable_flag = (
            callable_str.strip().upper() == "TRUE"
        )

        out[iso] = {
            "ratio": ratio,
            "callable": callable_flag,
        }

    return out


# ============================================================
# Parse BLAST erm gene detection
# ============================================================

def parse_blast_top_hits(
    path: str,
    pident_cutoff: float,
    qcov_cutoff: float,
) -> Dict[Tuple[str, str], bool]:

    detected: Dict[Tuple[str, str], bool] = {}

    rows = read_tsv(path)

    if not rows:
        return detected

    header = rows[0]
    idx = {h: i for i, h in enumerate(header)}

    for r in rows[1:]:

        if len(r) < len(header):
            r += [""] * (len(header) - len(r))

        iso = r[idx["Isolate"]]
        grp = r[idx["GeneGroup"]]

        if grp not in (
            "erm39",
            "erm55",
            "erm41",
        ):
            continue

        pident = (
            safe_float(r[idx["Pident"]])
            if "Pident" in idx
            else float("nan")
        )

        qcov = (
            safe_float(r[idx["QcovPct"]])
            if "QcovPct" in idx
            else float("nan")
        )

        ok = (
            pident == pident
            and qcov == qcov
            and pident >= pident_cutoff
            and qcov >= qcov_cutoff
        )

        detected[(iso, grp)] = ok

    return detected


# ============================================================
# Internal site-state logic
#
# IMPORTANT:
# These WT / MUT / MIXED states remain internal because the
# interpretation rules use them.
#
# interpretation.tsv will display actual nucleotide alleles
# instead of WT / MUT.
# ============================================================

def site_state_from_variant(
    af: float,
) -> str:

    if af != af:
        return "WT"

    if af >= 0.90:
        return "MUT"

    if af >= 0.10:
        return "MIXED"

    return "WT"


def call_rrl_rrs_site(
    iso: str,
    gene: str,
    pos_gene: int,
    dp_min: int,
    site_map: Dict[Tuple[str, str, int], dict],
    depths_ref: Dict[int, int],
) -> str:
    """
    Return the INTERNAL state used by the interpretation logic:

        WT
        MUT
        MIXED
        INDETERMINATE
    """

    refpos = site_ref_pos(
        gene,
        pos_gene,
    )

    depth = depths_ref.get(
        refpos,
        0,
    )

    if depth < dp_min:
        return "INDETERMINATE"

    key = (
        iso,
        gene,
        pos_gene,
    )

    if key in site_map:

        af = site_map[key].get(
            "AF",
            float("nan"),
        )

        return site_state_from_variant(
            af
        )

    return "WT"


# ============================================================
# Site display values
#
# Converts internal WT/MUT/MIXED states into nucleotide values
# for interpretation.tsv.
#
# Examples:
#
#   WT             -> A
#   MUT            -> G
#   MIXED          -> A/G
#   INDETERMINATE  -> N
# ============================================================

def display_rrl_rrs_site(
    iso: str,
    gene: str,
    pos_gene: int,
    state: str,
    site_map: Dict[Tuple[str, str, int], dict],
    ref_seq: str,
) -> str:

    refpos = site_ref_pos(
        gene,
        pos_gene,
    )

    reference = ref_base(
        ref_seq,
        refpos,
    )

    if state == "INDETERMINATE":
        return "N"

    if state == "WT":
        return reference

    key = (
        iso,
        gene,
        pos_gene,
    )

    if key not in site_map:
        return "N"

    alt = first_alt_base(
        site_map[key].get(
            "ALT",
            "",
        )
    )

    if state == "MUT":
        return alt

    if state == "MIXED":

        if (
            reference in ("A", "C", "G", "T")
            and alt in ("A", "C", "G", "T")
        ):
            return f"{reference}/{alt}"

        return "N"

    return "N"


# ============================================================
# erm41 positions 19 and 28
#
# These already return nucleotide bases because the specific
# allele is required by the decision tree.
# ============================================================

def call_erm41_base(
    iso: str,
    pos_gene: int,
    dp_min: int,
    site_map: Dict[Tuple[str, str, int], dict],
    depths_ref: Dict[int, int],
    ref_seq: str,
) -> str:

    refpos = site_ref_pos(
        "erm41",
        pos_gene,
    )

    depth = depths_ref.get(
        refpos,
        0,
    )

    if depth < dp_min:
        return "N"

    key = (
        iso,
        "erm41",
        pos_gene,
    )

    if key in site_map:

        af = site_map[key].get(
            "AF",
            float("nan"),
        )

        st = site_state_from_variant(
            af
        )

        if st == "MIXED":
            return "MIXED"

        if st == "MUT":

            alt = first_alt_base(
                site_map[key].get(
                    "ALT",
                    "",
                )
            )

            return alt

        return ref_base(
            ref_seq,
            refpos,
        )

    return ref_base(
        ref_seq,
        refpos,
    )


# ============================================================
# erm39 initiation codon
#
# Mapping reference: M. fortuitum ATCC35855 (CP194182.1)
# erm39 position 1: G>C changes GTG to CTG.
# ============================================================

def call_erm39_site(
    iso: str,
    dp_min: int,
    site_map: Dict[Tuple[str, str, int], dict],
) -> str:

    key = (
        iso,
        "erm39",
        ERM39_SITE,
    )

    if key not in site_map:
        return "INDETERMINATE"

    evidence = site_map[key]

    depth = evidence.get(
        "Depth",
        -1,
    )

    if depth < dp_min:
        return "INDETERMINATE"

    af = evidence.get(
        "AF",
        float("nan"),
    )

    return site_state_from_variant(
        af
    )


def display_erm39_site(
    iso: str,
    erm39_detected: str,
    state: str,
    site_map: Dict[Tuple[str, str, int], dict],
) -> str:
    """Display the erm39 initiation-codon nucleotide in interpretation.tsv."""

    if erm39_detected != "Y":
        return "NA"

    if state == "INDETERMINATE":
        return "N"

    if state == "WT":
        return "G"

    key = (iso, "erm39", ERM39_SITE)
    alt = first_alt_base(site_map.get(key, {}).get("ALT", ""))

    if state == "MUT":
        return alt

    if state == "MIXED":
        if alt in ("A", "C", "G", "T"):
            return f"G/{alt}"
        return "N"

    return "N"


# ============================================================
# erm41 truncation call
# ============================================================

def call_erm41_truncation(
    iso: str,
    trunc_map: Dict[str, dict],
) -> str:

    if iso not in trunc_map:
        return "INDETERMINATE"

    if not trunc_map[iso]["callable"]:
        return "INDETERMINATE"

    ratio = trunc_map[iso]["ratio"]

    if (
        ratio == ratio
        and ratio <= TRUNC_RATIO_CUTOFF
    ):
        return "TRUNCATED"

    return "NOT_TRUNCATED"


# ============================================================
# Clarithromycin interpretation
# ============================================================

# Clinical statements are kept separate from genetic evidence.
PRIORITY = {"NOT_PREDICTED": 1, "INDETERMINATE": 2, "POSSIBLE": 3, "PREDICTED": 4}
EPIC = {
    "rrl": {
        "PREDICTED": "Acquired high level macrolide resistance is predicted. Whole-genome sequencing detected a resistance-associated mutation in rrl.",
        "POSSIBLE": "Acquired high level macrolide resistance is possible. Whole-genome sequencing detected mixed alleles, including a resistance-associated variant, in rrl.",
        "INDETERMINATE": "Acquired high level macrolide resistance cannot be determined genotypically. Sequencing coverage was insufficient at one or more required rrl positions.",
        "NOT_PREDICTED": "Acquired high level macrolide resistance is not genotypically predicted. Whole-genome sequencing detected no resistance-associated mutations at the evaluated rrl positions. This result does not assess erm-mediated inducible resistance.",
    },
    "rrs": {
        "PREDICTED": "Amikacin resistance is predicted. Whole-genome sequencing detected a resistance-associated mutation in rrs.",
        "POSSIBLE": "Amikacin resistance is possible. Whole-genome sequencing detected mixed alleles, including a resistance-associated variant in rrs.",
        "INDETERMINATE": "Amikacin resistance cannot be determined genotypically. Sequencing coverage was insufficient at one or more required rrs positions.",
        "NOT_PREDICTED": "Amikacin resistance is not predicted. Whole-genome sequencing detected no resistance-associated mutations at the evaluated rrs positions.",
    },
    "erm41": {
        "PREDICTED": "Inducible macrolide resistance is predicted. Whole-genome sequencing of the erm(41) gene was consistent with a functional gene.",
        "INDETERMINATE": "Inducible macrolide resistance cannot be determined genotypically. Sequencing coverage of the erm(41) gene was insufficient",
    },
    "erm39": {
        "PREDICTED": "Inducible macrolide resistance is predicted. Whole-genome sequencing of the erm(39) was consistent with a functional gene.",
        "INDETERMINATE": "Inducible macrolide resistance cannot be determined genotypically. Sequencing quality or target coverage was insufficient to resolve the relevant erm determinant.",
    },
    "erm55": {
        "PREDICTED": "Inducible macrolide resistance is predicted. Whole-genome sequencing detected erm(55).",
    },
}


def assess_ribosomal(gene, calls, display):
    sites = RRL_SITES if gene == "rrl" else RRS_SITES
    groups = {s: [] for s in ("MUT", "MIXED", "INDETERMINATE", "WT")}
    for p in sites:
        state = calls.get(p, "INDETERMINATE")
        groups[state if state in groups else "INDETERMINATE"].append(f"{p}={display.get(p, 'N')}")
    labels = {"MUT": "resistance-associated mutation", "MIXED": "mixed alleles", "INDETERMINATE": "uncallable positions", "WT": "reference alleles"}
    reason = "; ".join(f"{gene} {labels[s]}: {', '.join(v)}" for s, v in groups.items() if v)
    status = next(status for state, status in [("MUT", "PREDICTED"), ("MIXED", "POSSIBLE"), ("INDETERMINATE", "INDETERMINATE"), ("WT", "NOT_PREDICTED")] if groups[state])
    return gene, status, reason


def assess_erm41(trunc, b19, b28):
    if trunc == "NOT_APPLICABLE":
        return None
    evidence = f"erm41 truncation={trunc}, position 28={b28}, position 19={b19}"
    if trunc == "TRUNCATED":
        status, detail = "NOT_PREDICTED", "characteristic truncation; consistent with nonfunctional gene"
    elif trunc != "NOT_TRUNCATED":
        status, detail = "INDETERMINATE", "truncation assessment unresolved"
    elif b28 == "C" or (b28 == "T" and b19 == "T"):
        status, detail = "NOT_PREDICTED", "genotype consistent with nonfunctional gene"
    elif b28 == "T" and b19 == "C":
        status, detail = "PREDICTED", "genotype consistent with functional gene"
    else:
        status, detail = "INDETERMINATE", "gene functionality unresolved (mixed, unexpected or uncallable relevant allele)"
    return "erm41", status, f"{evidence}; {detail}; evaluate with species identification (M. abscessus complex)"


def assess_erm39(detected, base):
    if detected != "Y":
        return None
    if base == "G":
        status, detail = "PREDICTED", "intact GTG initiation codon; consistent with functional gene"
    elif base == "C":
        status, detail = "NOT_PREDICTED", "GTG to CTG initiation codon; consistent with nonfunctional gene"
    else:
        status = "INDETERMINATE"
        detail = "mixed initiation codon alleles" if "/" in base else "uncallable initiation codon" if base == "N" else "unexpected initiation codon allele"
    return "erm39", status, f"erm39 detected, position 1={base}; {detail}; evaluate with species identification (M. fortuitum)"


def select_reporting(assessments):
    assessments = [a for a in assessments if a is not None]
    candidates = [(PRIORITY[status], EPIC[gene][status]) for gene, status, _ in assessments if status in EPIC[gene]]
    highest = max(p for p, _ in candidates)
    return "; ".join(dict.fromkeys(msg for p, msg in candidates if p == highest)), "; ".join(reason for _, _, reason in assessments)


def interpret_clarithro(rrl_calls, rrl_display, erm41_trunc, erm41_19, erm41_28, erm39, erm39_display, erm55):
    return select_reporting([
        assess_erm41(erm41_trunc, erm41_19, erm41_28),
        assess_erm39(erm39, erm39_display),
        ("erm55", "PREDICTED", "erm55 detected within assay thresholds; evaluate with species identification (M. chelonae)") if erm55 == "Y" else None,
        assess_ribosomal("rrl", rrl_calls, rrl_display),
    ])


def interpret_amikacin(rrs_calls, rrs_display):
    return select_reporting([assess_ribosomal("rrs", rrs_calls, rrs_display)])


# ============================================================
# Main
# ============================================================

def main():

    ap = argparse.ArgumentParser(
        description=(
            "Interpret per-isolate clarithromycin and amikacin "
            "resistance evidence."
        )
    )

    ap.add_argument(
        "--outdir",
        required=True,
        help=(
            "Pipeline output root "
            "(contains per-isolate subdirs + summary/)"
        ),
    )

    ap.add_argument(
        "--linelist",
        required=True,
        help=(
            "Linelist (CSV or TSV). "
            "Isolate must be in first column."
        ),
    )

    ap.add_argument(
        "--ref-fasta",
        default="",
        help=(
            "Reference FASTA used for mapping "
            "(default: <outdir>/scripts/ATCC19977.fasta)"
        ),
    )

    ap.add_argument(
        "--ref-contig",
        default="CU458896.1",
        help=(
            "Reference contig name in targets_depth.tsv "
            "(default: CU458896.1)"
        ),
    )

    ap.add_argument(
        "--dp-min",
        type=int,
        default=30,
        help=(
            "Depth threshold for site callability "
            "(default: 30)"
        ),
    )

    ap.add_argument(
        "--blast-pident",
        type=float,
        default=90.0,
        help=(
            "BLAST percent identity cutoff for erm detection "
            "(default: 90)"
        ),
    )

    ap.add_argument(
        "--blast-qcov",
        type=float,
        default=90.0,
        help=(
            "BLAST query-coverage cutoff for erm detection "
            "(default: 90)"
        ),
    )

    args = ap.parse_args()

    # --------------------------------------------------------
    # Paths
    # --------------------------------------------------------

    outdir = os.path.abspath(
        args.outdir
    )

    summary_dir = os.path.join(
        outdir,
        "summary",
    )

    sites_path = os.path.join(
        summary_dir,
        "sites_evidence.tsv",
    )

    trunc_path = os.path.join(
        summary_dir,
        "erm41_truncation_metrics.tsv",
    )

    blast_path = os.path.join(
        summary_dir,
        "blast_top_hits.tsv",
    )

    ref_fasta = (
        args.ref_fasta.strip()
        or os.path.join(
            outdir,
            "scripts",
            "ATCC19977.fasta",
        )
    )

    if not os.path.exists(ref_fasta):

        raise SystemExit(
            "ERROR: Reference FASTA not found: "
            f"{ref_fasta} "
            "(use --ref-fasta to set it)"
        )

    # --------------------------------------------------------
    # Load reference and evidence
    # --------------------------------------------------------

    _, ref_seq = fasta_load_first_contig(
        ref_fasta
    )

    site_map = parse_sites_evidence(
        sites_path
    )

    trunc_map = parse_trunc_metrics(
        trunc_path
    )

    blast_detect = parse_blast_top_hits(
        blast_path,
        args.blast_pident,
        args.blast_qcov,
    )

    isolates = read_isolates_from_linelist(
        args.linelist
    )

    out_tsv = os.path.join(
        summary_dir,
        "interpretation.tsv",
    )

    # --------------------------------------------------------
    # Output columns
    # --------------------------------------------------------

    header = (
        ["Isolate"]
        +
        [
            "clarithromycin_epic",
            "clarithromycin_reason",
            "amikacin_epic",
            "amikacin_reason",
        ]
        +
        [
            f"rrl_{p}"
            for p in RRL_SITES
        ]
        +
        [
            "erm41_28",
            "erm41_19",
        ]
        +
        [
            f"rrs_{p}"
            for p in RRS_SITES
        ]
        +
        [
            "erm41_truncation",
        ]
        +
        [
            "erm39_detected",
            "erm39_1",
            "erm55_detected",
        ]
        +
        [
            "notes",
        ]
    )

    # --------------------------------------------------------
    # Interpret isolates
    # --------------------------------------------------------

    with open(
        out_tsv,
        "w",
    ) as out:

        out.write(
            "\t".join(header)
            + "\n"
        )

        for iso in isolates:

            # ------------------------------------------------
            # Depth
            # ------------------------------------------------

            depth_path = os.path.join(
                outdir,
                iso,
                "variants",
                "targets_depth.tsv",
            )

            depths = read_depth_tsv(
                depth_path,
                args.ref_contig,
            )

            # ------------------------------------------------
            # erm detection
            # ------------------------------------------------

            erm41_blast = blast_detect.get(
                (iso, "erm41"),
                False,
            )

            erm39 = (
                "Y"
                if blast_detect.get(
                    (iso, "erm39"),
                    False,
                )
                else "N"
            )

            erm55 = (
                "Y"
                if blast_detect.get(
                    (iso, "erm55"),
                    False,
                )
                else "N"
            )

            erm39_state = call_erm39_site(
                iso,
                args.dp_min,
                site_map,
            )

            erm39_display = display_erm39_site(
                iso,
                erm39,
                erm39_state,
                site_map,
            )

            # ------------------------------------------------
            # erm41 applicability + genotype
            # ------------------------------------------------

            erm41_cov_callable = trunc_map.get(
                iso,
                {},
            ).get(
                "callable",
                False,
            )

            erm41_applicable = bool(
                erm41_cov_callable
                or erm41_blast
            )

            if not erm41_applicable:

                erm41_trunc = "NOT_APPLICABLE"
                erm41_19 = "NA"
                erm41_28 = "NA"

            else:

                erm41_trunc = call_erm41_truncation(
                    iso,
                    trunc_map,
                )

                erm41_19 = call_erm41_base(
                    iso,
                    19,
                    args.dp_min,
                    site_map,
                    depths,
                    ref_seq,
                )

                erm41_28 = call_erm41_base(
                    iso,
                    28,
                    args.dp_min,
                    site_map,
                    depths,
                    ref_seq,
                )

            # ------------------------------------------------
            # INTERNAL rrl / rrs states
            #
            # These remain WT / MUT / MIXED / INDETERMINATE
            # because the interpretation rules use them.
            # ------------------------------------------------

            rrl_calls: Dict[int, str] = {
                p: call_rrl_rrs_site(
                    iso,
                    "rrl",
                    p,
                    args.dp_min,
                    site_map,
                    depths,
                )
                for p in RRL_SITES
            }

            rrs_calls: Dict[int, str] = {
                p: call_rrl_rrs_site(
                    iso,
                    "rrs",
                    p,
                    args.dp_min,
                    site_map,
                    depths,
                )
                for p in RRS_SITES
            }

            # ------------------------------------------------
            # DISPLAY rrl / rrs alleles
            #
            # These values are written to interpretation.tsv.
            # ------------------------------------------------

            rrl_display: Dict[int, str] = {
                p: display_rrl_rrs_site(
                    iso,
                    "rrl",
                    p,
                    rrl_calls[p],
                    site_map,
                    ref_seq,
                )
                for p in RRL_SITES
            }

            rrs_display: Dict[int, str] = {
                p: display_rrl_rrs_site(
                    iso,
                    "rrs",
                    p,
                    rrs_calls[p],
                    site_map,
                    ref_seq,
                )
                for p in RRS_SITES
            }

            # ------------------------------------------------
            # Primary resistance interpretation
            # ------------------------------------------------

            clar_call, clar_reason = interpret_clarithro(
                rrl_calls, rrl_display, erm41_trunc, erm41_19, erm41_28,
                erm39, erm39_display, erm55,
            )
            amk_call, amk_reason = interpret_amikacin(rrs_calls, rrs_display)

            notes: List[str] = []
            if erm39 == "Y":
                notes.append(ERM39_NOTE)
            if erm55 == "Y":
                notes.append(ERM55_NOTE)

            # ------------------------------------------------
            # Write interpretation.tsv
            #
            # IMPORTANT:
            #
            # Logic uses:
            #   WT / MUT / MIXED / INDETERMINATE
            #
            # Output displays:
            #   A / C / G / T
            #   REF/ALT for mixed calls
            #   N for insufficient depth
            # ------------------------------------------------

            row = []

            row.append(
                display_isolate_name(
                    iso
                )
            )

            row += [
                clar_call,
                clar_reason,
                amk_call,
                amk_reason,
            ]

            row += [
                rrl_display[p]
                for p in RRL_SITES
            ]

            row += [
                erm41_28,
                erm41_19,
            ]

            row += [
                rrs_display[p]
                for p in RRS_SITES
            ]

            row += [
                erm41_trunc,
            ]

            row += [
                erm39,
                erm39_display,
                erm55,
            ]

            row += [
                "; ".join(notes),
            ]

            out.write(
                "\t".join(row)
                + "\n"
            )

            # Write the same final interpretation row to the
            # isolate-specific results directory.
            results_dir = os.path.join(
                outdir,
                iso,
                "results",
            )
            os.makedirs(
                results_dir,
                exist_ok=True,
            )

            isolate_out_tsv = os.path.join(
                results_dir,
                "interpretation.tsv",
            )

            with open(
                isolate_out_tsv,
                "w",
            ) as isolate_out:

                isolate_out.write(
                    "\t".join(header)
                    + "\n"
                )
                isolate_out.write(
                    "\t".join(row)
                    + "\n"
                )

    print(
        f"Wrote: {out_tsv}"
    )


if __name__ == "__main__":
    main()


