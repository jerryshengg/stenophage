#!/usr/bin/env python3
"""
trna_closest_bacterial_hit.py

for every real phage trna, whats the closest bacterial blast hit?

how it works / things to remember:
- ignores the hit_type column from the old parser (it just went off the title which was wrong sometimes).
  a hit only counts as bacterial if ncbi taxonomy says its in Bacteria
- no identity or coverage cutoff. if theres any bacterial hit the best one gets reported
- "COG phages" is the combined fasta from compile_phages.py, not a real phage, so those rows get dropped.
  but if a deduped seq happened to keep the COG phages header as its representative, the result
  still gets mapped back to the real phage copies w/ the same seq
- phage hits dont matter here, theyre just ignored
- if multiple bacterial hits tie for best, it still reports the first one but also saves all the
  tied accessions/genera so you can tell the "closest" one isnt really unique

ranking: bit score > query coverage > % identity > lowest evalue > longest alignment > accession (just so ties are always broken the same way)

inputs (defaults):
  parsed_trna_blast/all_hits_parsed.tsv, all_trnas.fasta, all_trnas_dedup.fasta, trna_metadata.tsv

outputs go in trna_closest_bacterial/:
  closest_bacterial_hit_per_trna.tsv - one row per real trna (no COG phages)
  phage_origin_summary.tsv - per phage, how often its trnas point to the same genus
  aatrna_origin_summary.tsv - per trna type (like Ile-GAT), is the closest genus the same across phages
  phage_by_aatrna_closest_genus.tsv - matrix for the heatmap
  ncbi_taxonomy_cache.tsv - saved taxonomy lookups so it doesnt have to redo them
  summary.txt

first run hits ncbi taxonomy for any taxids not cached yet. if trna_origin_rebuilt/ncbi_taxonomy_cache.tsv
is there it just reuses that
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import shutil
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path


COMPOSITE_NAMES = {"cogphages"}  # fake "phages" to skip
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
BATCH_SIZE = 100
RETRIES = 4


# ---- helper stuff ----

def norm_name(x: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(x or "").lower())


def is_composite(x: str) -> bool:
    return norm_name(x) in COMPOSITE_NAMES


# float/int that dont crash on blanks
def fnum(x, default=math.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def inum(x, default=0):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return default


def trna_num(x: str) -> str:
    m = re.search(r"(\d+)$", str(x or "").strip())
    return m.group(1) if m else str(x or "").strip()


# rebuild the same header format run_trnascan_extract.sh uses
def make_query_id(phage, aa, anticodon, number):
    return f"{phage}|tRNA-{aa}|anticodon_{anticodon}|tRNA_{trna_num(number)}"


def read_fasta(path: Path):
    records = []
    header = None
    seq = []

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq).upper()))
                header = line[1:].strip()
                seq = []
            else:
                seq.append(re.sub(r"\s+", "", line))

    if header is not None:
        records.append((header, "".join(seq).upper()))

    return records


def write_tsv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


# column names changed between blast outputs so just take whichever one exists
def find_col(fieldnames, choices, required=True):
    have = set(fieldnames or [])
    for name in choices:
        if name in have:
            return name
    if required:
        raise SystemExit(
            "Missing required column. Expected one of:\n  "
            + "\n  ".join(choices)
            + "\nFound:\n  "
            + "\n  ".join(fieldnames or [])
        )
    return None


# ---- ncbi taxonomy ----

TAX_FIELDS = [
    "taxid",
    "scientific_name",
    "rank",
    "superkingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "lineage",
    "taxonomy_class",
]


def blank_tax(taxid):
    return {
        "taxid": str(taxid),
        "scientific_name": "",
        "rank": "",
        "superkingdom": "",
        "phylum": "",
        "class": "",
        "order": "",
        "family": "",
        "genus": "",
        "species": "",
        "lineage": "",
        "taxonomy_class": "unresolved_taxonomy",
    }


# bacterium / virus / other based on the lineage
def classify_tax(record):
    lineage = {
        x.strip().lower()
        for x in (record.get("lineage") or "").split(";")
        if x.strip()
    }
    superkingdom = (record.get("superkingdom") or "").lower()

    if superkingdom == "bacteria" or "bacteria" in lineage:
        return "bacterium"

    viral_roots = {
        "viruses",
        "duplodnaviria",
        "varidnaviria",
        "monodnaviria",
        "riboviria",
        "ribozyviria",
        "adnaviria",
    }
    if superkingdom == "viruses" or lineage.intersection(viral_roots):
        return "virus"

    return "other"


def load_cache(path: Path):
    cache = {}
    if not path.is_file():
        return cache

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            taxid = str(row.get("taxid", "")).strip()
            if taxid:
                cache[taxid] = {k: row.get(k, "") for k in TAX_FIELDS}
    return cache


def save_cache(path: Path, cache):
    rows = [cache[k] for k in sorted(cache, key=lambda z: int(z) if z.isdigit() else z)]
    write_tsv(path, rows, TAX_FIELDS)


# pull rank names (genus, family etc) out of the efetch xml
def parse_tax_xml(data: bytes):
    root = ET.fromstring(data)
    result = {}

    for taxon in root.findall("./Taxon"):
        taxid = (taxon.findtext("TaxId") or "").strip()
        if not taxid:
            continue

        rec = blank_tax(taxid)
        rec["scientific_name"] = (taxon.findtext("ScientificName") or "").strip()
        rec["rank"] = (taxon.findtext("Rank") or "").strip()

        lineage_names = []
        lineage_ex = taxon.find("LineageEx")
        if lineage_ex is not None:
            for anc in lineage_ex.findall("./Taxon"):
                name = (anc.findtext("ScientificName") or "").strip()
                rank = (anc.findtext("Rank") or "").strip().lower()
                if name:
                    lineage_names.append(name)
                if rank in {"superkingdom", "phylum", "class", "order", "family", "genus", "species"}:
                    rec[rank] = name

        current_rank = rec["rank"].lower()
        current_name = rec["scientific_name"]
        if current_name:
            lineage_names.append(current_name)
        if current_rank in {"superkingdom", "phylum", "class", "order", "family", "genus", "species"}:
            rec[current_rank] = current_name

        rec["lineage"] = "; ".join(lineage_names)
        rec["taxonomy_class"] = classify_tax(rec)
        result[taxid] = rec

    return result


# asks ncbi efetch for a batch of taxids. set NCBI_EMAIL / NCBI_API_KEY env vars if you have them
# retries w/ backoff if ncbi is being annoying
def fetch_tax_batch(taxids):
    params = {
        "db": "taxonomy",
        "id": ",".join(taxids),
        "retmode": "xml",
        "tool": "stenophage_trna_closest_bacterial",
    }

    email = os.environ.get("NCBI_EMAIL", "").strip()
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    request = urllib.request.Request(
        EUTILS,
        data=urllib.parse.urlencode(params).encode(),
        headers={"User-Agent": "Stenophage-tRNA-analysis/1.0"},
        method="POST",
    )

    last = None
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(request, timeout=60) as response:
                return parse_tax_xml(response.read())
        except Exception as exc:
            last = exc
            wait = 2 ** attempt
            print(f"NCBI taxonomy request failed; retrying in {wait}s: {exc}")
            time.sleep(wait)

    raise RuntimeError(f"NCBI taxonomy lookup failed: {last}")


def build_taxonomy_cache(taxids, output_cache: Path, offline=False):
    cache = {}

    # reuse the old cache in trna_origin_rebuilt/ if its there
    old_cache = Path("trna_origin_rebuilt/ncbi_taxonomy_cache.tsv")
    if old_cache.is_file():
        cache.update(load_cache(old_cache))
        print(f"Reused taxonomy cache: {old_cache}")

    if output_cache.is_file():
        cache.update(load_cache(output_cache))

    wanted = {
        str(t).strip()
        for t in taxids
        if str(t).strip() and str(t).strip().lower() not in {"nan", "na", "none", "0"}
    }
    missing = sorted(
        wanted - set(cache),
        key=lambda z: int(z) if z.isdigit() else z,
    )

    print(f"Unique TaxIDs needed: {len(wanted)}")
    print(f"TaxIDs already cached: {len(wanted & set(cache))}")
    print(f"TaxIDs still needing lookup: {len(missing)}")

    # --offline: anything not cached just gets left blank
    if offline:
        for taxid in missing:
            cache[taxid] = blank_tax(taxid)
        save_cache(output_cache, cache)
        return cache

    for start in range(0, len(missing), BATCH_SIZE):
        batch = missing[start:start + BATCH_SIZE]
        print(f"Fetching taxonomy {start + 1}-{start + len(batch)} of {len(missing)}...")
        fetched = fetch_tax_batch(batch)

        for taxid in batch:
            cache[taxid] = fetched.get(taxid, blank_tax(taxid))

        save_cache(output_cache, cache)  # save every batch in case it dies halfway
        # without an api key ncbi only lets you do ~3 requests/sec
        if not os.environ.get("NCBI_API_KEY"):
            time.sleep(0.4)

    return cache


# ---- loading the blast table ----

# reads the parsed blast table and renames columns to one standard set
def load_blast(path: Path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        raw_rows = list(reader)

    cols = {
        "query": find_col(fields, ["query_id"]),
        "accession": find_col(fields, ["subject_accession", "saccver", "accession"]),
        "description": find_col(fields, ["subject_description", "description", "stitle"]),
        "taxid": find_col(fields, ["subject_taxid", "taxid", "staxid", "staxids"]),
        "pident": find_col(fields, ["percent_identity", "pident"]),
        "length": find_col(fields, ["alignment_length", "length"]),
        "qcov": find_col(fields, ["query_coverage", "qcovs", "query_cover"]),
        "evalue": find_col(fields, ["evalue"]),
        "bitscore": find_col(fields, ["bit_score", "bitscore"]),
        "sequence": find_col(
            fields,
            [
                "subject_sequence_oriented_to_query",
                "aligned_subject_sequence",
                "matched_bacterial_sequence",
                "subject_sequence",
                "sseq",
            ],
            required=False,
        ),
    }

    rows = []
    for raw in raw_rows:
        taxid_raw = str(raw.get(cols["taxid"], "") or "").strip()
        taxid = re.split(r"[;,]", taxid_raw)[0].strip()  # sometimes theres multiple, just use the first

        rows.append({
            "query_id": str(raw.get(cols["query"], "") or "").strip(),
            "subject_accession": str(raw.get(cols["accession"], "") or "").strip(),
            "subject_description": str(raw.get(cols["description"], "") or "").strip(),
            "taxid": taxid,
            "percent_identity": fnum(raw.get(cols["pident"]), 0.0),
            "alignment_length": inum(raw.get(cols["length"]), 0),
            "query_coverage": fnum(raw.get(cols["qcov"]), 0.0),
            "evalue": fnum(raw.get(cols["evalue"]), math.inf),
            "bit_score": fnum(raw.get(cols["bitscore"]), 0.0),
            "subject_sequence": (
                str(raw.get(cols["sequence"], "") or "").strip()
                if cols["sequence"] else ""
            ),
        })

    return rows


def blast_rank(row):
    return (
        -row["bit_score"],
        -row["query_coverage"],
        -row["percent_identity"],
        row["evalue"],
        -row["alignment_length"],
        row["subject_accession"],
    )


# only keep the best HSP per accession
def best_per_accession(rows):
    out = {}
    for row in sorted(rows, key=blast_rank):
        acc = row["subject_accession"]
        if acc and acc not in out:
            out[acc] = row
    return list(out.values())


def best_bacterial_summary(rows):
    """
    best bacterial hit for one query, no identity/coverage cutoff
    returns the blank no hit version if there arent any
    """
    rows = best_per_accession(rows)

    if not rows:
        return {
            "closest_hit_status": "no_bacterial_hit_retrieved",
            "best_bacterial_accession": "",
            "best_bacterial_taxid": "",
            "best_bacterial_name": "",
            "best_bacterial_genus": "",
            "best_bacterial_species": "",
            "best_bacterial_family": "",
            "best_bacterial_order": "",
            "best_bacterial_phylum": "",
            "best_percent_identity": "",
            "best_query_coverage": "",
            "best_alignment_length": "",
            "best_evalue": "",
            "best_bit_score": "",
            "best_bacterial_sequence": "",
            "exact_best_tie_count": 0,
            "exact_best_tied_accessions": "",
            "exact_best_tied_genera": "",
            "exact_best_tied_genus_count": 0,
            "retrieved_bacterial_accession_count": 0,
        }

    rows = sorted(rows, key=blast_rank)
    best = rows[0]

    # tied = same bit score and coverage as the best (0.01 wiggle room for rounding)
    tied = [
        r for r in rows
        if abs(r["bit_score"] - best["bit_score"]) <= 0.01
        and abs(r["query_coverage"] - best["query_coverage"]) <= 0.01
    ]

    tied_accessions = sorted({r["subject_accession"] for r in tied if r["subject_accession"]})
    tied_genera = sorted({r.get("genus", "") for r in tied if r.get("genus", "")})

    return {
        "closest_hit_status": "bacterial_hit_found",
        "best_bacterial_accession": best["subject_accession"],
        "best_bacterial_taxid": best["taxid"],
        "best_bacterial_name": best.get("scientific_name", ""),
        "best_bacterial_genus": best.get("genus", ""),
        "best_bacterial_species": best.get("species", ""),
        "best_bacterial_family": best.get("family", ""),
        "best_bacterial_order": best.get("order", ""),
        "best_bacterial_phylum": best.get("phylum", ""),
        "best_percent_identity": f"{best['percent_identity']:.3f}",
        "best_query_coverage": f"{best['query_coverage']:.2f}",
        "best_alignment_length": best["alignment_length"],
        "best_evalue": best["evalue"],
        "best_bit_score": best["bit_score"],
        "best_bacterial_sequence": best["subject_sequence"],
        "exact_best_tie_count": len(tied_accessions),
        "exact_best_tied_accessions": "; ".join(tied_accessions),
        "exact_best_tied_genera": "; ".join(tied_genera),
        "exact_best_tied_genus_count": len(tied_genera),
        "retrieved_bacterial_accession_count": len(rows),
    }


# ---- main ----

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--parsed-blast",
        type=Path,
        default=Path("parsed_trna_blast/all_hits_parsed.tsv"),
    )
    parser.add_argument(
        "--all-trnas",
        type=Path,
        default=Path("all_trnas.fasta"),
    )
    parser.add_argument(
        "--dedup-trnas",
        type=Path,
        default=Path("all_trnas_dedup.fasta"),
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=Path("trna_metadata.tsv"),
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("trna_closest_bacterial"),
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use cached taxonomy only; do not contact NCBI.",
    )
    args = parser.parse_args()

    for path in [args.parsed_blast, args.all_trnas, args.dedup_trnas, args.metadata]:
        if not path.is_file():
            raise SystemExit(f"Required input missing: {path}")

    args.outdir.mkdir(parents=True, exist_ok=True)

    # only the deduped seqs got blasted, so map every original trna to its representative
    all_records = read_fasta(args.all_trnas)
    dedup_records = read_fasta(args.dedup_trnas)

    seq_to_rep = {}
    for header, sequence in dedup_records:
        seq_to_rep.setdefault(sequence, header)

    original_to_rep = {}
    for header, sequence in all_records:
        if sequence not in seq_to_rep:
            raise SystemExit(
                f"Original tRNA cannot be mapped to deduplicated FASTA: {header}"
            )
        original_to_rep[header] = seq_to_rep[sequence]

    # metadata, split into real phages vs the COG phages combined file
    with args.metadata.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        metadata = list(reader)

    required_meta = {"phage", "contig", "trna_number", "aa", "anticodon"}
    missing_meta = required_meta - set(reader.fieldnames or [])
    if missing_meta:
        raise SystemExit(
            "Metadata missing columns: " + ", ".join(sorted(missing_meta))
        )

    biological_metadata = []
    composite_metadata = []

    for row in metadata:
        row = dict(row)
        row["query_id"] = make_query_id(
            row["phage"],
            row["aa"],
            row["anticodon"],
            row["trna_number"],
        )

        if is_composite(row["phage"]):
            composite_metadata.append(row)
        else:
            biological_metadata.append(row)

    # blast
    print("Loading parsed BLAST...")
    blast = load_blast(args.parsed_blast)
    print(f"BLAST alignment rows: {len(blast)}")

    # look up taxonomy for every taxid and tack it onto each blast row
    taxids = {r["taxid"] for r in blast if r["taxid"]}
    cache_path = args.outdir / "ncbi_taxonomy_cache.tsv"
    taxonomy = build_taxonomy_cache(taxids, cache_path, args.offline)

    for row in blast:
        tax = taxonomy.get(row["taxid"], blank_tax(row["taxid"]))
        row["taxonomy_class"] = tax["taxonomy_class"]
        row["scientific_name"] = tax["scientific_name"]
        row["genus"] = tax["genus"]
        row["species"] = tax["species"]
        row["family"] = tax["family"]
        row["order"] = tax["order"]
        row["phylum"] = tax["phylum"]

    bacterial = [r for r in blast if r["taxonomy_class"] == "bacterium"]
    viral = [r for r in blast if r["taxonomy_class"] == "virus"]

    print(f"Taxonomy-verified bacterial rows: {len(bacterial)}")
    print(f"Taxonomy-verified viral rows: {len(viral)}")

    by_query = defaultdict(list)
    for row in bacterial:
        by_query[row["query_id"]].append(row)

    # closest bacterial hit for each deduped query
    rep_summary = {}
    for _, rep in dedup_records:
        # leftover loop, doesnt do anything
        pass
    for rep_header, _ in dedup_records:
        rep_summary[rep_header] = best_bacterial_summary(by_query.get(rep_header, []))

    # now expand back out to one row per real trna
    master = []

    for meta in biological_metadata:
        original_query_id = meta["query_id"]
        rep = original_to_rep.get(original_query_id, "")

        if not rep:
            # skip metadata rows that arent in all_trnas.fasta
            continue

        summary = rep_summary.get(rep, best_bacterial_summary([]))

        master.append({
            "phage": meta.get("phage", ""),
            "phage_accession": meta.get("contig", ""),
            "trna_number": trna_num(meta.get("trna_number", "")),
            "aa": meta.get("aa", ""),
            "anticodon": meta.get("anticodon", ""),
            "aatrna": f"{meta.get('aa', '')}-{meta.get('anticodon', '')}",
            "trna_start": meta.get("start", ""),
            "trna_end": meta.get("end", ""),
            "trna_strand": meta.get("strand", ""),
            "trnascan_score": meta.get("score", ""),
            "original_query_id": original_query_id,
            "representative_query_id": rep,
            "representative_named_cog_phages": (
                "TRUE" if is_composite(rep.split("|")[0]) else "FALSE"
            ),
            **summary,
        })

    master_fields = [
        "phage",
        "phage_accession",
        "trna_number",
        "aa",
        "anticodon",
        "aatrna",
        "trna_start",
        "trna_end",
        "trna_strand",
        "trnascan_score",
        "original_query_id",
        "representative_query_id",
        "representative_named_cog_phages",
        "closest_hit_status",
        "best_bacterial_accession",
        "best_bacterial_taxid",
        "best_bacterial_name",
        "best_bacterial_genus",
        "best_bacterial_species",
        "best_bacterial_family",
        "best_bacterial_order",
        "best_bacterial_phylum",
        "best_percent_identity",
        "best_query_coverage",
        "best_alignment_length",
        "best_evalue",
        "best_bit_score",
        "best_bacterial_sequence",
        "exact_best_tie_count",
        "exact_best_tied_accessions",
        "exact_best_tied_genera",
        "exact_best_tied_genus_count",
        "retrieved_bacterial_accession_count",
    ]

    write_tsv(
        args.outdir / "closest_bacterial_hit_per_trna.tsv",
        master,
        master_fields,
    )

    # save the COG phages rows that got dropped just so theres a record
    write_tsv(
        args.outdir / "excluded_cog_phages_metadata.tsv",
        composite_metadata,
        list(composite_metadata[0].keys()) if composite_metadata else [
            "phage", "contig", "trna_number", "aa", "anticodon", "query_id"
        ],
    )

    # --------------------------------------------------------------
    # per phage summary
    # concordance = fraction of trnas w/ a genus that match the most common genus
    # --------------------------------------------------------------

    by_phage = defaultdict(list)
    for row in master:
        by_phage[row["phage"]].append(row)

    phage_summary = []

    for phage in sorted(by_phage):
        rows = by_phage[phage]
        with_hit = [r for r in rows if r["closest_hit_status"] == "bacterial_hit_found"]
        no_hit = [r for r in rows if r["closest_hit_status"] != "bacterial_hit_found"]

        genus_rows = [
            r for r in with_hit
            if r["best_bacterial_genus"]
        ]

        counts = Counter(r["best_bacterial_genus"] for r in genus_rows)
        if counts:
            max_n = max(counts.values())
            winners = sorted([g for g, n in counts.items() if n == max_n])
            dominant = "; ".join(winners)
            concordance = max_n / len(genus_rows)
        else:
            dominant = ""
            max_n = 0
            concordance = math.nan

        phage_summary.append({
            "phage": phage,
            "phage_accession": rows[0]["phage_accession"],
            "total_trnas": len(rows),
            "trnas_with_bacterial_hit": len(with_hit),
            "trnas_without_bacterial_hit": len(no_hit),
            "trnas_with_genus_assignment": len(genus_rows),
            "distinct_closest_bacterial_genera": len(counts),
            "dominant_closest_bacterial_genus": dominant,
            "trnas_matching_dominant_genus": max_n,
            "within_phage_genus_concordance": (
                "" if math.isnan(concordance) else f"{concordance:.4f}"
            ),
        })

    phage_fields = [
        "phage",
        "phage_accession",
        "total_trnas",
        "trnas_with_bacterial_hit",
        "trnas_without_bacterial_hit",
        "trnas_with_genus_assignment",
        "distinct_closest_bacterial_genera",
        "dominant_closest_bacterial_genus",
        "trnas_matching_dominant_genus",
        "within_phage_genus_concordance",
    ]

    write_tsv(
        args.outdir / "phage_origin_summary.tsv",
        phage_summary,
        phage_fields,
    )

    # per trna type summary (same idea but across phages)

    by_aatrna = defaultdict(list)
    for row in master:
        by_aatrna[row["aatrna"]].append(row)

    aatrna_summary = []

    for aatrna in sorted(by_aatrna):
        rows = by_aatrna[aatrna]
        with_hit = [r for r in rows if r["closest_hit_status"] == "bacterial_hit_found"]
        genus_rows = [r for r in with_hit if r["best_bacterial_genus"]]

        counts = Counter(r["best_bacterial_genus"] for r in genus_rows)
        if counts:
            max_n = max(counts.values())
            winners = sorted([g for g, n in counts.items() if n == max_n])
            dominant = "; ".join(winners)
            concordance = max_n / len(genus_rows)
        else:
            dominant = ""
            max_n = 0
            concordance = math.nan

        aatrna_summary.append({
            "aatrna": aatrna,
            "aa": rows[0]["aa"],
            "anticodon": rows[0]["anticodon"],
            "total_occurrences": len(rows),
            "phages_carrying": len({r["phage"] for r in rows}),
            "occurrences_with_bacterial_hit": len(with_hit),
            "occurrences_with_genus_assignment": len(genus_rows),
            "distinct_closest_bacterial_genera": len(counts),
            "dominant_closest_bacterial_genus": dominant,
            "occurrences_matching_dominant_genus": max_n,
            "across_phage_genus_concordance": (
                "" if math.isnan(concordance) else f"{concordance:.4f}"
            ),
        })

    aatrna_fields = [
        "aatrna",
        "aa",
        "anticodon",
        "total_occurrences",
        "phages_carrying",
        "occurrences_with_bacterial_hit",
        "occurrences_with_genus_assignment",
        "distinct_closest_bacterial_genera",
        "dominant_closest_bacterial_genus",
        "occurrences_matching_dominant_genus",
        "across_phage_genus_concordance",
    ]

    write_tsv(
        args.outdir / "aatrna_origin_summary.tsv",
        aatrna_summary,
        aatrna_fields,
    )

    # --------------------------------------------------------------
    # phage x trna type matrix for the heatmap
    # cells are the genus name(s), or a flag if hit w/ no genus / no hit
    # --------------------------------------------------------------

    aatrnas = sorted({r["aatrna"] for r in master})
    matrix = []

    for phage in sorted(by_phage):
        out = {"phage": phage}
        for aatrna in aatrnas:
            relevant = [r for r in by_phage[phage] if r["aatrna"] == aatrna]

            if not relevant:
                out[aatrna] = ""
                continue

            genera = sorted({
                r["best_bacterial_genus"]
                for r in relevant
                if r["best_bacterial_genus"]
            })

            if genera:
                out[aatrna] = "; ".join(genera)
            elif any(r["closest_hit_status"] == "bacterial_hit_found" for r in relevant):
                out[aatrna] = "BACTERIAL_HIT_NO_GENUS"
            else:
                out[aatrna] = "NO_BACTERIAL_HIT_RETRIEVED"

        matrix.append(out)

    write_tsv(
        args.outdir / "phage_by_aatrna_closest_genus.tsv",
        matrix,
        ["phage"] + aatrnas,
    )

    # summary txt

    found = sum(r["closest_hit_status"] == "bacterial_hit_found" for r in master)
    no_hit = len(master) - found
    tied_multi_genus = sum(r["exact_best_tied_genus_count"] > 1 for r in master)

    summary_lines = [
        "closest bacterial hit",
        "",
        f"blast rows: {len(blast)}",
        f"bacterial rows (ncbi taxonomy): {len(bacterial)}",
        f"viral rows: {len(viral)}",
        "",
        f"tRNAs in all_trnas.fasta: {len(all_records)}",
        f"deduped queries: {len(dedup_records)}",
        f"metadata rows: {len(metadata)}",
        f"COG phages rows dropped: {len(composite_metadata)}",
        f"tRNAs used: {len(master)}",
        f"phages: {len(by_phage)}",
        "",
        f"w/ a bacterial hit: {found}",
        f"no bacterial hit: {no_hit}",
        f"best hits tied across >1 genus: {tied_multi_genus}",
        "",
        "no identity/coverage cutoff",
        "ranking: bit score > query coverage > % identity > evalue > alignment length > accession",
        "best_bacterial_* = the closest hit, exact_best_tied_* = other hits tied w/ it",
    ]

    (args.outdir / "summary.txt").write_text("\n".join(summary_lines) + "\n")

    print()
    print("\n".join(summary_lines))
    print(f"\nOutputs written to: {args.outdir}")


if __name__ == "__main__":
    main()
