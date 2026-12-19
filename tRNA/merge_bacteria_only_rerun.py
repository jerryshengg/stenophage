#!/usr/bin/env python3
"""
merge_bacteria_only_rerun.py

takes the bacteria only blast rerun (from prepare_bacteria_only_rerun.py) and merges it back into
the closest hit table, then remakes all the summary tables + figures

the rerun table is the 12 column blast tabular format:
qseqid saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore

even w/ the bacteria filter on, the hit table still had some phage hits in it (self hits etc),
so it doesnt just trust that everything is bacterial. what it does:
  1. read the 12 col table
  2. look up each accession in nuccore to get the taxid (the hit table doesnt have it)
  3. look up the taxid in ncbi taxonomy
  4. only keep stuff thats actually in Bacteria
  5. pick the closest bacterial hit per query
  6. merge into the existing 455 trna table
  7. redo the phage + trna type summaries, matrix, and figures

no identity/coverage cutoff, closest = bit score > coverage > identity > evalue > length > accession
COG phages shouldnt be in the master table anymore and it doesnt get added back

defaults:
  existing table: trna_closest_bacterial/closest_bacterial_hit_per_trna.tsv
  rerun table: looks for bacteria_only_hit_table or hit_table (.tsv/.txt/.csv) in bacteria_only_rerun/
  dedup fasta: all_trnas_dedup.fasta
  output: trna_final/ (main one is trna_final/closest_bacterial_hit_per_trna.tsv)

needs internet the first time for the ncbi lookups, after that its all cached
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

try:
    import pandas as pd
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit(
        "This script needs pandas and matplotlib.\n"
        "Install once with:\n"
        "  python3 -m pip install pandas matplotlib"
    )


# ---- ncbi settings ----

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

ACCESSION_BATCH = 30
TAXID_BATCH = 100
RETRIES = 4

RERUN_CANDIDATES = [
    Path("bacteria_only_rerun/bacteria_only_hit_table.tsv"),
    Path("bacteria_only_rerun/bacteria_only_hit_table.txt"),
    Path("bacteria_only_rerun/bacteria_only_hit_table.csv"),
    Path("bacteria_only_rerun/hit_table.tsv"),
    Path("bacteria_only_rerun/hit_table.txt"),
    Path("bacteria_only_rerun/hit_table.csv"),
]


# ---- general helpers ----

def as_float(value, default=math.nan):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def as_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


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


def read_fasta(path: Path):
    records = []
    header = None
    parts = []

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts).upper()))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(re.sub(r"\s+", "", line))

    if header is not None:
        records.append((header, "".join(parts).upper()))

    return records


def get_json(url, params):
    params = dict(params)

    email = os.environ.get("NCBI_EMAIL", "").strip()
    api_key = os.environ.get("NCBI_API_KEY", "").strip()

    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    params["tool"] = "stenophage_trna_merge"

    full_url = url + "?" + urllib.parse.urlencode(params)

    last_error = None

    for attempt in range(RETRIES):
        try:
            request = urllib.request.Request(
                full_url,
                headers={"User-Agent": "Stenophage-tRNA-analysis/1.0"},
            )
            with urllib.request.urlopen(request, timeout=60) as response:
                return json.loads(response.read().decode("utf-8"))
        except Exception as exc:
            last_error = exc
            wait = 2 ** attempt
            print(
                f"NCBI request failed "
                f"(attempt {attempt + 1}/{RETRIES}); "
                f"retrying in {wait}s: {exc}"
            )
            time.sleep(wait)

    raise RuntimeError(f"NCBI request failed: {last_error}")


def post_bytes(url, params):
    params = dict(params)

    email = os.environ.get("NCBI_EMAIL", "").strip()
    api_key = os.environ.get("NCBI_API_KEY", "").strip()

    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key

    params["tool"] = "stenophage_trna_merge"

    data = urllib.parse.urlencode(params).encode("utf-8")

    last_error = None

    for attempt in range(RETRIES):
        try:
            request = urllib.request.Request(
                url,
                data=data,
                headers={"User-Agent": "Stenophage-tRNA-analysis/1.0"},
                method="POST",
            )
            with urllib.request.urlopen(request, timeout=60) as response:
                return response.read()
        except Exception as exc:
            last_error = exc
            wait = 2 ** attempt
            print(
                f"NCBI request failed "
                f"(attempt {attempt + 1}/{RETRIES}); "
                f"retrying in {wait}s: {exc}"
            )
            time.sleep(wait)

    raise RuntimeError(f"NCBI request failed: {last_error}")


# ---- reading the rerun 12 col blast table ----

BLAST12 = [
    "query_id",
    "subject_accession",
    "percent_identity",
    "alignment_length",
    "mismatches",
    "gap_opens",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bit_score",
]


def find_rerun_file(explicit: Path | None):
    if explicit is not None:
        if not explicit.is_file():
            raise SystemExit(f"Rerun table not found: {explicit}")
        return explicit

    found = [p for p in RERUN_CANDIDATES if p.is_file()]

    if not found:
        raise SystemExit(
            "Could not find the bacteria-only rerun hit table.\n"
            "Save it inside bacteria_only_rerun/ as one of:\n  "
            + "\n  ".join(str(x) for x in RERUN_CANDIDATES)
            + "\n\nOr pass it explicitly:\n"
            "  python3 merge_bacteria_only_rerun.py --rerun YOUR_FILE"
        )

    return found[0]


def detect_delimiter(path: Path):
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if "\t" in line:
                return "\t"
            if "," in line:
                return ","
            return None
    return None


def parse_rerun(path: Path, query_lengths):
    delimiter = detect_delimiter(path)
    rows = []

    with path.open(newline="") as handle:
        if delimiter is None:
            raw_rows = [
                re.split(r"\s+", line.strip())
                for line in handle
                if line.strip() and not line.startswith("#")
            ]
        else:
            raw_rows = [
                row
                for row in csv.reader(handle, delimiter=delimiter)
                if row and any(str(x).strip() for x in row)
                and not str(row[0]).startswith("#")
            ]

    if not raw_rows:
        raise SystemExit(f"No BLAST rows found in {path}")

    # check if theres a header row (depends how it got downloaded)
    first = [str(x).strip() for x in raw_rows[0]]
    first_lower = [x.lower() for x in first]

    header_tokens = {
        "qseqid", "query", "query_id", "query id",
        "saccver", "subject_accession", "subject acc.ver",
        "pident", "% identity",
    }

    has_header = any(x in header_tokens for x in first_lower)

    if has_header:
        header = first
        data_rows = raw_rows[1:]

        # ncbi uses different column names depending on where you download from, map them all to the same names
        aliases = {
            "query_id": {"qseqid", "query", "query_id", "query id"},
            "subject_accession": {
                "saccver", "subject_accession", "subject acc.ver",
                "subject accession"
            },
            "percent_identity": {"pident", "% identity", "percent_identity"},
            "alignment_length": {
                "length", "alignment length", "alignment_length"
            },
            "mismatches": {"mismatch", "mismatches"},
            "gap_opens": {"gapopen", "gap opens", "gap_opens"},
            "qstart": {"qstart", "q. start", "query start"},
            "qend": {"qend", "q. end", "query end"},
            "sstart": {"sstart", "s. start", "subject start"},
            "send": {"send", "s. end", "subject end"},
            "evalue": {"evalue", "e value", "e-value"},
            "bit_score": {"bitscore", "bit score", "bit_score"},
        }

        index = {}
        for target, names in aliases.items():
            for i, value in enumerate(first_lower):
                if value in names:
                    index[target] = i
                    break

        missing = [x for x in BLAST12 if x not in index]
        if missing:
            raise SystemExit(
                "BLAST table header is missing fields needed for merging:\n  "
                + "\n  ".join(missing)
            )

        for raw in data_rows:
            if len(raw) < len(header):
                continue
            item = {
                target: str(raw[idx]).strip()
                for target, idx in index.items()
            }
            rows.append(item)

    else:
        data_rows = raw_rows

        for raw in data_rows:
            if len(raw) < 12:
                continue

            item = {
                name: str(value).strip()
                for name, value in zip(BLAST12, raw[:12])
            }
            rows.append(item)

    normalized = []

    for row in rows:
        query = row["query_id"].strip()
        qlen = query_lengths.get(query)

        qstart = as_int(row["qstart"])
        qend = as_int(row["qend"])

        if qlen:
            covered_query_bases = abs(qend - qstart) + 1
            qcov = 100.0 * covered_query_bases / qlen
            qcov = min(qcov, 100.0)
        else:
            qcov = math.nan

        normalized.append({
            "query_id": query,
            "subject_accession": row["subject_accession"].strip(),
            "percent_identity": as_float(row["percent_identity"], 0.0),
            "alignment_length": as_int(row["alignment_length"]),
            "mismatches": as_int(row["mismatches"]),
            "gap_opens": as_int(row["gap_opens"]),
            "qstart": qstart,
            "qend": qend,
            "sstart": as_int(row["sstart"]),
            "send": as_int(row["send"]),
            "evalue": as_float(row["evalue"], math.inf),
            "bit_score": as_float(row["bit_score"], 0.0),
            "query_length": qlen if qlen else "",
            "query_coverage": qcov,
        })

    if not normalized:
        raise SystemExit(
            f"I could not parse any 12-column BLAST rows from {path}"
        )

    return normalized


# ---- accession -> taxid (nuccore) ----

ACCESSION_CACHE_FIELDS = [
    "subject_accession",
    "taxid",
    "ncbi_title",
]


def load_accession_cache(path):
    cache = {}
    if not path.is_file():
        return cache

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            acc = str(row.get("subject_accession", "")).strip()
            if acc:
                cache[acc] = {
                    "subject_accession": acc,
                    "taxid": str(row.get("taxid", "")).strip(),
                    "ncbi_title": str(row.get("ncbi_title", "")).strip(),
                }

    return cache


def save_accession_cache(path, cache):
    write_tsv(
        path,
        [cache[k] for k in sorted(cache)],
        ACCESSION_CACHE_FIELDS,
    )


def accession_base(accession):
    return accession.split(".")[0]


def lookup_accession_batch(accessions):
    """
    esearch a batch of accessions (OR'd together) in nuccore, then esummary to get the taxid for each
    """
    term = " OR ".join(
        f'"{acc}"[Accession]'
        for acc in accessions
    )

    search = get_json(
        ESEARCH,
        {
            "db": "nuccore",
            "term": term,
            "retmax": max(100, len(accessions) * 3),
            "retmode": "json",
        },
    )

    ids = search.get("esearchresult", {}).get("idlist", [])

    if not ids:
        return {}

    summary = get_json(
        ESUMMARY,
        {
            "db": "nuccore",
            "id": ",".join(ids),
            "retmode": "json",
        },
    )

    result = {}
    payload = summary.get("result", {})

    for uid in payload.get("uids", []):
        doc = payload.get(str(uid), {})
        acc = str(
            doc.get("accessionversion")
            or doc.get("caption")
            or ""
        ).strip()
        taxid = str(doc.get("taxid") or "").strip()
        title = str(doc.get("title") or "").strip()

        if acc:
            result[acc] = {
                "subject_accession": acc,
                "taxid": taxid,
                "ncbi_title": title,
            }

    # match back to what we asked for, if the version number is different (.1 vs .2) still match on the base accession
    matched = {}

    for requested in accessions:
        if requested in result:
            matched[requested] = {
                **result[requested],
                "subject_accession": requested,
            }
            continue

        req_base = accession_base(requested)
        candidates = [
            value
            for returned, value in result.items()
            if accession_base(returned) == req_base
        ]

        if candidates:
            matched[requested] = {
                **candidates[0],
                "subject_accession": requested,
            }

    return matched


def ensure_accession_taxids(accessions, cache_path, offline=False):
    cache = load_accession_cache(cache_path)

    wanted = {x for x in accessions if x}
    missing = sorted(wanted - set(cache))

    print(f"Unique rerun subject accessions: {len(wanted)}")
    print(f"Accession TaxIDs already cached: {len(wanted & set(cache))}")
    print(f"Accession TaxIDs needing lookup: {len(missing)}")

    if offline and missing:
        raise SystemExit(
            "--offline was requested, but some rerun accessions are not "
            "present in accession_taxid_cache.tsv."
        )

    for start in range(0, len(missing), ACCESSION_BATCH):
        batch = missing[start:start + ACCESSION_BATCH]
        print(
            f"Looking up Nuccore accessions "
            f"{start + 1}-{start + len(batch)} of {len(missing)}..."
        )

        found = lookup_accession_batch(batch)

        for acc in batch:
            cache[acc] = found.get(
                acc,
                {
                    "subject_accession": acc,
                    "taxid": "",
                    "ncbi_title": "",
                },
            )

        save_accession_cache(cache_path, cache)

        if not os.environ.get("NCBI_API_KEY"):
            time.sleep(0.4)

    return cache


# ---- taxid -> lineage ----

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


def classify_tax(rec):
    lineage = {
        x.strip().lower()
        for x in (rec.get("lineage") or "").split(";")
        if x.strip()
    }
    superkingdom = (rec.get("superkingdom") or "").lower()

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


def load_tax_cache(path):
    cache = {}
    if not path.is_file():
        return cache

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            taxid = str(row.get("taxid", "")).strip()
            if taxid:
                cache[taxid] = {
                    field: row.get(field, "")
                    for field in TAX_FIELDS
                }

    return cache


def save_tax_cache(path, cache):
    rows = [
        cache[k]
        for k in sorted(
            cache,
            key=lambda z: int(z) if z.isdigit() else z,
        )
    ]
    write_tsv(path, rows, TAX_FIELDS)


def parse_tax_xml(data):
    root = ET.fromstring(data)
    result = {}

    for taxon in root.findall("./Taxon"):
        taxid = (taxon.findtext("TaxId") or "").strip()

        if not taxid:
            continue

        rec = blank_tax(taxid)
        rec["scientific_name"] = (
            taxon.findtext("ScientificName") or ""
        ).strip()
        rec["rank"] = (taxon.findtext("Rank") or "").strip()

        lineage_names = []
        lineage_ex = taxon.find("LineageEx")

        if lineage_ex is not None:
            for anc in lineage_ex.findall("./Taxon"):
                name = (
                    anc.findtext("ScientificName") or ""
                ).strip()
                rank = (
                    anc.findtext("Rank") or ""
                ).strip().lower()

                if name:
                    lineage_names.append(name)

                if rank in {
                    "superkingdom",
                    "phylum",
                    "class",
                    "order",
                    "family",
                    "genus",
                    "species",
                }:
                    rec[rank] = name

        current_name = rec["scientific_name"]
        current_rank = rec["rank"].lower()

        if current_name:
            lineage_names.append(current_name)

        if current_rank in {
            "superkingdom",
            "phylum",
            "class",
            "order",
            "family",
            "genus",
            "species",
        }:
            rec[current_rank] = current_name

        rec["lineage"] = "; ".join(lineage_names)
        rec["taxonomy_class"] = classify_tax(rec)
        result[taxid] = rec

    return result


def fetch_tax_batch(taxids):
    return parse_tax_xml(
        post_bytes(
            EFETCH,
            {
                "db": "taxonomy",
                "id": ",".join(taxids),
                "retmode": "xml",
            },
        )
    )


def ensure_taxonomy(taxids, output_cache, offline=False):
    cache = {}

    # reuse taxonomy caches from the earlier runs so it doesnt redo everything
    for candidate in [
        Path("trna_closest_bacterial/ncbi_taxonomy_cache.tsv"),
        Path("trna_origin_rebuilt/ncbi_taxonomy_cache.tsv"),
        output_cache,
    ]:
        if candidate.is_file():
            cache.update(load_tax_cache(candidate))

    wanted = {
        str(x).strip()
        for x in taxids
        if str(x).strip()
    }
    missing = sorted(
        wanted - set(cache),
        key=lambda z: int(z) if z.isdigit() else z,
    )

    print(f"Unique TaxIDs from rerun: {len(wanted)}")
    print(f"TaxIDs already cached: {len(wanted & set(cache))}")
    print(f"TaxIDs needing taxonomy lookup: {len(missing)}")

    if offline and missing:
        raise SystemExit(
            "--offline was requested, but some TaxIDs are not cached."
        )

    for start in range(0, len(missing), TAXID_BATCH):
        batch = missing[start:start + TAXID_BATCH]
        print(
            f"Fetching taxonomy "
            f"{start + 1}-{start + len(batch)} of {len(missing)}..."
        )

        found = fetch_tax_batch(batch)

        for taxid in batch:
            cache[taxid] = found.get(taxid, blank_tax(taxid))

        save_tax_cache(output_cache, cache)

        if not os.environ.get("NCBI_API_KEY"):
            time.sleep(0.4)

    save_tax_cache(output_cache, cache)
    return cache


# ---- picking the closest hit ----

def hit_rank(row):
    return (
        -row["bit_score"],
        -row["query_coverage"],
        -row["percent_identity"],
        row["evalue"],
        -row["alignment_length"],
        row["subject_accession"],
    )


def best_per_accession(rows):
    best = {}

    for row in sorted(rows, key=hit_rank):
        acc = row["subject_accession"]
        if acc and acc not in best:
            best[acc] = row

    return list(best.values())


def summarize_best_bacterial(rows):
    rows = sorted(best_per_accession(rows), key=hit_rank)

    if not rows:
        return None

    best = rows[0]

    # keep track of ties (same bit score + coverage) so they dont just get hidden
    tied = [
        row
        for row in rows
        if abs(row["bit_score"] - best["bit_score"]) <= 0.01
        and abs(row["query_coverage"] - best["query_coverage"]) <= 0.01
    ]

    tied_acc = sorted(
        {r["subject_accession"] for r in tied}
    )
    tied_genera = sorted(
        {r["genus"] for r in tied if r["genus"]}
    )

    return {
        "best_bacterial_accession": best["subject_accession"],
        "best_bacterial_taxid": best["taxid"],
        "best_bacterial_name": best["scientific_name"],
        "best_bacterial_genus": best["genus"],
        "best_bacterial_species": best["species"],
        "best_bacterial_family": best["family"],
        "best_bacterial_order": best["order"],
        "best_bacterial_phylum": best["phylum"],
        "best_percent_identity": f"{best['percent_identity']:.3f}",
        "best_query_coverage": f"{best['query_coverage']:.2f}",
        "best_alignment_length": best["alignment_length"],
        "best_evalue": best["evalue"],
        "best_bit_score": best["bit_score"],
        "exact_best_tie_count": len(tied_acc),
        "exact_best_tied_accessions": "; ".join(tied_acc),
        "exact_best_tied_genera": "; ".join(tied_genera),
        "exact_best_tied_genus_count": len(tied_genera),
        "retrieved_bacterial_accession_count": len(rows),
    }


# ---- summary tables ----

def regenerate_summaries(master, outdir):
    by_phage = defaultdict(list)

    for row in master:
        by_phage[row["phage"]].append(row)

    phage_rows = []

    for phage in sorted(by_phage):
        rows = by_phage[phage]

        with_hit = [
            row for row in rows
            if row["closest_hit_status"] == "bacterial_hit_found"
        ]

        genus_rows = [
            row for row in with_hit
            if str(row.get("best_bacterial_genus", "")).strip()
        ]

        counts = Counter(
            row["best_bacterial_genus"]
            for row in genus_rows
        )

        if counts:
            max_n = max(counts.values())
            winners = sorted(
                genus for genus, count in counts.items()
                if count == max_n
            )
            dominant = "; ".join(winners)
            concordance = max_n / len(genus_rows)
        else:
            max_n = 0
            dominant = ""
            concordance = math.nan

        phage_rows.append({
            "phage": phage,
            "phage_accession": rows[0].get("phage_accession", ""),
            "total_trnas": len(rows),
            "trnas_with_bacterial_hit": len(with_hit),
            "trnas_without_bacterial_hit": len(rows) - len(with_hit),
            "trnas_with_genus_assignment": len(genus_rows),
            "distinct_closest_bacterial_genera": len(counts),
            "dominant_closest_bacterial_genus": dominant,
            "trnas_matching_dominant_genus": max_n,
            "within_phage_genus_concordance": (
                "" if math.isnan(concordance)
                else f"{concordance:.4f}"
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
        outdir / "phage_origin_summary.tsv",
        phage_rows,
        phage_fields,
    )

    by_aatrna = defaultdict(list)

    for row in master:
        by_aatrna[row["aatrna"]].append(row)

    aatrna_rows = []

    for aatrna in sorted(by_aatrna):
        rows = by_aatrna[aatrna]

        with_hit = [
            row for row in rows
            if row["closest_hit_status"] == "bacterial_hit_found"
        ]

        genus_rows = [
            row for row in with_hit
            if str(row.get("best_bacterial_genus", "")).strip()
        ]

        counts = Counter(
            row["best_bacterial_genus"]
            for row in genus_rows
        )

        if counts:
            max_n = max(counts.values())
            winners = sorted(
                genus for genus, count in counts.items()
                if count == max_n
            )
            dominant = "; ".join(winners)
            concordance = max_n / len(genus_rows)
        else:
            max_n = 0
            dominant = ""
            concordance = math.nan

        aatrna_rows.append({
            "aatrna": aatrna,
            "aa": rows[0].get("aa", ""),
            "anticodon": rows[0].get("anticodon", ""),
            "total_occurrences": len(rows),
            "phages_carrying": len({r["phage"] for r in rows}),
            "occurrences_with_bacterial_hit": len(with_hit),
            "occurrences_with_genus_assignment": len(genus_rows),
            "distinct_closest_bacterial_genera": len(counts),
            "dominant_closest_bacterial_genus": dominant,
            "occurrences_matching_dominant_genus": max_n,
            "across_phage_genus_concordance": (
                "" if math.isnan(concordance)
                else f"{concordance:.4f}"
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
        outdir / "aatrna_origin_summary.tsv",
        aatrna_rows,
        aatrna_fields,
    )

    # phage x trna type matrix
    aatrnas = sorted({row["aatrna"] for row in master})
    matrix = []

    for phage in sorted(by_phage):
        out = {"phage": phage}

        for aatrna in aatrnas:
            relevant = [
                row for row in by_phage[phage]
                if row["aatrna"] == aatrna
            ]

            if not relevant:
                out[aatrna] = ""
                continue

            genera = sorted({
                str(row.get("best_bacterial_genus", "")).strip()
                for row in relevant
                if str(row.get("best_bacterial_genus", "")).strip()
            })

            if genera:
                out[aatrna] = "; ".join(genera)
            elif any(
                row["closest_hit_status"] == "bacterial_hit_found"
                for row in relevant
            ):
                out[aatrna] = "BACTERIAL_HIT_NO_GENUS"
            else:
                out[aatrna] = "NO_BACTERIAL_HIT_RETRIEVED"

        matrix.append(out)

    write_tsv(
        outdir / "phage_by_aatrna_closest_genus.tsv",
        matrix,
        ["phage"] + aatrnas,
    )

    return phage_rows, aatrna_rows


# ---- figures ----

def save_fig(fig, base):
    fig.savefig(
        str(base) + ".png",
        dpi=300,
        bbox_inches="tight",
    )
    fig.savefig(
        str(base) + ".pdf",
        bbox_inches="tight",
    )
    plt.close(fig)


def create_visuals(master, phage_rows, aatrna_rows, outdir):
    visual_dir = outdir / "visuals"
    visual_dir.mkdir(parents=True, exist_ok=True)

    df = pd.DataFrame(master)
    phage_df = pd.DataFrame(phage_rows)
    aa_df = pd.DataFrame(aatrna_rows)

    # plot 1: phage x trna type grid
    cells = []

    for (phage, aatrna), group in df.groupby(
        ["phage", "aatrna"],
        sort=False,
    ):
        genera = sorted({
            str(x).strip()
            for x in group["best_bacterial_genus"].fillna("")
            if str(x).strip()
        })

        if genera:
            label = "; ".join(genera)
            status = "genus"
        else:
            label = "No bacterial hit"
            status = "none"

        cells.append({
            "phage": phage,
            "aatrna": aatrna,
            "label": label,
            "status": status,
        })

    cells = pd.DataFrame(cells)

    top_genera = (
        cells.loc[cells["status"] == "genus", "label"]
        .value_counts()
        .head(10)
        .index.tolist()
    )

    def display_label(row):
        if row["status"] == "none":
            return "No bacterial hit"
        if row["label"] in top_genera:
            return row["label"]
        return "Other bacterial genus"

    cells["display_label"] = cells.apply(
        display_label,
        axis=1,
    )

    phage_order = (
        phage_df.assign(
            n=pd.to_numeric(
                phage_df["total_trnas"],
                errors="coerce",
            )
        )
        .sort_values(["n", "phage"], ascending=[False, True])
        ["phage"]
        .tolist()
    )

    aatrna_order = (
        cells.groupby("aatrna")["phage"]
        .nunique()
        .sort_values(ascending=False)
        .index.tolist()
    )

    xmap = {x: i for i, x in enumerate(aatrna_order)}
    ymap = {y: i for i, y in enumerate(phage_order)}

    fig, ax = plt.subplots(
        figsize=(
            max(13, len(aatrna_order) * 0.42 + 5),
            max(9, len(phage_order) * 0.28 + 3),
        )
    )

    categories = [
        x for x in top_genera
        if x in set(cells["display_label"])
    ]

    if "Other bacterial genus" in set(cells["display_label"]):
        categories.append("Other bacterial genus")

    for category in categories:
        sub = cells[cells["display_label"] == category]
        ax.scatter(
            [xmap[x] for x in sub["aatrna"]],
            [ymap[y] for y in sub["phage"]],
            marker="s",
            s=72,
            label=category,
        )

    missing = cells[cells["display_label"] == "No bacterial hit"]
    if not missing.empty:
        ax.scatter(
            [xmap[x] for x in missing["aatrna"]],
            [ymap[y] for y in missing["phage"]],
            marker="x",
            s=45,
            label="No bacterial hit retrieved",
        )

    ax.set_xticks(range(len(aatrna_order)))
    ax.set_xticklabels(
        aatrna_order,
        rotation=60,
        ha="right",
        fontsize=8,
    )
    ax.set_yticks(range(len(phage_order)))
    ax.set_yticklabels(phage_order, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("AA-tRNA identity")
    ax.set_ylabel("Phage")
    ax.set_title(
        "Closest bacterial genus associated with each phage tRNA"
    )
    ax.grid(alpha=0.12)
    ax.legend(
        title="Closest bacterial genus",
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        frameon=False,
        fontsize=8,
    )

    save_fig(
        fig,
        visual_dir / "01_phage_by_aatrna_closest_genus",
    )

    # plot 2: within phage genus concordance
    p = phage_df.copy()
    p["concordance"] = pd.to_numeric(
        p["within_phage_genus_concordance"],
        errors="coerce",
    )
    p["n"] = pd.to_numeric(
        p["trnas_with_genus_assignment"],
        errors="coerce",
    )

    p = p[
        p["concordance"].notna()
        & (p["n"] >= 2)
    ].copy()

    if not p.empty:
        p["percent"] = p["concordance"] * 100
        p = p.sort_values("percent")

        fig, ax = plt.subplots(
            figsize=(10, max(7, len(p) * 0.28 + 2))
        )

        labels = [
            f"{phage} (n={int(n)})"
            for phage, n in zip(p["phage"], p["n"])
        ]

        ax.barh(labels, p["percent"])
        ax.set_xlim(0, 100)
        ax.set_xlabel(
            "tRNAs matching the phage's dominant closest bacterial genus (%)"
        )
        ax.set_ylabel("Phage")
        ax.set_title(
            "Within-phage consistency of closest bacterial genus"
        )
        ax.grid(axis="x", alpha=0.18)

        save_fig(
            fig,
            visual_dir / "02_within_phage_genus_concordance",
        )

    # plot 3: trna type concordance across phages
    a = aa_df.copy()
    a["concordance"] = pd.to_numeric(
        a["across_phage_genus_concordance"],
        errors="coerce",
    )
    a["nphages"] = pd.to_numeric(
        a["phages_carrying"],
        errors="coerce",
    )
    a["nresolved"] = pd.to_numeric(
        a["occurrences_with_genus_assignment"],
        errors="coerce",
    )

    a = a[
        a["concordance"].notna()
        & (a["nphages"] >= 2)
        & (a["nresolved"] >= 2)
    ].copy()

    if not a.empty:
        a["percent"] = a["concordance"] * 100
        a = a.sort_values("percent")

        fig, ax = plt.subplots(
            figsize=(10, max(7, len(a) * 0.30 + 2))
        )

        labels = [
            f"{name} ({int(n)} phages)"
            for name, n in zip(a["aatrna"], a["nphages"])
        ]

        ax.barh(labels, a["percent"])
        ax.set_xlim(0, 100)
        ax.set_xlabel(
            "Occurrences matching the AA-tRNA's dominant closest genus (%)"
        )
        ax.set_ylabel("AA-tRNA")
        ax.set_title(
            "Across-phage consistency of closest bacterial genus"
        )
        ax.grid(axis="x", alpha=0.18)

        save_fig(
            fig,
            visual_dir / "03_aatrna_genus_concordance",
        )

    # plot 4: how good the closest matches are, 1 dot per unique seq
    quality = (
        df[df["closest_hit_status"] == "bacterial_hit_found"]
        .drop_duplicates("representative_query_id")
        .copy()
    )

    quality["identity"] = pd.to_numeric(
        quality["best_percent_identity"],
        errors="coerce",
    )
    quality["coverage"] = pd.to_numeric(
        quality["best_query_coverage"],
        errors="coerce",
    )

    quality = quality[
        quality["identity"].notna()
        & quality["coverage"].notna()
    ]

    if not quality.empty:
        fig, ax = plt.subplots(figsize=(8, 7))
        ax.scatter(
            quality["coverage"],
            quality["identity"],
            s=35,
            alpha=0.7,
        )
        ax.set_xlabel("Query coverage of closest bacterial hit (%)")
        ax.set_ylabel("Identity of closest bacterial hit (%)")
        ax.set_title(
            "Sequence similarity of closest bacterial tRNA homologs"
        )
        ax.grid(alpha=0.18)

        save_fig(
            fig,
            visual_dir / "04_closest_hit_identity_vs_coverage",
        )

    # plot 5: most common closest genera
    genus_counts = (
        df.loc[
            df["best_bacterial_genus"].fillna("").astype(str).str.strip() != "",
            "best_bacterial_genus",
        ]
        .value_counts()
        .head(15)
        .sort_values()
    )

    if not genus_counts.empty:
        fig, ax = plt.subplots(
            figsize=(9, max(6, len(genus_counts) * 0.42 + 2))
        )
        ax.barh(genus_counts.index, genus_counts.values)
        ax.set_xlabel("Number of real phage tRNA occurrences")
        ax.set_ylabel("Closest bacterial genus")
        ax.set_title(
            "Most common closest bacterial genera"
        )
        ax.grid(axis="x", alpha=0.18)

        save_fig(
            fig,
            visual_dir / "05_closest_bacterial_genus_counts",
        )


# ---- main ----

def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--rerun",
        type=Path,
        default=None,
        help="Path to the new 12-column BLAST hit table.",
    )
    parser.add_argument(
        "--existing",
        type=Path,
        default=Path(
            "trna_closest_bacterial/"
            "closest_bacterial_hit_per_trna.tsv"
        ),
    )
    parser.add_argument(
        "--dedup-fasta",
        type=Path,
        default=Path("all_trnas_dedup.fasta"),
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("trna_final"),
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Use only cached NCBI accession/TaxID/taxonomy lookups.",
    )

    args = parser.parse_args()

    rerun_path = find_rerun_file(args.rerun)

    if not args.existing.is_file():
        raise SystemExit(
            f"Existing closest-hit table not found: {args.existing}"
        )

    if not args.dedup_fasta.is_file():
        raise SystemExit(
            f"Deduplicated FASTA not found: {args.dedup_fasta}"
        )

    args.outdir.mkdir(parents=True, exist_ok=True)

    print(f"Rerun table: {rerun_path}")
    print(f"Existing closest-hit table: {args.existing}")

    # the 12 col table doesnt have coverage so need query lengths to calculate it
    fasta = read_fasta(args.dedup_fasta)
    query_lengths = {
        header: len(sequence)
        for header, sequence in fasta
    }

    rerun = parse_rerun(rerun_path, query_lengths)

    print(f"Parsed rerun BLAST rows: {len(rerun)}")
    print(
        f"Unique rerun queries: "
        f"{len({r['query_id'] for r in rerun})}"
    )

    # accession -> taxid

    accession_cache_path = (
        args.outdir / "accession_taxid_cache.tsv"
    )

    accession_cache = ensure_accession_taxids(
        {r["subject_accession"] for r in rerun},
        accession_cache_path,
        args.offline,
    )

    for row in rerun:
        acc_info = accession_cache.get(
            row["subject_accession"],
            {
                "taxid": "",
                "ncbi_title": "",
            },
        )
        row["taxid"] = acc_info.get("taxid", "")
        row["ncbi_title"] = acc_info.get("ncbi_title", "")

    # taxid -> taxonomy

    tax_cache_path = args.outdir / "ncbi_taxonomy_cache.tsv"

    taxonomy = ensure_taxonomy(
        {r["taxid"] for r in rerun if r["taxid"]},
        tax_cache_path,
        args.offline,
    )

    for row in rerun:
        tax = taxonomy.get(
            row["taxid"],
            blank_tax(row["taxid"]),
        )

        row["taxonomy_class"] = tax["taxonomy_class"]
        row["scientific_name"] = tax["scientific_name"]
        row["genus"] = tax["genus"]
        row["species"] = tax["species"]
        row["family"] = tax["family"]
        row["order"] = tax["order"]
        row["phylum"] = tax["phylum"]
        row["lineage"] = tax["lineage"]

    # save every rerun row w/ its taxonomy so i can check what got thrown out
    audit_fields = [
        "query_id",
        "subject_accession",
        "ncbi_title",
        "taxid",
        "taxonomy_class",
        "scientific_name",
        "genus",
        "species",
        "family",
        "order",
        "phylum",
        "percent_identity",
        "alignment_length",
        "query_length",
        "query_coverage",
        "evalue",
        "bit_score",
    ]

    write_tsv(
        args.outdir / "rerun_taxonomy_audit.tsv",
        rerun,
        audit_fields,
    )

    bacterial = [
        r for r in rerun
        if r["taxonomy_class"] == "bacterium"
    ]

    nonbacterial = [
        r for r in rerun
        if r["taxonomy_class"] != "bacterium"
    ]

    write_tsv(
        args.outdir / "rerun_bacterial_hits_only.tsv",
        bacterial,
        audit_fields,
    )

    write_tsv(
        args.outdir / "rerun_nonbacterial_hits_removed.tsv",
        nonbacterial,
        audit_fields,
    )

    print(
        f"Rerun rows verified as Bacteria: {len(bacterial)}"
    )
    print(
        f"Rerun rows removed as viral/other: {len(nonbacterial)}"
    )

    # best bacterial rerun hit per query

    by_query = defaultdict(list)

    for row in bacterial:
        by_query[row["query_id"]].append(row)

    rerun_best = {
        query: summarize_best_bacterial(rows)
        for query, rows in by_query.items()
    }

    # load the existing 455 row table and merge the rerun in

    with args.existing.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        existing_fields = list(reader.fieldnames or [])
        master = list(reader)

    required_existing = {
        "phage",
        "aa",
        "anticodon",
        "aatrna",
        "representative_query_id",
        "closest_hit_status",
    }

    missing = required_existing - set(existing_fields)

    if missing:
        raise SystemExit(
            "Existing closest-hit table missing columns: "
            + ", ".join(sorted(missing))
        )

    # columns that get overwritten w/ the rerun result
    update_fields = [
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
        "exact_best_tie_count",
        "exact_best_tied_accessions",
        "exact_best_tied_genera",
        "exact_best_tied_genus_count",
        "retrieved_bacterial_accession_count",
    ]

    for field in update_fields:
        if field not in existing_fields:
            existing_fields.append(field)

    for extra in [
        "closest_hit_source",
    ]:
        if extra not in existing_fields:
            existing_fields.append(extra)

    before_found = sum(
        r.get("closest_hit_status") == "bacterial_hit_found"
        for r in master
    )

    updated_rows = 0
    updated_representatives = set()

    for row in master:
        rep = row.get("representative_query_id", "").strip()
        new = rerun_best.get(rep)

        if new is None:
            row["closest_hit_source"] = (
                "existing_combined_blast"
                if row.get("closest_hit_status")
                == "bacterial_hit_found"
                else "no_bacterial_hit_retrieved"
            )
            continue

        # rerun was only for the ones w/ no hit, so normally just fill it in.
        # if theres somehow already a hit, keep whichever one is better
        use_new = (
            row.get("closest_hit_status") != "bacterial_hit_found"
        )

        if not use_new:
            old_rank = (
                -as_float(row.get("best_bit_score"), 0.0),
                -as_float(row.get("best_query_coverage"), 0.0),
                -as_float(row.get("best_percent_identity"), 0.0),
                as_float(row.get("best_evalue"), math.inf),
                -as_int(row.get("best_alignment_length"), 0),
                row.get("best_bacterial_accession", ""),
            )

            new_rank = (
                -as_float(new.get("best_bit_score"), 0.0),
                -as_float(new.get("best_query_coverage"), 0.0),
                -as_float(new.get("best_percent_identity"), 0.0),
                as_float(new.get("best_evalue"), math.inf),
                -as_int(new.get("best_alignment_length"), 0),
                new.get("best_bacterial_accession", ""),
            )

            use_new = new_rank < old_rank

        if use_new:
            row["closest_hit_status"] = "bacterial_hit_found"

            for field in update_fields:
                row[field] = new.get(field, "")

            row["closest_hit_source"] = "bacteria_only_rerun"
            updated_rows += 1
            updated_representatives.add(rep)
        else:
            row["closest_hit_source"] = "existing_combined_blast"

    # save final table
    final_master_path = (
        args.outdir / "closest_bacterial_hit_per_trna.tsv"
    )

    write_tsv(
        final_master_path,
        master,
        existing_fields,
    )

    # redo summaries + matrix + figures

    phage_rows, aatrna_rows = regenerate_summaries(
        master,
        args.outdir,
    )

    create_visuals(
        master,
        phage_rows,
        aatrna_rows,
        args.outdir,
    )

    after_found = sum(
        r.get("closest_hit_status") == "bacterial_hit_found"
        for r in master
    )

    no_hit = len(master) - after_found

    rerun_queries_with_bacteria = len(
        {r["query_id"] for r in bacterial}
    )
    rerun_queries_total = len(
        {r["query_id"] for r in rerun}
    )

    # summary

    summary = f"""bacteria only rerun merge

rerun file: {rerun_path}
rerun rows: {len(rerun)}
unique rerun queries: {rerun_queries_total}
rows that are actually Bacteria (ncbi taxonomy): {len(bacterial)}
viral/other rows removed: {len(nonbacterial)}
queries w/ a bacterial hit: {rerun_queries_with_bacteria}

real phage tRNAs: {len(master)}
w/ bacterial hit before merge: {before_found}
rows filled from rerun: {updated_rows}
unique seqs filled from rerun: {len(updated_representatives)}
w/ bacterial hit after merge: {after_found}
still no bacterial hit: {no_hit}

closest hit = bit score > query coverage > % identity > evalue > alignment length > accession
no identity/coverage cutoff
rerun hits are checked against ncbi taxonomy so phage/self hits get dropped
COG phages (combined fasta) is left out

outputs: closest_bacterial_hit_per_trna.tsv, phage_origin_summary.tsv, aatrna_origin_summary.tsv,
phage_by_aatrna_closest_genus.tsv, rerun_taxonomy_audit.tsv, rerun_bacterial_hits_only.tsv,
rerun_nonbacterial_hits_removed.tsv, visuals/
"""

    (args.outdir / "summary.txt").write_text(summary)

    print()
    print(summary)
    print(f"Final outputs written to: {args.outdir}")


if __name__ == "__main__":
    main()
