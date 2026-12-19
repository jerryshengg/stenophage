#!/usr/bin/env python3
import os
import re
import csv
from datetime import datetime

# scrapes metadata (accession, host, country, date etc) out of all the genbank files into one csv
# just uses regex on the raw text instead of biopython

input_folder = "/Users/jerrysheng/Stenotrophomonas phage"
output_csv = "/Users/jerrysheng/Stenotrophomonas phage/phage_metadata.csv"

# dates on ncbi are all over the place, try a bunch of formats and output YYYY-MM-DD (or YYYY-MM / YYYY if thats all there is)
# if nothing works just return it as is
def standardize_date(date_str):
    if not date_str or date_str.strip() == "":
        return "unknown"

    date_str = date_str.strip()

    formats = [
        "%d-%b-%Y",
        "%b-%Y",
        "%Y-%m-%d",
        "%Y/%m/%d",
        "%m/%d/%Y",
        "%d/%m/%Y",
        "%Y",
    ]

    for fmt in formats:
        try:
            dt = datetime.strptime(date_str, fmt)
            if fmt == "%b-%Y":
                return dt.strftime("%Y-%m")
            elif fmt == "%Y":
                return dt.strftime("%Y")
            else:
                return dt.strftime("%Y-%m-%d")
        except ValueError:
            continue

    return date_str

def extract_accession(text):
    m = re.search(r"^ACCESSION\s+(.+)$", text, flags=re.MULTILINE)
    return m.group(1).strip() if m else "unknown"

def extract_genome_length(text):
    m = re.search(r"^LOCUS\s+\S+\s+(\d+)\s+bp\b", text, flags=re.MULTILINE)
    return m.group(1) if m else "unknown"

def extract_organism(text):
    m = re.search(r"^\s{2}ORGANISM\s+(.+)$", text, flags=re.MULTILINE)
    return m.group(1).strip() if m else "unknown"

# grabs the "source" feature + its indented qualifier lines
def extract_source_block(text):
    lines = text.splitlines()
    block = []
    in_source = False

    for line in lines:
        if re.match(r"^\s{5}source\s+", line):
            in_source = True
            block.append(line)
            continue

        if in_source:
            if re.match(r"^\s{21,}.*", line):
                block.append(line)
            else:
                break

    return "\n".join(block)

# pulls /qualifier="..." out of the source block, handles values that wrap onto multiple lines
def extract_qualifier(source_block, qualifier):
    if not source_block:
        return "unknown"

    pattern = rf'/{re.escape(qualifier)}="([^"]*(?:\n\s+[^"]*)*)"'
    m = re.search(pattern, source_block, flags=re.DOTALL)
    if not m:
        return "unknown"

    value = m.group(1)
    value = re.sub(r"\n\s+", " ", value).strip()
    return value if value else "unknown"

rows = []
files_seen = 0
gb_like_files = 0

for root, dirs, files in os.walk(input_folder):
    for file in files:
        path = os.path.join(root, file)
        files_seen += 1

        try:
            with open(path, "r", encoding="utf-8", errors="replace") as f:
                text = f.read()
        except:
            continue

        # skip anything that isnt a genbank file
        if "LOCUS" not in text or "ACCESSION" not in text:
            continue

        gb_like_files += 1

        source_block = extract_source_block(text)

        accession = extract_accession(text)
        genome_length_bp = extract_genome_length(text)
        organism = extract_organism(text)
        # fall back to /organism in source if the ORGANISM line is missing
        if organism == "unknown":
            organism = extract_qualifier(source_block, "organism")

        isolation_source = extract_qualifier(source_block, "isolation_source")
        host = extract_qualifier(source_block, "host")
        country = extract_qualifier(source_block, "geo_loc_name")
        collection_date = standardize_date(
            extract_qualifier(source_block, "collection_date")
        )

        rows.append([
            accession if accession else "unknown",
            organism if organism else "unknown",
            genome_length_bp if genome_length_bp else "unknown",
            isolation_source if isolation_source else "unknown",
            host if host else "unknown",
            country if country else "unknown",
            collection_date if collection_date else "unknown",
            file
        ])

with open(output_csv, "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow([
        "accession",
        "organism",
        "genome_length_bp",
        "isolation_source",
        "host",
        "country",
        "collection_date",
        "file_name"
    ])
    writer.writerows(rows)

print(f"Total files seen: {files_seen}")
print(f"GenBank-like files found: {gb_like_files}")
print(f"Rows written: {len(rows)}")
print(f"Output: {output_csv}")
