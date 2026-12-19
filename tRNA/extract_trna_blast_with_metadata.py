#!/usr/bin/env python3

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

# parses the plain text blast report from the ncbi website (the downloadable txt, not the hit table)
# for the phage trnas. uses trna_metadata.tsv to throw out self hits (the phage hitting its own genome)
# then splits hits into bacteria vs phage and keeps the top 10 of each per trna


# lowercase + only letters/numbers, for comparing names
def normalize(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


def parse_float(value: str, default: float = math.inf) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


# "tRNA_12" -> "12"
def trna_index(value: str) -> str:
    match = re.search(r"(\d+)$", str(value).strip())
    return match.group(1) if match else str(value).strip()


# query names look like phage|tRNA-Leu|anticodon_CAA|tRNA_3 (from run_trnascan_extract.sh)
def parse_query_name(query_name: str) -> dict:
    parts = query_name.split("|")
    raw_number = parts[3] if len(parts) > 3 else ""
    return {
        "query_id": query_name,
        "query_phage": parts[0] if len(parts) > 0 else "",
        "trna_type": parts[1] if len(parts) > 1 else "",
        "anticodon_label": parts[2] if len(parts) > 2 else "",
        "trna_number_label": raw_number,
        "trna_index": trna_index(raw_number),
    }


# (phage, trna number) -> metadata row. mainly need the contig accession for self hit removal
def load_trna_metadata(path: Path | None) -> tuple[dict[tuple[str, str], dict], list[str]]:
    if path is None:
        return {}, []
    if not path.is_file():
        raise SystemExit(f"Metadata file not found: {path}")

    mapping: dict[tuple[str, str], dict] = {}
    duplicate_keys: list[str] = []

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"phage", "contig", "trna_number", "aa", "anticodon"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                "Metadata file is missing required columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:
            phage = (row.get("phage") or "").strip()
            number = trna_index(row.get("trna_number") or "")
            key = (phage, number)
            if key in mapping:
                duplicate_keys.append(f"{phage}|{number}")
            mapping[key] = {
                "query_accession": (row.get("contig") or "").strip(),
                "query_aa_metadata": (row.get("aa") or "").strip(),
                "query_anticodon_metadata": (row.get("anticodon") or "").strip(),
                "query_trna_start": (row.get("start") or "").strip(),
                "query_trna_end": (row.get("end") or "").strip(),
                "query_trna_strand": (row.get("strand") or "").strip(),
                "query_trnascan_score": (row.get("score") or "").strip(),
                "query_source_fasta": (row.get("source_fasta") or "").strip(),
            }

    return mapping, duplicate_keys


# sort hits by what the title says. phage check goes first since phage titles
# usually also have the bacteria name in them
def classify_hit(description: str) -> str:
    lowered = description.lower()
    if "bacteriophage" in lowered or re.search(r"\bphage\b", lowered):
        return "bacteriophage"
    if "virus" in lowered or "viral" in lowered:
        return "other_virus"
    return "bacterium"


# guess the host genus from titles like "Stenotrophomonas phage XYZ"
def infer_phage_host(description: str) -> tuple[str, str]:
    match = re.match(
        r"^([A-Z][A-Za-z0-9_.-]+)\s+(?:bacteriophage|phage)\b",
        description,
    )
    if match:
        return match.group(1), "inferred_from_title"
    return "", ""


# number of separate gaps (a run of dashes = 1)
def count_gap_openings(query_aln: str, subject_aln: str) -> int:
    openings = 0
    previous_gap = False
    for q_base, s_base in zip(query_aln, subject_aln):
        current_gap = q_base == "-" or s_base == "-"
        if current_gap and not previous_gap:
            openings += 1
        previous_gap = current_gap
    return openings


# the summary table at the top of each query has the taxid, which the alignments section doesnt
def summary_metadata(query_block: str) -> dict[str, dict]:
    metadata: dict[str, dict] = {}
    before_alignments = query_block.split("Alignments:", 1)[0]
    pattern = re.compile(
        r"^(?P<prefix>.+?)\s+"
        r"(?P<taxid>\d+)\s+"
        r"(?P<max_score>\S+)\s+"
        r"(?P<total_score>\S+)\s+"
        r"(?P<query_cover>\d+%)\s+"
        r"(?P<evalue>\S+)\s+"
        r"(?P<pident>\d+(?:\.\d+)?)\s+"
        r"(?P<accession_length>\d+)\s+"
        r"(?P<accession>[A-Za-z0-9_.-]+)\s*$"
    )
    for line in before_alignments.splitlines():
        match = pattern.match(line.rstrip())
        if not match:
            continue
        metadata[match.group("accession")] = {
            "taxid": match.group("taxid"),
            "subject_length_summary": match.group("accession_length"),
        }
    return metadata


# split the alignments section into one chunk per subject. a subject can have several > lines
# (identical seqs w/ different accessions) so only start a new block once the last one had an alignment
def split_hit_blocks(alignments_text: str) -> list[str]:
    blocks: list[str] = []
    current: list[str] = []
    has_alignment = False

    for line in alignments_text.splitlines():
        if line.startswith(">"):
            if current and has_alignment:
                blocks.append("\n".join(current))
                current = [line]
                has_alignment = False
            else:
                current.append(line)
            continue

        if current:
            current.append(line)
            if line.startswith("Range ") or line.startswith("Score:"):
                has_alignment = True

    if current:
        blocks.append("\n".join(current))

    return blocks


def parse_report(
    text: str,
    query_host: str,
    trna_metadata: dict[tuple[str, str], dict],
) -> tuple[list[dict], set[tuple[str, str]]]:
    records: list[dict] = []
    metadata_keys_used: set[tuple[str, str]] = set()
    # one block per query trna
    query_blocks = re.split(r"(?=^Query #\d+:)", text, flags=re.MULTILINE)

    for query_block in query_blocks:
        if not re.match(r"^Query #\d+:", query_block):
            continue

        query_match = re.search(
            r"^Query #\d+:\s*(.*?)\s+Query ID:.*?Length:\s*(\d+)\s*$",
            query_block,
            flags=re.MULTILINE,
        )
        if not query_match:
            print("Warning: could not parse a query header; skipping one block.")
            continue

        query_name = query_match.group(1).strip()
        query_length = int(query_match.group(2))
        query_info = parse_query_name(query_name)
        query_info["query_length"] = query_length
        query_info["query_host"] = query_host

        # attach the metadata for this trna
        metadata_key = (query_info["query_phage"], query_info["trna_index"])
        metadata_row = trna_metadata.get(metadata_key, {})
        if metadata_row:
            metadata_keys_used.add(metadata_key)
        query_info.update(
            {
                "query_accession": metadata_row.get("query_accession", ""),
                "query_aa_metadata": metadata_row.get("query_aa_metadata", ""),
                "query_anticodon_metadata": metadata_row.get(
                    "query_anticodon_metadata", ""
                ),
                "query_trna_start": metadata_row.get("query_trna_start", ""),
                "query_trna_end": metadata_row.get("query_trna_end", ""),
                "query_trna_strand": metadata_row.get("query_trna_strand", ""),
                "query_trnascan_score": metadata_row.get(
                    "query_trnascan_score", ""
                ),
                "query_source_fasta": metadata_row.get("query_source_fasta", ""),
                "metadata_match": "TRUE" if metadata_row else "FALSE",
            }
        )

        if "Alignments:" not in query_block:
            continue

        summary = summary_metadata(query_block)
        alignments_text = query_block.split("Alignments:", 1)[1]
        hit_blocks = split_hit_blocks(alignments_text)
        raw_hit_rank = 0

        # go thru every subject, then every HSP (Range) inside it
        for hit_block in hit_blocks:
            descriptions = re.findall(r"^>(.+)$", hit_block, flags=re.MULTILINE)
            if not descriptions:
                continue
            description = descriptions[0].strip()

            accession_matches = re.findall(
                r"Sequence ID:\s*(\S+)\s+Length:\s*(\d+)",
                hit_block,
            )
            if not accession_matches:
                continue

            primary_accession = accession_matches[0][0]
            subject_length = int(accession_matches[0][1])
            alternate_accession_list = [
                accession for accession, _ in accession_matches[1:]
            ]
            alternate_accessions = ";".join(alternate_accession_list)
            all_subject_accessions = {primary_accession, *alternate_accession_list}

            raw_hit_rank += 1
            range_parts = re.split(
                r"(?=^Range \d+:)",
                hit_block,
                flags=re.MULTILINE,
            )
            hsp_parts = [part for part in range_parts[1:] if part.strip()]
            if not hsp_parts:
                hsp_parts = [hit_block]

            for hsp_index, hsp in enumerate(hsp_parts, start=1):
                range_match = re.search(
                    r"^Range \d+:\s*(\d+)\s+to\s+(\d+)",
                    hsp,
                    flags=re.MULTILINE,
                )
                score_match = re.search(
                    r"Score:\s*([\d.]+)\s+bits.*?Expect(?:\(\d+\))?:\s*([^,\s]+)",
                    hsp,
                )
                identity_match = re.search(
                    r"Identities:\s*(\d+)/(\d+)\(([\d.]+)%\),\s*"
                    r"Gaps:\s*(\d+)/(\d+)\(([\d.]+)%\),\s*"
                    r"Strand:\s*([A-Za-z]+)/([A-Za-z]+)",
                    hsp,
                )
                query_lines = re.findall(
                    r"^Query\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$",
                    hsp,
                    flags=re.MULTILINE,
                )
                subject_lines = re.findall(
                    r"^Sbjct\s+(\d+)\s+([A-Za-z-]+)\s+(\d+)\s*$",
                    hsp,
                    flags=re.MULTILINE,
                )

                # skip if the block is weird and something didnt parse
                if not (
                    score_match
                    and identity_match
                    and query_lines
                    and subject_lines
                ):
                    continue

                # stitch the wrapped alignment lines back together
                query_alignment = "".join(line[1] for line in query_lines)
                subject_alignment = "".join(line[1] for line in subject_lines)
                query_sequence = query_alignment.replace("-", "").upper()
                subject_sequence = subject_alignment.replace("-", "").upper()

                query_start = int(query_lines[0][0])
                query_end = int(query_lines[-1][2])
                subject_start = int(subject_lines[0][0])
                subject_end = int(subject_lines[-1][2])

                identities = int(identity_match.group(1))
                alignment_length = int(identity_match.group(2))
                percent_identity = float(identity_match.group(3))
                gap_bases = int(identity_match.group(4))
                mismatches = alignment_length - identities - gap_bases
                query_coverage = (
                    abs(query_end - query_start) + 1
                ) / query_length * 100
                subject_strand = identity_match.group(8).lower()

                hit_type = classify_hit(description)
                inferred_host, host_source = infer_phage_host(description)

                # self hit check: same accession as the query contig = self hit
                # if theres no accession for some reason, fall back to name in title + 100% full length match
                query_accession = query_info.get("query_accession", "")
                exact_accession_self_hit = (
                    bool(query_accession)
                    and query_accession in all_subject_accessions
                )

                title_fallback_self_hit = False
                if not query_accession:
                    query_phage_norm = normalize(query_info["query_phage"])
                    description_norm = normalize(description)
                    title_fallback_self_hit = (
                        bool(query_phage_norm)
                        and query_phage_norm in description_norm
                        and percent_identity >= 99.999
                        and query_coverage >= 99.0
                    )

                self_hit = exact_accession_self_hit or title_fallback_self_hit
                if exact_accession_self_hit:
                    self_hit_reason = (
                        "subject accession matches query contig accession from metadata"
                    )
                    self_hit_method = "exact_accession"
                elif title_fallback_self_hit:
                    self_hit_reason = (
                        "metadata accession unavailable; query phage name matched hit "
                        "title with full-length 100% match"
                    )
                    self_hit_method = "title_fallback"
                else:
                    self_hit_reason = ""
                    self_hit_method = ""

                metadata = summary.get(primary_accession, {})
                record = {
                    **query_info,
                    "raw_hit_rank": raw_hit_rank,
                    "hsp_index": hsp_index,
                    "subject_accession": primary_accession,
                    "alternate_accessions": alternate_accessions,
                    "subject_description": description,
                    "subject_length": subject_length,
                    "taxid": metadata.get("taxid", ""),
                    "hit_type": hit_type,
                    "matched_phage_host": inferred_host,
                    "matched_phage_host_source": host_source,
                    "percent_identity": f"{percent_identity:.3f}",
                    "alignment_length": alignment_length,
                    "mismatches": mismatches,
                    "gap_bases": gap_bases,
                    "gap_openings": count_gap_openings(
                        query_alignment,
                        subject_alignment,
                    ),
                    "query_start": query_start,
                    "query_end": query_end,
                    "query_coverage": f"{query_coverage:.2f}",
                    "subject_start": subject_start,
                    "subject_end": subject_end,
                    "subject_strand": subject_strand,
                    "reported_range_start": (
                        range_match.group(1) if range_match else ""
                    ),
                    "reported_range_end": (
                        range_match.group(2) if range_match else ""
                    ),
                    "evalue": score_match.group(2),
                    "bit_score": score_match.group(1),
                    "self_hit": "TRUE" if self_hit else "FALSE",
                    "self_hit_method": self_hit_method,
                    "self_hit_reason": self_hit_reason,
                    "query_sequence_aligned": query_sequence,
                    "subject_sequence_oriented_to_query": subject_sequence,
                }
                records.append(record)

    return records, metadata_keys_used


# best hit = highest bit score, then coverage, identity, lowest evalue, longest alignment
def rank_key(record: dict) -> tuple:
    return (
        -parse_float(record["bit_score"], 0.0),
        -parse_float(record["query_coverage"], 0.0),
        -parse_float(record["percent_identity"], 0.0),
        parse_float(record["evalue"], math.inf),
        -int(record["alignment_length"]),
    )


# sort hits and keep only the best HSP for each accession
def best_unique_accessions(records: list[dict]) -> list[dict]:
    ordered = sorted(records, key=rank_key)
    seen = set()
    unique = []
    for record in ordered:
        accession = record["subject_accession"]
        if accession in seen:
            continue
        seen.add(accession)
        unique.append(record)
    return unique


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Parse NCBI BLAST plain-text reports for phage tRNAs and use "
            "tRNA metadata accessions for exact self-hit removal."
        )
    )
    parser.add_argument("blast_text", type=Path)
    parser.add_argument(
        "--metadata",
        type=Path,
        default=None,
        help=(
            "Tab-separated tRNA metadata file containing phage, contig, "
            "trna_number, aa, anticodon, start, end, strand, score, and "
            "source_fasta columns."
        ),
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("parsed_trna_blast"),
    )
    parser.add_argument(
        "--query-host",
        default="Stenotrophomonas maltophilia",
    )
    args = parser.parse_args()

    if not args.blast_text.is_file():
        raise SystemExit(f"Input file not found: {args.blast_text}")

    trna_metadata, duplicate_metadata_keys = load_trna_metadata(args.metadata)

    args.outdir.mkdir(parents=True, exist_ok=True)
    text = args.blast_text.read_text(errors="replace")
    records, metadata_keys_used = parse_report(
        text,
        args.query_host,
        trna_metadata,
    )

    if not records:
        raise SystemExit(
            "No alignment records were parsed. Make sure this is the NCBI "
            "plain-text report containing Query # and Alignments sections."
        )

    # save everything + the self hits that got removed
    fields = list(records[0].keys())
    write_tsv(args.outdir / "all_hits_parsed.tsv", records, fields)

    self_hits = [record for record in records if record["self_hit"] == "TRUE"]
    nonself = [record for record in records if record["self_hit"] == "FALSE"]
    write_tsv(args.outdir / "self_hits_removed.tsv", self_hits, fields)

    # group the non self hits by (query, bacterium/phage)
    grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for record in nonself:
        grouped[(record["query_id"], record["hit_type"])].append(record)

    bacterial_top10: list[dict] = []
    phage_top10: list[dict] = []
    closest_bacteria: list[dict] = []
    shortfalls: list[dict] = []

    # top 10 bacteria + top 10 phage for each trna, and note any that had less than 10
    query_ids = sorted({record["query_id"] for record in records})
    for query_id in query_ids:
        bacteria = best_unique_accessions(
            grouped.get((query_id, "bacterium"), [])
        )
        phages = best_unique_accessions(
            grouped.get((query_id, "bacteriophage"), [])
        )

        for rank, record in enumerate(bacteria[:10], start=1):
            output = dict(record)
            output["category_rank"] = rank
            bacterial_top10.append(output)

        for rank, record in enumerate(phages[:10], start=1):
            output = dict(record)
            output["category_rank"] = rank
            phage_top10.append(output)

        if bacteria:
            output = dict(bacteria[0])
            output["category_rank"] = 1
            closest_bacteria.append(output)

        if len(bacteria) < 10 or len(phages) < 10:
            shortfalls.append(
                {
                    "query_id": query_id,
                    "bacterial_hits_available": len(bacteria),
                    "bacteriophage_hits_available": len(phages),
                }
            )

    ranked_fields = ["category_rank"] + fields
    write_tsv(
        args.outdir / "top10_bacterial_matches.tsv",
        bacterial_top10,
        ranked_fields,
    )
    write_tsv(
        args.outdir / "top10_bacteriophage_matches.tsv",
        phage_top10,
        ranked_fields,
    )
    write_tsv(
        args.outdir / "closest_bacterial_matches.tsv",
        closest_bacteria,
        ranked_fields,
    )
    write_tsv(
        args.outdir / "queries_with_fewer_than_10_category_hits.tsv",
        shortfalls,
        [
            "query_id",
            "bacterial_hits_available",
            "bacteriophage_hits_available",
        ],
    )

    # fasta of the closest bacterial match seqs (subject side of the alignment)
    fasta_path = args.outdir / "closest_bacterial_trnas.fasta"
    with fasta_path.open("w") as handle:
        for record in closest_bacteria:
            header = (
                f">{record['query_id']}|closest_bacterium|"
                f"{record['subject_accession']}|"
                f"identity={record['percent_identity']}|"
                f"coverage={record['query_coverage']}|"
                f"strand={record['subject_strand']}"
            )
            sequence = record["subject_sequence_oriented_to_query"]
            handle.write(header + "\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")

    # report anything that didnt line up between the blast queries and the metadata file
    metadata_queries_missing = sorted(
        {
            (record["query_phage"], record["trna_index"])
            for record in records
            if record["metadata_match"] == "FALSE"
        }
    )
    unused_metadata_keys = sorted(set(trna_metadata) - metadata_keys_used)

    metadata_report_path = args.outdir / "metadata_match_report.tsv"
    metadata_report_rows = []
    for phage, number in metadata_queries_missing:
        metadata_report_rows.append(
            {
                "status": "BLAST query missing from metadata",
                "phage": phage,
                "trna_number": number,
            }
        )
    for phage, number in unused_metadata_keys:
        metadata_report_rows.append(
            {
                "status": "metadata row not present among parsed BLAST queries",
                "phage": phage,
                "trna_number": number,
            }
        )
    for key in duplicate_metadata_keys:
        phage, number = key.rsplit("|", 1)
        metadata_report_rows.append(
            {
                "status": "duplicate metadata key; last row used",
                "phage": phage,
                "trna_number": number,
            }
        )
    write_tsv(
        metadata_report_path,
        metadata_report_rows,
        ["status", "phage", "trna_number"],
    )

    # summary counts
    summary_path = args.outdir / "summary.txt"
    summary_path.write_text(
        "\n".join(
            [
                f"Parsed alignment records: {len(records)}",
                f"Unique queries parsed: {len(query_ids)}",
                f"Metadata rows loaded: {len(trna_metadata)}",
                f"Parsed queries matched to metadata: {len(metadata_keys_used)}",
                f"Parsed queries missing metadata: {len(metadata_queries_missing)}",
                f"Self-hits flagged: {len(self_hits)}",
                "Self-hit rule: exact query contig accession match when metadata is available; title fallback only when accession is unavailable",
                f"Top bacterial rows written: {len(bacterial_top10)}",
                f"Top bacteriophage rows written: {len(phage_top10)}",
                f"Queries with a bacterial match: {len(closest_bacteria)}",
                f"Queries with fewer than 10 hits in at least one category: {len(shortfalls)}",
            ]
        )
        + "\n"
    )

    print(summary_path.read_text(), end="")
    print(f"Outputs written to: {args.outdir}")


if __name__ == "__main__":
    main()
