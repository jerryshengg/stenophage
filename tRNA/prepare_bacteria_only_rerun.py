#!/usr/bin/env python3
"""
prepare_bacteria_only_rerun.py
some trnas didnt get any bacterial hit in the first blast (prob cause phage hits filled up the max target seqs)
so this pulls out just those unique seqs so i can blast them again against bacteria only
doesnt redo trnascan/dedup/blast, just makes the files for the rerun

needs: trna_closest_bacterial/closest_bacterial_hit_per_trna.tsv and all_trnas_dedup.fasta
makes (in bacteria_only_rerun/):
  missing_unique_trnas.fasta - what to upload to ncbi
  missing_query_map.tsv - which actual phage trnas each query covers
  summary.txt - counts + the blast settings i used
"""

import csv
from collections import defaultdict
from pathlib import Path


CLOSEST_TABLE = Path(
    "trna_closest_bacterial/closest_bacterial_hit_per_trna.tsv"
)
DEDUP_FASTA = Path("all_trnas_dedup.fasta")
OUTDIR = Path("bacteria_only_rerun")


# returns list of (header, seq)
def read_fasta(path):
    records = []
    header = None
    seq_parts = []

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append(
                        (header, "".join(seq_parts).upper())
                    )
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)

    if header is not None:
        records.append(
            (header, "".join(seq_parts).upper())
        )

    return records


def main():
    if not CLOSEST_TABLE.is_file():
        raise SystemExit(
            f"Missing input: {CLOSEST_TABLE}\n"
            "Run trna_closest_bacterial_hit.py first."
        )

    if not DEDUP_FASTA.is_file():
        raise SystemExit(
            f"Missing input: {DEDUP_FASTA}"
        )

    OUTDIR.mkdir(parents=True, exist_ok=True)

    with CLOSEST_TABLE.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)

    required = {
        "phage",
        "trna_number",
        "aa",
        "anticodon",
        "original_query_id",
        "representative_query_id",
        "closest_hit_status",
    }

    missing_cols = required - set(reader.fieldnames or [])

    if missing_cols:
        raise SystemExit(
            "Closest-hit table is missing columns: "
            + ", ".join(sorted(missing_cols))
        )

    # real trna copies (not deduped) w/ no bacterial hit yet
    missing_rows = [
        row
        for row in rows
        if row["closest_hit_status"]
        != "bacterial_hit_found"
    ]

    # collapse to the representative ids since thats what actually got blasted
    missing_rep_ids = sorted(
        {
            row["representative_query_id"].strip()
            for row in missing_rows
            if row["representative_query_id"].strip()
        }
    )

    fasta_records = read_fasta(DEDUP_FASTA)
    fasta_by_header = {
        header: sequence
        for header, sequence in fasta_records
    }

    # every id should be in the dedup fasta, stop if not
    not_found = [
        query_id
        for query_id in missing_rep_ids
        if query_id not in fasta_by_header
    ]

    if not_found:
        raise SystemExit(
            f"{len(not_found)} missing representative IDs were not found "
            f"in {DEDUP_FASTA}.\n"
            f"First missing ID: {not_found[0]}"
        )

    # write the fasta for the rerun
    rerun_fasta = OUTDIR / "missing_unique_trnas.fasta"

    with rerun_fasta.open("w") as handle:
        for query_id in missing_rep_ids:
            handle.write(f">{query_id}\n")
            sequence = fasta_by_header[query_id]

            # 80 bp per line
            for i in range(0, len(sequence), 80):
                handle.write(sequence[i:i + 80] + "\n")

    # map each unique query back to every real copy it stands in for
    copies_by_rep = defaultdict(list)

    for row in missing_rows:
        copies_by_rep[
            row["representative_query_id"]
        ].append(row)

    map_path = OUTDIR / "missing_query_map.tsv"
    map_fields = [
        "representative_query_id",
        "number_real_tRNA_copies",
        "phages",
        "real_tRNA_copies",
    ]

    with map_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=map_fields,
            delimiter="\t",
        )
        writer.writeheader()

        for rep in missing_rep_ids:
            copies = copies_by_rep[rep]

            phages = sorted(
                {
                    row["phage"]
                    for row in copies
                }
            )

            copy_labels = sorted(
                {
                    (
                        f"{row['phage']}|"
                        f"{row['aa']}-{row['anticodon']}|"
                        f"tRNA_{row['trna_number']}"
                    )
                    for row in copies
                }
            )

            writer.writerow({
                "representative_query_id": rep,
                "number_real_tRNA_copies": len(copies),
                "phages": "; ".join(phages),
                "real_tRNA_copies": "; ".join(copy_labels),
            })

    # notes for myself on how to run the blast on the website
    summary = f"""bacteria only blast rerun

tRNAs with no bacterial hit: {len(missing_rows)}
unique seqs to rerun: {len(missing_rep_ids)}
fasta: {rerun_fasta}
map: {map_path}

blast settings: blastn, core_nt, organism = Bacteria (taxid 2), max target seqs 100
download the hit table and save it in {OUTDIR}/ (bacteria_only_hit_table.csv)
no identity/coverage cutoff for the closest hit
"""

    (OUTDIR / "summary.txt").write_text(summary)

    print(summary)


if __name__ == "__main__":
    main()
