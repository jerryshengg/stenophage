#!/usr/bin/env python3

from collections import OrderedDict
from pathlib import Path

# removes exact duplicate trna seqs from all_trnas.fasta (keeps first one) and logs what got removed
# run from inside the tRNA folder
INPUT = Path("all_trnas.fasta")
DEDUP_OUTPUT = Path("all_trnas_dedup.fasta")
DUPLICATE_LOG = Path("duplicate_log.tsv")


def read_fasta(path):
    """reads fasta, handles seqs split over multiple lines. yields (header, seq)"""
    header = None
    sequence_parts = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence_parts).upper()

                header = line[1:]
                sequence_parts = []
            else:
                if header is None:
                    raise ValueError(
                        "Sequence encountered before the first FASTA header."
                    )

                sequence_parts.append(
                    line.replace(" ", "").replace("\t", "")
                )

        if header is not None:
            yield header, "".join(sequence_parts).upper()


if not INPUT.exists():
    raise FileNotFoundError(f"Could not find {INPUT}")

records = list(read_fasta(INPUT))

# seq -> list of every header that has that exact seq
sequence_groups = OrderedDict()

for header, sequence in records:
    if not sequence:
        print(f"Warning: skipping empty sequence: {header}")
        continue

    sequence_groups.setdefault(sequence, []).append(header)

with DEDUP_OUTPUT.open("w") as fasta_out, DUPLICATE_LOG.open("w") as log_out:
    log_out.write(
        "representative_id\tduplicate_id\tsequence_length\tcopy_count\n"
    )

    for sequence, headers in sequence_groups.items():
        representative = headers[0]

        # keep the first one, write 80 bp per line
        fasta_out.write(f">{representative}\n")

        for start in range(0, len(sequence), 80):
            fasta_out.write(sequence[start:start + 80] + "\n")

        # log the rest as dupes
        for duplicate in headers[1:]:
            log_out.write(
                f"{representative}\t"
                f"{duplicate}\t"
                f"{len(sequence)}\t"
                f"{len(headers)}\n"
            )

# print summary
total = len(records)
unique = len(sequence_groups)
removed = total - unique
duplicate_groups = sum(
    1 for headers in sequence_groups.values()
    if len(headers) > 1
)

print("Deduplication complete")
print(f"Original records:          {total}")
print(f"Unique sequences retained: {unique}")
print(f"Duplicate records removed: {removed}")
print(f"Repeated sequence groups:  {duplicate_groups}")
print(f"Deduplicated FASTA:        {DEDUP_OUTPUT}")
print(f"Duplicate mapping:         {DUPLICATE_LOG}")
