#!/bin/bash

# runs trnascan on every phage fasta, then pulls out the trna seqs into one fasta + a metadata table

STENO="$HOME/Stenophage"

FASTA_DIR="$STENO/Phages/fasta"
TRNA_DIR="$STENO/tRNA"

OUT="$TRNA_DIR/tRNAscan_output"
TRNA_FASTA="$TRNA_DIR/all_trnas.fasta"
META="$TRNA_DIR/trna_metadata.tsv"

mkdir -p "$OUT"

# reset combined fasta and write header for metadata
> "$TRNA_FASTA"
echo -e "phage\tcontig\ttrna_number\taa\tanticodon\tstart\tend\tstrand\tscore\tsource_fasta" > "$META"

for fasta in "$FASTA_DIR"/*.fa "$FASTA_DIR"/*.fasta "$FASTA_DIR"/*.fna; do
    [ -e "$fasta" ] || continue

    phage=$(basename "$fasta")
    phage="${phage%.*}"

    echo "Running tRNAscan-SE on $phage..."

    scan_out="$OUT/${phage}.trnascan.tsv"

    # -B = bacterial mode
    tRNAscan-SE -B -o "$scan_out" "$fasta"

    awk -v fasta="$fasta" \
        -v phage="$phage" \
        -v trna_fasta="$TRNA_FASTA" \
        -v meta="$META" '
        # read the genome into memory first so we can cut the trnas out of it
        BEGIN {
            while ((getline line < fasta) > 0) {
                if (line ~ /^>/) {
                    contig = line
                    sub(/^>/, "", contig)
                    sub(/[ \t].*/, "", contig)
                    seqs[contig] = ""
                } else {
                    gsub(/[ \t\r\n]/, "", line)
                    seqs[contig] = seqs[contig] toupper(line)
                }
            }
        }

        # reverse complement for trnas on the minus strand
        function revcomp(seq,    i, b, rc) {
            rc = ""
            for (i = length(seq); i >= 1; i--) {
                b = substr(seq, i, 1)
                if (b == "A") b = "T"
                else if (b == "T") b = "A"
                else if (b == "G") b = "C"
                else if (b == "C") b = "G"
                else b = "N"
                rc = rc b
            }
            return rc
        }

        # skip header lines of the trnascan output, everything else is one trna per line
        /^[^#]/ && NF >= 9 && $1 != "Sequence" && $1 != "Name" && $1 !~ /^-/ {
            contig = $1
            trna_num = $2
            start = $3
            end = $4
            aa = $5
            anticodon = $6
            score = $9

            strand = "+"
            s = start
            e = end

            # trnascan gives start > end when its on the - strand
            if (start > end) {
                strand = "-"
                s = end
                e = start
            }

            seq = substr(seqs[contig], s, e - s + 1)

            if (strand == "-") {
                seq = revcomp(seq)
            }

            header = phage "|tRNA-" aa "|anticodon_" anticodon "|tRNA_" trna_num

            print ">" header >> trna_fasta
            print seq >> trna_fasta

            print phage "\t" contig "\t" trna_num "\t" aa "\t" anticodon "\t" s "\t" e "\t" strand "\t" score "\t" fasta >> meta
        }
    ' "$scan_out"

done

echo "Done."
echo "Combined tRNA FASTA: $TRNA_FASTA"
echo "Metadata table: $META"
echo "Raw tRNAscan outputs: $OUT"
