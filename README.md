# Stenophage

Code used to generate the figures and statistics in the *Stenotrophomonas* phage paper.

## Requirements

- Python 3 with pandas, numpy, scipy, scikit-learn, matplotlib, seaborn, and Biopython
- tRNAscan-SE (tRNA step only)

Some scripts define input paths at the top of the file. Update these before running.

## Figures

| Figure | Script |
|---|---|
| 1, S1 | `ANI/fastani_heatmap.py` |
| 3 | `COGs/make_cog_phrog_figure.py` |
| 4 | `Summary/scatterplot_updated.py` |
| 5A-D | `Summary/plot_phage_summary_updated.py` |
| 5E, S3 | `RSCU/rscu_plot_updated.py` |
| S2 | `RSCU/rscu_heatmap_updated.py` |
| 6, S4 | `tRNA/update_trna_final_visuals.py` |

## Run order

### Genome summary

```
python summarize_phages.py
python compile_phages.py
python scatterplot_updated.py
python plot_phage_summary_updated.py
```

The plotting scripts use `phage_summary_reconciled.csv`, which is `phage_summary.csv` after manual curation.

### ANI

Run fastANI all-vs-all and save the output as `fastani.csv`, then run `fastani_heatmap.py`.

### COG / PHROG

Annotate the Pharokka (PHANOTATE) proteins with eggNOG-mapper, then:

```
python rebuild_cog.py --input <folder> --output cog_final
python make_cog_phrog_figure.py --outdir figure3_revised_data
```

The input folder must contain the eggNOG-mapper annotations and seed orthologs, `pharokka_cds_final_merged_output.tsv`, and `phanotate.faa`.

### tRNA origin

Run from inside `tRNA/`:

```
bash run_trnascan_extract.sh
python dedup_trnas.py
```

BLAST `all_trnas_dedup.fasta` on NCBI and save the text report as `blast_results.txt`.

```
python extract_trna_blast_with_metadata.py blast_results.txt --metadata trna_metadata.tsv
python trna_closest_bacterial_hit.py
python prepare_bacteria_only_rerun.py
```

BLAST `bacteria_only_rerun/missing_unique_trnas.fasta` against bacteria only (settings in `bacteria_only_rerun/summary.txt`) and save the hit table in `bacteria_only_rerun/`.

```
python merge_bacteria_only_rerun.py
python update_trna_final_visuals.py
```

NCBI taxonomy caches are included, so both NCBI scripts can be run with `--offline`.

### Codon usage / RSCU

```
python RSCU/rebuild_rscu.py
```

This also runs the RSCU plot and heatmap scripts.
