#!/usr/bin/env python3
"""redoes codon usage / RSCU from the annotated CDS in the genbank files (this is the version used in the paper),
then runs the plot + heatmap scripts on it"""
from pathlib import Path
from collections import Counter, defaultdict
import argparse
import pandas as pd
from Bio import SeqIO
from Bio.Data import CodonTable
import subprocess, sys

p=argparse.ArgumentParser()
p.add_argument('--root', type=Path, default=Path.home()/'Stenophage')
p.add_argument('--out', type=Path, default=None)
a=p.parse_args(); root=a.root.expanduser(); out=a.out or root/'RSCU'/'CDS_rebuilt'
# load phage summary + trna metadata (drop the combined cog_phages entry)
summary=pd.read_csv(root/'Summary'/'phage_summary.csv',dtype={'phage':str})
meta=pd.read_csv(root/'tRNA'/'trna_metadata.tsv',sep='\t',dtype=str)
meta=meta[meta.phage.str.lower().str.replace(r'[^a-z0-9]','',regex=True)!='cogphages'].copy()
assert len(summary)==103 and summary.phage.is_unique
assert set(meta.contig)<=set(summary.phage), 'tRNA accession mismatch'
assert not meta.duplicated(['contig','trna_number']).any(), 'Duplicate prediction IDs'
# map each phage to its genbank file, plus the 2 host genomes
files={Path(x.file).stem:root/'Phages'/x.file for x in summary.itertuples()}
assert len(files)==103
for host in ('K279a','D457'): files[host]=root/'RSCU'/f'{host}.gb'
missing=[str(f) for f in files.values() if not f.is_file()]
if missing: raise SystemExit('Missing annotated GenBank files:\n'+'\n'.join(missing))
# need trnascan output for every phage too
scan_dir=root/'tRNA'/'tRNAscan_output'
missing_scan=[name for name in files if name not in ('K279a','D457') and not (scan_dir/f'{name}.trnascan.tsv').is_file()]
if missing_scan: raise SystemExit('Missing tRNAscan outputs: '+str(missing_scan))
# all 64 codons + which codons go with each amino acid (table 11 = bacterial code)
codons=[a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG']
table=CodonTable.unambiguous_dna_by_id[11]; families=defaultdict(list)
for c,aa in table.forward_table.items(): families[aa].append(c)
counts=[]; rscu=[]; qc=[]
for name,path in files.items():
    cnt=Counter(); q=Counter(); records=list(SeqIO.parse(path,'genbank'))
    if not records: raise ValueError(f'No records: {path}')
    if name not in ('K279a','D457'):
        expected=summary.loc[summary.file==path.name,'phage'].item()
        if len(records)!=1 or records[0].id!=expected: raise ValueError(f'Accession mismatch: {path}')
    for rec in records:
        for f in rec.features:
            if f.type!='CDS': continue
            q['CDS_total']+=1
            # skip pseudogenes and anything w/ weird translation (slippage etc)
            if 'pseudo' in f.qualifiers or 'pseudogene' in f.qualifiers:
                q['pseudo_excluded']+=1; continue
            if int(f.qualifiers.get('transl_table',['11'])[0])!=11:
                raise ValueError(f'Non-table-11 CDS: {name} {f.location}')
            if 'transl_except' in f.qualifiers or 'ribosomal_slippage' in f.qualifiers:
                q['exception_excluded']+=1; continue
            # pull the cds seq, trim to codons, drop the stop at the end. if theres a stop in the middle toss the whole cds
            seq=str(f.extract(rec.seq)).upper(); offset=int(f.qualifiers.get('codon_start',['1'])[0])-1
            seq=seq[offset:]; q['trailing_bases_trimmed']+=len(seq)%3
            triplets=[seq[i:i+3] for i in range(0,len(seq)-2,3)]
            if triplets and triplets[-1] in table.stop_codons: triplets.pop(); q['terminal_stops_removed']+=1
            if any(c in table.stop_codons for c in triplets): q['internal_stop_CDS_excluded']+=1; continue
            q['CDS_used']+=1
            for c in triplets:
                if c in table.forward_table: cnt[c]+=1
                else: q['ambiguous_codons_excluded']+=1
    total=sum(cnt.values())
    if not total: raise ValueError(f'No usable CDS codons: {name}')
    counts.append(dict(phage=name,total_codons=total,GC3=sum(n for c,n in cnt.items() if c[2] in 'GC')/total,**{c:cnt[c] for c in codons}))
    # RSCU = observed count / (expected if all synonymous codons were used equally)
    row=dict(phage=name,**{c:float('nan') for c in codons})
    for fam in families.values():
        denom=sum(cnt[c] for c in fam)
        if denom:
            for c in fam: row[c]=cnt[c]*len(fam)/denom
    rscu.append(row); qc.append(dict(phage=name,accessions=';'.join(r.id for r in records),**q,total_codons=total))
    print(name,total,flush=True)
out.mkdir(parents=True,exist_ok=True)
# same order as before: phages alphabetical, hosts last
order=sorted(n for n in files if n not in ('K279a','D457'))+['K279a','D457']
for rows,filename in [(counts,'codon_usage_counts.csv'),(rscu,'codon_usage_RSCU.csv'),(qc,'cds_extraction_qc.csv')]:
    pd.DataFrame(rows).set_index('phage').loc[order].to_csv(out/filename)
# trna counts per phage / per anticodon for the trna side of things
lookup=summary.set_index('phage').file.map(lambda x:Path(x).stem)
meta['phage']=meta.contig.map(lookup)
long=meta.groupby(['phage','aa','anticodon']).size().rename('count').reset_index()
long.to_csv(out/'trna_long_table.csv',index=False)
tot=meta.groupby('phage').size().reindex(order[:-2],fill_value=0).rename('tRNA_total')
tot.to_csv(out/'trna_totals_by_phage.csv',index_label='phage')
print('tRNA-positive:',(tot>0).sum(),'negative:',(tot==0).sum(),'total predictions:',tot.sum())
assert len(order)==105
# run the plotting scripts on the new output
for script in ('rscu_plot_updated.py','rscu_heatmap_updated.py'):
    subprocess.run([sys.executable,str(Path(__file__).with_name(script)),str(out)],check=True)
