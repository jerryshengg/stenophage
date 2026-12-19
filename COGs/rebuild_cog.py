from pathlib import Path
import pandas as pd
import re
from Bio import SeqIO
import matplotlib.pyplot as plt
import argparse

# rebuilds the whole COG analysis from the eggnog/pharokka outputs
# usage: python rebuild_cog.py --input <folder w/ galaxy files> --output <outdir>
p=argparse.ArgumentParser(); p.add_argument('--input',type=Path,default=Path('.')); p.add_argument('--output',type=Path,default=Path('cog_rebuilt')); args=p.parse_args(); root=args.input; out=args.output; out.mkdir(parents=True,exist_ok=True)
# COG ids that ncbi puts in category X (mobilome). pulled these off the ncbi cog X page
# (oct 2026 version, grabbed dec 6 2026). should be 134 of them
ids='0582 0675 1372 1662 1783 1943 2369 2452 2801 2826 2842 2915 2932 2963 3039 3293 3299 3311 3316 3328 3335 3344 3378 3385 3436 3464 3466 3497 3498 3499 3500 3501 3547 3561 3600 3617 3628 3636 3645 3646 3654 3666 3668 3676 3677 3728 3740 3747 3778 3941 3948 3953 4195 4220 4228 4342 4373 4379 4381 4382 4383 4384 4385 4386 4387 4388 4396 4397 4416 4422 4474 4518 4537 4540 4584 4626 4643 4644 4653 4672 4675 4678 4679 4695 4707 4718 4722 4723 4733 4824 4926 4940 4983 5003 5004 5005 5280 5281 5283 5301 5302 5314 5323 5361 5362 5377 5410 5412 5421 5433 5437 5449 5471 5511 5518 5525 5527 5529 5534 5545 5558 5562 5565 5566 5585 5614 5655 5659 5951 5952 5953 5954 5955 5956'
whitelist={'COG'+x for x in ids.split()}; assert len(whitelist)==134
# load eggnog annotations, seed orthologs, pharokka table + the protein fasta
# proteins are the phanotate calls from pharokka, not the genbank CDS, so theres more of them (11,665)
(out/'ncbi_cog_x_ids.txt').write_text('\n'.join(sorted(whitelist))+'\n')
a=pd.read_csv(next(root.glob('Galaxy3*annotations*')),sep='\t',dtype=str).rename(columns={'#query':'gene'}); s=pd.read_csv(next(root.glob('Galaxy2*seed_orthologs*')),sep='\t',dtype=str).rename(columns={'#qseqid':'gene'}); ph=pd.read_csv(root/'pharokka_cds_final_merged_output.tsv',sep='\t',dtype=str); fasta=[r.id for r in SeqIO.parse(root/'phanotate.faa','fasta')]
# sanity checks so nothing got dropped/duplicated, 103 phages total
for d in [a,s,ph]: assert d.gene.is_unique
assert len(fasta)==len(set(fasta)) and set(fasta)==set(ph.gene); assert set(a.gene)<=set(fasta) and set(s.gene)<=set(fasta); assert ph.contig.nunique()==103
# merge everything onto the pharokka genes. if a protein is S or - in eggnog but hits one of the X cogs, relabel it as X
m=ph.merge(a,on='gene',how='left',validate='one_to_one',indicator='annotation_status').merge(s[['gene','evalue']].rename(columns={'evalue':'seed_evalue'}),on='gene',how='left',validate='one_to_one')
m['native_COG']=m.COG_category.fillna('-'); m['matched_X_COGs']=m.eggNOG_OGs.fillna('').map(lambda x:';'.join(sorted(set(re.findall(r'COG\d{4}',x)) & whitelist)))
m['X_added']=m.native_COG.isin(['S','-']) & m.matched_X_COGs.ne(''); m['final_COG']=m.native_COG.mask(m.X_added,'X'); m.to_csv(out/'cog_protein_master.csv',index=False); m[m.X_added].to_csv(out/'cog_x_reclassification.csv',index=False)
# big functional groups for the pie chart
letters=list('ABCDEFGHIJKLMNOPQRSTUVWXYZ'); groups={'Information storage and processing':'ABJKL','Cellular processes and signaling':'DMNOTUVWYZ','Metabolism':'CEFGHIPQ','Mobilome':'X','Poorly characterized':'RS'}; lookup={c:g for g,cs in groups.items() for c in cs}
# count each unique letter per protein, excluding S and missing for fine-grained analysis
# (proteins w/ multiple letters count once for each letter)
long=m[['gene','contig','final_COG']].copy(); long['letter']=long.final_COG.map(lambda x:sorted(set(re.findall('[A-Z]',x)))); long=long.explode('letter'); fine=long[long.letter.notna() & long.letter.ne('S')].copy(); counts=fine.letter.value_counts().reindex(letters,fill_value=0); native=m.native_COG.map(lambda x:sorted(set(re.findall('[A-Z]',x)))).explode(); native=native[native.ne('S')].value_counts().reindex(letters,fill_value=0)
summary=pd.DataFrame({'category':letters,'native_assignments':native.values,'corrected_assignments':counts.values}); summary['percent_informative_assignments']=100*summary.corrected_assignments/counts.sum(); summary.to_csv(out/'cog_category_counts.csv',index=False)
# for the coarse pie, a protein in 2 groups gets 0.5 in each, so everything adds up to total CDS count
def coarse(x):
    cs=set(re.findall('[A-Z]',x)); cs=cs-{'S'} if cs-{'S'} else cs
    return sorted({lookup[c] for c in cs}) if cs else ['Unassigned']
co=m[['gene','contig','final_COG']].copy(); co['group']=co.final_COG.map(coarse); co['weight']=co.group.map(lambda x:1/len(x)); co=co.explode('group'); cc=co.groupby('group').weight.sum().reindex(list(groups)+['Unassigned'],fill_value=0); cc.rename('protein_equivalents').to_csv(out/'cog_coarse_counts.csv'); assert abs(cc.sum()-len(m))<1e-6
# per phage stats (how many cds got an actual cog vs phrog function)
per=m.groupby('contig').agg(predicted_CDS=('gene','size'),eggNOG_records=('COG_category','count'),X_added=('X_added','sum'),informative_COG=('final_COG',lambda x:(~x.isin(['S','-'])).sum()),PHROG_known=('category',lambda x:(x!='unknown function').sum())); per['informative_COG_percent']=100*per.informative_COG/per.predicted_CDS; per['PHROG_known_percent']=100*per.PHROG_known/per.predicted_CDS; per.to_csv(out/'cog_per_phage.csv'); pd.crosstab(fine.contig,fine.letter).reindex(index=per.index,columns=letters,fill_value=0).to_csv(out/'cog_per_phage_category_counts.csv')
phcounts=m.category.value_counts(); phcounts.rename('proteins').to_csv(out/'phrog_category_counts.csv')
# fig 3 draft: bar of every letter + pie of broad groups
fig,ax=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1.4,1]}); ax[0].bar(letters,counts.values,color='#477caa'); ax[0].set(ylabel='COG category assignments',xlabel='COG category',title='A  Fine-grained COG classification'); ax[0].tick_params(axis='x',labelsize=8); ax[0].spines[['top','right']].set_visible(False); positive=cc[cc>0]; wedges,_,_=ax[1].pie(positive,autopct=lambda x:f'{x:.1f}%' if x>=3 else '',startangle=90,colors=['#4c78a8','#f58518','#54a24b','#e45756','#b279a2','#b7b7b7'][:len(positive)],textprops={'fontsize':9}); ax[1].legend(wedges,positive.index,loc='upper center',bbox_to_anchor=(.5,-.03),fontsize=8,frameon=False); ax[1].set_title('B  Broad functional classification'); fig.tight_layout(); fig.savefig(out/'figure3_cog.png',dpi=300,bbox_inches='tight'); plt.close(fig)
# phrog category bar plot, unknown function in grey
fig,ax=plt.subplots(figsize=(9,5)); v=phcounts.sort_values(); ax.barh(v.index,v.values,color=['#aaaaaa' if i=='unknown function' else '#477caa' for i in v.index]); ax.set_xlabel('Predicted proteins'); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); fig.savefig(out/'phrog_categories.png',dpi=300); plt.close(fig)
# dump a bunch of numbers to the terminal for the results section
print('proteins',len(m),'genomes',len(per),'annotations',len(a),'seed',len(s),'seed<=.001',(pd.to_numeric(s.evalue)<=.001).sum()); print('native',m.native_COG.value_counts().to_string()); print('X added',m.X_added.sum()); print('final',m.final_COG.value_counts().to_string()); print('informative proteins',per.informative_COG.sum(),'assignments',counts.sum(),'categories',(counts>0).sum()); print(summary[summary.corrected_assignments>0].sort_values('corrected_assignments',ascending=False).to_string(index=False)); print(cc); print(phcounts); print('X IDs',m.loc[m.X_added,'matched_X_COGs'].value_counts()); print('coverage medians',per[['informative_COG_percent','PHROG_known_percent']].median())
# version w/ just the top 7 categories (fig 3A in the paper shows all 19, thats make_cog_phrog_figure.py)
labels={'L':'Replication, recombination and repair','X':'Mobilome: prophages, transposons','M':'Cell wall/membrane/envelope biogenesis','F':'Nucleotide transport and metabolism','H':'Coenzyme transport and metabolism','O':'Post-translational modification, protein turnover, chaperones','K':'Transcription','G':'Carbohydrate transport and metabolism','T':'Signal transduction mechanisms','N':'Cell motility','D':'Cell cycle control, cell division, chromosome partitioning','I':'Lipid transport and metabolism','P':'Inorganic ion transport and metabolism','V':'Defense mechanisms','E':'Amino acid transport and metabolism','U':'Intracellular trafficking, secretion, vesicular transport','J':'Translation, ribosomal structure and biogenesis','C':'Energy production and conversion','Q':'Secondary metabolites biosynthesis, transport and catabolism'}
top=counts[counts>0].sort_values(ascending=False).head(7).sort_values()
fig,ax=plt.subplots(figsize=(10,4.5)); bars=ax.barh([f'{c} — {labels.get(c,c)}' for c in top.index],top.values,color='#477caa'); ax.bar_label(bars,padding=4,fontsize=10); ax.set_xlabel('Number of COG category assignments'); ax.set_xlim(0,top.max()*1.16); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); fig.savefig(out/'figure3_top7.png',dpi=300,bbox_inches='tight'); plt.close(fig)
