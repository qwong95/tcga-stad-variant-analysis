"""Generate eight exploratory research figures in PNG and SVG."""
import argparse, textwrap
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
p=argparse.ArgumentParser(); p.add_argument('input'); p.add_argument('output'); p.add_argument('--baseline',default='data/processed/v0.4.0'); a=p.parse_args(); src=Path(a.input); out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
def read(n): return pd.read_csv(src/(n+'.tsv'),sep='\t')
def save(fig,n):
    fig.tight_layout(); fig.savefig(out/(n+'.png'),dpi=220,bbox_inches='tight'); fig.savefig(out/(n+'.svg'),bbox_inches='tight'); plt.close(fig)
def label(s): return textwrap.fill(s.removeprefix('REACTOME_').replace('_',' ').title(),45)
cg=read('cancer_gene_recurrence'); status=cg.set_index('Gene').NCG6_status.to_dict(); cohort=read('cohort_accounting'); n=sum(cohort.Status=='mutation_observed')
for name in ['adjusted_gene_analysis','adjusted_cooccurrence']:
    d=read(name); d=d[d.Status=='ok'].sort_values('FDR'); pair=name.endswith('cooccurrence'); top=d.head(20)
    if not pair and 'TP53' not in top.Gene.values: top=pd.concat([top.head(19),d[d.Gene=='TP53']])
    top=top.iloc[::-1]; fig,ax=plt.subplots(figsize=(12,8)); labels=[]
    for i,r in enumerate(top.itertuples()):
        gene=r.Gene_A+' / '+r.Gene_B if pair else r.Gene; category='' if pair else status.get(gene,'Other'); color=('#00796b' if r.FDR<.05 else '#888888') if pair else {'Known':'#00796b','Candidate':'#4977a8','Other':'#888888'}[category]
        ax.errorbar(r.OR,i,xerr=[[r.OR-r.CI_low],[r.CI_high-r.OR]],fmt='o',color=color); labels.append(gene+(' · '+category if category else '')+f'   {r.OR:.2f} [{r.CI_low:.2f}, {r.CI_high:.2f}]   q={r.FDR:.2g}')
    ax.set_yticks(range(len(top)),labels,fontsize=8); ax.set_xscale('log'); ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}')); ax.axvline(1,ls='--',color='black',alpha=.5); ax.set_xlabel('Odds ratio (95% Wald CI)'); ax.set_title(('Gene-pair association adjusted for background count' if pair else 'Gene association with ln(1 + background mutation count)')+f'\n{n} mutation-observed patients; q = BH FDR'); save(fig,name)
d=cg.nlargest(20,'Patients_mutated').iloc[::-1]; fig,ax=plt.subplots(figsize=(8,7)); ax.barh(d.Gene,d.Percent,color=d.NCG6_status.map({'Known':'#00796b','Candidate':'#4977a8'})); ax.set(xlabel='Patients with mutation (%)',title=f'NCG 6 recurrence ({n} patients)'); from matplotlib.patches import Patch
ax.legend(handles=[Patch(color='#00796b',label='Known'),Patch(color='#4977a8',label='Candidate')]); save(fig,'cancer_gene_recurrence')
e=read('pathway_enrichment').nsmallest(15,'FDR').iloc[::-1]; fig,ax=plt.subplots(figsize=(10,8)); sc=ax.scatter(e.Fold,range(len(e)),s=20+e.Overlap,c=-np.log10(e.FDR.clip(lower=1e-300)),cmap='viridis'); ax.set_yticks(range(len(e)),[label(x) for x in e.Pathway],fontsize=8); ax.set(xlabel='Fold enrichment',title='Curated cancer gene overrepresentation\nConditional on observed mutated genes'); fig.colorbar(sc,ax=ax,label='−log10(FDR)'); save(fig,'pathway_enrichment')
d=read('pathway_summary').nlargest(15,'Patients_mutated').iloc[::-1]; fig,ax=plt.subplots(figsize=(10,8)); ax.barh(range(len(d)),d.Percent); ax.set_yticks(range(len(d)),[label(x) for x in d.Pathway],fontsize=8); ax.set(xlabel='Patients with ≥1 member gene mutation (%)',title='Pathway mutation prevalence (not activation)'); save(fig,'pathway_mutation_frequency')
m=read('pathway_patient_matrix'); names=e.Pathway.tolist(); mat=m[m.Pathway.isin(names)].pivot(index='Pathway',columns='Patient_ID',values='Mutated').loc[names]; counts=pd.read_csv(Path(a.baseline)/'focused_patient_counts.tsv',sep='\t').sort_values('Mutation_Count',ascending=False); mat=mat[counts.Patient_ID]; fig,ax=plt.subplots(figsize=(12,7)); ax.imshow(mat,aspect='auto',interpolation='nearest',cmap='Greys',vmin=0,vmax=1); ax.set_yticks(range(len(mat)),[label(x) for x in mat.index],fontsize=8); ax.set(xlabel='Patients ordered by decreasing mutation count',title='Mutation profiles of top enriched pathways'); ax.set_xticks([]); save(fig,'pathway_heatmap')
b=pd.read_csv(Path(a.baseline)/'cooccurrence.tsv',sep='\t'); print('Baseline columns:',list(b)); q=next(c for c in b if c.lower()=='fdr'); adj=read('adjusted_cooccurrence'); fig,ax=plt.subplots(figsize=(6,4)); vals=[sum(b[q]<.05),sum(adj.FDR<.05)]; bars=ax.bar(['Unadjusted','Adjusted'],vals); ax.bar_label(bars); ax.set(ylabel='Pairs with FDR < 0.05',title='Gene-pair associations (435 tests each)',ylim=(0,435)); save(fig,'cooccurrence_comparison')
fig,ax=plt.subplots(figsize=(7,3)); vals=cohort.Status.value_counts(); bars=ax.barh(['Mutation observed','Empty masked MAF'],[vals.get('mutation_observed',0),vals.get('empty_masked_maf',0)]); ax.bar_label(bars); ax.set(xlim=(0,480),xlabel='Identified patients',title=f'Cohort accounting: {len(cohort)} identified patients'); save(fig,'cohort_accounting')
