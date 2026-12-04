import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
p=argparse.ArgumentParser(); p.add_argument('input',type=Path); p.add_argument('output',type=Path); a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
def read(n): return pd.read_csv(a.input/(n+'.tsv'),sep='\t')
def save(n):
    plt.tight_layout(); plt.savefig(a.output/(n+'.png'),dpi=300); plt.savefig(a.output/(n+'.svg')); plt.close()
g=read('gene_mutation_frequency').head(30).iloc[::-1]; plt.figure(figsize=(8,9)); plt.barh(g.Hugo_Symbol,g.Percent); plt.xlabel('Observed eligible patients (%)'); save('gene_frequency')
b=read('focused_patient_counts'); plt.figure(); plt.hist(np.log10(b.Mutation_Count+1),bins=30); plt.xlabel('log10(focused mutation count + 1)'); plt.ylabel('Patients'); save('mutation_counts')
c=read('mutation_classification').sort_values('Validated_annotations'); plt.figure(figsize=(8,7)); plt.barh(c.Category,c.Validated_annotations); plt.xlabel('Validated annotations'); save('consequences')
v=read('variant_allele_frequency'); plt.figure(); plt.hist(pd.to_numeric(v.VAF,errors='coerce').dropna(),bins=40); plt.xlabel('Variant allele frequency'); plt.ylabel('Annotations'); save('vaf')
m=read('patient_gene_matrix').set_index('Patient_ID'); order=b.sort_values(['Mutation_Count','Patient_ID'],ascending=[False,True]).Patient_ID; m=m.reindex(order); cells=read('oncoplot_data'); classes=sorted(set(cells.Classifications.dropna().loc[lambda s: ~s.str.contains(';')]))+['Multiple']; lookup={k:i+1 for i,k in enumerate(classes)}; mat=np.zeros((len(m.columns),len(m)),dtype=int); pi={k:i for i,k in enumerate(m.index)}; gi={k:i for i,k in enumerate(m.columns)}
for r in cells.itertuples():
    if r.Patient_ID in pi and r.Hugo_Symbol in gi: mat[gi[r.Hugo_Symbol],pi[r.Patient_ID]]=lookup['Multiple' if ';' in r.Classifications else r.Classifications]
colors=['#eeeeee']+list(plt.get_cmap('tab20').colors[:len(classes)]); fig,ax=plt.subplots(figsize=(15,8)); ax.imshow(mat,aspect='auto',interpolation='nearest',cmap=ListedColormap(colors),vmin=0,vmax=len(classes)); ax.set_yticks(range(len(m.columns)),m.columns); ax.set_xlabel('Patients ordered by focused mutation count'); ax.set_xticks([]); ax.legend(handles=[Patch(color=colors[i+1],label=k) for i,k in enumerate(classes)],loc='upper center',bbox_to_anchor=(.5,-.06),ncol=4,fontsize=8); save('oncoplot')
for name in ['mutation_spectrum','gene_group_comparison','cooccurrence']:
    if not (a.input/(name+'.tsv')).exists(): continue
    t=read(name)
    if name=='mutation_spectrum': plt.figure(); plt.bar(t.Substitution,t.Count); plt.ylabel('Unique events')
    elif name=='gene_group_comparison':
        t=t.sort_values('FDR').head(20); y=np.arange(len(t)); plt.figure(figsize=(8,8)); plt.barh(y-.2,100*t.High_mutated/t.High_total,height=.4,label='High'); plt.barh(y+.2,100*t.Lower_mutated/t.Lower_total,height=.4,label='Lower'); plt.yticks(y,t.Gene); plt.xlabel('Patients mutated (%)'); plt.legend()
    else:
        genes=list(m.columns); z=pd.DataFrame(np.nan,index=genes,columns=genes)
        for r in t.itertuples(): z.loc[r.Gene_A,r.Gene_B]=z.loc[r.Gene_B,r.Gene_A]=np.log2((r.Both+.5)*(r.Neither+.5)/((r.A_only+.5)*(r.B_only+.5)))
        plt.figure(figsize=(10,9)); plt.imshow(z,cmap='coolwarm',vmin=-4,vmax=4); plt.xticks(range(len(genes)),genes,rotation=90); plt.yticks(range(len(genes)),genes); plt.colorbar(label='Log2 odds ratio (0.5 correction)')
    save(name)
