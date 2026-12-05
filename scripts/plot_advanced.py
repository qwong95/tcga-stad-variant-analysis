import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(); p.add_argument('input'); p.add_argument('output'); a=p.parse_args(); src=Path(a.input); out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
for name,label in [('adjusted_gene_analysis','Gene'),('adjusted_cooccurrence','Gene_A')]:
    d=pd.read_csv(src/(name+'.tsv'),sep='\t'); d=d[d.Status=='ok'].sort_values('FDR').head(20).iloc[::-1]; labels=d[label] if label=='Gene' else d.Gene_A+' / '+d.Gene_B
    if d.empty: continue
    fig,ax=plt.subplots(figsize=(8,7)); ax.errorbar(d.OR,range(len(d)),xerr=[d.OR-d.CI_low,d.CI_high-d.OR],fmt='o'); ax.set_yticks(range(len(d)),labels); ax.set_xscale('log'); ax.axvline(1,ls='--'); ax.set_xlabel('Odds ratio (95% Wald CI)'); fig.tight_layout()
    for ext in ['png','svg']: fig.savefig(out/(name+'.'+ext),dpi=300)
    plt.close(fig)
