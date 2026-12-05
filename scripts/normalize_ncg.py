"""Normalize NCG 6 by Entrez ID; targeted septin alias repairs, not global HGNC mapping."""
import argparse, datetime
from pathlib import Path
import pandas as pd
import openpyxl

def normalize(source, dest):
    w=openpyxl.load_workbook(source,read_only=True,data_only=True)
    known={r[0] for r in list(w.worksheets[2].values)[1:]}
    literature=list(w.worksheets[0].values)[1:]
    assert known=={r[0] for r in literature if r[3]=='Known Cancer'}
    repairs={5413:'SEPTIN5',10801:'SEPTIN9',23157:'SEPTIN6',124404:'SEPTIN12'}
    rows={}
    for eid,symbol,*_ in literature:
        gene=repairs.get(eid,symbol)
        assert isinstance(gene,str) and gene and not isinstance(gene,datetime.date)
        row=(gene,'Known' if eid in known else 'Candidate',eid,str(symbol))
        assert eid not in rows or rows[eid]==row
        rows[eid]=row
    d=pd.DataFrame(rows.values(),columns=['Gene','NCG6_status','Entrez_ID','Original_symbol']).sort_values('Gene')
    assert len(d)==2372 and not d.Gene.duplicated().any() and sum(d.NCG6_status=='Known')==711
    Path(dest).parent.mkdir(parents=True,exist_ok=True); d.to_csv(dest,sep='\t',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('workbook'); p.add_argument('output'); a=p.parse_args(); normalize(a.workbook,a.output)
