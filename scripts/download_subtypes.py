from pathlib import Path
import hashlib, urllib.request
ROOT=Path('data/reference/subtypes')
FILES=[('stad_tcga_pub_sample.tsv','stad_tcga_pub','sample','5907fad03dff1a8789dd25ac474575019a93c7d229b6780a577e15bb47d27be2'),('stad_pancan_sample.tsv','stad_tcga_pan_can_atlas_2018','sample','e082f706bbbb5ff1104389b93cdc852f9dd31019b0bcf4afcbf7d7654cb2ace1'),('stad_pancan_patient.tsv','stad_tcga_pan_can_atlas_2018','patient','e92acfd65317e19e8682460999f984f6b57d340dc38ed184bce3b6fa8411a4d5')]
if __name__=='__main__':
    ROOT.mkdir(parents=True,exist_ok=True)
    for name,study,kind,sha in FILES:
        url=f'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/{study}/data_clinical_{kind}.txt'
        with urllib.request.urlopen(url,timeout=90) as r: data=r.read()
        if hashlib.sha256(data).hexdigest()!=sha: raise ValueError(f'{name}: checksum differs from uploaded pointer; review release before accepting')
        (ROOT/name).write_bytes(data)
        print(name,len(data),sha)
