"""Point-estimate decomposition of fitted and fixed scores; no inferential claims."""
from pathlib import Path
import argparse,json
import numpy as np
from sklearn.model_selection import GroupKFold
from analysis import auc,model
from source_contract import read_archive,PREDICTORS,SOURCE_SHA256

def decompose(y,s,g):
    y=np.asarray(y,dtype=int);s=np.asarray(s,dtype=float);g=np.asarray(g)
    if not (len(y)==len(s)==len(g)) or not np.isfinite(s).all():
        raise ValueError("Inconsistent or nonfinite score data")
    if not np.isin(y,[0,1]).all() or len(np.unique(y))!=2:
        raise ValueError("Binary class labels with both classes are required")
    T=int(y.sum()*(len(y)-y.sum()))
    W=0; weighted=0.; within=[]; varying=0; varying_mixed=0
    for k in np.unique(g):
        ix=g==k
        var=bool(np.ptp(s[ix])>0)
        varying+=var
        a=int(y[ix].sum());w=a*(int(ix.sum())-a)
        if w:
            v=auc(y[ix],s[ix]);W+=w;weighted+=w*v;within.append(v);varying_mixed+=var
    pooled=auc(y,s)
    return {"pooled":pooled,"within_equal":float(np.mean(within)) if within else None,
            "within_pair":weighted/W if W else None,"between":(T*pooled-weighted)/(T-W) if T>W else None,
            "T":T,"W":W,"mixed_residues":len(within),"varying_residues":varying,"varying_mixed_residues":varying_mixed}

def grouped_predictions(X,y,g):
    out=np.full(len(y),np.nan)
    for tr,te in GroupKFold(10).split(X,y,g):
        if np.intersect1d(g[tr],g[te]).size:
            raise RuntimeError("Residue leakage")
        out[te]=model().fit(X[tr],y[tr]).predict_proba(X[te])[:,1]
    if not np.isfinite(out).all(): raise RuntimeError("Missing grouped prediction")
    return out

def calculate(d):
    out={}
    for gene in ["F8","F9"]:
        z=d[d.gene==gene];X=z[PREDICTORS].to_numpy(float);y=z.label.to_numpy(int);g=z.pos.to_numpy(int)
        pred=grouped_predictions(X,y,g)
        out[gene]={
            "fixed_alpha_missense":decompose(y,X[:,0],g),
            "grouped_four_feature":decompose(y,pred,g),
            "apparent_four_feature":decompose(y,model().fit(X,y).predict_proba(X)[:,1],g),
            "residue_constant_reference":decompose(y,np.zeros(len(y)),g)
        }
    return {"source_sha256":SOURCE_SHA256,"interpretation":"Descriptive point estimates; no new hypothesis test or uncertainty interval.", "cohorts":out}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mapped_csv",type=Path);p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.write_text(json.dumps(calculate(read_archive(args.mapped_csv)),indent=2,allow_nan=False)+"\n")
if __name__=="__main__": main()
