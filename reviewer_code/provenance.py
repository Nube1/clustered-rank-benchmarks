"""Audit the private source archive's frozen normalized label/score joins.
No variant identifiers or row-level data leave this script."""
from pathlib import Path
import argparse,hashlib,json,io,zipfile
import pandas as pd,numpy as np
from source_contract import digest,SOURCE_SHA256,PREDICTORS

ARCHIVE_SHA256='1e63d31a2654ba508bff7ad837cee3d1a0ef479b72f3a49f9893db5474f95288'
PREFIX='haemophilia-endpoint-benchmark/'
def audit(path):
    if digest(path)!=ARCHIVE_SHA256:raise ValueError("Archive hash mismatch")
    manifest={}
    with zipfile.ZipFile(path) as z:
        def read(name):
            data=z.read(PREFIX+name);manifest[name]={'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)};return data
        def csv(name):return pd.read_csv(io.BytesIO(read(name)))
        mapped_raw=read('peer_revision/results/matched_benchmark_variants.csv')
        assert hashlib.sha256(mapped_raw).hexdigest()==SOURCE_SHA256
        d=pd.read_csv(io.BytesIO(mapped_raw));labels=csv('closure/results/cdc_variant_severity.csv')
        scores=csv('peer_revision/results/revel_by_substitution.csv')
        flow=csv('closure/results/cdc_mapping_flow.csv')
        source_manifest=csv('closure/results/source_manifest.csv')
        version=read('peer_revision/inputs/revel_version.txt').decode().strip()
        out={}
        for gene,prefix in [('F8','extension/inputs/F8'),('F9','remaining/inputs/canonical/F9')]:
            am=csv(prefix+'_am.raw')
            conf=json.loads(read(prefix+'_confidence.raw'))
            canonical=json.loads(read(prefix+'.json'))['sequence']
            l=labels[(labels.gene==gene)&(labels.n_flags==1)&~labels.mild_flag.astype(bool)].copy()
            l['dataset']='CDC';l['label']=l.severe_flag.astype(int)
            l=l.merge(scores,on=['dataset','gene','mutation'],how='left',validate='one_to_one')
            l=l.dropna(subset=PREDICTORS).sort_values('mutation').reset_index(drop=True)
            m=d[(d.dataset=='CDC')&(d.gene==gene)&~d.mild_flag.astype(bool)].dropna(subset=PREDICTORS).sort_values('mutation').reset_index(drop=True)
            assert l[['mutation','pos','label']].equals(m[['mutation','pos','label']])
            for p in PREDICTORS:assert np.allclose(l[p],m[p],rtol=0,atol=1e-12)
            ams=am.set_index('protein_variant').am_pathogenicity
            cp=pd.Series(conf['confidenceScore'],index=conf['residueNumber'])
            assert np.allclose(m.mutation.map(ams),m.AlphaMissense,rtol=0,atol=1e-12)
            assert np.allclose(m.pos.map(cp),m.pLDDT,rtol=0,atol=1e-12)
            assert all(canonical[pos-1]==mut[0] for mut,pos in zip(m.mutation,m.pos))
            out[gene]=dict(mapped_rows=len(m),positive=int(m.label.sum()),score_join_matches={k:len(m) for k in PREDICTORS},direct_AM_matches=len(m),direct_pLDDT_matches=len(m),reference_residue_matches=len(m),normalized_rows=int((labels.gene==gene).sum()),source_flow=flow[flow.gene==gene].drop(columns='gene').iloc[0].astype(int).to_dict())
        cdc=source_manifest[source_manifest.file.isin(['CHAMP.xlsx','CHBMP.xlsx','F8_v4.gb','F9_v4.gb'])].to_dict(orient='records')
        return dict(archive_sha256=ARCHIVE_SHA256,matched_sha256=SOURCE_SHA256,cohorts=out,files=manifest,archived_source_manifest=cdc,archived_revel_version=version,limitations='Matches the frozen normalized label table, score join and frozen canonical AM/pLDDT records. Raw CDC workbook extraction and original prediction-training overlap were not independently reconstructed; upstream manifest entries are historical assertions, not fresh downloads.')
def main():
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    a.output.write_text(json.dumps(audit(a.archive),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
