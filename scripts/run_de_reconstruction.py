#!/usr/bin/env python3
"""Reproduce three historical F4-vs-F0 PyDESeq2 contrasts from local count matrices.
No modification to original data, output goes to results/reproducibility_audit/de_v5.
"""
import argparse
from pathlib import Path
import json, sys
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
import importlib.metadata

TARGET = 'ENSG00000181577'
REFERENCE = {
    'GSE135251_full': ('GSE135251_F4_vs_F0_full_DESeq2.csv', 60),
    'GSE135251_disease_only': ('GSE135251_F4_vs_F0_disease_only.csv', 52),
    'GSE162694_age_sex_adjusted': ('GSE162694_F4_vs_F0_DESeq2.csv', 47),
}


def prepare_135(root):
    source = root/'data/processed/GSE135251/GSE135251_counts_matrix.npz'
    with np.load(source, allow_pickle=False) as z:
        counts=z['counts']; genes=z['gene_ids'].astype(str); samples=z['sample_ids'].astype(str)
    meta=pd.read_csv(root/'data/processed/GSE135251/GSE135251_metadata_clean.csv')
    assert meta['geo_accession'].is_unique and len(meta)==216
    meta=meta.set_index('geo_accession')
    assert set(samples)==set(meta.index)
    # Historical code used metadata sample order, not count matrix column order.
    sel=meta.loc[meta['fibrosis_stage'].isin([0,4])].copy()
    assert len(sel)==60
    pos=pd.Index(samples).get_indexer(sel.index)
    assert (pos>=0).all()
    df=pd.DataFrame(counts[:,pos].T, index=sel.index,columns=genes)
    df.columns=df.columns.str.split('.').str[0]
    assert df.columns.is_unique
    filt=(df.sum(axis=0)>=10)&((df>0).sum(axis=0)>=3)
    df=df.loc[:,filt]
    sel['condition']='F'+sel['fibrosis_stage'].astype(int).astype(str)
    assert TARGET in df.columns
    return df,sel


def prepare_162(root):
    p=root/'data/raw/GSE162694_raw_counts.csv.gz'
    counts=pd.read_csv(p,index_col=0)
    counts.index=counts.index.astype(str).str.split('.').str[0]
    assert counts.index.is_unique
    meta=pd.read_csv(root/'data/processed/GSE162694_metadata_aligned.csv')
    assert meta['sample_id'].is_unique
    meta=meta.set_index('sample_id')
    assert set(meta.index)==set(counts.columns)
    # Historical code selected counts in matrix order.
    meta=meta.loc[counts.columns]
    sel=meta.loc[meta['fibrosis_stage'].isin([0,4])].copy()
    assert len(sel)==47
    sel['condition']='F'+sel['fibrosis_stage'].astype(int).astype(str)
    sel['age']=pd.to_numeric(sel['age'],errors='raise')
    sel['age_centered']=sel['age']-sel['age'].mean()
    assert sel[['age_centered','sex','condition']].notna().all().all()
    df=counts.loc[:,sel.index].T
    filt=(df.sum(axis=0)>=10)&((df>0).sum(axis=0)>=3)
    df=df.loc[:,filt].astype(int)
    assert TARGET in df.columns
    return df,sel


def run_one(label,counts,metadata,design,root,out):
    inference=DefaultInference(n_cpus=2)
    print(f'\nRUN {label}: samples={len(metadata)}, genes={counts.shape[1]}, design={design}',flush=True)
    assert counts.index.equals(metadata.index)
    dds=DeseqDataSet(counts=counts,metadata=metadata,design=design,inference=inference,refit_cooks=True,low_memory=True)
    dds.deseq2()
    stats=DeseqStats(dds,contrast=['condition','F4','F0'],inference=inference,alpha=0.05)
    stats.summary()
    result=stats.results_df
    assert TARGET in result.index
    row=result.loc[TARGET]
    ref_file=REFERENCE[label][0]
    reference=pd.read_csv(root/'results'/ref_file,index_col=0).loc[TARGET]
    fields=['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']
    audit={'contrast':label,'n':len(metadata),'n_f0':int((metadata['condition']=='F0').sum()),'n_f4':int((metadata['condition']=='F4').sum()),'genes_after_filter':counts.shape[1],'design':design,'pydeseq2':importlib.metadata.version('pydeseq2')}
    for field in fields:
        new=float(row[field]); old=float(reference[field]);audit[field+'_new']=new;audit[field+'_historical']=old
        audit[field+'_absolute_difference']=abs(new-old) if np.isfinite(new) and np.isfinite(old) else None
    # Fixed tolerance for log2FC and padj; historical fits can diverge by version.
    audit['match_log2fc']=bool(np.isclose(row['log2FoldChange'],reference['log2FoldChange'],atol=0.01,rtol=0))
    audit['match_padj']=bool(np.isclose(row['padj'],reference['padj'],atol=1e-7,rtol=.05))
    result.to_csv(out/(label+'_DE_results.csv'))
    print('RESULT:',json.dumps(audit,indent=2),flush=True)
    return audit


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--project',type=Path,required=True)
    parser.add_argument('--only',choices=['all','135251_full','135251_disease_only','162694'],default='all')
    args=parser.parse_args();root=args.project.expanduser().resolve()
    out=root/'results/reproducibility_audit/de_v5';out.mkdir(parents=True,exist_ok=True)
    reports=[]
    if args.only in ('all','135251_full','135251_disease_only'):
        counts,meta=prepare_135(root)
        if args.only in ('all','135251_full'):
            reports.append(run_one('GSE135251_full',counts,meta,'~condition',root,out))
        if args.only in ('all','135251_disease_only'):
            chosen=meta['disease'].astype(str).eq('NAFLD')
            reports.append(run_one('GSE135251_disease_only',counts.loc[chosen],meta.loc[chosen],'~condition',root,out))
    if args.only in ('all','162694'):
        counts,meta=prepare_162(root)
        reports.append(run_one('GSE162694_age_sex_adjusted',counts,meta,'~age_centered + sex + condition',root,out))
    pd.DataFrame(reports).to_csv(out/'Cell57_DE_Reconstruction_Audit.csv',index=False)
    print('\nSaved:',out/'Cell57_DE_Reconstruction_Audit.csv')
    print('Source data and historical results were not modified.')
    if not all(x['match_log2fc'] and x['match_padj'] for x in reports):
        print('WARNING: at least one historical comparison differs. Inspect audit.');sys.exit(2)

if __name__=='__main__':main()
