"""Validated per-cohort input alignment, intentionally no implicit sample matching."""
from pathlib import Path
import numpy as np
import pandas as pd

TARGET_ENSEMBL = 'ENSG00000181577'
TARGET_ENTREZ = '221416'

def _check_unique(index, name):
    if pd.Index(index).has_duplicates:
        raise ValueError(f'Duplicate identifiers in {name}')

def _stage(meta, id_col):
    if id_col not in meta or 'fibrosis_stage' not in meta:
        raise ValueError(f'Missing {id_col} or fibrosis_stage in metadata')
    meta = meta.copy()
    meta['fibrosis_stage'] = pd.to_numeric(meta['fibrosis_stage'], errors='coerce')
    _check_unique(meta[id_col], 'metadata '+id_col)
    return meta.set_index(id_col)

def load_135251(root):
    root=Path(root)
    zpath=root/'data/processed/GSE135251/GSE135251_counts_matrix.npz'
    with np.load(zpath, allow_pickle=False) as z:
        matrix=z['counts']
        genes=z['gene_ids'].astype(str)
        samples=z['sample_ids'].astype(str)
    if matrix.shape != (len(genes),len(samples)):
        raise ValueError('GSE135251 matrix shape/identifiers incompatible')
    _check_unique(genes,'GSE135251 genes'); _check_unique(samples,'GSE135251 samples')
    meta=_stage(pd.read_csv(root/'data/processed/GSE135251/GSE135251_metadata_clean.csv'),'geo_accession')
    missing=set(samples)-set(meta.index)
    if missing: raise ValueError(f'GSE135251 missing metadata for {len(missing)} count columns')
    idx=meta.loc[samples]
    if TARGET_ENSEMBL not in genes: raise ValueError('Target Ensembl ID absent from counts')
    mask=idx['disease'].astype(str).str.casefold().ne('control') & idx['fibrosis_stage'].isin(range(5))
    # Assumes exactly 10 control-designated samples; verify rather than silently exclude.
    if int(mask.sum())!=206: raise ValueError(f'Expected 206 non-controls, got {mask.sum()}; inspect disease field')
    sub=matrix[:, np.asarray(mask)]
    target=sub[int(np.flatnonzero(genes==TARGET_ENSEMBL)[0]), :].astype(float)
    return sub, target, idx.loc[mask, 'fibrosis_stage'].to_numpy(dtype=int), samples[mask]

def load_162694(root):
    root=Path(root)
    cpath=root/'data/raw/GSE162694_raw_counts.csv.gz'
    frame=pd.read_csv(cpath, index_col=0)
    frame.index=frame.index.astype(str)
    frame.columns=frame.columns.astype(str)
    _check_unique(frame.index,'GSE162694 genes');_check_unique(frame.columns,'GSE162694 samples')
    meta=_stage(pd.read_csv(root/'data/processed/GSE162694_metadata_aligned.csv'),'sample_id')
    missing=set(meta.index)-set(frame.columns)
    if missing: raise ValueError(f'GSE162694 metadata IDs missing from expression matrix: {len(missing)}')
    meta=meta.loc[frame.columns]
    mask=meta['fibrosis_stage'].isin(range(5))
    if int(mask.sum())!=112: raise ValueError(f'Expected 112 histologically staged samples, got {mask.sum()}')
    if TARGET_ENSEMBL not in frame.index: raise ValueError('Target Ensembl ID absent')
    sub=frame.loc[:,mask].to_numpy(dtype=float)
    tar=frame.loc[TARGET_ENSEMBL, mask].to_numpy(dtype=float)
    if not np.isfinite(sub).all() or np.any(sub<0): raise ValueError('Invalid count data')
    return sub,tar,meta.loc[mask,'fibrosis_stage'].to_numpy(dtype=int),frame.columns[mask].to_numpy()

def load_130970_tpm(root):
    root=Path(root)
    path=root/'data/raw/GSE130970_all_sample_salmon_tximport_TPM_entrez_gene_ID.csv'
    frame=pd.read_csv(path,index_col=0)
    frame.index=frame.index.astype(str).str.replace(r'\\.0$', '', regex=True)
    frame.columns=frame.columns.astype(str)
    _check_unique(frame.index,'GSE130970 genes');_check_unique(frame.columns,'GSE130970 samples')
    meta=_stage(pd.read_csv(root/'data/processed/GSE130970_metadata_aligned.csv'),'Unnamed: 0')
    if set(frame.columns) != set(meta.index): raise ValueError('GSE130970 sample IDs do not match metadata')
    meta=meta.loc[frame.columns]
    mask=meta['fibrosis_stage'].isin(range(5))
    if int(mask.sum())!=78: raise ValueError(f'Expected 78 staged samples, got {mask.sum()}')
    if TARGET_ENTREZ not in frame.index: raise ValueError('Entrez ID 221416 absent')
    tar=frame.loc[TARGET_ENTREZ,mask].to_numpy(dtype=float)
    if not np.isfinite(tar).all() or np.any(tar<0): raise ValueError('Invalid target TPM')
    return np.log2(1+tar),meta.loc[mask,'fibrosis_stage'].to_numpy(dtype=int),frame.columns[mask].to_numpy()
