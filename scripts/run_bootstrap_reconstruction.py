#!/usr/bin/env python3
"""Repeat paired percentile bootstrap using per-cohort fixed normalization.

Note: Bootstrap CI depends on input sample ORDER even with the same RNG seed.
A mismatch against historical CI can therefore mean a sample-order discrepancy,
not necessarily a biological or numerical error. We always report it, never force PASS.
"""
import argparse
import csv
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.bulk_loading import load_135251, load_162694, load_130970_tpm
from src.bulk_normalization import normalize_target

SEEDS={'GSE135251':20261103,'GSE162694':20261104,'GSE130970':20261102}
LOADERS={'GSE135251':load_135251,'GSE162694':load_162694,'GSE130970':load_130970_tpm}

def paired_bootstrap(stage,expression,n_boot,seed):
    stage=np.asarray(stage);expression=np.asarray(expression)
    rng=np.random.default_rng(seed)
    values=[]
    for _ in range(n_boot):
        idx=rng.integers(0,len(stage),len(stage))
        x=stage[idx]; y=expression[idx]
        if np.unique(x).size<2 or np.unique(y).size<2:
            continue
        rho=float(spearmanr(x,y).statistic)
        if np.isfinite(rho):values.append(rho)
    if len(values)<int(0.95*n_boot):
        raise RuntimeError('Insufficient valid bootstrap draws')
    return np.quantile(values,[0.025,0.975]),len(values)

def run(project,n_boot):
    ref_path=project/'results/LINC03040_three_cohort_bootstrap_summary.csv'
    reference=pd.read_csv(ref_path).set_index('cohort') if ref_path.exists() else None
    outputs=[]
    for cohort,loader in LOADERS.items():
        if cohort=='GSE130970':
            expression,stage,samples=loader(project)
        else:
            matrix,target,stage,samples=loader(project)
            expression,_,_=normalize_target(matrix,target)
        observed=float(spearmanr(stage,expression).statistic)
        (low,high),valid=paired_bootstrap(stage,expression,n_boot,SEEDS[cohort])
        result={'cohort':cohort,'n':len(stage),'rho':observed,'bootstrap_ci_low':float(low),
                'bootstrap_ci_high':float(high),'seed':SEEDS[cohort],
                'requested_draws':n_boot,'valid_draws':valid,
                'sample_order':'source-matrix-aligned order (see loader)',
                'method':'paired percentile bootstrap; fixed normalization'}
        if reference is not None and cohort in reference.index:
            ref=reference.loc[cohort]
            result['historical_low']=float(ref['bootstrap_ci_low'])
            result['historical_high']=float(ref['bootstrap_ci_high'])
            result['delta_low']=float(low-ref['bootstrap_ci_low'])
            result['delta_high']=float(high-ref['bootstrap_ci_high'])
            result['ci_exact_match']=bool(np.allclose([low,high],
                [ref['bootstrap_ci_low'],ref['bootstrap_ci_high']],atol=1e-8,rtol=0))
            result['primary_rho_match']=bool(abs(observed-float(ref['rho']))<1e-8)
        print(result,flush=True)
        outputs.append(result)
    return outputs

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--project',type=Path,default=Path.home()/'Documents/LINC03040_fibrosis')
    parser.add_argument('--n-boot',type=int,default=5000)
    args=parser.parse_args()
    if args.n_boot<100: parser.error('Use at least 100 iterations')
    root=args.project.expanduser().resolve()
    results=run(root,args.n_boot)
    dest=root/'results/reproducibility_audit/Cell55_Bootstrap_From_Matrices.csv'
    dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('w',newline='',encoding='utf-8') as file:
        writer=csv.DictWriter(file,fieldnames=list(dict.fromkeys(k for row in results for k in row)))
        writer.writeheader();writer.writerows(results)
    print('Report:',dest)
    if any(not r.get('primary_rho_match',True) for r in results):
        raise SystemExit('ERROR: primary correlation mismatch')
    if any(r.get('ci_exact_match') is False for r in results):
        print('NOTE: CI differs from historic result; inspect original sample ordering before claiming exact reproduction.')
if __name__=='__main__':main()
