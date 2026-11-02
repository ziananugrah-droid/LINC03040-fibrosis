#!/usr/bin/env python3
"""Run three cohort primary correlations directly from original local matrices."""
import argparse,sys,csv
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.bulk_loading import load_135251,load_162694,load_130970_tpm
from src.bulk_normalization import normalize_target

EXPECTED={'GSE135251':(206,0.435993776), 'GSE162694':(112,0.264226945),'GSE130970':(78,0.4314256)}

def correlate(stages,values):
    obj=spearmanr(stages,values)
    return float(obj.statistic),float(obj.pvalue)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',type=Path,default=Path.home()/'Documents/LINC03040_fibrosis')
    parser.add_argument('--out',type=Path,default=None)
    args=parser.parse_args()
    root=args.project.expanduser().resolve()
    report=[]
    for cohort,loader in [('GSE135251',load_135251),('GSE162694',load_162694),('GSE130970',load_130970_tpm)]:
        try:
            if cohort=='GSE130970':
                x,stages,samples=loader(root); eligible='n/a (TPM)'
            else:
                counts,target,stages,samples=loader(root)
                x,_,eligible=normalize_target(counts,target)
            rho,p=correlate(stages,x)
            rho_no_f4,p_no_f4=correlate(stages[stages<4],x[stages<4])
            n_target,r_target=EXPECTED[cohort]
            result={'cohort':cohort,'n':len(stages),'rho':rho,'pvalue':p,'n_no_f4':int((stages<4).sum()),'rho_no_f4':rho_no_f4,'p_no_f4':p_no_f4,'eligible_genes':eligible,'match_expected':len(stages)==n_target and abs(rho-r_target)<1e-6,'status':'PASS'}
            if not result['match_expected']: result['status']='MISMATCH'
        except Exception as exc:
            result={'cohort':cohort,'status':'ERROR','error':repr(exc)}
        report.append(result)
        print(result)
    dest=args.out or root/'results/reproducibility_audit/Cell54_Bulk_Reconstruction.csv'
    dest.parent.mkdir(parents=True,exist_ok=True)
    keys=sorted(set().union(*(set(r) for r in report)))
    with dest.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(report)
    print('Report:',dest)
    if any(x['status']!='PASS' for x in report): sys.exit(1)

if __name__=='__main__':main()
