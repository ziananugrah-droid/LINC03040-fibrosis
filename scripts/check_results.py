#!/usr/bin/env python3
"""Lightweight, standalone verification of previously generated audit reports."""
import argparse, json, math
from pathlib import Path
import pandas as pd

EXPECTED={'GSE135251':(.4359937758325665,206), 'GSE162694':(.2642269452091405,112),'GSE130970':(.431425633655581,78)}

def main():
 p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);args=p.parse_args()
 folder=args.project.expanduser()/'results/reproducibility_audit'
 report={};errors=[]
 b=pd.read_csv(folder/'Cell54_Bulk_Reconstruction.csv').set_index('cohort')
 for cohort,(rho,n) in EXPECTED.items():
  ok=bool(cohort in b.index and int(b.loc[cohort,'n'])==n and abs(float(b.loc[cohort,'rho'])-rho)<1e-7 and b.loc[cohort,'status']=='PASS')
  report['bulk_'+cohort]=ok
 c=pd.read_csv(folder/'Cell55_Bootstrap_From_Matrices.csv').set_index('cohort')
 for cohort in EXPECTED:
  row=c.loc[cohort];report['bootstrap_'+cohort]=bool(int(row['valid_draws'])==5000 and float(row['bootstrap_ci_low'])<float(row['rho'])<float(row['bootstrap_ci_high']))
 d=pd.read_csv(folder/'de_v5/Cell57_DE_Reconstruction_Audit.csv')
 report['de_three_contrasts']=bool(len(d)==3 and d['match_log2fc'].astype(str).str.lower().eq('true').all() and d['match_padj'].astype(str).str.lower().eq('true').all())
 s=json.loads((folder/'Cell62_OneShot_SingleCell_Report.json').read_text())
 report['singlecell']=bool(s['status']=='PASS' and len(s['datasets'])==2 and all(s['checks'].values()))
 print(json.dumps({'checks':report,'status':'PASS' if all(report.values()) else 'FAIL'},indent=2))
 return 0 if all(report.values()) else 2
if __name__=='__main__':raise SystemExit(main())
