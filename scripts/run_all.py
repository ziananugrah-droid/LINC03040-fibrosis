#!/usr/bin/env python3
"""Run validated pipeline modules; separately capture logs, return codes, and run report.

Default mode runs correlation, bootstrap, DE and single-cell in sequence. Exits
non-zero if any stage fails; does not conceal errors or skip failures silently.
"""
import argparse, json, os, subprocess, sys, time, importlib.metadata
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
STEPS={
 'bulk': ['scripts/run_bulk_reconstruction.py'],
 'bootstrap':['scripts/run_bootstrap_reconstruction.py'],
 'de':['scripts/run_de_reconstruction.py'],
 'singlecell':['scripts/run_singlecell.py'],
}

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--project',type=Path,required=True,help='Local LINC03040_fibrosis data project root')
 p.add_argument('--steps',nargs='+',choices=list(STEPS),default=list(STEPS))
 p.add_argument('--n-boot',type=int,default=5000)
 p.add_argument('--continue-on-error',action='store_true')
 args=p.parse_args()
 project=args.project.expanduser().resolve()
 if not (project/'data').is_dir(): p.error(f'Data directory missing: {project / "data"}')
 audit=project/'results/reproducibility_audit';audit.mkdir(parents=True,exist_ok=True)
 out=audit/'integrated_v1';out.mkdir(parents=True,exist_ok=True)
 report={'scope':'Processed-source matrices to target statistics; external cell annotations; not FASTQ or de novo annotation',
         'project_root':str(project),'started_utc':datetime.now(timezone.utc).isoformat(),
         'python':sys.version,'steps':[]}
 for key in args.steps:
  cmd=[sys.executable,str(ROOT/STEPS[key][0]),'--project',str(project)]
  if key=='bootstrap':cmd.extend(['--n-boot',str(args.n_boot)])
  logfile=out/(key+'.log')
  print(f'\n==== {key.upper()} ====',flush=True)
  started=time.monotonic()
  with logfile.open('w',encoding='utf-8') as fh:
   proc=subprocess.run(cmd,cwd=ROOT,stdout=fh,stderr=subprocess.STDOUT,check=False)
  entry={'step':key,'returncode':proc.returncode,'status':'PASS' if proc.returncode==0 else 'FAIL',
         'duration_seconds':round(time.monotonic()-started,1),'log':str(logfile)}
  report['steps'].append(entry);print(json.dumps(entry),flush=True)
  if proc.returncode!=0:
   print('Failure tail:')
   print('\n'.join(logfile.read_text(errors='replace').splitlines()[-30:]))
   if not args.continue_on_error:break
 report['finished_utc']=datetime.now(timezone.utc).isoformat()
 report['status']='PASS' if len(report['steps'])==len(args.steps) and all(x['returncode']==0 for x in report['steps']) else 'FAIL'
 dest=out/'Integrated_Run_Report.json';dest.write_text(json.dumps(report,indent=2),encoding='utf-8')
 print('\nREPORT:',dest,'STATUS:',report['status'])
 return 0 if report['status']=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
