#!/usr/bin/env python3
"""Pre-publication safety and consistency audit of the repository; report, don't silently change files."""
import argparse,json,re,hashlib
from pathlib import Path

def main():
 p=argparse.ArgumentParser();p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[1]);args=p.parse_args()
 root=args.repo.resolve();issues=[];warnings=[];checked=0
 excluded={'.git','__pycache__','.pytest_cache'}
 for f in root.rglob('*'):
  if not f.is_file() or any(x in excluded for x in f.relative_to(root).parts):continue
  checked+=1; rel=str(f.relative_to(root));sz=f.stat().st_size
  if sz>20*1024*1024:issues.append({'file':rel,'issue':'Large binary >20 MiB: inspect before publishing'})
  if f.suffix.lower() in {'.fastq','.bam','.sam','.mtx','.gz','.h5ad'}:issues.append({'file':rel,'issue':'Potential raw/processed dataset included'})
  if f.suffix.lower() in {'.py','.ipynb','.md','.txt','.json','.yml','.yaml','.csv','.sh'}:
   try:text=f.read_text(encoding='utf-8')
   except UnicodeDecodeError:continue
   if rel != 'scripts/release_audit.py' and re.search(r'/Users/[^/\s\"\']+|/home/[^/\s\"\']+|/mnt/data/',text):warnings.append({'file':rel,'issue':'Absolute local filesystem path found; inspect notebook outputs'})
   if re.search(r'(?i)(github_pat_[A-Za-z0-9_]+|ghp_[A-Za-z0-9]{20,}|sk-[A-Za-z0-9]{25,})',text):issues.append({'file':rel,'issue':'Possible secret token: redact immediately'})
 for required in ['README.md','DATA_PROVENANCE.md','RELEASE_CHECKLIST.md','scripts/run_all.py','scripts/build_publication.py','scripts/release_audit.py']:
  if not (root/required).exists():issues.append({'file':required,'issue':'Missing required file'})
 result={'checked_files':checked,'blocking_issues':issues,'review_warnings':warnings,'publication_ready':False,
         'explanation':'Automated file scan is not a replacement for manual privacy, licensing, provenance, and notebook review.'}
 (root/'Release_Audit_Report.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
 print(json.dumps(result,indent=2));return 1 if issues else 0
if __name__=='__main__':raise SystemExit(main())
