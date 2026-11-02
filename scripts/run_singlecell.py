#!/usr/bin/env python3
"""One-shot, read-only, gene-level reconstruction from original scRNA matrices.
Uses original cell/cluster annotations, not independent lineage re-annotation.
"""
import argparse, csv, gzip, itertools, json, math, re, shlex, traceback
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import fisher_exact

TARGET='ENSG00000181577'
BILIARY={4,7,24,39}  # historical, requires original publication annotation validation

def op(path):
    return gzip.open(path,'rt',newline='') if str(path).endswith('.gz') else open(path,'rt',newline='')

def normalize_library(s):
    # Compare full library identity: donor and CD45 +/- and A/B fraction.
    s=str(s).strip().lower()
    s=re.sub(r'^gsm\d+_', '', s)
    s=s.replace(' ', '').replace('_','').replace('-1','') if False else s
    return re.sub(r'[^a-z0-9+\-]', '', s)  # preserve hyphen, +, A/B

def normalize_barcode(s):
    s=str(s).strip().upper()
    return re.sub(r'-1$', '', s)

def run_atlas(root):
    raw=root/'data/raw/GSE124395'
    cluster_path=raw/'GSE124395_clusterpartition.txt.gz'
    expr_path=raw/'GSE124395_Normalhumanlivercellatlasdata.txt.gz'
    cluster={}
    with op(cluster_path) as fh:
        for n,line in enumerate(fh):
            if n==0:continue
            parts=shlex.split(line)
            if len(parts)!=2:raise ValueError(f'Bad cluster row {n+1}: {parts[:3]}')
            ident,cl=parts
            if ident in cluster:raise ValueError('Duplicate cluster ID: '+ident)
            cluster[ident]=int(float(cl))
    hit=[]
    with op(expr_path) as fh:
        r=csv.reader(fh,delimiter='\t',quotechar='"')
        cell_ids=next(r)
        for n,row in enumerate(r,2):
            if row and (row[0].strip().upper() in ('C6ORF223','LINC03040') or row[0].strip().split('.')[0]==TARGET):
                hit.append((row[0],row[1:],n))
    if len(hit)!=1:raise ValueError(f'Expected exactly one gene target row, found {[x[0] for x in hit]}')
    gene,vals,source_line=hit[0]
    if len(cell_ids)!=len(vals):
        if len(cell_ids)==len(vals)+1 and not cell_ids[0]:cell_ids=cell_ids[1:]
        else:raise ValueError(f'Header {len(cell_ids)} vs values {len(vals)}')
    if len(set(cell_ids))!=len(cell_ids):raise ValueError('Duplicate expression header IDs')
    ev=dict(zip(cell_ids,(float(v) for v in vals)))
    missing=set(cluster)-set(ev)
    if missing:raise ValueError(f'{len(missing)} annotated cells missing from expression; examples {sorted(missing)[:5]}')
    extra=len(set(ev)-set(cluster))
    counts=Counter(); rows=[]
    for cid,cl in cluster.items():
        v=ev[cid]
        if not math.isfinite(v):raise ValueError('Non-finite target expression')
        pos=int(v>0);bil=cl in BILIARY
        counts[(bil,'cells')]+=1; counts[(bil,'positive')]+=pos
        rows.append((cid,cl,pos,v))
    a=counts[(True,'positive')];b=counts[(True,'cells')];c=counts[(False,'positive')];d=counts[(False,'cells')]
    odds,p=fisher_exact([[a,b-a],[c,d-c]])
    return {'target_row':gene,'target_row_line':source_line,'original_expression_cells':len(ev),
            'annotation_cells':len(cluster),'unannotated_expression_cells_excluded':extra,
            'cluster_ids_assumed_biliary':sorted(BILIARY),
            'biliary_positive':a,'biliary_total':b,'other_positive':c,'other_total':d,
            'fisher_cell_level_odds_ratio':float(odds),'fisher_cell_level_p':float(p),
            'historical_counts_match':(a,b,c,d)==(28,1022,1,9350),
            'note':'Atlas cluster mapping is a historical assumption; Fisher is CELL-level, not donor-level.'},rows

def run_cirrhosis(root):
    raw=root/'data/raw/GSE136103'
    meta_path=root/'data/processed/GSE136103_cell_metadata.csv'
    required=['seurat_cell_id','dataset','liver','condition','annotation_lineage']
    meta=pd.read_csv(meta_path,usecols=required,dtype=str).fillna('')
    if meta['seurat_cell_id'].duplicated().any():raise ValueError('Duplicated seurat_cell_id in metadata')
    # Key by actual source library identity, not donor: multiple fractions can share barcodes.
    keys={};collisions=[];invalid=[]
    for rec in meta.itertuples(index=False):
        # pandas order follows requested data column order; use named attributes
        full=rec.seurat_cell_id
        if '_' not in full:
            invalid.append(full);continue
        lib_from_id, bc=full.rsplit('_',1)
        lib_ds=normalize_library(rec.dataset)
        lib_seurat=normalize_library(lib_from_id)
        if lib_ds!=lib_seurat:
            invalid.append({'cell':full,'dataset':rec.dataset,'prefix':lib_from_id});continue
        key=(lib_ds,normalize_barcode(bc))
        if key in keys:collisions.append((key,full,keys[key]['seurat_cell_id']))
        else:keys[key]={'seurat_cell_id':full,'dataset':rec.dataset,'donor':rec.liver,
                        'condition':rec.condition,'lineage':rec.annotation_lineage}
    if invalid:raise ValueError(f'{len(invalid)} metadata IDs/prefixes inconsistent; examples {invalid[:4]}')
    if collisions:raise ValueError(f'{len(collisions)} duplicate library+barcode keys; examples {collisions[:3]}')
    mats=sorted(raw.glob('GSM*_matrix.mtx.gz'))
    if len(mats)!=20:raise ValueError(f'Expected 20 matrices, found {len(mats)}')
    seen=set(); per_lib=[]; lineage=defaultdict(lambda:{'total':0,'positive':0,'target_umi':0});donors=defaultdict(lambda:{'total':0,'positive':0,'target_umi':0,'condition':set()})
    n_raw=0; n_raw_pos=0; rows=[]; mismatches=[]
    for mat in mats:
        source=mat.name.removesuffix('_matrix.mtx.gz')
        lib_label=re.sub(r'^GSM\d+_', '',source)
        library=normalize_library(lib_label)
        genes=raw/(source+'_genes.tsv.gz');barcodes=raw/(source+'_barcodes.tsv.gz')
        if not genes.exists() or not barcodes.exists():raise FileNotFoundError(f'Missing pair for {source}')
        with op(genes) as fh:
            target_indexes=[i for i,line in enumerate(fh) if line.split('\t',1)[0].split('.')[0]==TARGET]
        if len(target_indexes)!=1:raise ValueError(f'{source}: target indices={target_indexes}')
        with op(barcodes) as fh:bc=[normalize_barcode(x) for x in fh]
        if len(bc)!=len(set(bc)):raise ValueError(f'{source}: repeated barcodes within library')
        # Sparse per library; never concatenate dense matrices.
        m=mmread(str(mat)).tocsr()
        if m.shape[1]!=len(bc):raise ValueError(f'{source}: bad matrix/barcode shape {m.shape} / {len(bc)}')
        gcounts=np.asarray(m.getrow(target_indexes[0]).toarray()).ravel()
        del m
        if (gcounts<0).any() or (gcounts!=np.floor(gcounts)).any():raise ValueError(f'{source}: unexpected target counts')
        count_matched=0;count_pos=0;count_umi=0;rawpos=int((gcounts>0).sum())
        for barcode,v in zip(bc,gcounts):
            key=(library,barcode)
            if key not in keys:continue  # raw cell not retained in processed annotated metadata
            if key in seen:raise ValueError(f'Duplicate matching raw key: {key}')
            seen.add(key);rec=keys[key];cnt=int(v);pos=int(cnt>0)
            lineage[rec['lineage']]['total']+=1
            lineage[rec['lineage']]['positive']+=pos
            lineage[rec['lineage']]['target_umi']+=cnt
            k=rec['donor'];
            if any(x!=rec['condition'] for x in donors[k]['condition']):raise ValueError(f'Donor has two conditions: {k}')
            donors[k]['condition'].add(rec['condition'])
            if rec['lineage'].lower()=='cholangiocytes':
                donors[k]['total']+=1;donors[k]['positive']+=pos;donors[k]['target_umi']+=cnt
            rows.append((rec['seurat_cell_id'],source,rec['donor'],rec['condition'],rec['lineage'],cnt,pos))
            count_matched+=1;count_pos+=pos;count_umi+=cnt
        n_raw+=len(bc);n_raw_pos+=rawpos
        per_lib.append({'source':source,'raw_cells':len(bc),'raw_target_positive':rawpos,
                        'annotated_matched':count_matched,'annotated_positive':count_pos,
                        'annotated_umi':count_umi,'raw_unannotated':len(bc)-count_matched})
        print(f'{source}: annotated {count_matched}/{len(bc)}; positive {count_pos}',flush=True)
    unmatched=set(keys)-seen
    chol=lineage.get('Cholangiocytes',{'total':0,'positive':0,'target_umi':0})
    donor_rows=[{'liver':d,'condition':next(iter(s['condition'])) if s['condition'] else 'UNKNOWN',
                'total':s['total'],'positive':s['positive'],'target_umi':s['target_umi'],
                'detection_pct':100*s['positive']/s['total'] if s['total'] else None}
                for d,s in sorted(donors.items())]
    evals=[r for r in donor_rows if r['total']>0]
    healthy=[r for r in evals if r['condition'].lower() in ('uninjured','healthy','control')]
    cirrh=[r for r in evals if r['condition'].lower()=='cirrhotic']
    exact=None
    if len(evals)==9 and len(healthy)==5 and len(cirrh)==4:
        vals=np.array([x['detection_pct'] for x in evals]);labels=np.array([x['condition'].lower()=='cirrhotic' for x in evals]);
        observed=float(vals[labels].mean()-vals[~labels].mean())
        diffs=[]
        for sel in itertools.combinations(range(9),4):
            mask=np.zeros(9,dtype=bool);mask[list(sel)]=True
            diffs.append(float(vals[mask].mean()-vals[~mask].mean()))
        exact={'observed_difference_percentage_points':observed,'permutations':len(diffs),
               'p_two_sided':float(np.mean(np.abs(diffs)>=abs(observed)-1e-12)),
               'historical_match':abs(observed-(-0.5669703701170654))<1e-9 and abs(float(np.mean(np.abs(diffs)>=abs(observed)-1e-12))-0.6587301587301587)<1e-12}
    return {'libraries':len(mats),'raw_library_cells':n_raw,'raw_library_target_positive':n_raw_pos,
            'metadata_total':len(meta),'metadata_unique_keys':len(keys),'annotated_matched':len(seen),
            'metadata_unmatched':len(unmatched),'metadata_unmatched_example':list(map(str,sorted(unmatched)[:8])),
            'lineages':dict(lineage),'cholangiocytes':chol,
            'historical_chol_count_match':(chol['total'],chol['positive'])==(3369,84),
            'donor_cholangiocyte_rows':donor_rows,'donor_permutation':exact,
            'library_summary':per_lib,
            'note':'Lineages and donor assignments are from existing processed metadata; not independent reannotation.'},rows

def main():
    p=argparse.ArgumentParser();p.add_argument('--project',required=True,type=Path);args=p.parse_args();root=args.project.expanduser().resolve()
    out=root/'results/reproducibility_audit';out.mkdir(parents=True,exist_ok=True)
    report={'scope':'Raw target-expression reconstruction joined to pre-existing cluster/lineage annotations; not original cell QC or annotation reproduction',
            'datasets':{},'errors':{},'checks':{},'status':'INCOMPLETE'}
    for name,func in [('GSE124395',run_atlas),('GSE136103',run_cirrhosis)]:
        try:
            print('Running',name,flush=True)
            result,cellrows=func(root);report['datasets'][name]=result
            if name=='GSE124395':
                fp=out/'Cell62_GSE124395_Annotated_Cell_Target.csv'
                pd.DataFrame(cellrows,columns=['cell_id','cluster','positive','expression']).to_csv(fp,index=False)
                report['checks']['atlas_28_1022_1_9350']=result['historical_counts_match']
            else:
                fp=out/'Cell62_GSE136103_Annotated_Cell_Target.csv'
                pd.DataFrame(cellrows,columns=['seurat_cell_id','source_library','donor','condition','lineage','target_umi','positive']).to_csv(fp,index=False)
                report['checks']['cirrhosis_84_3369']=result['historical_chol_count_match']
                report['checks']['metadata_all_58358_matched']=result['annotated_matched']==58358 and result['metadata_unmatched']==0
                perm=result['donor_permutation']
                report['checks']['donor_permutation']=bool(perm and perm['historical_match'])
            print(name, 'completed; cell table:',fp,flush=True)
        except Exception as exc:
            report['errors'][name]={'message':str(exc),'traceback':traceback.format_exc()}
            print(name,'ERROR:',exc,flush=True)
    report['status']='PASS' if not report['errors'] and report['checks'] and all(report['checks'].values()) else 'REVIEW_REQUIRED'
    dest=out/'Cell62_OneShot_SingleCell_Report.json';dest.write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
    print('\nFINAL STATUS:',report['status'],'CHECKS:',report['checks'])
    print('Report:',dest)
    return 0 if report['status']=='PASS' else 2
if __name__=='__main__':raise SystemExit(main())
