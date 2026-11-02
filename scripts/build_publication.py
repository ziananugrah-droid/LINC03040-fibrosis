#!/usr/bin/env python3
"""Build figures/tables FROM verified pipeline audit outputs; does not fabricate unavailable source values."""
import argparse, hashlib, json, sys
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COHORTS=['GSE135251','GSE162694','GSE130970']

def require(p):
    if not p.exists(): raise FileNotFoundError(f'Required audit missing: {p}. Run scripts/run_all.py first.')
    return p

def as_bool(x):return str(x).strip().lower() in ('true','1','yes')

def draw(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=220,bbox_inches='tight')
    fig.savefig(path.with_suffix('.pdf'),bbox_inches='tight')
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--output',type=Path,default=None)
    p.add_argument('--allow-unverified',action='store_true',help='Allow plotting incomplete/non-PASS audit records (for diagnosis only).')
    args=p.parse_args(); root=args.project.expanduser().resolve()
    audit=root/'results/reproducibility_audit'
    out=(args.output or (audit/'publication_v2')).expanduser().resolve()
    figdir=out/'figures'; tabdir=out/'tables';figdir.mkdir(parents=True,exist_ok=True);tabdir.mkdir(parents=True,exist_ok=True)
    paths={'bulk':audit/'Cell54_Bulk_Reconstruction.csv','bootstrap':audit/'Cell55_Bootstrap_From_Matrices.csv',
           'de':audit/'de_v5/Cell57_DE_Reconstruction_Audit.csv','sc':audit/'Cell62_OneShot_SingleCell_Report.json',
           'integrated':audit/'integrated_v1/Integrated_Run_Report.json'}
    for path in paths.values(): require(path)
    integrated=json.loads(paths['integrated'].read_text())
    if not args.allow_unverified:
        assert integrated.get('status')=='PASS' and len(integrated.get('steps',[]))==4 and all(x['status']=='PASS' for x in integrated['steps']), 'Integrated report is not 4/4 PASS'
    bulk=pd.read_csv(paths['bulk']); boots=pd.read_csv(paths['bootstrap']); de=pd.read_csv(paths['de']); sc=json.loads(paths['sc'].read_text())
    assert set(bulk['cohort'])==set(COHORTS)==set(boots['cohort']), 'Cohort set mismatch'
    assert set(de['contrast'])=={'GSE135251_full','GSE135251_disease_only','GSE162694_age_sex_adjusted'}, 'DE contrasts mismatch'
    if not args.allow_unverified:
        assert all(bulk['status']=='PASS'), 'Bulk audit failed'
        assert all(boots['ci_exact_match'].map(as_bool)), 'Bootstrap audit failed'
        assert all(de['match_log2fc'].map(as_bool)) and all(de['match_padj'].map(as_bool)), 'DE audit failed'
        assert sc.get('status')=='PASS' and all(sc.get('checks',{}).values()), 'Single cell failed'
    main=bulk.merge(boots[['cohort','bootstrap_ci_low','bootstrap_ci_high','seed','valid_draws']],on='cohort',validate='one_to_one')
    main=main.set_index('cohort').loc[COHORTS].reset_index()
    main[['cohort','n','rho','pvalue','bootstrap_ci_low','bootstrap_ci_high','n_no_f4','rho_no_f4','p_no_f4','seed','valid_draws']].to_csv(tabdir/'Table_Bulk_Associations.csv',index=False)
    decols=['contrast','n','n_f0','n_f4','design','genes_after_filter','baseMean_new','log2FoldChange_new','lfcSE_new','stat_new','pvalue_new','padj_new','pydeseq2']
    de[decols].to_csv(tabdir/'Table_Target_Differential_Expression.csv',index=False)
    a=sc['datasets']['GSE124395'];b=sc['datasets']['GSE136103'];ch=b['cholangiocytes']
    rows=[{'dataset':'GSE124395','population':'Biliary clusters 4,7,24,39','positive':a['biliary_positive'],'total':a['biliary_total'],'scope':'cell-level; source-derived cluster mapping'},
          {'dataset':'GSE124395','population':'Other annotated clusters','positive':a['other_positive'],'total':a['other_total'],'scope':'cell-level'},
          {'dataset':'GSE136103','population':'Cholangiocytes','positive':ch['positive'],'total':ch['total'],'scope':'cell-level; published lineage annotation'}]
    pd.DataFrame(rows).to_csv(tabdir/'Table_SingleCell_Detection.csv',index=False)
    donor=pd.DataFrame(b['donor_cholangiocyte_rows']);donor.to_csv(tabdir/'Table_Cholangiocyte_Donor_Level.csv',index=False)
    pd.DataFrame([{'comparison':'Cirrhotic minus healthy donor mean detection percentage','difference_percentage_points':b['donor_permutation']['observed_difference_percentage_points'], 'p_two_sided':b['donor_permutation']['p_two_sided'],'n_permutations':b['donor_permutation']['permutations'],'n_evaluable':int((donor.total>0).sum())}]).to_csv(tabdir/'Table_Donor_Permutation.csv',index=False)
    pd.DataFrame([{'metric':'GSE124395 cell-level Fisher OR','value':a['fisher_cell_level_odds_ratio']}, {'metric':'GSE124395 cell-level Fisher p','value':a['fisher_cell_level_p']}]).to_csv(tabdir/'Table_Atlas_Fisher.csv',index=False)
    # Figure A: association with bootstrap CIs
    y=np.arange(3); fig,ax=plt.subplots(figsize=(7.5,3.5));
    ax.errorbar(main['rho'],y,xerr=[(main.rho-main.bootstrap_ci_low).to_numpy(),(main.bootstrap_ci_high-main.rho).to_numpy()],fmt='o',capsize=4)
    ax.axvline(0,ls='--',lw=.8,color='gray');ax.set_yticks(y,COHORTS);ax.invert_yaxis();ax.set_xlabel('Spearman ρ (95% paired bootstrap CI)');ax.set_title('LINC03040 and histological fibrosis stage');ax.set_xlim(-.1,.75)
    for i,r in main.iterrows():ax.text(.73,i,f'n={int(r.n)}',va='center',ha='right',fontsize=9)
    fig.tight_layout();draw(fig,figdir/'FigureA_Bulk_Association_CI')
    # Figure B: F4 sensitivity, with n and p values
    fig,ax=plt.subplots(figsize=(8,3.7)); x=np.arange(3);w=.34
    ax.bar(x-w/2,main.rho,width=w,label='All staged F0–F4')
    ax.bar(x+w/2,main.rho_no_f4,width=w,label='F0–F3 only')
    ax.set_xticks(x,COHORTS);ax.set_ylabel('Spearman ρ');ax.set_ylim(0,.56);ax.set_title('Sensitivity to F4 exclusion');ax.legend(frameon=False,fontsize=9)
    for i,r in main.iterrows():ax.text(i+w/2,float(r.rho_no_f4)+.012,f'p={r.p_no_f4:.2g}',ha='center',fontsize=8)
    fig.tight_layout();draw(fig,figdir/'FigureB_F4_Exclusion')
    # Figure C: target DE contrasts
    order=['GSE135251_full','GSE135251_disease_only','GSE162694_age_sex_adjusted'];d=de.set_index('contrast').loc[order]
    labels=['GSE135251 full','GSE135251 disease-only','GSE162694 age/sex adjusted']
    fig,ax=plt.subplots(figsize=(8,3.6));z=np.arange(3)
    ax.errorbar(d.log2FoldChange_new,z,xerr=1.96*d.lfcSE_new,fmt='o',capsize=4)
    ax.axvline(0,ls='--',color='gray',lw=.8);ax.set_yticks(z,labels);ax.invert_yaxis();ax.set_xlabel('LINC03040 log₂ fold change (F4 vs F0), Wald SE × 1.96');ax.set_title('Target differential expression (exploratory Wald intervals)')
    for i,(_,r) in enumerate(d.iterrows()):ax.text(float(r.log2FoldChange_new)+1.96*float(r.lfcSE_new)+.1,i,f'padj={r.padj_new:.2g}',fontsize=8,va='center')
    ax.set_xlim(0,7.2);fig.tight_layout();draw(fig,figdir/'FigureC_Target_DE')
    # Figure D: single-cell fractions
    fig,ax=plt.subplots(figsize=(7.5,3.6));positive=np.array([r['positive'] for r in rows]);tot=np.array([r['total'] for r in rows]);pct=100*positive/tot
    ax.barh(np.arange(3),pct);ax.set_yticks(np.arange(3),['GSE124395 biliary','GSE124395 other','GSE136103 cholangiocytes']);ax.invert_yaxis();ax.set_xlabel('Detected cells (%)');ax.set_title('C6orf223 detection among annotated cells')
    for i,(v,n,t) in enumerate(zip(pct,positive,tot)):ax.text(max(float(v),.02)+.025,i,f'{n}/{t}',va='center',fontsize=9)
    ax.set_xlim(0,max(pct)*1.5);fig.tight_layout();draw(fig,figdir/'FigureD_Cell_Detection')
    sources=[{'file':str(v),'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for v in paths.values()]
    manifest={'status':'PASS' if not args.allow_unverified else 'DIAGNOSTIC', 'inputs':sources,'figures':sorted(p.name for p in figdir.iterdir()),'tables':sorted(p.name for p in tabdir.iterdir()),
        'scope':'Derived audit outputs grounded in processed-source matrices; no raw FASTQ, no de novo annotation, no other manuscript figures asserted automated.',
        'limitations':['Fisher GSE124395 uses cells, not independent donors','Atlas biliary cluster labels from prior historical mapping','GSE136103 cell and donor annotations from processed metadata','Only LINC03040 DE concordance verified; genome-wide parity not tested','Comparisons in TPM and normalized counts are cohort-specific; not pooled']}
    (out/'Publication_Manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    (out/'PUBLICATION_NOTES.md').write_text('# Output notes\n\nFigures A–D and six CSV tables are generated from pipeline audit values, **not** newly re-estimated from matrix counts. Reproduce analyses with `scripts/run_all.py` before generation. These figures are new audit-based panels and do **not** automatically replace manuscript Figures 1–4 or supplementary figures.\n\nFigure C horizontal whiskers are Wald normal-approximation ±1.96 SE, not shrinkage intervals. Figure D plots detection fractions with no inferential independence assumption. Details and caveats are in Publication_Manifest.json.\n',encoding='utf-8')
    print(json.dumps({'status':manifest['status'],'output':str(out),'figures':len(manifest['figures']),'tables':len(manifest['tables'])},indent=2))
    return 0
if __name__=='__main__':sys.exit(main())
