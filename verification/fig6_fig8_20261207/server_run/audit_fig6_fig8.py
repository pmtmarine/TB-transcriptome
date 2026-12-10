"""Source-bound numeric checks; never modifies historical inputs or scripts."""
from pathlib import Path
import csv, json, hashlib, sys, time, subprocess, os
from datetime import datetime, timezone
import numpy as np
from scipy import stats
import scipy

ROOT = Path(__file__).resolve().parent
DATA = Path('/home/qzj/tb_revision_windows_upload/tb_revision_downloads/extracted')
FFS = DATA / 'analysis/vep/2.geo-data/data/COCONUT/FFS'

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024), b''): h.update(b)
    return h.hexdigest()

def selected(p, genes):
    with p.open() as f:
        reader=csv.reader(f, delimiter='\t'); header=next(reader)
        rows={}
        for row in reader:
            if row and row[0] in genes:
                if row[0] in rows: raise ValueError('Duplicate gene: '+row[0])
                rows[row[0]]=np.array([float(x) if x not in ('','NA','NaN','nan') else np.nan for x in row[1:]])
    if not rows: raise ValueError('No selected genes: '+str(p))
    n=len(next(iter(rows.values())))
    samples=header[1:] if len(header)==n+1 else header
    assert len(samples)==n and len(samples)==len(set(samples))
    return samples,rows

def phenotype(p):
    rows=list(csv.reader(p.open(),delimiter='\t'))
    if rows[0][0]=='SampleID': rows=rows[1:]
    rows=[r[:2] for r in rows if len(r)>=2]
    assert len(rows)==len({r[0] for r in rows})
    return dict(rows)

def writecsv(name, rows):
    with (ROOT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def main():
    started=time.monotonic()
    if (ROOT/'audit_status.json').exists(): raise RuntimeError('Existing audit: do not overwrite')
    status={'state':'running','started_utc':datetime.now(timezone.utc).isoformat(),'pid':os.getpid(),
            'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__}
    (ROOT/'audit_status.json').write_text(json.dumps(status,indent=2))
    inputs=[];samples_out=[];results=[]
    ext=DATA/'external/TB_revision_external_files_20260707'
    configs=[('A','GSE107995',DATA/'core/COCONUT_1.TB.vs.Control/GSE107995.expr.txt',DATA/'core/COCONUT_1.TB.vs.Control/GSE107995.pheno.txt','TB','Control','3.345e-08'),
             ('B','GSE37250',ext/'GSE37250_split_gene_matrix.txt',ext/'GSE37250_pheno.txt','TB_HIV','HIV','1.400e-05'),
             ('C','GSE37250',ext/'GSE37250_split_gene_matrix.txt',ext/'GSE37250_pheno.txt','TB','HIV','7.362e-06'),
             ('D','GSE144127',ext/'GSE144127_TPM_correct_symbol.txt',ext/'GSE144127_pheno.txt','TB','Other_Disease','4.915e-12')]
    cache={}
    for panel,dataset,expr,pheno,g1,g0,target in configs:
        if expr not in cache: cache[expr]=selected(expr,{'CD274'})
        ids,rows=cache[expr]; groups=phenotype(pheno)
        included=[(s,groups[s],float(v)) for s,v in zip(ids,rows['CD274']) if s in groups and groups[s] in (g1,g0)]
        assert all(np.isfinite(v) for s,g,v in included),'Nonfinite expression: do not silently drop'
        x=np.array([v for s,g,v in included if g==g1]); y=np.array([v for s,g,v in included if g==g0])
        assert len(x)>1 and len(y)>1
        welch=stats.ttest_ind(x,y,equal_var=False)
        mwu=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
        vx=x.var(ddof=1)/len(x);vy=y.var(ddof=1)/len(y);se=np.sqrt(vx+vy)
        df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1))
        delta=float(x.mean()-y.mean()); margin=stats.t.ppf(.975,df)*se
        row=dict(panel=panel,dataset=dataset,group1=g1,group0=g0,n1=len(x),n0=len(y),
                 mean1=float(x.mean()),mean0=float(y.mean()),sd1=float(x.std(ddof=1)),sd0=float(y.std(ddof=1)),
                 median1=float(np.median(x)),median0=float(np.median(y)),
                 mean_difference=delta,mean_difference_ci_low=delta-margin,mean_difference_ci_high=delta+margin,
                 welch_t=float(welch.statistic),welch_df=float(df),welch_p=float(welch.pvalue),
                 mwu_U=float(mwu.statistic),mwu_p=float(mwu.pvalue),rank_biserial=float(2*mwu.statistic/(len(x)*len(y))-1),
                 figure_p=target,welch_formatted=f'{welch.pvalue:.3e}',mwu_formatted=f'{mwu.pvalue:.3e}',
                 welch_matches_figure=f'{welch.pvalue:.3e}'==target,mwu_matches_figure=f'{mwu.pvalue:.3e}'==target,
                 pheno_samples_unmatched=sum(s not in ids for s,g in groups.items() if g in (g1,g0)))
        results.append(row)
        samples_out.extend(dict(panel=panel,dataset=dataset,sample=s,group=g,CD274=v) for s,g,v in included)
        inputs.extend([expr,pheno]);print('CD274',panel,row['welch_formatted'],row['mwu_formatted'],flush=True)
    writecsv('fig8_test_comparison.csv',results);writecsv('fig8_CD274_samples.csv',samples_out)
    # Only the original scoring function is executed in its established pandas environment.
    env=os.environ.copy();env['PYTHONPATH']='/home/qzj/tb_reproduction_20261207_run01/python_packages'
    proc=subprocess.run([sys.executable,str(ROOT/'risk6_source_function.py')],env=env,timeout=600,check=False)
    if proc.returncode: raise RuntimeError('RISK6 source-function step failed: '+str(proc.returncode))
    risk_info=json.loads((ROOT/'risk6_function_details.json').read_text())
    risk_results=[]
    for comp,target in [('TB_Control','0.88'),('TB_LTBI','0.78')]:
        scores=list(csv.DictReader((ROOT/f'risk6_{comp}_scores.csv').open()))
        valid=[r for r in scores if np.isfinite(float(r['score']))]
        y=np.array([int(r['label']) for r in valid]);s=np.array([float(r['score']) for r in valid])
        n1=int(y.sum());n0=len(y)-n1;ranks=stats.rankdata(s)
        auc=(ranks[y==1].sum()-n1*(n1+1)/2)/(n1*n0)
        risk_results.append(dict(comparison=comp,n=len(valid),n_TB=n1,n_negative=n0,
                         nonfinite_score_excluded=len(scores)-len(valid),auc=float(auc),auc_formatted=f'{auc:.2f}',
                         figure_auc=target,matches_display=f'{auc:.2f}'==target,
                         available_up=';'.join(risk_info[comp]['available_up']),available_down=';'.join(risk_info[comp]['available_down'])))
        print('RISK6',comp,float(auc),flush=True)
    writecsv('fig6_risk6_auc_comparison.csv',risk_results)
    sources=[FFS/'plot_2group_gene.py',FFS/'Control_TB_plot_import.txt',FFS/'RISK6Gene_ScoreTable/Risk6_score_roc.py',
             FFS/'RISK6Gene_ScoreTable/risk6_score.sh',FFS/'risk6_roc.py',FFS/'pre_model/risk6.R',
             FFS/'TB_Control_plot/CD274.png',FFS/'RISK6Gene_ScoreTable/TB_Control_roc_curve.png',FFS/'RISK6Gene_ScoreTable/TB_LTBI_roc_curve.png']
    for comp,folder in [('TB_Control','COCONUT_1.TB.vs.Control'),('TB_LTBI','COCONUT_2.TB.vs.LTBI')]:
        inputs.extend([DATA/'core'/folder/'all_merge_expr.txt',DATA/'core'/folder/(comp+'.pheno')])
    manifest=[dict(path=str(p),bytes=p.stat().st_size,sha256=digest(p)) for p in sorted(set(inputs+sources))]
    (ROOT/'source_manifest.json').write_text(json.dumps(manifest,indent=2))
    status.update(state='completed',finished_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.monotonic()-started)
    (ROOT/'audit_status.json').write_text(json.dumps(status,indent=2));print('COMPLETED',flush=True)

if __name__=='__main__': main()
