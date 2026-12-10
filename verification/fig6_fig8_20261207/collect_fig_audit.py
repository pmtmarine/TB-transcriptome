"""Summarize completed score files without re-executing any scoring function."""
from pathlib import Path
import csv,json,math,hashlib

root=Path(r'D:\Codex\TB_fig6_fig8_audit_20261207')
run=root/'server_run'
info=json.loads((run/'risk6_function_details.json').read_text())
rows=[]
for name,target in [('TB_Control',.88),('TB_LTBI',.78)]:
    source=list(csv.DictReader((run/f'risk6_{name}_scores.csv').open()))
    keep=[];excluded=[]
    for r in source:
        score=float(r['score']) if r['score'].strip() else float('nan')
        (keep if math.isfinite(score) else excluded).append({**r,'numeric_score':score})
    pos=[r['numeric_score'] for r in keep if r['label']=='1']
    neg=[r['numeric_score'] for r in keep if r['label']=='0']
    auc=sum((x>y)+.5*(x==y) for x in pos for y in neg)/(len(pos)*len(neg))
    rows.append(dict(comparison=name,input_n=len(source),scored_n=len(keep),n_TB=len(pos),n_negative=len(neg),
                     excluded_nonfinite=len(excluded),excluded_TB=sum(r['label']=='1' for r in excluded),
                     excluded_negative=sum(r['label']=='0' for r in excluded),
                     auc=auc,figure_auc=target,matches_display=f'{auc:.2f}'==f'{target:.2f}',
                     available_up=';'.join(info[name]['available_up']),available_down=';'.join(info[name]['available_down'])))
with (root/'fig6_risk6_auc_comparison.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(root/'collection_status.json').write_text(json.dumps({'state':'collected_from_existing_scores',
    'original_wrapper':'failed at final CSV parsing; audit_status.json is stale, not running',
    'scientific_scoring_retried':False,'auc_method':'pairwise positive-negative concordance, ties weight 0.5',
    'missing_policy':'blank/NaN excluded only for comparison to archived plotting code; count reported, not endorsed'},indent=2))
print(json.dumps(rows,indent=2))
