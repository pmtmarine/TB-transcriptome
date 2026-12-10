"""Run only the archived scoring function; explicitly not the original plotting CLI."""
from pathlib import Path
import ast, json, sys, warnings
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
DATA=Path('/home/qzj/tb_revision_windows_upload/tb_revision_downloads/extracted')
source=DATA/'analysis/vep/2.geo-data/data/COCONUT/FFS/RISK6Gene_ScoreTable/Risk6_score_roc.py'
tree=ast.parse(source.read_text())
fn=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='calculate_risk6_score')
namespace={'np':np}
exec(compile(ast.Module(body=[fn],type_ignores=[]),str(source),'exec'),namespace)
details={}
for comp,folder,negative in [('TB_Control','COCONUT_1.TB.vs.Control','Control'),('TB_LTBI','COCONUT_2.TB.vs.LTBI','LTBI')]:
    directory=DATA/'core'/folder
    expr=pd.read_csv(directory/'all_merge_expr.txt',sep='\t',index_col=0)
    pheno=pd.read_csv(directory/(comp+'.pheno'),sep='\t')
    assert not pheno.iloc[:,0].duplicated().any() and not expr.index.duplicated().any()
    wanted=pheno.iloc[:,1].isin(['TB',negative]);pheno=pheno.loc[wanted]
    common=[s for s in pheno.iloc[:,0] if s in expr.columns]
    groups=pheno.set_index(pheno.columns[0]).reindex(common).iloc[:,0]
    with warnings.catch_warnings(record=True) as records:
        warnings.simplefilter('always')
        scores,up,down=namespace['calculate_risk6_score'](expr.loc[:,common])
    pd.DataFrame({'SampleID':common,'Phenotype':groups.values,'label':(groups=='TB').astype(int).values,'score':scores.reindex(common).values}).to_csv(ROOT/f'risk6_{comp}_scores.csv',index=False)
    selected=expr.loc[up+down,common]
    details[comp]={'available_up':up,'available_down':down,'input_shape':list(expr.shape),
                   'mapping_used':{negative:0,'TB':1},'mapping_in_archived_main':{'Control':0,'TB':1},
                   'mapping_override_required':negative!='Control','warnings':[str(w.message) for w in records],
                   'per_gene_values_le_minus1':{g:int((selected.loc[g]<=-1).sum()) for g in selected.index},
                   'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__}
(ROOT/'risk6_function_details.json').write_text(json.dumps(details,indent=2))
