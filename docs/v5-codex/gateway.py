"""Only transport exposed for X1. No path, URL, arbitrary SQL or network argument."""
import os,sys,json,importlib,inspect,hashlib
from pathlib import Path
from mcp.server.fastmcp import FastMCP
a=sys.argv[1]; role=sys.argv[2]; dest=Path(sys.argv[3])
root=Path(sys.executable).resolve().parents[2] if False else Path(sys.argv[4])
sys.path.insert(0,str(root/'src'))
for k in list(os.environ):
 if k.startswith(('ATLAS_','CCRCC_')):del os.environ[k]
os.environ['ATLAS_RUN_DIR' if a=='uc' else 'CCRCC_RUN_DIR']='2026-12-30_v5fixed'
pkg='ucatlas' if a=='uc' else 'ccrcc'
mods={n:importlib.import_module(pkg+'.mcp_servers.'+n) for n in ('omics','kg','cell','pathway','external')}
def audit(event,args):
 if event in ('socket.connect','socket.getaddrinfo','subprocess.Popen'):raise PermissionError('offline only')
guard=False
allowed={'omics':['top_genes','get_de_results','normal_tissue_protein']+(['protein_level','adjusted_change'] if a=='uc' else ['depmap_dependency','purity_effect','mutation_recurrence']),
 'kg':['convergence_ranking','gene_scores','search_literature'],
 'cell':['celltype_expression']+(['composition_effect'] if a=='uc' else ['tumor_cell_vs_proximal_tubule']),
 'pathway':['pathway_activity','top_tfs','communication'],
 'external':['mr_hits','mendelian_randomization']}
catalog={k:getattr(mods[m],k) for m in allowed for k in allowed[m]}
api=FastMCP('atlas')
def shrink(obj):
 if isinstance(obj,dict):
  return {k:shrink(v) for k,v in obj.items() if k not in ('evidence_ids','rank_interval_90','components','profile_scores','drugs','open_targets_score','ot_literature','n_literature_relations')}
 if isinstance(obj,list):return [shrink(t) for t in obj]
 return obj
from mcp.types import ToolAnnotations
@api.tool(annotations=ToolAnnotations(readOnlyHint=True,openWorldHint=False,destructiveHint=False))
def query(tool:str,arguments:str='{}')->str:
 """Call one atlas operation. Pass arguments as a JSON object encoded in a string. Operation names and signatures are given in the task."""
 global guard
 if not guard:sys.addaudithook(audit);guard=True
 used=len(list(dest.glob('*.call')))
 if used>=(36 if role=='single' else 6):return 'Budget exhausted. Submit.'
 marker=dest/(str(used)+'.call')
 with marker.open('x') as h:h.write(json.dumps([tool,arguments]))
 try:
  kw=json.loads(arguments)
  assert isinstance(kw,dict) and tool in catalog and len(arguments)<400
  for k,v in kw.items():
   if k in ('n','k','min_cohorts'):assert type(v)==int and 1<=v<=40
   else:assert type(v)==str and len(v)<=120 and not any(x in v for x in ('/','\\','..',':'))
  inspect.signature(catalog[tool]).bind(**kw)
  ans=catalog[tool](**kw)
  if tool in ('gene_scores','convergence_ranking'):ans=shrink(ans)
  out=json.dumps(ans,ensure_ascii=False,allow_nan=False,default=str,separators=(',',':'))
  if len(out)>10000:out=out[:9970]+' [truncated]'
 except Exception as e:
  out='Unavailable: '+type(e).__name__
 marker.with_suffix('.reply').write_text(out,encoding='utf8')
 return out
if __name__=='__main__':
 if role=='test':
  for name,fn in catalog.items():
   print(name,inspect.signature(fn))
   params={k:('CXCR2' if a=='uc' else 'CA9') for k,v in inspect.signature(fn).parameters.items() if v.default==inspect.Parameter.empty}
   role='single'
   print(query(name,json.dumps(params))[:76])
 else:api.run(transport='stdio')
