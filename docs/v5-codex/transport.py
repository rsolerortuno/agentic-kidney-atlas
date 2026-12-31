"""One ephemeral Codex process. Prompts via stdin. Raw traces only in the private ledger."""
from pathlib import Path
import subprocess as sp,sys,os,json,time,shutil,hashlib
here=Path(__file__).resolve().parent
strong='gpt-6.3-astra';weak='gpt-6.2-sol'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,obj):
 with p.open('x',encoding='utf8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def run(w,folder,atlas,role,prompt,limit,tool=False):
 folder.mkdir(exist_ok=False,parents=True)
 model,effort=(strong,'low') if role in ['single','lead','selector'] else (weak,'medium')
 cwd=w.parent/'atlas-v5-isolated'/folder.parent.name/folder.name
 cwd.mkdir(exist_ok=False,parents=True)
 cmd=[shutil.which('codex'),'exec','--ignore-user-config','--ephemeral','--skip-git-repo-check','--no-subagents','--web-search','disabled','-s','read-only','-m',model,'--effort',effort,'-c','project_doc_max_bytes=0','-c','approval_policy="never"','--json']
 for feature in ['shell_tool','unified_exec','plugins','apps','computer_use','image_generation','memories','shell_snapshot','code_mode']:
  cmd.extend(['--disable',feature])
 if tool:
  params={'command':(w/atlas/'.venv/Scripts/python.exe').as_posix(),'args':['-B',(here/'gateway.py').as_posix(),atlas,role,folder.as_posix(),(w/atlas).as_posix()],'startup_timeout_sec':120,'tool_timeout_sec':90,'required':True,'enabled_tools':['query']}
  for k,v in params.items():cmd.extend(['-c','mcp_servers.atlas.'+k+'='+json.dumps(v)])
 cmd.append('-')
 t=time.time();save(folder/'request.json',dict(model=model,effort=effort,role=role,tools=tool,limit=limit,start_utc=t,prompt_sha=hashlib.sha256(prompt.encode()).hexdigest()))
 with (folder/'events.jsonl').open('xb') as out,(folder/'stderr.txt').open('xb') as err:
  proc=sp.Popen(cmd,cwd=cwd,stdin=sp.PIPE,stdout=out,stderr=err)
  try:proc.communicate(prompt.encode(),timeout=limit)
  except sp.TimeoutExpired:
   sp.run(['taskkill','/T','/F','/PID',str(proc.pid)],capture_output=True);proc.wait()
 events=[];bad=[];answers=[];usage=None;mc=0
 for line in (folder/'events.jsonl').read_bytes().splitlines():
  try:e=json.loads(line)
  except ValueError:bad.append('bad_event');continue
  events.append(e['type'])
  if e['type']=='turn.completed':usage=e.get('usage')
  if e['type']!='item.completed':continue
  item=e['item'];kind=item['type']
  if kind=='agent_message' and item.get('phase')!='commentary':answers.append(item['text'])
  elif kind=='mcp_tool_call' and tool and item.get('server')=='atlas' and item.get('tool')=='query':mc+=1
  elif kind=='tool_call' and tool and item.get('tool')=='exec':pass
  elif kind not in ['reasoning','agent_message','todo_list']:bad.append(kind)
 calls=len(list(folder.glob('*.call')))
 if mc and not calls:bad.append('gateway_no_receipts')
 r=dict(model_requested=model,effort=effort,exit_code=proc.returncode,seconds=time.time()-t,usage=usage,mc=mc,receipts=calls,bad=bad,answer=answers[-1] if answers else '',finished='turn.completed' in events,trace_sha=sha(folder/'events.jsonl'))
 save(folder/'result.json',r)
 return r
if __name__=='__main__':
 w=Path(sys.argv[1]);dir=w/'technical'/('test'+str(time.time_ns()))
 for a,role,tool in [('ccrcc','probe',True),('uc','selector',False)]:
  prompt='Interface preflight. '+('Call atlas query exactly once with tool top_genes and arguments encoded as a string containing {"n":1}. Only report OK if the result is nonempty.' if tool else 'Without calling any tools, select the two largest scores from Q23456=4, Q78901=9, Q32111=7. Output only a JSON array of the two codes.')
  r=run(w,dir/role,a,role,prompt,210,tool)
  print(role,str(r)[:480],flush=True)
