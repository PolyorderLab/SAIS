"""Development-only metadata oracle; no private libraries or Python runtime bridge."""
import copy,itertools,json,pathlib,subprocess,sys
root=pathlib.Path(sys.argv[1]).resolve();out=pathlib.Path(sys.argv[2]).resolve()
expected='81c1ace80b3260a34298c10d0ddb2ef390ac28c0'
assert subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()==expected
subprocess.run(['git','-C',str(root),'diff','--exit-code','HEAD'],check=True,stdout=subprocess.DEVNULL)
sys.path.insert(0,str(root/'investigation068'))
from base061 import convergence_evidence
config={'scft':{'tol':1e-7,'relative':False,'tolmode':'Residual'},'cellopt':{'tol_stress':1e-5}}
contexts=[None,{'kind':'fixed_cell'},{'kind':'cell_optimized'},{'kind':'unknown'},{},[]]
rows=[]
for context,status,residual,stress,cell in itertools.product(contexts,['Polyorder.Successful()','JuPolyorder.Successful()','Polyorder.Acceptable()',None],[1e-8,1e-6,-1.,'nan'],[.3,1e-6,None,-1.,'inf'],[{'tol_stress':1e-5},{'gtol':1e-5},{'gtol':1e-5,'tol_stress':1e-3},{},None]):
    c=copy.deepcopy(config);c['cellopt']=cell;s={'convergence':status,'residual':residual}
    if stress is not None:s['stress_norm']=stress
    rows.append(dict(summary=s,config=c,calculation=context,expected=convergence_evidence(s,c,context)))
out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(rows,allow_nan=False));print('Wrote',len(rows),'metadata oracle cases')
