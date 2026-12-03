"""Development-only fixture generator. Never imported by the Julia classifier.

Run with the frozen Python environment; the oracle checkout is an explicit arg.
"""
import sys,json,itertools,subprocess,os,hashlib,io,tarfile,tempfile,shutil
from pathlib import Path
import numpy as np
from scipy.io import savemat
from scipy.signal import find_peaks,peak_widths
from scipy.optimize import linear_sum_assignment
from skimage.measure import euler_number
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
commit=subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()
if commit!='7439304d867ab0adac761f0cdf68540cf18659b8':raise RuntimeError('Oracle checkout must be the pinned, history-cleaned v4.0.2 commit')
subprocess.run(['git','-C',str(root),'diff','--exit-code','HEAD'],check=True,stdout=subprocess.DEVNULL)
library_config=json.loads((Path(__file__).resolve().parents[1]/'references/manifest.json').read_text())
private_files={}
for item in library_config['files']:
    source=Path(os.environ['SAIS_REFERENCE_DIR'])/item['filename'] if 'SAIS_REFERENCE_DIR' in os.environ else Path(item['path'])
    if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest()!=item['sha256']:
        raise RuntimeError('Authorized reference library missing or mismatched; set SAIS_REFERENCE_DIR')
    private_files[item['filename']]=source
out.mkdir(exist_ok=False,parents=True)
sys.path[:0]=[str(root/'structure061'),str(root/'investigation068')]
from acceptance402 import PROTOTYPES,apply
from scattering import references
rng=np.random.default_rng(12402);cases=[];accept=[];numeric=[]
def save(key,fields,A):
    p=out/key;p.mkdir();savemat(p/'field.mat',dict(A=A,**{f'phi{chr(65+i)}':v if v.ndim>1 else v[:,None] for i,v in enumerate(fields)}))
    import yaml
    fa=float(fields[0].mean());config=dict(system=dict(chain_density=1.,components=[dict(type='BCP',volume_fraction=1.,length=1.,blocks=[dict(segment='A',length=fa),dict(segment='B',length=1-fa)])],χN_map=[['A','B',30.]]),scft=dict(tol=1e-7,tolmode='Residual',relative=False),cellopt=dict(gtol=1e-5))
    (p/'config.yml').write_text(yaml.safe_dump(config,allow_unicode=True),encoding='utf8')
    # MAT inputs use the companion directory for both summary and config.
    summary=dict(F=30*fa*(1-fa)-1.-(.1 if np.ptp(fields[0])>1e-5 else 0),residual=1e-9,stress_norm=1e-8,convergence='JuPolyorder.Successful()')
    (p/'summary.yml').write_text(yaml.safe_dump(summary),encoding='utf8')
    cases.append(dict(id=key,input=str(p/'field.mat'),metadata_dir=str(p)))
def spheres(points,A=np.eye(3),n=24,sigma=.065,weights=None):
    x=np.stack(np.meshgrid(*[np.arange(n)/n]*3,indexing='ij'),axis=-1);v=np.zeros((n,)*3)
    for p,w in zip(points,np.ones(len(points)) if weights is None else weights):
        d=(x-p+.5)%1-.5;v+=w*np.exp(-np.sum((d@A.T)**2,axis=-1)/(2*sigma*sigma))
    v=.01+.95*v/v.max();return [v,1-v],A
for name in ['SC','BCC','FCC','DSc','A15']:
    f,A=spheres(PROTOTYPES[name]);save(name,f,A)
    for shift in [0,3]:
        fs=[np.roll(v,shift,axis=0) for v in f];r=apply(dict(candidate=name,status='scattering_supported'),fs,A)
        accept.append(dict(id=f'{name}_{shift}',fields=[v.tolist() for v in fs],A=A.tolist(),phase=name,candidate=r['candidate'],reason=r['acceptance_evidence']['reason']))
f,A=spheres(PROTOTYPES['FCC'],weights=[1,1,1,.98]);save('unequal_FCC',f,A)
f,A=spheres(PROTOTYPES['BCC']);save('BCC_supercell',[np.tile(v,(2,1,1)) for v in f],np.diag([2.,1.,1.]))
for repeats in [1,2,3]:
    a=.4+.3*np.cos(2*np.pi*repeats*np.arange(96)/96);save(f'LAM_{repeats}',[a,1-a],np.array([[6.]]))
a=np.full(32,.4);save('DIS',[a,1-a],np.array([[6.]]))
N=36;x,y=np.meshgrid(np.arange(N)/N,np.arange(N)/N,indexing='ij');A=np.array([[1.,-.5],[0,np.sqrt(3)/2]])
v=np.zeros((N,N))
for a,b in itertools.product([-1,0,1],repeat=2):v+=np.exp(-((x-a-.25-.5*(y-b-.25))**2+.75*(y-b-.25)**2)/(.09**2*2))
v=.01+.95*v/v.max();save('HEX',[v,1-v],A);save('HEX_extruded',[np.repeat(a[:,:,None],5,axis=2) for a in [v,1-v]],np.block([[A,np.zeros((2,1))],[np.zeros((1,2)),np.ones((1,1))]]))
for name,S in [('BCC',np.array([[1,1,0],[0,1,0],[0,0,1]])),('FCC',np.array([[2,1,0],[1,1,1],[0,0,1]])),('SC',np.diag([2,2,1]))]:
    f,_=spheres(PROTOTYPES[name]);grid=np.stack(np.meshgrid(*[np.arange(24)]*3,indexing='ij'),axis=-1);index=tuple(np.moveaxis((grid@S.T)%24,-1,0))
    save('repr_'+name,[a[index] for a in f],S.astype(float))
if '--supercells-only' in sys.argv[3:]:cases=[c for c in cases if c['id'].startswith('repr_')]
for i in range(20):
    a=rng.integers(-5,6,size=(3,8));cost=rng.random((6,6));mask=rng.random((5,6,7))>.7;v=np.round(rng.random(40),1);ix,ps=find_peaks(v,prominence=.05);widths=peak_widths(v,ix,rel_height=.5)[0]
    numeric.append(dict(Hinput=a.tolist(),H=hermite_normal_form(Matrix(a)).tolist(),cost=cost.tolist(),assignment=cost[linear_sum_assignment(cost)].tolist(),mask=mask.astype(int).tolist(),euler=int(euler_number(mask,connectivity=1)),v=v.tolist(),peaks=ix.tolist(),prominence=ps['prominences'].tolist(),widths=widths.tolist()))
# Sympy integers need conversion.
(out/'numeric.json').write_text(json.dumps(numeric,default=int));(out/'acceptance.json').write_text(json.dumps(accept));(out/'cases.json').write_text(json.dumps(dict(cases=cases)))
# Historical Python expects a vendor directory. Export into a temporary non-Git
# tree so private libraries never have to be placed back in a repository.
with tempfile.TemporaryDirectory(prefix='private-oracle-',dir=out) as temp:
    stage=Path(temp)
    archive=subprocess.check_output(['git','-C',str(root),'archive','--format=tar','HEAD'])
    with tarfile.open(fileobj=io.BytesIO(archive)) as tf:tf.extractall(stage,filter='data')
    vendor=stage/'scft_phase_identifier_v3/vendor';vendor.mkdir(parents=True,exist_ok=True)
    for name,source in private_files.items():shutil.copy2(source,vendor/name)
    subprocess.run([sys.executable,str(stage/'entry.py'),'--batch',str(out/'cases.json'),'--out',str(out/'oracle')],cwd=stage,check=True)
