"""Synthetic XOR phase-control fixture;never a modular catalog result."""
from pathlib import Path
import argparse,json,hashlib,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(folder,*,kind='xor'):
    folder.mkdir(parents=True,exist_ok=True);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    A=np.asarray([[1,0,0],[1,1,0],[1,0,1],[1,1,1]],dtype=np.int64)
    N=np.asarray([[1,0,0],[-1,1,0],[-1,0,1]],dtype=np.int64);minor=np.asarray([0,1,2])
    forms=np.asarray([[0,1,1],[1,1,1],[0,0,0],[0,0,0],[0,0,0]],dtype=np.int64)
    if kind=='and':forms[1]=0
    old=A@forms.T//2;bits=np.bitwise_xor.reduce(old,axis=1)
    source=folder/'source.json';problem=folder/'problem.npz';carry=folder/'carry.json';technology=folder/'technology.npz';seed=folder/'seed.json';portfolio=folder/'portfolio.json'
    atomic_json(source,dict(control=True,control_kind=kind,inputs=2,input_words=[0,1,2,3],carry_bits=list(map(int,bits)),description='SyntheticAND/OR count control. NOT a modular leaf.'))
    atomic_json(carry,dict(control=True,outputs=5))
    np.savez_compressed(problem,A=A,inverse=N,minor_rows=minor,C=A@N,metadata=np.asarray(json.dumps(dict(source_sha256=sha(source),control=True))))
    np.savez_compressed(technology,scalar_forms=forms,metadata=np.asarray(json.dumps(dict(source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),control=True))))
    atomic_json(seed,dict(technology_bank_sha256=sha(technology),known_seed_indices=list(range(5))))
    atomic_json(portfolio,dict(source_sha256=sha(source),problem_sha256=sha(problem),queries=[],retained_teacher='synthetic_control',
        retained_teacher_forms_sha256=hashlib.sha256(json.dumps(forms.tolist(),separators=(',',':')).encode()).hexdigest()))
    print(dict(control_fixture=str(folder)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--folder',type=Path,required=True);p.add_argument('--kind',choices=('xor','and'),default='xor');a=p.parse_args();run(a.folder,kind=a.kind)
