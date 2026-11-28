"""Full-range0..7counter fixture with a forced,known two-output solution."""
from pathlib import Path
import argparse,json,hashlib,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(folder):
    folder.mkdir(parents=True,exist_ok=True);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    A=np.asarray([[1,*(w>>i&1 for i in range(3))]for w in range(8)],dtype=np.int64);minor=np.asarray([0,1,2,4]);N=np.eye(4,dtype=np.int64);N[1:,0]=-1
    forms=np.asarray([[0,2,0,0],[0,0,2,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]],dtype=np.int64)
    bits=np.bitwise_xor.reduce(A@forms.T//2,axis=1);source=folder/'source.json';problem=folder/'problem.npz';carry=folder/'carry.json';technology=folder/'technology.npz'
    atomic_json(source,dict(control=True,control_kind='forced_full_range0to7',inputs=3,input_words=list(range(8)),carry_bits=list(map(int,bits))))
    atomic_json(carry,dict(control=True,outputs=5))
    np.savez_compressed(problem,A=A,inverse=N,minor_rows=minor,C=A@N,metadata=np.asarray(json.dumps(dict(source_sha256=sha(source),control=True))))
    np.savez_compressed(technology,scalar_forms=forms,metadata=np.asarray(json.dumps(dict(source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),control=True))))
    atomic_json(folder/'seed.json',dict(technology_bank_sha256=sha(technology),known_seed_indices=list(range(5))))
    print(dict(control_fixture=str(folder)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--folder',type=Path,required=True);a=p.parse_args();run(a.folder)
