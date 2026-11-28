"""Independent replay of exact portable SAT cuts and any reported decoder closures."""

import argparse
import gzip,json
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.replay_quotient_witness_conflicts import independent_labels
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog


def replay(path):
    from pysat.solvers import Cadical153
    validate_current_catalog()
    if path.suffix=='.gz':
        with gzip.open(path,'rt',encoding='utf-8') as source:data=json.load(source)
    else:data=json.loads(path.read_bytes())
    if data['source_catalog_sha256']!=EXPECTED or data['status']=='running':raise ValueError('terminal matching basis bank required')
    L=np.stack([independent_labels(r) for r in data['decoders']])
    # Use the replayed negative subset only. After a decoder is fixed, all
    # effective clauses are negative; SAT with at-least-one coverage has
    # the same feasibility because true zero choices can be removed.
    by_bank=defaultdict(list);total=0;reused=0;n=data['variables'];closed=set(data['closed_decoders'])
    for cut in data['cuts']:
        N,P=tuple(cut['negative']),tuple(cut['positive'])
        if 'integer_moments' in cut:
            proof=cut['integer_moments'];weights={int(w):v for w,v in proof['certificate'].items()}
        else:weights={**dict.fromkeys(N,-1),**dict.fromkeys(P,1)}
        if (set(N)!={w for w,v in weights.items() if v<0} or set(P)!={w for w,v in weights.items() if v>0}
                or any(type(v) is not int or not v or not 0<=w<1<<n for w,v in weights.items())):
            raise ValueError('bad transported zero-implication support')
        moments=defaultdict(int)
        for word,value in weights.items():
            moments[0]+=value;at=word
            while at:
                i=at&-at;at^=i;moments[i]+=value;bt=at
                while bt:
                    j=bt&-bt;bt^=j;moments[i|j]+=value
        if any(moments.values()):
            raise ValueError('bad transported degree-2 moment identity')
        premise=np.sort(L[:,N],axis=1)
        eligible=(premise[:,0]>=0)&np.all(np.diff(premise,axis=1)>0,axis=1)
        invalid=np.min(L[:,P],axis=1)<0
        bad=np.flatnonzero(eligible&invalid).tolist();safe=np.flatnonzero(eligible&~invalid).tolist()
        if bad!=cut['excluded_decoders'] or safe!=cut['relevant_safe_decoders'] or not bad:
            raise ValueError('misconditional basis clause')
        for i in bad:
            if i in closed:by_bank[i].append(N)
        total+=len(bad);reused+=int(len(bad)>1)
    if (total,reused)!=(data['cut_applications'],data['stats'].get('cuts_on_multiple_decoders',0)):
        raise ValueError('cross-basis reuse counts differ')
    for i in data['closed_decoders']:
        label=L[i];groups=defaultdict(list)
        for w in np.flatnonzero(label>=0):groups[int(label[w])].append(int(w)+1)
        with Cadical153() as solver:
            for g in groups.values():solver.add_clause(g)
            for N in by_bank[i]:solver.add_clause([-w-1 for w in N])
            solver.conf_budget(500000)
            if solver.solve_limited() is not False:raise ValueError('joint decoder exclusion did not replay')
    print('JOINT_BANK_REPLAY',data['modulus'],len(L),len(data['cuts']),total,reused,len(data['closed_decoders']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('reports',nargs='+',type=Path)
    for path in p.parse_args().reports:replay(path)
