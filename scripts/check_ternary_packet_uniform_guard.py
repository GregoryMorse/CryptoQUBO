"""Exact Boolean counterexample oracle for a uniform borrowed-input guard."""

import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys
from threading import Timer

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_shifted_series import _program
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.compile_ternary_joint_window import select_packet
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_joint_ternary_sum_guides import WINDOW, borrowed_ports


def signed_guard_coefficients():
    """Canonical sign-plus promise vector in the source packet coordinates."""
    _,atoms,trits,_,_=_program(11,3)
    ids=(*(p for i in sum(WINDOW,()) for p in trits[i]),
         *(v for _,_,ports in borrowed_ports() for v in ports if v is not None))
    d=len(ids)+8
    pos={v:i for i,v in enumerate(ids)}
    promise=[]
    for q,aliases in atoms:
        if all(i==0 or i in pos for i,_,_ in aliases):
            v=restrict_coefficients(q,tuple((None,b+s,0) if i==0 else (pos[i],b,s)
                                           for i,b,s in aliases),d)
            promise.append(v)
    if not promise:
        raise ValueError('borrowed promise is empty')
    return tuple(map(sum,zip(*promise))),d,len(promise)


class WeightedCNF:
    def __init__(self,d):
        self.d=d;self.next=d+1;self.clauses=[];self.products={}
        self.true=self.new()
        self.clauses.append([self.true])

    def new(self):
        u=self.next; self.next+=1
        return u

    def add(self,*clause):
        pair=set(clause)
        if self.true in pair or any(-v in pair for v in pair):
            return
        self.clauses.append(list(dict.fromkeys(v for v in clause if v!=-self.true)))

    def and_bit(self,i,j):
        key=(i,j)
        if key not in self.products:
            a,b=i+1,j+1; nu=self.new()
            self.add(-nu,a);self.add(-nu,b);self.add(nu,-a,-b)
            self.products[key]=nu
        return self.products[key]

    def integer_terms(self,q):
        """Append the exact assertion q(x) <= bound."""
        c,h,edges=_zero_auxiliary_terms(q,self.d)
        terms=[(i+1,w) for i,w in enumerate(h) if w]
        terms.extend((self.and_bit(i,j),w) for (i,j),w in edges.items() if w)
        lits=[]
        for i,w in terms:
            if w<0:
                c+=w;i=-i;w=-w
            lits.append((i,w))
        return c,lits

    def budget(self,q,bound):
        c,lits=self.integer_terms(q)
        lits.sort(key=lambda x:(-x[1],abs(x[0]),x[0]))
        suffix=[0]*(len(lits)+1)
        for i in range(len(lits)-1,-1,-1):
            suffix[i]=suffix[i+1]+lits[i][1]

        @lru_cache(maxsize=None)
        def node(i,k):
            if k<0:
                return -self.true
            if k>=suffix[i]:
                return self.true
            if self.next>250000:
                raise MemoryError('BDD node limit reached')
            bit,w=lits[i]
            lo,hi=node(i+1,k),node(i+1,k-w)
            if lo==hi:
                return lo
            y=self.new()
            self.add(bit,-y,lo);self.add(bit,y,-lo)
            self.add(-bit,-y,hi);self.add(-bit,y,-hi)
            return y

        self.add(node(0,bound-c))
        node.cache_clear()

    def xor(self,a,b):
        if a==b or a==-b:
            return -self.true if a==b else self.true
        if abs(a)==self.true:
            return -b if a>0 else b
        if abs(b)==self.true:
            return -a if b>0 else a
        y=self.new()
        self.add(a,b,-y);self.add(-a,-b,-y);self.add(-a,b,y);self.add(a,-b,y)
        return y

    def majority(self,a,b,c):
        pair=(a,b,c)
        for i in range(3):
            x,y,z=pair[i],pair[(i+1)%3],pair[(i+2)%3]
            if x==y:
                return x
            if x==-y:
                return z
        t=self.new()
        self.add(a,b,-t);self.add(a,c,-t);self.add(b,c,-t)
        self.add(-a,-b,t);self.add(-a,-c,t);self.add(-b,-c,t)
        return t

    def budget_adder(self,q,bound):
        c,terms=self.integer_terms(q)
        threshold=bound-c; max_sum=sum(w for _,w in terms)
        if threshold<0:
            self.add(-self.true)
            return
        if threshold>=max_sum:
            return
        columns=[[] for _ in range(max_sum.bit_length()+1)]
        for a,w in terms:
            for i in range(w.bit_length()):
                if w>>i&1:
                    columns[i].append(a)
        sums=[];carry=-self.true
        for i,column in enumerate(columns):
            while len(column)>2:
                a,b,c=(column.pop() for _ in range(3))
                column.append(self.xor(self.xor(a,b),c))
                columns[i+1].append(self.majority(a,b,c))
            a,b=(column+[-self.true,-self.true])[:2]
            sums.append(self.xor(self.xor(a,b),carry))
            carry=self.majority(a,b,carry)
        prefix=[]
        for i in range(len(sums)-1,-1,-1):
            bit=sums[i]
            if not threshold>>i&1:
                self.add(-bit,*prefix)
                prefix.append(bit)
            else:
                prefix.append(-bit)


def evaluate(coeff,bits):
    c,h,q=_zero_auxiliary_terms(coeff,len(bits))
    return c+sum(a*b for a,b in zip(h,bits,strict=True))+sum(w*bits[i]*bits[j] for (i,j),w in q.items())


def nearby_lower_bound(q,guard,X,O,seed):
    W=np.c_[X,O[seed]]
    d=W.shape[1]
    mats=[];delta=[]
    flip=1-2*W
    for v in (q,guard):
        c,h,j=_zero_auxiliary_terms(v,d)
        E=np.zeros((d,d),dtype=np.int64)
        for (i,k),w in j.items():
            E[i,k]=E[k,i]=w
        D=W@E+np.asarray(h,dtype=np.int64)
        if np.any(c+W@np.asarray(h,dtype=np.int64)+(W*(W@E)).sum(axis=1)//2):
            raise ValueError('witness neighborhood is not centered at a zero')
        mats.append(E);delta.append(flip*D)
    peak=1;best=None;checked=0
    choices=[(i,) for i in range(d)]+[(i,k) for i in range(d) for k in range(i+1,d)]
    for ix in choices:
        i=ix[0]
        if len(ix)==1:
            p,g=(row[:,i] for row in delta)
        else:
            k=ix[1];joint=flip[:,i]*flip[:,k]
            p,g=(row[:,i]+row[:,k]+E[i,k]*joint for row,E in zip(delta,mats,strict=True))
        mask=g>0
        checked+=int(mask.sum())
        if not np.any(mask):
            continue
        req=np.where(mask,(np.maximum(0,1-p)+g-1)//np.maximum(g,1),0)
        rid=int(np.argmax(req));bound=int(req[rid])
        if bound>peak:
            B=W[rid].tolist()
            for pos in ix:
                B[pos]^=1
            a,b=evaluate(q,B),evaluate(guard,B)
            if (a,b)!=(p[rid],g[rid]):
                raise ValueError('local flip witness did not exactly replay')
            peak=bound
            best=dict(row=rid,flips=ix,word=sum(x<<j for j,x in enumerate(B)),packet_energy=a,guard_energy=b)
    return dict(tested_off_promise_words=checked,uniform_weight_lower_bound=peak,lower_bound_witness=best)


def check(q,guard,d,weight,seconds,encoding='bdd'):
    from pysat.solvers import Glucose4
    cnf=WeightedCNF(d)
    full=tuple(a+weight*b for a,b in zip(q,guard,strict=True))
    encode=cnf.budget if encoding=='bdd' else cnf.budget_adder
    try:
        encode(tuple(-a for a in guard),-1)
        encode(full,0)
    except MemoryError:
        if encoding!='bdd':
            raise
        return dict(weight=weight,physical_bits=d,encoding=encoding,status='bounded_unresolved_encoding_limit',
                    allocated_boolean_variables=cnf.next-1,partial_clauses=len(cnf.clauses))
    sha=hashlib.sha256(json.dumps(cnf.clauses,separators=(',',':')).encode()).hexdigest()
    row=dict(weight=weight,physical_bits=d,boolean_variables=cnf.next-1,clauses=len(cnf.clauses),encoding=encoding,
             cnf_sha256=sha)
    with Glucose4(bootstrap_with=cnf.clauses) as sat:
        timer=Timer(seconds,sat.interrupt);timer.daemon=True
        timer.start()
        try:
            result=sat.solve_limited(expect_interrupt=True)
        finally:
            timer.cancel();timer.join();sat.clear_interrupt()
        row['solver_counts']=sat.accum_stats()
        if result is True:
            yes=set(sat.get_model())
            bits=tuple(int(i+1 in yes) for i in range(d))
            bad=evaluate(guard,bits);value=evaluate(q,bits)
            if bad<1 or value+weight*bad>0:
                raise ValueError('SAT model did not replay in the original integer polynomial')
            row.update(status='counterexample',word=sum(b<<i for i,b in enumerate(bits)),
                       guard_energy=bad,packet_energy=value)
        elif result is False:
            row['status']='sat_unsatisfiable_off_promise'
        else:
            row['status']='bounded_unresolved'
    return row


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('exact','source','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--weights',nargs='+',type=int,default=[1,2,4,8,16])
    p.add_argument('--seconds',type=int,choices=range(1,21),default=8)
    p.add_argument('--encoding',choices=('bdd','adder'),default='bdd')
    p.add_argument('--witness-only',action='store_true')
    a=p.parse_args()
    if a.output.exists() or any(w<1 or w>32 for w in a.weights):
        p.error('fresh receipt and guard multipliers in 1..32 required')
    qrow,_,_,X,O,seed,_=select_packet(json.loads(a.exact.read_bytes()),json.loads(a.source.read_bytes()))
    if qrow['unit_gap_numerator']!=1:
        p.error('use an already verified small unit-gap packet')
    g,d,n=signed_guard_coefficients()
    if a.witness_only:
        report=nearby_lower_bound(qrow['coefficients'],g,X,O,seed)
        atomic_json(a.output,report);print(report,flush=True)
        sys.exit(0)
    report=dict(status='guard_oracle_running',host_atoms=n,guard=g,records=[])
    for w in a.weights:
        row=check(qrow['coefficients'],g,d,w,a.seconds,a.encoding)
        report['records'].append(row);atomic_json(a.output,report);print(row,flush=True)
        if row['status']=='sat_unsatisfiable_off_promise':
            break
    report['status']='finished';atomic_json(a.output,report)
