"""Search a fixed-support integer penalty for the 49-variable modulo-2401 leaf."""

import argparse
from itertools import combinations
from math import prod
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np
from scipy.linalg import qr
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, eye, hstack, vstack

from compiler.prime_seven_fourth import construct, verify
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.polish_streaming_fixed_leaf import atomic_json


class ConditionalSeparator:
    """Minimize on the complement of a prescribed zero graph.

    If a boundary word has valid extensions, their component projections
    must form a Cartesian product. The cheapest invalid word is then
    obtained by making exactly one component leave its permitted set,
    while minimizing the other components without restrictions.
    """

    def __init__(self,n,boundary,edges,good):
        if not 0<=boundary<=15 or not boundary<n<=62:
            raise ValueError("unsupported conditional separator dimensions")
        self.n = n
        self.boundary = boundary
        self.good = frozenset(good)
        self.edges = tuple(edges)
        if (any(not 0<=i<j<n for i,j in self.edges)
                or len(set(self.edges))!=len(self.edges)
                or any(not 0<=w<1<<n for w in self.good)):
            raise ValueError("invalid separator support or zero word")
        self.terms = ((-1,-1),*((i,i) for i in range(n)),*self.edges)
        self.anchors = np.arange(1<<boundary,dtype=np.int64)
        self.anchor_bits = self.anchors[:,None]>>np.arange(boundary)&1
        self.good_by_anchor = {}
        low = (1<<boundary)-1
        for w in self.good:
            self.good_by_anchor.setdefault(w&low,[]).append(w)
        self.active = np.array(sorted(self.good_by_anchor),dtype=np.int64)
        self.no_section = np.ones(len(self.anchors),dtype=bool)
        self.no_section[self.active] = False
        links = {i:set() for i in range(boundary,n)}
        for i,j in self.edges:
            if i>=boundary:
                links[i].add(j)
                links[j].add(i)
        self.parts = []
        pools = [1]*len(self.active)
        while links:
            queue = [min(links)]
            sites = set(queue)
            for u in queue:
                new = links.pop(u)-sites
                sites.update(new)
                queue.extend(sorted(new))
            ids = np.array(sorted(sites),dtype=np.int64)
            if len(ids)>8:
                raise ValueError("bounded conditional component exceeded")
            states = np.arange(1<<len(ids),dtype=np.int64)[:,None]>>np.arange(len(ids))&1
            words = states @ (1<<ids)
            mask = int(sum(1<<ids))
            allowed = np.zeros((len(self.active),len(states)),dtype=bool)
            pos = {int(w):i for i,w in enumerate(words)}
            for k,key in enumerate(self.active):
                options = {w&mask for w in self.good_by_anchor[int(key)]}
                pools[k] *= len(options)
                for w in options:
                    allowed[k,pos[w]] = True
            self.parts.append((ids,states,words,mask,allowed))
        if pools != [len(self.good_by_anchor[int(k)]) for k in self.active]:
            raise ValueError("zero graph is not a product in the supplied partition")

    def matrix(self,words):
        b = np.array(words,dtype=np.int64)[:,None]>>np.arange(self.n)&1
        return np.column_stack((np.ones(len(b),dtype=np.int64),b,
                               *(b[:,i]*b[:,j] for i,j in self.edges)))

    def minimum_invalid(self,x,limit=1):
        # Energies are converted to floats only for masking/minimum
        # selection. Keep all integer energies exactly representable.
        if np.issubdtype(x.dtype,np.integer) and sum(abs(int(a)) for a in x)>=2**53:
            raise ValueError("integer separator energies exceed exact float range")
        q = np.zeros((self.n,self.n),dtype=x.dtype)
        for (i,j),c in zip(self.edges,x[1+self.n:]):
            q[i,j] = c
        d = x[1:1+self.n]
        r = self.boundary
        total = x[0]+self.anchor_bits @ d[:r]
        for i,j in self.edges:
            if j<r:
                total += q[i,j]*self.anchor_bits[:,i]*self.anchor_bits[:,j]
        words = self.anchors.copy()
        changes = []
        for ids,states,cell_words,mask,allowed in self.parts:
            base = states @ d[ids]
            for a,b in combinations(range(len(ids)),2):
                base += q[ids[a],ids[b]]*states[:,a]*states[:,b]
            h = self.anchor_bits @ q[:r,ids]
            energy = base + h @ states.T
            low_index = np.argmin(energy,axis=1)
            low = energy[self.anchors,low_index]
            total += low
            words |= cell_words[low_index]
            wrong = energy[self.active].astype(float)
            wrong[allowed] = np.inf
            pick = np.argmin(wrong,axis=1)
            added = wrong[np.arange(len(pick)),pick]-low[self.active]
            changes.append((added,cell_words[pick],mask))
        minimum = total.astype(float)
        minimum[self.active] = np.inf
        unrestricted = words.copy()
        for added,cell_words,mask in changes:
            trial = total[self.active]+added
            better = trial < minimum[self.active]
            chosen = self.active[better]
            # Use the unrestricted minimizers for all untouched cells.
            words[chosen] = (unrestricted[chosen]&~mask)|cell_words[better]
            minimum[chosen] = trial[better]
        order = np.argsort(minimum,kind="stable")[:limit]
        return [(int(words[i]),float(minimum[i])) for i in order]

    def vector(self,x):
        return _zero_auxiliary_vector(int(x[0]),tuple(map(int,x[1:1+self.n])),
                                      dict(zip(self.edges,map(int,x[1+self.n:]))))


def search(leaf,good,cap,seconds,integer,*,fill_boundary=False):
    n = leaf["variables"]
    c,h,edges = _zero_auxiliary_terms(leaf["coefficients"],n)
    support = {k for k in edges if edges[k]}
    if fill_boundary:
        support.update(combinations(range(15),2))
    sep = ConditionalSeparator(n,15,sorted(support),good)
    seed = np.array((c,*h,*(edges.get(k,0) for k in sep.edges)),dtype=np.int64)
    if sep.minimum_invalid(seed)[0][1] != 1:
        raise ValueError("separator did not replay the verified control")
    eq = sep.matrix(good)
    _,r,pivots = qr(eq.T.astype(float),pivoting=True,mode="economic")
    independent = pivots[:int(np.count_nonzero(np.abs(r.diagonal())>1e-8))]
    equality = csr_matrix(eq[independent],dtype=float)
    start = time.monotonic()
    bound = np.array([50_000,*([cap]*(len(seed)-1))])
    cutset = set()
    rows = []
    mode = "integer" if integer else "lp"
    stats = []
    cols = len(seed)
    I = eye(cols,format="csr")
    dist = vstack((hstack((I,-I)),hstack((-I,-I))),format="csr")
    obj = np.r_[np.zeros(cols),np.ones(cols)]
    x = np.clip(seed,-bound,bound)

    for k in range(50):
        if time.monotonic()>=start+seconds:
            break
        scores = sep.minimum_invalid(x,384)
        score = scores[0][1]
        near = np.rint(x).astype(np.int64)
        if score>=1-1e-7:
            if np.all(eq@near==0) and sep.minimum_invalid(near)[0][1]>=1:
                return sep.vector(near),stats,"integer_candidate"
            if mode=="integer":
                return None,stats,"integrality_or_tolerance"
            mode = "integer"
        added = [w for w,e in scores if e<1-1e-7 and w not in cutset]
        if k and score<1-1e-7 and not added:
            return None,stats,"stalled_on_cut_tolerance"
        cutset.update(added)
        rows.append(sep.matrix(added))
        cuts = csr_matrix(np.vstack(rows),dtype=float)
        eqmat = hstack((equality,csr_matrix(equality.shape)),format="csr")
        ineq = vstack((dist,hstack((-cuts,csr_matrix(cuts.shape)))),format="csr")
        limit = max(1,start+seconds-time.monotonic())
        tail = np.r_[seed,-seed,-np.ones(cuts.shape[0])]
        limits = Bounds(np.r_[-bound,np.zeros(cols)],np.r_[bound,np.full(cols,np.inf)])
        if mode=="lp":
            result = linprog(obj,A_ub=ineq,b_ub=tail,A_eq=eqmat,b_eq=np.zeros(len(independent)),
                             bounds=list(zip(limits.lb,limits.ub)),method="highs",
                             options={"time_limit":limit})
        else:
            result = milp(obj,integrality=np.r_[np.ones(cols),np.zeros(cols)],bounds=limits,
                          constraints=(LinearConstraint(ineq,-np.inf,tail),
                                       LinearConstraint(eqmat,0,0)),
                          options={"time_limit":limit})
        stats.append(dict(iteration=k,mode=mode,cuts=len(cutset),tested_gap=score,status=result.status))
        print(stats[-1],flush=True)
        if result.x is None:
            return None,stats,"solver_returned_no_candidate"
        x = result.x[:cols]
    return None,stats,"budget"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--cap",type=int,choices=range(56,71),default=64)
    p.add_argument("--seconds",type=int,choices=range(20,181),default=70)
    p.add_argument("--integer",action="store_true")
    p.add_argument("--source-version",type=int,choices=(7,9,11),default=7)
    p.add_argument("--fill-boundary",action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("use a fresh output path")
    leaf = construct(args.source_version)
    proof = verify(leaf,deadline=time.monotonic()+90)
    good = proof["all_zero_words"]
    q,history,status = search(leaf,good,args.cap,args.seconds,args.integer,
                              fill_boundary=args.fill_boundary)
    out = dict(status=status,cap=args.cap,variables=leaf["variables"],history=history,
               source_version=args.source_version,fill_boundary=args.fill_boundary)
    if q is not None:
        audit = component_cube_audit(q,leaf["variables"],15,deadline=time.monotonic()+90)
        if audit.pop("all_zero_words") != good or max(map(abs,q[1:]))>args.cap:
            raise ValueError("independent cube audit rejected coefficient proposal")
        out.update(status="verified",coefficients=q,independent_cube_audit=audit)
    atomic_json(args.output,out)
    print(out["status"],flush=True)


if __name__=="__main__":
    main()
