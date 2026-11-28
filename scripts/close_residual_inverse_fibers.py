"""Reuse a capped LP while checking coordinated changes of two inverse witnesses."""

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.projective_qubo import lift_matrix
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,complement_shared_leaf,compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.compress_catalog_affine_ports import digest
from scripts.fit_flexible_projective_fibers import inverse_fibers,exact_real_projection
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.optimize_projective_leaf import half_rows
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay_face_bound(chart,L,cared,objective,cap,proof):
    """An integer replay of a lower bound on the summed selected energies."""
    n=chart['variables'];root=n-1
    den=proof['denominator']
    if type(den) is not int or den<1:
        raise ValueError('positive exact multiplier denominator required')
    chosen=sorted(set(cared))
    cut=sorted(proof['rows'],key=lambda pair:pair[0])
    if (len({w for w,a in cut})!=len(cut) or any(not 0<=w<1<<root or type(a) is not int or a<0 for w,a in cut)
            or any(w not in chosen or type(a) is not int for w,a in proof['equalities'] )
            or any(type(i) is not int or not 0<=i<len(L[n:-1]) or type(a) is not int for i,a in proof['edges'])):
        raise ValueError('invalid bound row or multiplier')
    weights=[a for name in ('rows','equalities','edges') for _,a in proof[name]]
    if sum(map(abs,weights))+den>=1<<46:
        raise ValueError('finite exact replay envelope exceeded')
    rf=half_rows(chart,root,objective)[0].sum(axis=0)
    g=den*rf
    mass=0
    if cut:
        F,b=half_rows(chart,root,[w for w,a in cut]); lam=np.array([a for w,a in cut],dtype=np.int64)
        g -= F.T@lam; mass=int(b@lam)
    Z=half_rows(chart,root,chosen)[0]
    E=np.zeros(len(Z),dtype=np.int64)
    for w,a in proof['equalities']:
        E[chosen.index(w)] += a
    g -= Z.T@E
    for i,a in proof['edges']:
        g -= int(a)*L[n+i]
    value=mass-cap*sum(abs(a) for i,a in proof['edges'])-cap*n*sum(map(abs,map(int,g)))
    return Fraction(value,den)


class CappedFace:
    def __init__(self,env,chart,L,cared,active,cap,stop):
        import gurobipy as gp
        self.gp,self.chart,self.root,self.stop = gp,chart,chart['variables']-1,stop
        self.L,self.cap,self.cared,self.batches = L,cap,sorted(cared),[]
        self.model = gp.Model(env=env)
        self.model.Params.Threads = 1
        self.model.Params.SoftMemLimit = .36
        self.model.Params.Method = 1
        self.model.Params.FeasibilityTol = 1e-9
        self.model.Params.OptimalityTol = 1e-9
        n=chart['variables']
        self.A = self.model.addMVar(L.shape[1],lb=-cap*n,ub=cap*n)
        self.up = self.model.addConstr(L[n:-1]@self.A<=cap)
        self.lo = self.model.addConstr(L[n:-1]@self.A>=-cap)
        self.eq = self.model.addConstr(half_rows(chart,self.root,cared)[0]@self.A==0)
        self.words = set()
        self.add(active)

    def add(self,words):
        fresh = set(words)-self.words
        if fresh:
            words=sorted(fresh)
            F,b = half_rows(self.chart,self.root,words)
            cons=self.model.addConstr(F@self.A>=b)
            self.batches.append((words,cons))
            self.words.update(fresh)

    def minimize(self,row,subcap=.40):
        left=self.stop-time.monotonic()
        if left<.04:
            return None,None
        self.model.Params.TimeLimit=min(left,subcap)
        self.model.setObjective(row@self.A)
        self.model.optimize()
        if self.model.Status!=self.gp.GRB.OPTIMAL:
            return None,None
        return float(self.model.ObjVal),np.asarray(self.A.X)

    def exact_bound(self,words):
        for scale in (100000,100000000):
            quantize=lambda x:int(round(float(x)*scale))
            rows=[[w,a] for keys,C in self.batches for w,p in zip(keys,C.Pi) if (a:=max(0,quantize(p)))]
            eq=[[w,a] for w,p in zip(self.cared,self.eq.Pi) if (a:=quantize(p))]
            edges=[[i,a] for i,p in enumerate(self.up.Pi+self.lo.Pi) if (a:=quantize(p))]
            proof=dict(denominator=scale,rows=rows,equalities=eq,edges=edges)
            value=replay_face_bound(self.chart,self.L,self.cared,words,self.cap,proof)
            if value>0:
                return dict(proof,exact_lower=str(value))
        return None

    def close(self):
        self.model.dispose()


def run(source,partial,cap,seconds,second_limit,output,*,close_single=False):
    import gurobipy as gp
    if (source['variables']>18 or partial['status']!='bounded_no_exact_section'
            or partial['source_parent_fingerprint']!=inverse_leaf_fingerprint(source)):
        raise ValueError('bounded current partial chart required')
    step=min((r for r in partial['epochs'] if 'uncovered' in r),key=lambda r:(r['uncovered'],r['selected_loss']))
    if len(step['uncovered_fibers'])!=1:
        raise ValueError('exactly one outstanding inverse fiber required')
    first,=step['uncovered_fibers']
    n=source['variables'];root=n-1; mask=(1<<n)-1
    canon=lambda w:min(w,w^mask)
    chart=complement_shared_leaf(source,partial['gauge'])
    fib=inverse_fibers(chart)
    choices={int(k):w for k,w in partial['best_partial_section'].items()}
    if set(choices)!=set(fib) or any(w not in fib[k] for k,w in choices.items()) or choices[first]==0:
        raise ValueError('the partial section lost a label or released its zero anchor')
    anchor=next(k for k in choices if choices[k]==0)
    act={canon(w) for w in partial['active_words']}
    L,_=lift_matrix(n,root)
    sections={k:dict(zip(ws,half_rows(chart,root,ws)[0])) for k,ws in fib.items()}
    oracle=GrayHalfCubeOracle(dict(chart,width=n))
    stamp=digest(SHARED_CATALOG)
    end=time.monotonic()+seconds
    report=dict(status='bounded_no_exact_completion',modulus=source['modulus'],first=first,cap=cap,
                source_shared_sha256=stamp,parent_fingerprint=inverse_leaf_fingerprint(source),
                gauge=partial['gauge'],single_release=[],double_release=[],rational_certificate=None)

    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        rank=Counter()
        order=sorted(w for k,w in choices.items() if k!=first)
        label_by_word={w:k for k,w in choices.items()}
        face=CappedFace(env,chart,L,order,act|set(fib[first]),cap,min(end,time.monotonic()+(seconds if close_single else 8)))
        try:
            for w,row in sections[first].items():
                val,y=face.minimize(row)
                if close_single:
                    for _ in range(12):
                        if y is None or val>1e-8:
                            break
                        bad,scan=oracle.scan(L@y,batch=192,deadline=face.stop)
                        if bad==[]:
                            proof=exact_real_projection(chart,root,oracle,y,L,set(order)|{w},set().union(*fib.values()),end)
                            if proof and Fraction(proof['normalized_maxQ'])<cap:
                                report.update(status='verified_rational',rational_certificate=proof,chosen=[w])
                            break
                        fresh={canon(z) for z in bad or ()}-face.words
                        if not fresh:
                            break
                        act.update(fresh);face.add(fresh)
                        val,y=face.minimize(row,2.)
                if val is not None:
                    for z,p in zip(order,face.eq.Pi):
                        rank[label_by_word[z]]+=abs(float(p))
                report['single_release'].append(dict(word=w,lower_estimate=val,
                                                     exact_bound=face.exact_bound([w]) if val is not None and val>1e-8 else None))
                if report['rational_certificate']:
                    break
        finally:
            face.close()

        for second in sorted(set(fib)-{first,anchor},key=lambda k:(-rank[k],k))[:second_limit]:
            if time.monotonic()+1.0>=end or report['rational_certificate']:
                break
            care={w for k,w in choices.items() if k not in (first,second)}
            menus=set(fib[first])|set(fib[second])
            face=CappedFace(env,chart,L,care,act|menus,cap,min(end,time.monotonic()+14))
            trial=dict(second=second,leverage=rank[second],sizes=[len(fib[first]),len(fib[second])],
                       screened=[],joint=[],cuts=0)
            report['double_release'].append(trial)
            try:
                menu=[]
                for k in (first,second):
                    kept=[]
                    for w,row in sections[k].items():
                        val,_=face.minimize(row,.24)
                        if val is None or val<=1e-8:
                            kept.append(w)
                    # Include timeouts in the numerical shortlist. The fit
                    # count is bounded; this is not an exhaustive rejection.
                    kept.sort(key=lambda w:((w^choices[k]).bit_count(),w))
                    trial['screened'].append(len(kept))
                    menu.append(kept)
                    if not kept:
                        break
                if len(menu)!=2 or not menu[1]:
                    continue
                pair=sorted(((a,b) for a in menu[0] for b in menu[1]),
                            key=lambda ab:(sum((w^choices[k]).bit_count() for w,k in zip(ab,(first,second))),ab))
                for a,b in pair[:160]:
                    if time.monotonic()+.15>=face.stop:
                        break
                    row=sections[first][a]+sections[second][b]
                    val,y=face.minimize(row)
                    entry=dict(words=[a,b],lower_estimate=val)
                    trial['joint'].append(entry)
                    if y is None or val>1e-8:
                        continue
                    for _ in range(10):
                        bad,sc=oracle.scan(L@y,batch=192,deadline=face.stop)
                        entry['scan']=sc['status']
                        if bad==[]:
                            cover=care|{a,b}
                            proof=exact_real_projection(chart,root,oracle,y,L,cover,set().union(*fib.values()),end)
                            if proof is not None and Fraction(proof['normalized_maxQ'])<cap:
                                report.update(status='verified_rational',rational_certificate=proof,
                                              chosen=[a,b],second=second,required_count=len(cover))
                            break
                        fresh={canon(w) for w in bad or ()}-face.words
                        if not fresh:
                            break
                        act.update(fresh);face.add(fresh);trial['cuts']+=len(fresh)
                        val,y=face.minimize(row,.9)
                        if y is None or val>1e-8:
                            break
                    if report['rational_certificate']:
                        break
            finally:
                face.close()
                atomic_json(output,report)
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError('source catalog changed during rational closure')
    report['active_words']=sorted(act)
    atomic_json(output,report)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('partial',type=Path); p.add_argument('output',type=Path)
    p.add_argument('--cap',type=int,choices=range(32,96),default=64)
    p.add_argument('--seconds',type=int,choices=range(5,101),default=70)
    p.add_argument('--second-limit',type=int,choices=range(31),default=12)
    p.add_argument('--close-single',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    partial=json.loads(a.partial.read_bytes())
    r=run(compile_shared_inverse_leaf(partial['modulus']),partial,a.cap,a.seconds,a.second_limit,a.output,
          close_single=a.close_single)
    print(r['status'],len(r['double_release']),(r['rational_certificate'] or {}).get('normalized_maxQ'),flush=True)
