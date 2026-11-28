"""Synthesize a packed two-trit tail for the balanced ternary midpoint."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement, product
import json
from math import lcm
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

import numpy as np
from scipy.optimize import linprog
from scripts.analyze_ternary_collective_cell import features
from scripts.polish_streaming_fixed_leaf import atomic_json


def partition(columns, shifts):
    """Independent direct residue classification for a given affine readout."""
    groups = [[[] for _ in range(9)] for _ in range(3)]
    invalid = set()
    for pos,(b,t) in enumerate(((1,-1),(0,0),(2,1))):
        for w in range(1<<len(columns)):
            d = sum(a for j,(a,_) in enumerate(columns) if w>>j&1)%9
            a = sum(a for j,(_,a) in enumerate(columns) if w>>j&1)%3
            full = w<<2 | b
            if (a-t*d)%3==shifts[pos]:
                groups[pos][d].append(full)
            else:
                invalid.add(full)
    return [fiber for row in groups for fiber in row],invalid


def charts(width):
    """One representative per signed permutation of output columns."""
    bank = [(d,a) for d in range(9) for a in range(3)
            if (d or a) and (d,a)<=((-d)%9,(-a)%3)]
    for columns in combinations_with_replacement(bank,width):
        ww = tuple(range(1<<width))
        pts = [(sum(d for j,(d,_) in enumerate(columns) if w>>j&1)%9,
                sum(a for j,(_,a) in enumerate(columns) if w>>j&1)%3) for w in ww]
        labels = []
        for t in (-1,0,1):
            fibers = [[[] for _ in range(9)] for _ in range(3)]
            for w,(d,a) in zip(ww,pts):
                fibers[(a-t*d)%3][d].append(w)
            labels.append(tuple((s,g) for s,g in enumerate(fibers) if all(g)))
            if not labels[-1]:
                break
        if len(labels)==3 and labels[-1]:
            yield columns,labels


def probe(width, seconds, maximum_charts, max_nodes):
    n = width+2
    sites = tuple(features((1<<n)-1,n))
    rows = np.asarray([[int(k in f) for k in sites]
                       for f in (features(w,n) for w in range(1<<n))],dtype="float64")
    ob = np.zeros(len(sites))
    legal_inputs = (1,0,2)  # (b,c) on the t=-1,0,+1 one-hot chart.
    deadline = time.monotonic()+seconds
    cs = list(charts(width))
    # Prefer measurable duplicate freedom; coordinates are already signed-permutation canonical.
    cs.sort(key=lambda row:-sum(max(sum(len(f)>1 for f in gg) for _,gg in labels)
                               for labels in row[1]))
    stats = dict(radix_charts=len(cs),radix_charts_tested=0,readouts_tested=0,
                 bounded_readouts=0,lp_calls=0,numerical_unknowns=0)
    for cols,labs in cs[:maximum_charts]:
        if time.monotonic()>=deadline:
            break
        stats["radix_charts_tested"]+=1
        choices = sorted(product(*labs),key=lambda tup:sum(len(f)==1 for _,gg in tup for f in gg))
        for labels in choices:
            if time.monotonic()>=deadline:
                break
            stats["readouts_tested"]+=1
            groups = tuple(tuple((w<<2)|b for w in ff)
                           for b,(_,gg) in zip(legal_inputs,labels) for ff in gg)
            good = set().union(*map(set,groups))
            bad = {w for w in range(1<<n) if (w&3) in legal_inputs and w not in good}
            lower = -np.asarray([int(w in bad) for w in range(1<<n)],dtype="float64")
            tally = 0

            def walk(seed):
                nonlocal tally
                if tally>=max_nodes or time.monotonic()>=deadline:
                    return None
                tally+=1
                stats["lp_calls"]+=1
                result = linprog(ob,A_ub=-rows,b_ub=lower,
                                 A_eq=rows[list(seed)] if seed else None,
                                 b_eq=np.zeros(len(seed)) if seed else None,
                                 bounds=(None,None),method="highs",
                                 options={"time_limit":max(.02,deadline-time.monotonic())})
                if not result.success:
                    stats["numerical_unknowns"]+=int(result.status!=2)
                    return None
                en = rows @ result.x
                missing = min((f for f in groups if min(en[w] for w in f)>1e-7),
                              key=lambda f:(len(f),min(en[w] for w in f)),default=())
                if not missing:
                    exact = [Fraction(float(x)).limit_denominator(16384) for x in result.x]
                    den = lcm(*(x.denominator for x in exact))
                    q = tuple(int(x*den) for x in exact)
                    energy = [sum(q[j]*int(v) for j,v in enumerate(a)) for a in rows]
                    if (min(energy)>=0 and all(energy[w]>0 for w in bad)
                            and all(min(energy[w] for w in f)==0 for f in groups)):
                        return q
                    stats["numerical_unknowns"]+=1
                    return None
                for w in sorted(missing,key=lambda w:en[w]):
                    hit = walk((*seed,w))
                    if hit is not None:
                        return hit
                return None

            result = walk(tuple(f[0] for f in groups if len(f)==1))
            if result is not None:
                return dict(status="verified",statistics=stats,columns=cols,
                            slope_order=(-1,0,1),shifts=tuple(s for s,_ in labels),
                            coefficients=tuple(zip(sites,result)),groups=len(groups),
                            maxQ=max(map(abs,result)))
            stats["bounded_readouts"]+=int(tally>=max_nodes)
    return dict(status="no_certificate",statistics=stats)


def _verify_dual(certificate, width):
    columns = certificate["columns"]
    n = width+2
    groups,invalid = partition(columns,certificate["shifts"])
    if not all(groups):
        raise ValueError("dual does not refer to a covering chart")
    mandatory = {fiber[0] for fiber in groups if len(fiber)==1}
    terms = {}
    deficit = 0
    for kind in ("nonnegative","equalities"):
        for w,c in certificate[kind]:
            if (type(w) is not int or type(c) is not int or not 0<=w<1<<n
                    or (kind=="nonnegative" and c<=0)
                    or (kind=="equalities" and w not in mandatory)):
                raise ValueError("invalid dual support")
            if kind=="nonnegative" and w in invalid:
                deficit += c
            for k in features(w,n):
                terms[k]=terms.get(k,0)+c
    if any(terms.values()) or deficit<=0:
        raise ValueError("dual is not an exact Farkas contradiction")


def verify_refutation(report):
    """Replay all certificates using integer arithmetic, no optimizer."""
    width = report["width"]
    if width!=5:
        raise ValueError("five-bit packed-tail refutation expected")
    expected = {(tuple(c),tuple(s[0] for s in labels))
                for c,choices in charts(width) for labels in product(*choices)}
    witnessed = set()
    for cert in report["certificates"]:
        k = (tuple(tuple(c) for c in cert["columns"]),tuple(cert["shifts"]))
        if k in witnessed or k not in expected:
            raise ValueError("duplicate or unexpected chart")
        _verify_dual(cert,width)
        witnessed.add(k)
    if expected!=witnessed:
        raise ValueError("packed-tail census not fully refuted")
    return len(witnessed)


def refute_roots(seconds):
    width = 5
    n = width+2
    deadline = time.monotonic()+seconds
    sites = tuple(features((1<<n)-1,n))
    rows = np.asarray([[int(k in f) for k in sites]
                       for f in (features(w,n) for w in range(1<<n))],dtype="float64")
    cs = list(charts(width))
    proof = dict(width=width,radix_charts=len(cs),certificates=[])
    for cols,chosen in cs:
        for lab in product(*chosen):
            shifts = tuple(x[0] for x in lab)
            groups,bad = partition(cols,shifts)
            mandatory = [f[0] for f in groups if len(f)==1]
            eq = np.concatenate((rows.T,rows[mandatory].T),axis=1)
            lb = np.zeros(eq.shape[1])
            lb[list(bad)] = 1
            eq = np.vstack((eq,lb))
            rhs = np.zeros(eq.shape[0])
            rhs[-1] = 1
            if time.monotonic()>=deadline:
                raise TimeoutError("dual census deadline")
            res = linprog(np.zeros(eq.shape[1]),A_eq=eq,b_eq=rhs,
                          bounds=[(0,None)]*len(rows)+[(None,None)]*len(mandatory),
                          options={"time_limit":max(.1,deadline-time.monotonic())},
                          method="highs")
            if not res.success:
                raise ValueError("readout was not refuted by its mandatory rows")
            q = tuple(Fraction(float(x)).limit_denominator(16384) for x in res.x)
            den = lcm(*(x.denominator for x in q))
            q = tuple(int(x*den) for x in q)
            cert = dict(columns=cols,shifts=shifts,
                        nonnegative=[(w,v) for w,v in enumerate(q[:len(rows)]) if v],
                        equalities=[(w,v) for w,v in zip(mandatory,q[len(rows):]) if v])
            _verify_dual(cert,width)
            proof["certificates"].append(cert)
    proof.update(status="exactly_refuted",readouts=verify_refutation(proof))
    return proof


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--seconds",type=float,default=14)
    p.add_argument("--max-charts",type=int,default=400)
    p.add_argument("--max-nodes",type=int,default=96)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--refute-roots",action="store_true")
    group.add_argument("--verify",action="store_true",help="replay saved certificates instead of fitting")
    a = p.parse_args()
    if a.verify:
        report = json.loads(a.output.read_bytes())
        print("verified exact duals",verify_refutation(report))
        return
    if (a.output.exists() or not 1<=a.seconds<=45
            or not 1<=a.max_charts<=400 or not 1<=a.max_nodes<=200):
        p.error("fresh receipt and bounded local search required")
    result = refute_roots(a.seconds) if a.refute_roots else probe(5,a.seconds,a.max_charts,a.max_nodes)
    atomic_json(a.output,result)
    print({k:v for k,v in result.items() if k!="certificates"},flush=True)


if __name__ == "__main__":
    main()
