"""Bounded searches for a two-product, three-state ternary technology cell."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json


def features(word, n):
    return ((), *((i,) for i in range(n) if word >> i & 1),
            *combinations((i for i in range(n) if word >> i & 1), 2))


def truth(word, shape):
    sign = word & 1
    trits = [((word >> i & 1), (word >> (i+1) & 1)) for i in (1,3,5,7)]
    if any(a == b == sign for a,b in trits):
        return None
    s = 2*sign-1
    t,u,v,w = (b-a for a,b in trits)
    goal = s*(t*u+v*w)
    if shape == "direct":
        shift = 0
    elif shape == "product-correction":
        _,c,d,e,_,g,h,i = (word >> j & 1 for j in range(1,9))
        shift = -2-2*sign+c-e+g-i
    elif shape == "square-correction":
        shift = s*(t*t+u*u+v*v+w*w)-2*sign+1
    else:
        raise ValueError("unknown readout shape")
    return (goal-shift) % 3


def verify(n, q, shape):
    coeff = {tuple(k):v for k,v in q}
    witnesses = set()
    zero_count = 0
    for word in range(1 << n):
        e = sum(coeff.get(k,0) for k in features(word,n))
        inputs = word & 511
        target = truth(inputs,shape)
        if e < 0 or target is not None and e == 0 and (word >> 9).bit_count() % 3 != target:
            raise ValueError("collective cell certificate is not exact")
        if target is not None and e == 0:
            witnesses.add(inputs)
            zero_count += 1
    if len(witnesses) != 162:
        raise ValueError("collective cell lost a promised input")
    return dict(legal_inputs=len(witnesses),legal_zero_words=zero_count,cube=1<<n)


def fit(shape,cap,seconds,neutral):
    from pyscipopt import Model, quicksum

    n = 12
    started = time.monotonic()
    model = Model()
    try:
        model.hideOutput()
        model.setRealParam("limits/time",seconds)
        model.setRealParam("limits/memory",256)
        model.setIntParam("parallel/maxnthreads",1)
        variables = (*features((1<<n)-1,n),)
        q = {k:model.addVar(vtype="INTEGER",lb=-cap if k else 0,ub=cap) for k in variables}
        if neutral:
            for i in range(n):
                model.addCons(2*q[i,]+quicksum(q[tuple(sorted((i,j)))] for j in range(n) if i!=j)==0)
        for b in range(512):
            if neutral and b & 1:
                continue
            required = truth(b,shape)
            options = []
            for r in range(8):
                energy = quicksum(q[k] for k in features(b+(r<<9),n))
                valid = required is not None and r.bit_count()%3==required
                model.addCons(energy >= int(required is not None and not valid))
                if valid:
                    enabled = model.addVar(vtype="BINARY")
                    model.addConsIndicator(energy <= 0, binvar=enabled)
                    options.append(enabled)
            if options:
                model.addCons(quicksum(options)>=1)
        model.optimize()
        ans = dict(shape=shape,cap=cap,seconds=seconds,neutral=neutral,
                   status=str(model.getStatus()),nodes=model.getNNodes())
        if model.getNSols():
            sol = model.getBestSol()
            coeff = [(k,round(model.getSolVal(sol,v))) for k,v in q.items()]
            ans.update(coefficients=coeff,certificate=verify(n,coeff,shape),
                       actual_maxQ=max(abs(v) for _,v in coeff))
        ans["wall_seconds"] = time.monotonic()-started
        return ans
    finally:
        model.freeProb()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--seconds",type=float,default=8)
    p.add_argument("--cap",type=int,default=16)
    p.add_argument("--free-fields",action="store_true")
    args = p.parse_args()
    if args.output.exists() or not 1<=args.seconds<=20 or not 2<=args.cap<=64:
        p.error("fresh output, cap 2..64, and 1..20 seconds per chart required")
    results = []
    for case in ("direct","product-correction","square-correction"):
        ans = fit(case,args.cap,args.seconds,not args.free_fields)
        results.append(ans)
        print(case,ans["status"],ans.get("certificate"),flush=True)
        atomic_json(args.output,dict(records=results))


if __name__ == "__main__":
    main()
