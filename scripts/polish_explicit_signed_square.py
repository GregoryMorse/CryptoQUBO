"""Polish a sampled explicit section without changing its decoded zero relation."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import PARENT_FIELDS
from compiler.signed_projective_square import _attach_complement_sign, _explicit_program, _gauge
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, compile_shared_inverse_variant, inverse_leaf_fingerprint,
    metrics, restrict_coefficients, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.compile_ternary_joint_window import ZeroGaugeSearch
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def _zero_gauge(model, words):
    n = model['variables']
    Z = ZeroGaugeSearch(model)
    bits = np.array([[w>>j&1 for j in range(n)] for w in words],dtype=np.int8)
    Z.observe(bits)
    return _gauge(model,words,Z.word)[0],Z.word


def _insert_root(q, d, n, w):
    signed = _attach_complement_sign(q,d,d)
    c,h,j = _zero_auxiliary_terms(signed,d+1)
    bits = tuple(w>>i&1 for i in range(d+1))
    aliases = tuple((i,b,1-2*b) for i,b in enumerate(bits))
    c,h,j = _zero_auxiliary_terms(restrict_coefficients(signed,aliases,d+1),d+1)
    return np.asarray(_zero_auxiliary_vector(c,h+[0]*(n-d-1),j),dtype=np.int64)


def optimize(parent, spec, *, split_seconds, cap):
    initial = spec['root_coefficients']
    root_q = initial[1:]+initial[:1]
    args = (spec['support'],spec['anchor'],spec['projective_row'])
    selected = spec['selected_words']
    before,words = _explicit_program(parent,selected,root_q,*args)
    n,d = before['variables'],parent['variables']
    base,w = _zero_gauge(before,words)
    # Only the small root polynomial varies. Its exact linear contribution
    # to the compiled and gauged full QUBO can be read column by column.
    k = len(root_q)
    identity = np.eye(k,dtype=int)
    T = np.column_stack([_insert_root(row,d,n,w) for row in identity])
    fixed = np.asarray(base['coefficients'])-T@root_q
    live = np.any(T!=0,axis=1)
    if (np.abs(fixed[~live])>cap).any():
        raise ValueError('fixed bank terms already exceed the requested cap')
    z = (np.arange(1<<d)[:,None]>>np.arange(d))&1
    F = np.column_stack([z,*[z[:,i]*z[:,j] for i,j in combinations(range(d),2)],np.ones(len(z),dtype=int)])
    req = np.ones(len(z),dtype=int)
    req[selected] = 0
    root_check = LinearConstraint(F,req,np.where(req,np.inf,0))
    qcap = LinearConstraint(T[live],-cap-fixed[live],cap-fixed[live])
    sol = milp(np.zeros(k),integrality=np.ones(k),bounds=Bounds(-64,64),
               constraints=(root_check,qcap),options=dict(time_limit=split_seconds,mip_rel_gap=0))
    trial = dict(root_gauge=w,status=int(sol.status),has_incumbent=sol.x is not None,requested_cap=cap)
    if sol.x is None:
        return base,trial
    coef = tuple(map(int,np.rint(sol.x)))
    e = F@coef
    rebuilt = fixed+T@coef
    if (e<req).any() or (e[selected]!=0).any() or (np.abs(rebuilt)>cap).any():
        raise ValueError('MILP incumbent failed exact integer checks')
    raw,zwords = _explicit_program(parent,selected,coef,*args)
    test,_ = _gauge(raw,zwords,w)
    if tuple(rebuilt)!=test['coefficients']:
        raise ValueError('compiled polynomial does not match section-polish map')
    leaf,_ = _zero_gauge(raw,zwords)
    return min((base,leaf),key=shared_leaf_rank),trial


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--prime',type=int,default=29)
    cli.add_argument('--seconds',type=int,choices=range(1,31),default=12)
    cli.add_argument('--cap',type=int,choices=range(2,65),default=16)
    cli.add_argument('--commit',action='store_true')
    args = cli.parse_args()
    stem = args.output.stem
    path = args.output.parent
    staged,backup,backup_txt = (path/(stem+x) for x in ('_leaf.json','_before.json','_before.txt'))
    if any(f.exists() for f in (args.output,staged,backup,backup_txt)):
        cli.error('fresh outputs required')
    snapshot = SHARED_CATALOG.read_bytes()
    summary = SHARED_CATALOG.with_suffix('.txt')
    text = summary.read_bytes()
    doc = json.loads(snapshot)
    root = compile_shared_inverse_leaf(args.prime)
    parent = {k:root[k] for k in PARENT_FIELDS}
    source = args.source.read_bytes()
    candidates = json.loads(source)
    if inverse_leaf_fingerprint(parent)!=candidates['parent']:
        raise ValueError('parent no longer matches its exact section source')
    spec = next(s for s in candidates['lp_feasible'] if s.get('root_coefficients'))
    point,trial = optimize(parent,spec,split_seconds=args.seconds,cap=args.cap)
    m,n = point['modulus'],point['variables']
    proof = verify_shared_leaf_certificate(point,deadline=time.monotonic()+45)
    oracle = component_cube_audit(point['coefficients'],n,parent['variables']+1,
                                  deadline=time.monotonic()+45)
    stat = metrics(point)
    if (proof['all_zero_words']!=oracle['all_zero_words'] or oracle['assignments']!=1<<n
            or oracle['minimum_invalid_energy']<1 or stat['maxh']!=0):
        raise ValueError('explicit signed cube disagrees with its typed replay')
    point.update(verification=proof,independent_component_cube_audit=oracle,metrics=stat,
                 construction_parent_fingerprint=inverse_leaf_fingerprint(parent),
                 source='scripts/polish_explicit_signed_square.py')
    compile_shared_inverse_variant(point)
    eligible = n<=4*(m-1).bit_length() and stat['maxQ']<=16
    receipt = dict(modulus=m,variables=n,new_metrics=stat,eligible=eligible,published=False,
                   fingerprint=inverse_leaf_fingerprint(point),trial=trial,
                   source_sha256=sha256(source).hexdigest(),before_sha256=sha256(snapshot).hexdigest(),
                   unit_pairs=proof['unit_pairs'],assignments=oracle['assignments'])
    atomic_json(staged,point)
    if args.commit and eligible:
        if SHARED_CATALOG.read_bytes()!=snapshot or summary.read_bytes()!=text:
            raise ValueError('catalog changed during exact audit')
        if any(row['modulus']==m for row in doc['entries']):
            raise ValueError('this tool only adds new atomic moduli')
        doc['entries'] = sorted((*doc['entries'],point),key=lambda row:row['modulus'])
        rendered = shared_summary(doc)
        atomic_text(backup,snapshot.decode('utf-8'))
        atomic_text(backup_txt,text.decode('utf-8'))
        atomic_json(SHARED_CATALOG,doc)
        atomic_text(summary,rendered)
        receipt.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(args.output,receipt)
    print(json.dumps(receipt),flush=True)


if __name__=='__main__':
    main()
