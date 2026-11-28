"""Prove which imported extremal cells are outside adjacent-root sums.

A quadratic nonnegative on the6-cube with zero-feature rank21 spans an
extreme ray of the22-dimensional coefficient cone. Any nonnegative sum
decomposition of it must use proportional summands. Adjacent-root pair
coefficients have the form lambda*a_i*a_j and obey every disjoint-pair
quartic identity. A violated identity therefore rules out ANY positive
sum of adjacent-root penalties,not just one guessed root expression.
"""
from pathlib import Path
from itertools import combinations
import hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import cut_to_quadratic
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def run(source,output):
    from sympy import Matrix
    data=json.loads(source.read_text());_,F=features(range(64),6);F=F.astype(np.int64);results=[];nonroot=[]
    for rep in data['representatives']:
        q=cut_to_quadratic(rep['coefficients'],rep['rhs'],7);E=F@np.asarray(q,dtype=np.int64)
        if np.min(E)<0:raise ValueError('invalid imported cell')
        zeroes=np.flatnonzero(E==0);rank=Matrix(F[zeroes].tolist()).rank()
        if rank!=21:raise ValueError('imported cell does not span an independently checked extreme ray')
        p=dict(zip(combinations(range(6),2),q[6:-1]));witness=None
        for i,j,k,l in combinations(range(6),4):
            products=(p[i,j]*p[k,l],p[i,k]*p[j,l],p[i,l]*p[j,k])
            if len(set(products))>1:witness=dict(axes=(i,j,k,l),disjoint_pair_products=products);break
        if witness:nonroot.append(rep['class'])
        results.append(dict(family=rep['class'],primitive_quadratic=q,all64energies=E.tolist(),zero_feature_rank=rank,
            rank_one_pair_identity_violation=witness,positive_sum_of_adjacent_roots_excluded=bool(witness)))
    report=dict(format='cryptoqubo.exact-nonroot-six-cell-families.v1',source=data['source'],
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        proved_outside_adjacent_root_cone_families=nonroot,representative_certificates=results,
        proof='Full cube positivity+zero-feature rank21 implies extreme ray;each adjacent-root pair vector has rank-one offdiagonal quartic identities;any positive decomposition must be proportional.',
        converse_for_families_without_quartic_witness_NOT_claimed=True,public_modular_catalog_mutated=False)
    atomic_json(output,report);print(dict(exact_nonroot_families=nonroot),flush=True);return report


if __name__=='__main__':run(ROOT/'compiler/data/smapo_cut7_orbit_representatives.json',ROOT/'research_results/compact_campaign_20261001/round891/nonroot_family_certificate.json')
