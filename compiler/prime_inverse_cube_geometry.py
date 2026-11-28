"""Exact antipodal-plane restrictions for ideal quadratic inverse leaves.

THEOREM (odd prime p, v TOTAL Boolean coordinates, arbitrary affine offsets,
real quadratic coefficients, hidden auxiliaries allowed): if Q>=0, every
zero decodes to xy=1 mod p, and every unit pair has a zero witness, then

                  2**v >= h*(h-1)+2, h=(p-1)//2.

Proof. Choose one zero z_x for every unit x. For any four selected words
with XOR zero, put o=bitwise-majority of the first three. Their three
differences from o are disjoint, so the four complementary parity words
have the same sum of ALL quadratic features. Nonnegativity forces these
four words to zero too (the identity also holds for degenerate cubes).
Their decoded pairs are (A-x_i,B-y_i), A=sum(x_i)/2,B=sum(y_i)/2 in F_p.
If all are valid, B*x_i**2-A*B*x_i+A=0 for four distinct x_i. A polynomial
of degree<=2 cannot have four distinct roots unless A=B=0. The four x_i
therefore have sum0 and inverse-sum0. Their root polynomial has odd
elementary coefficients e1=e3=0, hence is even: the quartet is exactly
{a,-a,b,-b}. Conversely such quartets have only valid completions.

Now bucket all unordered witness pairs by their nonzero Boolean XOR.
A bucket containing a non-antipodal pair {a,b} has at most two pairs,
the only possible other pair being {-a,-b}. A bucket containing an
antipodal pair contains ONLY antipodal pairs. There are 2*h*(h-1)
non-antipodal pairs and at least one antipodal bucket. Thus at least
h*(h-1)+1 different nonzero XORs exist, proving the bound.

For a fixed Boolean-coordinate dictionary, every NON-antipodal quartet
must have odd parity in at least one selected coordinate. This gives
sound support-family cuts, not the over-strong plane-free Sidon proxy.
These are necessary conditions, NOT positive QUBO/compiler theorems.
"""
from itertools import combinations
import math
import numpy as np
from sympy import isprime


def prime_inverse_variable_lower_bound(prime):
    if type(prime)is not int or prime<3 or not isprime(prime):
        raise ValueError('odd prime required')
    h=(prime-1)//2
    return (h*(h-1)+1).bit_length()


def context(truth,decoded,prime):
    truth=np.asarray(truth);decoded=np.asarray(decoded)
    prime_inverse_variable_lower_bound(prime)
    if (truth.ndim!=2 or not 1<=len(truth)<=64 or not 1<=truth.shape[1]<=256 or
            truth.dtype.kind not in 'biu'or np.any((truth!=0)&(truth!=1))or
            decoded.shape!=(len(truth),2)or decoded.dtype.kind not in 'biu'):
        raise ValueError('bounded exact Boolean dictionary and residue labels required')
    decoded=decoded.astype(np.int64)%prime
    if np.any(decoded[:,0]*decoded[:,1]%prime!=1)or len(set(map(int,decoded[:,0])))!=len(decoded):
        raise ValueError('distinct actual unit inverse labels required')
    return truth,decoded


def replay_support_cut(truth,decoded,prime,cut):
    truth,decoded=context(truth,decoded,prime)
    rows=cut['source_rows']
    if len(rows)!=4 or len(set(rows))!=4 or any(type(i)is not int or not 0<=i<len(truth)for i in rows):
        raise ValueError('four distinct source rows required')
    labels=decoded[rows]
    if np.all(labels.sum(axis=0)%prime==0):raise ValueError('a harmless antipodal quartet was excluded')
    wanted=np.flatnonzero(np.bitwise_xor.reduce(truth[rows],axis=0)).tolist()
    if wanted!=cut['resolving_dictionary_indices']:raise ValueError('semantic parity cut changed')
    half=(labels.sum(axis=0)*pow(2,-1,prime))%prime
    completion=(half-labels)%prime
    bad=int(np.count_nonzero(completion[:,0]*completion[:,1]%prime!=1))
    if not bad:raise AssertionError('non-antipodal hyperbola reflection was harmless')
    return dict(decoded_invalid_completions=bad,exact_support_family_cut=True)


def support_cuts(truth,decoded,prime,*,maximum=256,maximum_subsumption_checks=2000000):
    truth,decoded=context(truth,decoded,prime)
    if not 1<=maximum<=2048 or not 1<=maximum_subsumption_checks<=10000000:
        raise ValueError('bounded support-cut bank required')
    if math.comb(len(truth),4)>600000:raise ValueError('bounded exact quartet census required')
    masks=[sum(int(v)<<j for j,v in enumerate(row))for row in truth]
    labels=decoded.tolist();unique={};bad=harmless=0
    for rows in combinations(range(len(truth)),4):
        a,b,c,d=rows
        if ((labels[a][0]+labels[b][0]+labels[c][0]+labels[d][0])%prime==0 and
                (labels[a][1]+labels[b][1]+labels[c][1]+labels[d][1])%prime==0):
            harmless+=1;continue
        bad+=1;mask=masks[a]^masks[b]^masks[c]^masks[d]
        unique.setdefault(mask,rows)
    selected=[];subsumed=checks=0;examined=0
    for mask in sorted(unique,key=lambda a:(a.bit_count(),a)):
        examined+=1;redundant=False
        for earlier in selected:
            if checks>=maximum_subsumption_checks:break
            checks+=1
            if mask&earlier==earlier:redundant=True;subsumed+=1;break
        if redundant:continue
        selected.append(mask)
        if len(selected)>=maximum:break
    cuts=[dict(source_rows=list(unique[mask]),
        resolving_dictionary_indices=[j for j in range(truth.shape[1])if mask>>j&1])for mask in selected]
    for cut in cuts:replay_support_cut(truth,decoded,prime,cut)
    return cuts,dict(total_source_quartets=math.comb(len(truth),4),
        nonantipodal_quartets=bad,harmless_antipodal_quartets=harmless,
        distinct_necessary_parity_masks=len(unique),retained_exact_support_family_cuts=len(cuts),
        subsumed_masks=subsumed,subsumption_checks=checks,
        all_necessary_masks_returned_or_subsumed=examined==len(unique),
        source_quartet_census_complete=True,Sidon_plane_free_requirement_NOT_imposed=True,
        positive_QUBO_feasibility_NOT_implied=True)


def replay_coordinate_cut(truth,decoded,prime,cut):
    """Injectivity or exact non-antipodal parity, independently of readouts."""
    if cut['kind']=='nonantipodal_quartet':return replay_support_cut(truth,decoded,prime,cut)
    truth,decoded=context(truth,decoded,prime);rows=cut['source_rows']
    if cut['kind']!='distinct_unit_injectivity'or len(rows)!=2 or len(set(rows))!=2:
        raise ValueError('recognized exact coordinate-code cut required')
    if any(type(i)is not int or not 0<=i<len(truth)for i in rows):raise ValueError('source row outside coordinate code')
    wanted=np.flatnonzero(truth[rows[0]]^truth[rows[1]]).tolist()
    if wanted!=cut['resolving_dictionary_indices']or decoded[rows[0],0]==decoded[rows[1],0]:
        raise ValueError('unit injectivity clause changed')
    return dict(exact_unit_injectivity_cut=True)


def coordinate_conflicts(truth,decoded,selected,prime,*,maximum=64):
    """Separate ALL collision types of one selected code in O(rows**2).

    Pair XOR buckets find bad quartets without enumerating all quartets.
    Every learned clause uses the FULL dictionary, excluding a family of
    supports, while preserving opposite-pair (harmless) planes.
    """
    truth,decoded=context(truth,decoded,prime);S=list(map(int,selected))
    if len(S)!=len(set(S))or any(not 0<=j<truth.shape[1]for j in S)or not 1<=maximum<=256:
        raise ValueError('bounded selected code and conflict batch required')
    codes=[sum(int(row[j])<<i for i,j in enumerate(S))for row in truth]
    full=[sum(int(v)<<j for j,v in enumerate(row))for row in truth]
    cuts={};lookup={}
    def append(rows,kind):
        mask=0
        for i in rows:mask^=full[i]
        indices=[j for j in range(truth.shape[1])if mask>>j&1]
        cut=dict(kind=kind,source_rows=list(rows),resolving_dictionary_indices=indices)
        replay_coordinate_cut(truth,decoded,prime,cut)
        if set(indices)&set(S):raise AssertionError('separated clause does not exclude the selected code')
        cuts.setdefault(tuple(indices),cut)
    for i,code in enumerate(codes):
        if code in lookup:append((lookup[code],i),'distinct_unit_injectivity')
        else:lookup[code]=i
        if len(cuts)>=maximum:return list(cuts.values())
    if cuts:return list(cuts.values())
    buckets={}
    for a,b in combinations(range(len(codes)),2):buckets.setdefault(codes[a]^codes[b],[]).append((a,b))
    labels=decoded.tolist();seen=set()
    for pairs in buckets.values():
        for first,second in combinations(pairs,2):
            rows=tuple(sorted((*first,*second)))
            if len(set(rows))!=4 or rows in seen:continue
            seen.add(rows)
            if (sum(labels[i][0]for i in rows)%prime==0 and sum(labels[i][1]for i in rows)%prime==0):continue
            append(rows,'nonantipodal_quartet')
            if len(cuts)>=maximum:return list(cuts.values())
    return list(cuts.values())


def audit_prime_leaf_collisions(leaf):
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    p=leaf['modulus'];lower=prime_inverse_variable_lower_bound(p)
    audit=verify_shared_leaf(leaf);witnesses=audit['witnesses']
    if len(witnesses)>128:raise ValueError('bounded finite collision audit required')
    buckets={}
    for (a,_b,u),(c,_d,v)in combinations(witnesses,2):
        buckets.setdefault(u^v,[]).append((a,c))
    anti=nonanti=0;max_nonanti=0
    for pairs in buckets.values():
        flags=[(a+b)%p==0 for a,b in pairs]
        if any(flags):
            if not all(flags):raise AssertionError('antipodal and non-antipodal pairs share a XOR bucket')
            anti+=1
        else:
            if len(pairs)>2:raise AssertionError('more than two non-antipodal pairs share a XOR bucket')
            if len(pairs)==2 and {(-x)%p for x in pairs[0]}!=set(pairs[1]):
                raise AssertionError('non-antipodal collision is not its opposite residue pair')
            nonanti+=1;max_nonanti=max(max_nonanti,len(pairs))
    return dict(prime=p,variables=leaf['variables'],global_variable_lower_bound=lower,
        exact_variable_count_optimum_certified=leaf['variables']==lower,
        distinct_XOR_buckets=len(buckets),antipodal_XOR_buckets=anti,
        nonantipodal_XOR_buckets=nonanti,maximum_nonantipodal_bucket_size=max_nonanti,
        every_unit_pair_has_one_independently_checked_zero=True,
        coefficient_bound_or_no_auxiliary_assumption_used=False)
