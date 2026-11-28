"""Exact two-way local-fiber threshold grammar and signed circuit proofs.

For each fixed local state-pair, a quadratic energy difference is affine
in the unchanged context bits. Choosing minimum energy, with a consistent
tie rule, gives at least ONE strictly separable zero section whenever an
ideal QUBO exists. It does not make EVERY zero section separable.

The conflicts here are valid only in that WLOG response-selector grammar,
NOT universal quadratic-zero conflicts. Signed affine-feature dependencies
with positive integer weights certify the failed strict classifier.
"""
from itertools import combinations
from math import gcd,lcm
from functools import reduce
from fractions import Fraction
import numpy as np


def compile_fiber_classes(groups,variables):
    if type(variables)is not int or not 1<=variables<=16 or not groups:
        raise ValueError('bounded native fiber context required')
    groups=[list(map(int,g))for g in groups]
    if any(not 1<=len(g)<=2 or g!=sorted(set(g))or any(not 0<=w<1<<variables for w in g)for g in groups):
        raise ValueError('only singleton or two-way distinct native fibers supported')
    flat=[w for g in groups for w in g]
    if len(flat)!=len(set(flat))or len(flat)>2048:raise ValueError('bounded disjoint native fibers required')
    ambiguous=[(i,g)for i,g in enumerate(groups)if len(g)==2];mask=0
    for _,g in ambiguous:mask|=g[0]^g[1]
    if mask.bit_count()>6:raise ValueError('local ambiguity union exceeds six coordinates')
    local=[i for i in range(variables)if mask>>i&1];context=[i for i in range(variables)if not mask>>i&1]
    project=lambda w:sum(((w>>axis)&1)<<j for j,axis in enumerate(local))
    classes={}
    for index,(first,second)in ambiguous:
        if (first&~mask)!=(second&~mask):raise AssertionError('fiber changes a context coordinate')
        pair=(project(first),project(second))
        if pair[0]>=pair[1]:raise AssertionError('local state-pair ordering changed')
        entry=classes.setdefault(pair,dict(local_patterns=list(pair),group_indices=[],words=[],features=[]))
        entry['group_indices'].append(index);entry['words'].append([first,second])
        entry['features'].append([1,*[(first>>axis)&1 for axis in context]])
    if len(classes)>32:raise ValueError('bounded local state-pair class count exceeded')
    return dict(local_axes=local,context_axes=context,classes=[classes[p]for p in sorted(classes)],
        strict_selector_grammar_is_WLOG_for_existence=True,
        NOT_a_claim_that_all_zero_sections_are_separable=True,
        NOT_a_sufficient_QUBO_condition=True)


def verify_classifier_conflict(classes,proof,selectors):
    index=proof['class_index']
    if type(index)is not int or not 0<=index<len(classes):raise ValueError('classifier class out of range')
    cls=classes[index];groups=proof['group_indices'];words=proof['zero_words'];weights=proof['positive_integer_weights']
    if (not groups or len(groups)!=len(set(groups))or len(groups)!=len(words)or len(groups)!=len(weights)or
        any(type(w)is not int or w<=0 or w.bit_length()>1024 for w in weights)):
        raise ValueError('distinct labeled groups and positive exact circuit weights required')
    positions={g:i for i,g in enumerate(cls['group_indices'])};terms=[]
    for group,word,weight in zip(groups,words,weights):
        if group not in positions:raise ValueError('classifier group from another local pair class')
        at=positions[group];pair=cls['words'][at]
        if word not in pair:raise ValueError('classifier label is not a valid fiber word')
        sign=1 if word==pair[0]else -1
        terms.append((weight*sign,cls['features'][at]))
    dimension=len(cls['features'][0])
    if any(sum(weight*int(row[j])for weight,row in terms)for j in range(dimension)):
        raise ValueError('signed affine circuit is not exactly zero')
    if proof['strict_margin_contradiction']!=sum(weights):raise ValueError('classifier strict margin changed')
    expected=[-selectors[w]for w in words]
    if proof['learned_clause']!=expected:raise ValueError('classifier pattern clause changed')
    if proof.get('valid_only_in_strict_response_selector_grammar')is not True:
        raise ValueError('classifier conflict misrepresented as a universal quadratic cut')
    return True


def classifier_rectangle_conflicts(classes,selectors,maximum=4096):
    """Necessary label circuits, NOT a Sidon ban on the four cube words."""
    if not 0<=maximum<=8192:raise ValueError('bounded classifier circuit bank required')
    if not maximum:return []
    found=[];seen=set()
    for index,cls in enumerate(classes):
        A=np.asarray(cls['features'],dtype=np.int64);buckets={}
        for a,b in combinations(range(len(A)),2):
            key=tuple(map(int,A[a]+A[b]));earlier=buckets.setdefault(key,[])
            for c,d in earlier:
                if len({a,b,c,d})!=4:continue
                for flip in(0,1):
                    rows=[a,b,c,d];labels=[flip,flip,1-flip,1-flip]
                    words=[cls['words'][i][label]for i,label in zip(rows,labels)]
                    key_clause=tuple(sorted(-selectors[w]for w in words))
                    if key_clause in seen:continue
                    proof=dict(class_index=index,group_indices=[cls['group_indices'][i]for i in rows],
                        zero_words=words,positive_integer_weights=[1]*4,strict_margin_contradiction=4,
                        learned_clause=[-selectors[w]for w in words],
                        valid_only_in_strict_response_selector_grammar=True,
                        recovery_method='exact_affine_feature_parallelogram_label_circuit')
                    verify_classifier_conflict(classes,proof,selectors);seen.add(key_clause);found.append(proof)
                    if len(found)>=maximum:return found
            earlier.append((a,b))
    return found


def recover_classifier_conflict(classes,index,chosen,dual,selectors):
    cls=classes[index];A=np.asarray(cls['features'],dtype=np.int64)
    labels=np.asarray([int(chosen[g]==pair[1])for g,pair in zip(cls['group_indices'],cls['words'])])
    signs=1-2*labels;values=-np.asarray(dual,dtype=float)*signs;scale=float(np.max(abs(values),initial=0))
    if not np.isfinite(scale)or scale<=0:return None
    positions=np.flatnonzero(abs(values)>scale*1e-9)
    if len(positions)>64:return None
    for normalizer in dict.fromkeys((1.,scale,float(np.min(abs(values[positions]))))):
        for limit in(64,256,4096,65536):
            fractions=[Fraction(float(values[i]/normalizer)).limit_denominator(limit)for i in positions]
            denominator=1
            for f in fractions:denominator=lcm(denominator,f.denominator)
            if denominator.bit_length()>256:continue
            weights=[int(f*denominator)for f in fractions]
            divisor=reduce(gcd,map(abs,weights))
            if not divisor:continue
            weights=[w//divisor for w in weights]
            groups=[cls['group_indices'][int(i)]for i in positions];words=[int(chosen[g])for g in groups]
            proof=dict(class_index=index,group_indices=groups,zero_words=words,positive_integer_weights=weights,
                strict_margin_contradiction=sum(weights),learned_clause=[-selectors[w]for w in words],
                valid_only_in_strict_response_selector_grammar=True,recovery_method='numeric_classifier_ray_exact_integer_check')
            try:verify_classifier_conflict(classes,proof,selectors)
            except ValueError:continue
            return proof
    return None
