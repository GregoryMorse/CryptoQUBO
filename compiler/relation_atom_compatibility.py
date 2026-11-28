"""Exact overlap-projection compatibility blocks for finite relation cells.

For two cells,their private output coordinates are disjoint. Their joint
output fiber is therefore nonempty iff their allowed projections onto the
SHARED output coordinates intersect. Test that on every observed pair of
input-feature patterns. One failed pattern makes the two selectors globally
incompatible,independently of the carry phase. Block compilation generalizes
a learned selector pair to every template pair at those two placements.

No independence between the two INPUT feature patterns is assumed:only
actually observed joint patterns are tested. Biclique helpers live in SAT,
not in the constructed QUBO,and preserve exactly the pair-conflict graph.
"""
from functools import lru_cache
import time
import numpy as np


@lru_cache(maxsize=65536)
def projected_masks(local_masks,positions):
    result=[]
    arity=max((int(mask).bit_length()-1).bit_length()for mask in local_masks)
    # Masks may omit high local codes. Positions still determine the needed
    # enumeration bound,and adding nonexistent local codes changes nothing.
    arity=max(arity,max(positions,default=-1)+1)
    for mask in local_masks:
        value=0
        for word in range(1<<arity):
            if mask>>word&1:value|=1<<sum((word>>axis&1)<<j for j,axis in enumerate(positions))
        result.append(value)
    return tuple(result)


class RelationAtomCompatibility:
    def __init__(self,features,atoms):
        self.features=np.asarray(features);self.atoms=tuple(atoms);grouped={}
        for j,atom in enumerate(atoms):grouped.setdefault((atom.feature,atom.output_axes),[]).append(j)
        self.groups=list(grouped.items());self.home={j:g for g,(_,members)in enumerate(self.groups)for j in members}
        self.pattern_pairs={};self.blocks={};self.emitted={}

    def group_key(self,a,b):return tuple(sorted((self.home[a],self.home[b])))

    def block(self,a,b):
        key=self.group_key(a,b)
        if key in self.blocks:return self.blocks[key]
        ga,gb=key;((fa,axes_a),A),((fb,axes_b),B)=self.groups[ga],self.groups[gb]
        if len(A)>256 or len(B)>256:raise ValueError('bounded local template blocks required')
        shared=tuple(sorted(set(axes_a)&set(axes_b)))
        if len(shared)>6:raise ValueError('small-cell shared projection must fit64bits')
        pa=tuple(axes_a.index(i)for i in shared);pb=tuple(axes_b.index(i)for i in shared)
        Ta=np.asarray([projected_masks(self.atoms[j].local_zero_masks,pa)for j in A],dtype=np.uint64)
        Tb=np.asarray([projected_masks(self.atoms[j].local_zero_masks,pb)for j in B],dtype=np.uint64)
        features_key=(fa,fb)
        if features_key not in self.pattern_pairs:
            self.pattern_pairs[features_key]=tuple(sorted(set(zip(map(int,self.features[:,fa]),map(int,self.features[:,fb])))))
        observed=self.pattern_pairs[features_key];bad=np.zeros((len(A),len(B)),dtype=bool)
        for x,y in observed:bad|=(Ta[:,x,None]&Tb[None,:,y])==0
        rows=[sum(1<<int(j)for j in np.flatnonzero(row))for row in bad]
        record=dict(group_ids=key,atom_indices_A=A,atom_indices_B=B,shared_output_axes=shared,
            actual_input_pattern_pairs=observed,incompatible_columns_by_row=rows,incompatible_pairs=int(np.count_nonzero(bad)))
        self.blocks[key]=record;return record

    def compile(self,a,b,add_clause,new_variable,*,deadline=None,remaining_literals=20000000):
        key=self.group_key(a,b)
        if key in self.emitted:return self.emitted[key]
        block=self.block(a,b);A=block['atom_indices_A'];B=block['atom_indices_B'];rows=block['incompatible_columns_by_row']
        patterns={}
        for i,mask in enumerate(rows):
            if mask:patterns.setdefault(mask,[]).append(i)
        plan=[];clause_count=0;helpers=0
        for mask,left_rows in patterns.items():
            right_cols=[j for j in range(len(B))if mask>>j&1]
            if len(left_rows)*len(right_cols)>len(left_rows)+len(right_cols):
                plan.append((True,left_rows,right_cols));clause_count+=len(left_rows)+len(right_cols);helpers+=1
            else:
                plan.append((False,left_rows,right_cols));clause_count+=len(left_rows)*len(right_cols)
        if 2*clause_count>remaining_literals or(deadline is not None and time.monotonic()>=deadline):return None
        for factored,L,R in plan:
            if factored:
                # Selected A forces h,selected B forces not-h. The helper is
                # existential,so no additional restriction is imposed.
                helper=new_variable()
                for i in L:add_clause([-(A[i]+1),helper])
                for j in R:add_clause([-(B[j]+1),-helper])
            else:
                for i in L:
                    for j in R:add_clause([-(A[i]+1),-(B[j]+1)])
        emitted=dict(**block,SAT_clauses=clause_count,SAT_only_biclique_helpers=helpers,
            complete_pair_conflict_block_emitted=True,additional_QUBO_variables=0)
        self.emitted[key]=emitted;return emitted
