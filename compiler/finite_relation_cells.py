"""Solver-free zero-auxiliary relation synthesis on at most six coordinates.

Given the REQUIRED zero truth set T,retain every published facet cell that
vanishes on all of T. Their common zero set is the minimal-face closure of
T. If it equals T,a greedy sum constructs an exactly verified relation.
Otherwise this COMPLETE PUBLISHED catalogue cannot encode exactly T.
Positive results are independently cube-checked and do not depend on the
completeness claim. Negative results explicitly cite that published claim.

This is a finite technology-cell compiler,not a modular-leaf constructor,
not coefficient optimization,and not a uniform multiplication recurrence.
"""
from pathlib import Path
from itertools import combinations
import hashlib,json
import numpy as np


class FiniteRelationCellCatalog:
    def __init__(self,cache=None,metadata=None):
        directory=Path(__file__).with_name('data')
        cache=Path(cache)if cache is not None else directory/'six_coordinate_facets.npz'
        metadata=Path(metadata)if metadata is not None else directory/'six_coordinate_relation_cells.json'
        self.metadata=json.loads(metadata.read_text())
        if hashlib.sha256(cache.read_bytes()).hexdigest()!=self.metadata['full_cache_sha256']:raise ValueError('verified technology-cell cache checksum changed')
        with np.load(cache,allow_pickle=False)as arrays:
            self.Q=arrays['coefficients'].copy();self.Z=arrays['zero_masks'].copy()
        if self.Q.shape!=(116764,22)or self.Z.shape!=(116764,):raise ValueError('published six-coordinate catalogue dimensions changed')
        self._arity={}

    def cells(self,arity):
        if type(arity)is not int or not 1<=arity<=6:raise ValueError('one through six literal coordinates required')
        if arity in self._arity:return self._arity[arity]
        if arity==1:
            Q=np.asarray([(1,0),(-1,1)],dtype=np.int16);Z=np.asarray([1,2],dtype=np.uint64)
        else:
            allowed=np.all(self.Q[:,arity:6]==0,axis=1)
            pairs=tuple(combinations(range(6),2))
            unused=[6+k for k,(i,j)in enumerate(pairs)if j>=arity]
            if unused:allowed&=np.all(self.Q[:,unused]==0,axis=1)
            positions=[*range(arity),*(6+k for k,(i,j)in enumerate(pairs)if j<arity),21]
            Q=self.Q[allowed][:,positions];Z=self.Z[allowed]&np.uint64((1<<(1<<arity))-1)
        expected={1:2,2:4,3:16,4:56,5:368,6:116764}[arity]
        if len(Q)!=expected:raise ValueError('published lower-arity zero-lift facet count mismatch')
        Q.setflags(write=False);Z.setflags(write=False);self._arity[arity]=(Q,Z)
        return Q,Z

    def synthesize(self,zero_truth_mask,arity):
        Q,Z=self.cells(arity);universe=(1<<(1<<arity))-1;nf=arity*(arity+1)//2+1
        if type(zero_truth_mask)is not int or not 0<=zero_truth_mask<=universe:raise ValueError('literal bounded zero truth mask required')
        wanted_false=universe^zero_truth_mask
        if not wanted_false:return self._verified([0]*nf,zero_truth_mask,arity,(),0)
        if not zero_truth_mask:return self._verified([*([0]*(nf-1)),1],zero_truth_mask,arity,(),0)
        indices=np.flatnonzero((Z&np.uint64(zero_truth_mask))==np.uint64(zero_truth_mask))
        common=int(np.bitwise_and.reduce(Z[indices]))if len(indices)else universe
        forced_false=common&wanted_false
        if forced_false:
            return dict(status='published-complete-catalog-infeasible',arity=arity,auxiliaries=0,
                forced_zero_false_patterns=tuple(i for i in range(1<<arity)if forced_false>>i&1),
                completeness_source=self.metadata['source'],compatible_facets=len(indices),
                global_infeasibility_depends_on_published_facet_completeness=True)
        q=np.zeros(nf,dtype=np.int64);remaining=wanted_false;chosen=[]
        while remaining:
            gains=[(remaining&(universe^int(Z[i]))).bit_count()for i in indices];best_gain=max(gains)
            if not best_gain:raise ValueError('facet closure and greedy coverage disagree')
            candidates=[int(i)for i,gain in zip(indices,gains)if gain==best_gain]
            i=min(candidates,key=lambda i:(int(np.max(np.abs(q+Q[i]))),int(np.count_nonzero(q+Q[i])),int(np.sum(np.abs(q+Q[i])))))
            q+=Q[i];chosen.append(i);remaining&=int(Z[i])
        return self._verified(list(map(int,q)),zero_truth_mask,arity,tuple(chosen),len(indices))

    def synthesize_partial(self,required_zero_mask,required_positive_mask,arity):
        """Allow don't-cares;shared-output partial cells need not be gates.

        A positive is independently cube-verified. An infeasibility result
        relies explicitly on the published complete-facet enumeration.
        Coefficient optimality across facet sums is not claimed.
        """
        Q,Z=self.cells(arity);universe=(1<<(1<<arity))-1;nf=arity*(arity+1)//2+1
        if(any(type(v)is not int or not 0<=v<=universe for v in(required_zero_mask,required_positive_mask))
                or required_zero_mask&required_positive_mask):raise ValueError('disjoint bounded zero/positive masks required')
        indices=np.flatnonzero((Z&np.uint64(required_zero_mask))==np.uint64(required_zero_mask))
        if not required_positive_mask:q=[0]*nf;chosen=[]
        elif not required_zero_mask:q=[*([0]*(nf-1)),1];chosen=[]
        else:
            common=int(np.bitwise_and.reduce(Z[indices]))if len(indices)else universe
            forced=common&required_positive_mask
            if forced:
                return dict(status='published-complete-catalog-infeasible',arity=arity,auxiliaries=0,
                    required_zero_mask=required_zero_mask,required_positive_mask=required_positive_mask,
                    forced_zero_positive_patterns=tuple(i for i in range(1<<arity)if forced>>i&1),compatible_facets=len(indices),
                    completeness_source=self.metadata['source'],global_infeasibility_depends_on_published_facet_completeness=True)
            q=np.zeros(nf,dtype=np.int64);remaining=required_positive_mask;chosen=[]
            while remaining:
                gains=[(remaining&(universe^int(Z[i]))).bit_count()for i in indices];gain=max(gains)
                if not gain:raise ValueError('partial facet closure and positive coverage disagree')
                candidates=[int(i)for i,g in zip(indices,gains)if g==gain]
                i=min(candidates,key=lambda i:(int(np.max(abs(q+Q[i]))),int(np.count_nonzero(q+Q[i])),int(np.sum(abs(q+Q[i])))))
                q+=Q[i];chosen.append(i);remaining&=int(Z[i])
            q=list(map(int,q))
        words=np.arange(1<<arity,dtype=np.uint64);B=((words[:,None]>>np.arange(arity,dtype=np.uint64))&1).astype(np.int64)
        F=np.column_stack([B,*(B[:,i]*B[:,j]for i,j in combinations(range(arity),2)),np.ones(len(B),dtype=np.int64)])
        E=F@np.asarray(q,dtype=np.int64)
        if(np.min(E)<0 or any(E[i]!=0 for i in range(len(E))if required_zero_mask>>i&1)
                or any(E[i]<1 for i in range(len(E))if required_positive_mask>>i&1)):
            raise ValueError('partial relation failed independent complete Boolean cube audit')
        return dict(status='verified',arity=arity,auxiliaries=0,coefficients=tuple(q),
                    required_zero_mask=required_zero_mask,required_positive_mask=required_positive_mask,
                    zero_truth_mask=sum(1<<i for i,e in enumerate(E)if not e),facet_components=tuple(chosen),compatible_facets=len(indices),
                    maxQ=max(map(abs,q)),NNZ=sum(v!=0 for v in q),L1=sum(map(abs,q)),
                    full_cube_assignments_checked=len(E),coefficient_optimality_NOT_claimed=True,source=self.metadata['source'])

    def _verified(self,q,truth,arity,components,compatible):
        words=np.arange(1<<arity,dtype=np.uint64);B=((words[:,None]>>np.arange(arity,dtype=np.uint64))&1).astype(np.int64)
        F=np.column_stack((B,*(B[:,i]*B[:,j]for i,j in combinations(range(arity),2)),np.ones(len(words),dtype=np.int64)))
        E=F@np.asarray(q,dtype=np.int64);zeroes=sum(1<<i for i,e in enumerate(E)if e==0)
        if np.min(E)<0 or zeroes!=truth:raise ValueError('constructed relation failed independent full-cube integer audit')
        return dict(status='verified',arity=arity,auxiliaries=0,coefficients=tuple(q),zero_truth_mask=truth,
            maxQ=max(map(abs,q)),NNZ=sum(bool(v)for v in q),L1=sum(map(abs,q)),
            facet_components=components,compatible_facets=compatible,full_cube_assignments_checked=len(words),
            coefficient_optimality_NOT_claimed=True,source=self.metadata['source'])
