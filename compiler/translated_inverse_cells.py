"""Translation-label quotient classes and exact many-target count fitting.

On a dyadic inverse chart, Y->Y+b (b even) permutes the units. Its new
inverse X'=1/(Y+b) need not preserve the OLD affine readout module. This
allows a replacement state cell to use genuinely different arithmetic
labels. Arithmetic membership still does not prove a quadratic separator.
"""
import hashlib
import numpy as np
from compiler.dyadic_coordinate_windows import _dyadic_tables


def cyclic_key(values,modulus):
    V=np.asarray(values,dtype=np.int64)%modulus
    if V.ndim!=1 or not 1<=len(V)<=2048 or not 4<=modulus<=4096 or modulus&(modulus-1):
        raise ValueError('bounded literal dyadic cyclic residual required')
    valuation,_inverse=_dyadic_tables(modulus);orders=valuation[V];at=int(np.argmin(orders));s=int(orders[at])
    if s==modulus.bit_length()-1:return ('zero',)
    divisor=1<<s;order=modulus//divisor
    normalized=(V//divisor)*pow(int(V[at]//divisor),-1,order)%order
    return s,hashlib.sha256(normalized.astype('<i8').tobytes()).hexdigest()


def cyclic_multiplier(source,target,modulus):
    """Replay the exact odd scalar, not merely a proposed hash equality."""
    source=np.asarray(source,dtype=np.int64)%modulus;target=np.asarray(target,dtype=np.int64)%modulus
    if source.shape!=target.shape or cyclic_key(source,modulus)!=cyclic_key(target,modulus):return None
    if not np.any(source):return 1
    valuation,_inverse=_dyadic_tables(modulus);at=int(np.argmin(valuation[source]));divisor=1<<int(valuation[source[at]]);order=modulus//divisor
    multiplier=int(target[at]//divisor)*pow(int(source[at]//divisor),-1,order)%order
    if multiplier%2!=1 or np.any((source*multiplier-target)%modulus):return None
    return multiplier


def targets(projection,modulus,*,maximum_classes=24):
    """All even translations proposed, identical cyclic residual modules merged.

    Keep up to maximum_classes hardest-to-distinguish high-valuation classes
    first. Skipping a class is a scheduling choice, never infeasibility.
    The original-label class is excluded ONLY because an identical module
    has already been searched by the source-bound predecessor campaign.
    """
    if not 1<=maximum_classes<=64:raise ValueError('finite translation-class portfolio required')
    prepared=projection['prepared'];Y=prepared['T'][:,1];K=prepared['K'];p=prepared['pivots']
    if np.any((Y-K@Y[p])%modulus):raise ValueError('retained right operand must already be affine')
    baseline=cyclic_key(prepared['residual_targets'][:,0],modulus)
    inverses=np.asarray([pow(i,-1,modulus)if i&1 else 0 for i in range(modulus)],dtype=np.int64)
    groups={};zero=[];original=[]
    for start in range(0,modulus,512):
        shifts=np.arange(start,min(start+512,modulus),2,dtype=np.int64)
        X=inverses[(Y[:,None]+shifts[None,:])%modulus]
        residual=(X-K@X[p])%modulus
        for j,shift in enumerate(shifts):
            key=cyclic_key(residual[:,j],modulus)
            if key==('zero',):zero.append(dict(shift=int(shift),X=X[:,j].copy()));continue
            if key==baseline:
                if cyclic_multiplier(prepared['residual_targets'][:,0],residual[:,j],modulus)is None:
                    raise ValueError('original-module pruning lost its exact cyclic identity')
                original.append(int(shift));continue
            row=groups.get(key)
            if row is None:groups[key]=dict(shift=int(shift),X=X[:,j].copy(),residual=residual[:,j].copy(),
                valuation=key[0],key=key,equivalent_shifts=[int(shift)])
            else:
                # Hashes propose a class; replay its exact scalar module
                # equivalence before using it to prune a translation.
                old=row['residual'];valuation,_inv=_dyadic_tables(modulus);at=int(np.argmin(valuation[old]));d=1<<key[0];order=modulus//d
                multiplier=int(residual[at,j]//d)*pow(int(old[at]//d),-1,order)%order
                if multiplier%2!=1 or np.any((old*multiplier-residual[:,j])%modulus):
                    raise ValueError('cyclic residual hash failed exact unit-multiplier identity')
                row['equivalent_shifts'].append(int(shift))
    selected=sorted(groups.values(),key=lambda r:(-r['valuation'],r['shift']))[:maximum_classes]
    return dict(selected=selected,affine_targets=zero,original_module_translations=original,
        distinct_new_classes=len(groups),selected_classes=len(selected),all_even_translations_proposed=modulus//2,
        all_classes_scheduled=len(selected)==len(groups),non_original_classes_only=True)


def many_target_span(first,second,targets,modulus):
    """One exact two-generator Smith test per basis AND per target column."""
    A=np.asarray(first);B=np.asarray(second);T=np.asarray(targets)
    if(A.ndim!=2 or B.shape!=A.shape or T.ndim!=2 or T.shape[0]!=A.shape[1]
            or not 1<=len(A)<=128 or not 1<=A.shape[1]<=2048 or not 1<=T.shape[1]<=64
            or len(A)*A.shape[1]*T.shape[1]>1<<20
            or any(v.dtype.kind not in'biu'for v in(A,B,T))
            or type(modulus)is not int or not 4<=modulus<=4096 or modulus&(modulus-1)):
        raise ValueError('bounded exact dyadic many-target systems required')
    A=A.astype(np.int64)%modulus;B=B.astype(np.int64)%modulus;T=T.astype(np.int64)%modulus
    valuation,inverses=_dyadic_tables(modulus);width=modulus.bit_length()-1;indices=np.arange(len(A))
    joined=np.stack((A,B),axis=2);pivot=np.argmin(valuation[joined].reshape(len(A),-1),axis=1)
    at=pivot//2;side=pivot%2;s=valuation[joined.reshape(len(A),-1)[indices,pivot]];divisor=1<<s;reduced=modulus//divisor
    one=np.where(side[:,None]==0,A,B)//divisor[:,None]
    two=np.where(side[:,None]==0,B,A)//divisor[:,None]
    wanted=T[None,:,:]//divisor[:,None,None]
    good=np.all(T[None,:,:]%divisor[:,None,None]==0,axis=1)
    inverse=inverses[one[indices,at]]%reduced
    remainder=(two-one*inverse[:,None]*two[indices,at,None])%reduced[:,None]
    rhs=(wanted-one[:,:,None]*inverse[:,None,None]*wanted[indices,at,None,:])%reduced[:,None,None]
    orders=np.minimum(valuation[remainder],(width-s)[:,None]);next_at=np.argmin(orders,axis=1);t=orders[indices,next_at]
    next_divisor=1<<t;order=reduced//next_divisor
    coefficient=(rhs[indices,next_at,:]//next_divisor[:,None]*inverses[remainder[indices,next_at]//next_divisor,None])%order[:,None]
    good&=np.all(rhs%next_divisor[:,None,None]==0,axis=1)
    good&=np.all(remainder[:,:,None]*coefficient[:,None,:]%reduced[:,None,None]==rhs,axis=1)
    return good
