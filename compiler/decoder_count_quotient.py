"""Count equal joint decoder columns without claiming energy feasibility.

Replace a disjoint group of s Boolean coordinates by the binary count of
its ones, using ceil(log2(s+1)) coordinates. Literal affine decoding is
preserved, including offsets and free high modes. Unused binary count codes
are allowed arithmetic coordinates, not automatically valid QUBO states.
"""


def quotient(decoder,core_bits,groups,codes=None):
    m=decoder['modulus'];groups=tuple(tuple(sorted(g))for g in groups)
    flattened=[i for g in groups for i in g]
    if(not 1<=core_bits<=44 or not groups or any(len(g)<2 for g in groups)
       or len(flattened)!=len(set(flattened))
       or any(type(i)is not int or not 0<=i<core_bits for i in flattened)
       or len(decoder['left_weights'])!=len(decoder['right_weights'])):
        raise ValueError('disjoint repeated-column core groups required')
    kept=tuple(i for i in range(core_bits)if i not in flattened)
    codes=[None]*len(groups)if codes is None else codes
    if len(codes)!=len(groups):raise ValueError('one optional code per count group required')
    descriptions=[];cursor=len(kept)
    for group,code in zip(groups,codes):
        column=tuple(decoder[name][group[0]]%m for name in('left_weights','right_weights'))
        if column==(0,0)or any(tuple(decoder[name][i]%m for name in('left_weights','right_weights'))!=column for i in group):
            raise ValueError('each group must have the same nonzero JOINT decoder column')
        width=len(group).bit_length()
        phase=None
        if code is None:code=tuple(range(len(group)+1))
        else:
            code=tuple(code)
            if(len(code)!=len(group)+1 or len(set(code))!=len(code)
               or any(type(v)is not int or not 0<=v<1<<width for v in code)
               or any(2*v%m for v in column)):
                raise ValueError('injective bounded count code and joint order-two column required')
            phases=[p for p in range(1<<(width+1))if all(
                ((p&1)^((p>>1)&word).bit_count()%2)==(count&1)
                for count,word in enumerate(code))]
            if not phases:raise ValueError('count parity must remain an affine Boolean decoder')
            phase=min(phases,key=lambda p:(p.bit_count(),p))
        descriptions.append(dict(original_axes=group,new_axes=tuple(range(cursor,cursor+width)),
            joint_column=column,maximum_original_count=len(group),count_codes=code,
            decoder_parity_phase=phase))
        cursor+=width
    changed=dict(decoder)
    for side in('left','right'):
        old=decoder[side+'_weights'];values=[old[i]for i in kept]
        for group in descriptions:
            weight=old[group['original_axes'][0]];phase=group['decoder_parity_phase']
            if phase is None:values.extend((weight*(1<<j))%m for j in range(len(group['new_axes'])))
            else:
                changed[side+'_offset']=(changed[side+'_offset']+weight*(phase&1))%m
                values.extend((weight*(phase>>(j+1)&1))%m for j in range(len(group['new_axes'])))
        changed[side+'_weights']=values+list(old[core_bits:])
    mapping=dict(kind='equal_column_count_code',original_core_bits=core_bits,
        core_bits=cursor,kept_axes=kept,groups=descriptions,
        free_high_bits=len(decoder['left_weights'])-core_bits,
        arithmetic_decoder_only_NOT_quadratic_energy=True)
    return changed,mapping


def project_word(word,mapping):
    if(type(word)is not int or not 0<=word<1<<mapping['original_core_bits']
       or mapping['kind']not in('equal_column_binary_count','equal_column_count_code')):
        raise ValueError('literal original core word and count mapping required')
    result=sum((word>>i&1)<<j for j,i in enumerate(mapping['kept_axes']))
    for group in mapping['groups']:
        count=sum(word>>i&1 for i in group['original_axes'])
        result|=group.get('count_codes',tuple(range(group['maximum_original_count']+1)))[count]<<group['new_axes'][0]
    return result
