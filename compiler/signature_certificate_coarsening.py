"""Push exact universal-face certificates through a finite signature map.

Prefix coordinates are unchanged. A code depending only on the coarse
signature is a special case of a code on the finer signature. The returned
certificate still requires exact target-feature and arithmetic replay.
"""


def terminal_count_coarsening(fine,coarse):
    F=fine['retained_native_axes'];C=coarse['retained_native_axes']
    if(not set(C)<=set(F)or set(F+fine['counted_native_axes'])!=set(C+coarse['counted_native_axes'])
       or fine['prefix_bits']!=coarse['prefix_bits']):
        raise ValueError('coarse signature must forget retained states into the same count')
    lookup=[]
    for label in range(fine['maximum_label']+1):
        context={axis:label>>i&1 for i,axis in enumerate(F)}
        count=(label>>len(F))+sum(context[axis]for axis in F if axis not in C)
        mapped=sum(context[axis]<<i for i,axis in enumerate(C))+(count<<len(C))
        if not 0<=mapped<=coarse['maximum_label']:raise ValueError('coarse label outside its range')
        lookup.append(mapped)
    return lookup


def push_certificate(proof,prefix_bits,lookup):
    result={}
    mask=(1<<prefix_bits)-1
    for field in('zero_word_weights','inequality_word_weights'):
        merged={}
        for word,weight in proof[field]:
            label=word>>prefix_bits
            if not 0<=label<len(lookup):raise ValueError('proof word outside finite source signature')
            mapped=(word&mask)|(lookup[label]<<prefix_bits)
            merged[mapped]=merged.get(mapped,0)+weight
        result[field]=[(word,value)for word,value in sorted(merged.items())if value]
    return result
