"""Exact four-zero rectangle trades across a disjoint Boolean interface.

For input pairs u,u' and v,v' with equal coordinatewise sums, swapping
their two output words preserves every quadratic feature sum. If all four
selected words are zero but any swapped word is invalid, nonnegativity
rules out that witness choice. This is a QUBO obstruction, not Sidonness.
"""
from itertools import combinations


def batch_rectangle_trades(left_values,right_values,maximum=8192):
    """Precompute sound four-literal cuts, without selecting a transversal.

    Values are semantic INPUT square labels and OUTPUT residue labels,
    not the raw integer values of Boolean words. Within each output word,
    only pairs belonging to distinct semantic input groups are relevant.
    A cap limits preprocessing; an incomplete batch is only an accelerator,
    never a complete infeasibility claim.
    """
    if maximum<0:raise ValueError('nonnegative batch cap required')
    left_width=(len(left_values)-1).bit_length()
    if len(left_values)!=1<<left_width:raise ValueError('input cube required')
    buckets={}
    for word,(semantic_input,square)in enumerate(left_values):
        buckets.setdefault(square,[]).append((word,semantic_input))
    signatures={};cuts=[];seen=set();pair_options=0
    for output,square in enumerate(right_values):
        for(a,x),(b,y)in combinations(buckets.get(square,[]),2):
            if x==y:continue # one representative per semantic input
            pair_options+=1;key=(a&b,a^b)
            for old_square,previous,c,d in signatures.get(key,[]):
                if old_square==square:continue # swap stays valid
                zero=tuple(sorted((a|(output<<left_width),b|(output<<left_width),
                                   c|(previous<<left_width),d|(previous<<left_width))))
                if zero in seen:continue
                if len(cuts)>=maximum:
                    return cuts,dict(complete=False,pair_options_seen=pair_options,clauses=len(cuts))
                seen.add(zero)
                swapped=(a|(previous<<left_width),b|(previous<<left_width),
                         c|(output<<left_width),d|(output<<left_width))
                cuts.append(dict(zero_words=list(zero),swapped_words=list(swapped),
                                 invalid_swapped_words=list(swapped)))
            signatures.setdefault(key,[]).append((square,output,a,b))
    return cuts,dict(complete=True,pair_options_seen=pair_options,clauses=len(cuts))


def find_rectangle_trade(selected,left_width,valid):
    by_output={}
    mask=(1<<left_width)-1
    for word in selected:by_output.setdefault(word>>left_width,[]).append(word&mask)
    pairs={}
    for output,inputs in by_output.items():
        for a,b in combinations(inputs,2):
            key=(a&b,a^b)
            for previous,c,d in pairs.get(key,[]):
                if previous==output:continue
                zero=[a|(output<<left_width),b|(output<<left_width),c|(previous<<left_width),d|(previous<<left_width)]
                swapped=[a|(previous<<left_width),b|(previous<<left_width),c|(output<<left_width),d|(output<<left_width)]
                if any(not valid[w]for w in swapped):
                    return dict(zero_words=zero,swapped_words=swapped,invalid_swapped_words=[w for w in swapped if not valid[w]])
            pairs.setdefault(key,[]).append((output,a,b))
    return None


def verify_rectangle_trade(trade,width,valid):
    zero=trade['zero_words'];swapped=trade['swapped_words']
    if len(zero)!=4 or len(swapped)!=4 or any(not 0<=w<1<<width for w in zero+swapped):raise ValueError('four-word trade required')
    if any(not valid[w]for w in zero)or not any(not valid[w]for w in swapped):raise ValueError('trade does not link valid zeros to an invalid word')
    for i in range(width):
        if sum(w>>i&1 for w in zero)!=sum(w>>i&1 for w in swapped):raise ValueError('linear moments differ')
        for j in range(i+1,width):
            if sum((w>>i&1)*(w>>j&1)for w in zero)!=sum((w>>i&1)*(w>>j&1)for w in swapped):raise ValueError('quadratic moments differ')
    return True
