"""Choose complete source-zero charts compatible with Boolean complementation.

For zero-offset decoders with both radix sums zero modulo m, complementing
all bits maps (a,b) to(-a,-b). A zero-Ising-field source polynomial is exactly
complement invariant. Independent minimum-Hamming choices can unnecessarily
select different aliases in such paired fibers. Choose a source zero once
per semantic sign pair, then take its bitwise complement for the other.
This is a finite source-chart heuristic, not an optimality restriction on
arbitrary QUBOs or a modular-leaf compiler.
"""
from itertools import combinations,product
from math import gcd
from scripts.polish_streaming_fixed_leaf import side_residues


def source_complement_charts(entry,modulus,maximum=64):
    if entry[4] or entry[7] or not 1<=maximum<=256:raise ValueError('bounded zero-auxiliary product source required')
    L,R=entry[2],entry[3];n=len(L)+len(R);q=entry[6];mask=(1<<n)-1
    if n>20 or sum(L)%modulus or sum(R)%modulus:raise ValueError('both radix decoders must negate under full complementation')
    fields=[2*int(v) for v in q[:n]]
    for (i,j),v in zip(combinations(range(n),2),q[n:-1]):fields[i]+=v;fields[j]+=v
    if any(fields):raise ValueError('source polynomial does not have coefficientwise zero Ising fields')
    left=side_residues(L,modulus);right=side_residues(R,modulus);groups={}
    for a,b,z in entry[5]:
        if z:raise ValueError('product source has an unexpected output word')
        word=int(a)|(int(b)<<len(L));label=(int(left[a]),int(right[b]));groups.setdefault(label,set()).add(word)
    expected={(a,pow(a,-1,modulus)) for a in range(1,modulus) if gcd(a,modulus)==1}
    if set(groups)!=expected:raise ValueError('source raw zeros omit a semantic unit pair')
    pairs=[]
    for label in sorted(groups):
        other=tuple((-a)%modulus for a in label)
        if label==other:raise ValueError('self-negating unit fibers need a separate chart rule')
        if label>other:continue
        options=tuple(sorted(groups[label],key=lambda w:(w.bit_count(),w)))
        if any(mask^w not in groups[other] for w in options):raise ValueError('source zero metadata violates exact complement symmetry')
        pairs.append((label,other,options))
    count=1
    for _,_,options in pairs:
        count*=len(options)
        if count>maximum:raise ValueError('finite source-alias chart enumeration guard exceeded')
    labels=tuple(sorted(groups));charts=[]
    for choices in product(*(options for _,_,options in pairs)):
        chart={}
        for (label,other,_),word in zip(pairs,choices):chart[label]=word;chart[other]=mask^word
        charts.append(tuple(chart[label] for label in labels))
    return tuple(charts)
