"""Choose exact violating words across quadratic-flip windows, not one prefix."""
import numpy as np


def choose(words,energies,invalid,maximum=512,phase=0):
    W=np.asarray(words);E=np.asarray(energies);I=np.asarray(invalid)
    if W.ndim!=2 or E.shape!=W.shape or I.shape!=W.shape or maximum<1:
        raise ValueError('compatible bounded window arrays required')
    options=[];height=len(W)
    for window in range(height):
        bad=np.flatnonzero(I[window]&(E[window]<1))
        if not len(bad):continue
        # Two witnesses at most per window in the first sweep. Broad
        # coverage is more useful than hundreds of rows from one prefix.
        order=bad[np.argsort(E[window,bad],kind='stable')[:2]]
        for rank,index in enumerate(order):
            options.append((rank,int(E[window,index]),(window+phase)%height,window,int(index)))
    options.sort();seen=set();result=[]
    for _,energy,_,window,index in options:
        word=int(W[window,index])
        if word in seen:continue
        seen.add(word);result.append(dict(word=word,energy=energy,window=window,zero_index=index))
        if len(result)>=maximum:break
    return result
