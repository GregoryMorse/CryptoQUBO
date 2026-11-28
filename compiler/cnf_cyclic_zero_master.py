"""Exact bit-vector CNF for affine cyclic radix labels and zero membership.

All auxiliaries here are SAT search variables, NOT emitted QUBO variables.
Every true zero selector implies its affine modular label. At least one zero
per input is required, and multiple correct zeros are deliberately allowed.
"""
import hashlib,json


class CNF:
    def __init__(self,fold_constants=False):
        self.variables=1;self.clauses=[[1]];self.cache={};self.fold_constants=fold_constants
    def fresh(self):
        self.variables+=1;return self.variables
    def clause(self,literals):
        values=set(map(int,literals))
        if 1 in values or any(-v in values for v in values):return
        values.discard(-1);self.clauses.append(sorted(values))
    def gate(self,kind,args):
        if self.fold_constants:
            if kind=='xor':
                parity=0;active=set()
                for value in args:
                    if abs(value)==1:parity^=int(value==1);continue
                    parity^=int(value<0);v=abs(value)
                    if v in active:active.remove(v)
                    else:active.add(v)
                if not active:return 1 if parity else-1
                if len(active)==1:return (-1 if parity else 1)*next(iter(active))
                return (-1 if parity else 1)*self.raw_gate(kind,tuple(sorted(active)))
            if kind=='maj':
                for value in args:
                    if args.count(value)>=2:return value
                for i,value in enumerate(args):
                    if -value in args:
                        j=args.index(-value);return args[3-i-j]
                if 1 in args:return self.gate('or',tuple(v for v in args if v!=1))
                if -1 in args:return self.gate('and',tuple(v for v in args if v!=-1))
            if kind in('and','or'):
                annihilator=-1 if kind=='and'else 1;identity=-annihilator
                if annihilator in args or any(-v in args for v in args):return annihilator
                args=tuple(sorted(set(v for v in args if v!=identity)))
                if not args:return identity
                if len(args)==1:return args[0]
        return self.raw_gate(kind,args)
    def raw_gate(self,kind,args):
        args=tuple(sorted(args));key=(kind,args)
        if key in self.cache:return self.cache[key]
        if all(abs(v)==1 for v in args):
            values=[int(v==1)for v in args]
            answer=(sum(values)%2 if kind=='xor'else int(sum(values)>=2)if kind=='maj'else int(all(values))if kind=='and'else int(any(values)))
            return 1 if answer else-1
        out=self.fresh();self.cache[key]=out
        for mask in range(1<<len(args)):
            values=[(mask>>j)&1 for j in range(len(args))]
            answer=(sum(values)%2 if kind=='xor'else int(sum(values)>=2)if kind=='maj'else int(all(values))if kind=='and'else int(any(values)))
            self.clause([(-literal if bit else literal)for literal,bit in zip(args,values)]+[out if answer else-out])
        return out
    def add(self,a,b):
        carry=-1;answer=[]
        for i,(x,y)in enumerate(zip(a,b)):
            answer.append(self.gate('xor',(x,y,carry)))
            if i+1<len(a):carry=self.gate('maj',(x,y,carry))
        return answer
    def constant(self,value,width):return [1 if value>>i&1 else-1 for i in range(width)]
    def force_value(self,bits,value):
        for i,v in enumerate(bits):self.clause([v if value>>i&1 else-v])
    def forbid_value(self,bits,value):self.clause([-v if value>>i&1 else v for i,v in enumerate(bits)])


def build_master(inputs,digits,order,residual,fixed_weights=None,encoding_version=1):
    if(not 1<=inputs<=6 or not 1<=digits<=6 or order not in(2,4,8,16)or
        len(residual)!=1<<inputs or any(type(v)is not int or not 0<=v<order for v in residual)):
        raise ValueError('bounded literal cyclic zero-master required')
    if fixed_weights is not None and(len(fixed_weights)!=digits or list(fixed_weights)!=sorted(fixed_weights)or
        any(type(v)is not int or not 1<=v<=order//2 for v in fixed_weights)):
        raise ValueError('canonical fixed state weights required')
    if encoding_version not in(1,2):raise ValueError('recognized immutable CNF encoding version required')
    cnf=CNF(fold_constants=encoding_version==2);width=order.bit_length()-1
    def vector():return [cnf.fresh()for _ in range(width)]
    W=[vector()for _ in range(digits)];S=[vector()for _ in range(inputs)];C=vector()
    zero=[cnf.fresh()for _ in range(1<<(inputs+digits))]
    for j,bits in enumerate(W):
        for value in range(order):
            if not 1<=value<=order//2:cnf.forbid_value(bits,value)
        if fixed_weights is not None:cnf.force_value(bits,fixed_weights[j])
    for left,right in zip(W,W[1:]):
        for a in range(1,order//2+1):
            for b in range(1,a):
                cnf.clause([-v if a>>j&1 else v for j,v in enumerate(left)]+
                    [-v if b>>j&1 else v for j,v in enumerate(right)])
    prefixes=[C]
    for mask in range(1,1<<inputs):
        bit=(mask&-mask).bit_length()-1;prefixes.append(cnf.add(prefixes[mask^(1<<bit)],S[bit]))
    states=[cnf.constant(0,width)]
    for mask in range(1,1<<digits):
        bit=(mask&-mask).bit_length()-1;states.append(cnf.add(states[mask^(1<<bit)],W[bit]))
    targets={}
    for value in sorted(set(residual)):
        for state in range(1<<digits):
            targets[value,state]=cnf.add([-v for v in states[state]],cnf.constant((value+1)%order,width))
    for pattern,value in enumerate(residual):
        words=[]
        for state in range(1<<digits):
            z=zero[pattern+(state<<inputs)];words.append(z)
            for a,b in zip(prefixes[pattern],targets[value,state]):
                cnf.clause([-z,-a,b]);cnf.clause([-z,a,-b])
        cnf.clause(words)
    return cnf,dict(weights=W,shears=S,base=C,zero=zero)


def zero_rule_clauses(ids,rule):
    antecedents=[-ids['zero'][w]for w in rule['antecedent_zero_words']]
    return [antecedents+[ids['zero'][w]]for w in rule['forced_zero_words']]


def decode_model(model,ids):
    positive={v for v in model if v>0}
    def integer(bits):return sum((v in positive)<<i for i,v in enumerate(bits))
    return dict(weights=[integer(b)for b in ids['weights']],shears=[integer(b)for b in ids['shears']],
        base=integer(ids['base'])),[i for i,v in enumerate(ids['zero'])if v in positive]


def cnf_digest(clauses):
    return hashlib.sha256(json.dumps(clauses,separators=(',',':')).encode()).hexdigest()
