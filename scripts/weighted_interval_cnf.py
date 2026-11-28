"""Exact logarithmic-weight Boolean encoding of integer interval cuts.

Bit heaps of XOR/full-adder gates avoid pseudo-polynomial BDD growth when a
Farkas dependency has large integer coefficients. These are SAT auxiliaries,
not variables of the final QUBO. The stored gate definitions support direct
truth-table regression independently of any SAT solver.
"""


class WeightedCNF:
    def __init__(self,top,*,maximum_variables=500000):
        self.top=int(top);self.maximum=maximum_variables;self.clauses=[];self.definitions=[];self.cache={}
        self.truth=self.allocate();self.clauses.append([self.truth])
    def allocate(self):
        if self.top>=self.maximum:raise MemoryError('bounded weighted-cut CNF variable guard')
        self.top+=1;return self.top
    def xor(self,a,b):
        if a==b:return -self.truth
        if a==-b:return self.truth
        if a==self.truth:return -b
        if b==self.truth:return -a
        if a==-self.truth:return b
        if b==-self.truth:return a
        key=('xor',*sorted((a,b)))
        if key in self.cache:return self.cache[key]
        z=self.allocate();self.cache[key]=z;self.definitions.append(('xor',z,a,b))
        self.clauses.extend([[-a,-b,-z],[-a,b,z],[a,-b,z],[a,b,-z]]);return z
    def conjunction(self,a,b):
        if a==b:return a
        if a==-b:return -self.truth
        if a==self.truth:return b
        if b==self.truth:return a
        if a==-self.truth or b==-self.truth:return -self.truth
        key=('and',*sorted((a,b)))
        if key in self.cache:return self.cache[key]
        z=self.allocate();self.cache[key]=z;self.definitions.append(('and',z,a,b))
        self.clauses.extend([[-a,-b,z],[a,-z],[b,-z]]);return z
    def majority(self,a,b,c):
        for x,y,z in((a,b,c),(a,c,b),(b,c,a)):
            if x==y:return x
            if x==-y:return z
        if self.truth in(a,b,c):
            rest=[v for v in(a,b,c)if v!=self.truth];return -self.conjunction(-rest[0],-rest[1])
        if -self.truth in(a,b,c):
            rest=[v for v in(a,b,c)if v!=-self.truth];return self.conjunction(*rest)
        key=('majority',*sorted((a,b,c)))
        if key in self.cache:return self.cache[key]
        z=self.allocate();self.cache[key]=z;self.definitions.append(('majority',z,a,b,c))
        self.clauses.extend([[-a,-b,z],[-a,-c,z],[-b,-c,z],[a,b,-z],[a,c,-z],[b,c,-z]]);return z
    def weighted_at_most(self,literals,weights,bound):
        if len(literals)!=len(weights)or any(type(w)is not int or w<=0 for w in weights):raise ValueError('positive literal integer weights required')
        total=sum(weights)
        if bound>=total:return
        if bound<0:self.clauses.append([]);return
        width=total.bit_length();heap=[[]for _ in range(width+1)]
        for literal,weight in zip(literals,weights):
            for bit in range(weight.bit_length()):
                if weight>>bit&1:heap[bit].append(literal)
        for bit in range(width):
            while len(heap[bit])>=3:
                a,b,c=(heap[bit].pop()for _ in range(3));s=self.xor(self.xor(a,b),c);carry=self.majority(a,b,c)
                heap[bit].append(s);heap[bit+1].append(carry)
        carry=-self.truth;bits=[]
        for bit in range(width+1):
            if len(heap[bit])>2:raise ValueError('bit heap did not finish compression')
            a=heap[bit][0]if heap[bit]else-self.truth;b=heap[bit][1]if len(heap[bit])==2 else-self.truth
            bits.append(self.xor(self.xor(a,b),carry));carry=self.majority(a,b,carry)
        self.clauses.append([-carry])
        equal=self.truth
        for bit in reversed(range(len(bits))):
            if bound>>bit&1:equal=self.conjunction(equal,bits[bit])
            else:self.clauses.append([-equal,-bits[bit]])
    def interval(self,labels,cut):
        rows=cut['rows'];weights=cut['weights'];N=cut['negative_weight_sum']
        literals=[labels[i]if w>0 else-labels[i]for i,w in zip(rows,weights)]
        self.weighted_at_most(literals,[abs(w)for w in weights],N+N//2)
