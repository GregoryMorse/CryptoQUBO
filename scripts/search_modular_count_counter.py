"""Exact lazy modular-word synthesis of a coupled adjacent-root counter.

Minor count values are b in0..2**bits-1. The integer form is c=M*b and its
full-care count is C*b. A shared modular-adder DAG computes these counts
modulo2**bits. Original-parent-affine phases are eliminated via their exact
minor,not fixed. Only violated range/phase constraints are learned.

No LP,coefficient cap,guessed height,or individual-output quadratic proxy.
Every output bit except bit0is charged. A positive still needs native
composition and complete modular/COPY/offset interface verification.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.search_retained_geometry_height import timed_solve,add_height_cut
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


class ModularWords:
    def __init__(self,cnf,bits):
        self.cnf=cnf;self.bits=bits;self.zero=tuple([-cnf.truth]*bits)
        self.additions={};self.products={};self.subsets={}

    def add(self,left,right):
        if left==self.zero:return right
        if right==self.zero:return left
        key=tuple(sorted((tuple(left),tuple(right))))
        if key in self.additions:return self.additions[key]
        carry=-self.cnf.truth;out=[]
        for bit,(a,b)in enumerate(zip(left,right)):
            out.append(self.cnf.xor(self.cnf.xor(a,b),carry))
            if bit+1<self.bits:carry=self.cnf.majority(a,b,carry)
        result=tuple(out);self.additions[key]=result;return result

    def multiply(self,word,constant):
        constant%=1<<self.bits;key=(tuple(word),constant)
        if key in self.products:return self.products[key]
        value=self.zero
        for bit in range(self.bits):
            if constant>>bit&1:value=self.add(value,tuple([-self.cnf.truth]*bit+list(word[:self.bits-bit])))
        self.products[key]=value;return value

    def sum(self,words):
        words=[tuple(w)for w in words if tuple(w)!=self.zero]
        if not words:return self.zero
        while len(words)>1:
            words=[self.add(words[i],words[i+1])if i+1<len(words)else words[i]for i in range(0,len(words),2)]
        return words[0]

    def subset_sum(self,words,mask,start=0,end=None):
        if end is None:end=len(words)
        if not mask:return self.zero
        if end-start==1:return tuple(words[start])
        key=(start,end,mask)
        if key in self.subsets:return self.subsets[key]
        middle=(start+end)//2;left_mask=mask&((1<<middle)-1);right_mask=mask^left_mask
        value=self.add(self.subset_sum(words,left_mask,start,middle),self.subset_sum(words,right_mask,middle,end))
        self.subsets[key]=value;return value


def parity(cnf,literals,constant=0):
    value=cnf.truth if constant else-cnf.truth
    for literal in literals:value=cnf.xor(value,literal)
    return value


def add_range(cnf,minor_words,row,cap):
    literals=[v for word in minor_words for v in word]
    weights=[int(c)*(1<<bit)for c in row for bit in range(len(minor_words[0]))]
    snapshot=(cnf.top,len(cnf.clauses),len(cnf.definitions))
    try:
        add_height_cut(cnf,literals,dict(weights=weights,bound=cap))
        add_height_cut(cnf,literals,dict(weights=[-v for v in weights],bound=0))
    except MemoryError:
        cnf.top=snapshot[0];del cnf.clauses[snapshot[1]:];del cnf.definitions[snapshot[2]:]
        cnf.cache={key:v for key,v in cnf.cache.items()if abs(v)<=cnf.top}
        raise


def verify_counter(a,meta,reduced_form,bits):
    form=np.zeros(a['Bfull'].shape[1],dtype=np.int64);form[a['active_columns']]=reduced_form
    S=a['Bfull']@form;cap=(1<<bits)-1;kept=meta['retained_teacher_indices'];A=a['A']
    if np.any((S<0)|(S>cap)):raise ValueError('counter fails full exact care range')
    outputs=[a['old'][:,j]for j in kept]+[(S>>bit)&1 for bit in range(1,bits)]
    if len(outputs)>=a['old'].shape[1]:raise ValueError('counter does not save states')
    residual=np.bitwise_xor.reduce(outputs,axis=0)^a['carry'];phi=a['parent_inverse']@residual[a['parent_minor']]%2
    if not np.array_equal(A@phi%2,residual):raise ValueError('counter loses complete actual carry')
    inputs=A.shape[1]-1;width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1);terms=[]
    for out,j in enumerate(kept):
        f=a['teacher_forms'][j]
        terms.append(dict(constant=int(f[0]),input_coefficients=list(map(int,f[1:])),output_terms=[(out,-2)]))
    axes=[(j,int(v))for j,v in enumerate(form[A.shape[1]:])if v]
    axes.extend((len(kept)+bit-1,-(1<<bit))for bit in range(1,bits))
    terms.append(dict(constant=int(form[0]),input_coefficients=list(map(int,form[1:A.shape[1]])),output_terms=axes))
    for term in terms:
        row=[*term['input_coefficients'],*([0]*len(outputs))]
        for j,v in term['output_terms']:row[inputs+j]+=v
        q=[x+y for x,y in zip(q,adjacent_root_penalty(term['constant'],row))]
    return dict(new_joint_count=form.tolist(),counter_bits=bits,outputs=len(outputs),physical_affine_phase=phi.tolist(),
        integer_equation_terms=terms,integer_cell=dict(coefficients=q),
        actual_count_values=sorted(set(map(int,S))),all_actual_care_ranges_and_carry_parity_verified=True,
        global_nonnegativity_by_integer_adjacent_root_identities=True,all_output_states_charged_once=True)


class CounterMaster:
    def __init__(self,a,meta,bits):
        self.a=a;self.meta=meta;self.bits=bits;self.cap=(1<<bits)-1
        self.B=a['Bfull'][:,a['active_columns']];self.M=a['inverse_numerator'];self.C=a['C_numerator']
        d=len(self.M)
        if(int(a['denominator'])!=1 or not np.array_equal(self.M@self.B[a['count_minor']],np.eye(d,dtype=np.int64))
                or not np.array_equal(self.C,self.B@self.M)or np.any((self.B!=0)&(self.B!=1))):
            raise ValueError('exact unimodular Boolean count design required')
        if not np.array_equal(a['parent_inverse']@a['A'][a['parent_minor']],np.eye(a['A'].shape[1],dtype=np.int64)):
            raise ValueError('parent phase inverse differs')
        self.cnf=WeightedCNF(bits*d);self.words=ModularWords(self.cnf,bits)
        self.minor_words=[tuple(range(bits*j+1,bits*(j+1)+1))for j in range(d)]
        self.coefficients=[self.words.sum([self.words.multiply(word,int(v))for word,v in zip(self.minor_words,row)if v])for row in self.M]
        self.cnf.clauses.append([-self.coefficients[0][0]]) # S->cap-S flips c0 parity.
        self.residues={int(row):word for row,word in zip(a['count_minor'],self.minor_words)}
        self.phase_rows=set();self.range_rows=set()
        self.target=a['carry'].copy()
        kept=meta['retained_teacher_indices']
        if kept:self.target^=np.bitwise_xor.reduce(a['old'][:,kept],axis=1)
        h=[self.output_parity(int(i))for i in a['parent_minor']]
        self.phase=[parity(self.cnf,[h[k]for k in np.flatnonzero(row%2)],
                           int(sum(int(v)*int(self.target[int(a['parent_minor'][k])])for k,v in enumerate(row)))%2)
                    for row in a['parent_inverse']]

    def residue(self,i):
        if i not in self.residues:
            mask=sum(int(v)<<j for j,v in enumerate(self.B[i]))
            self.residues[i]=self.words.subset_sum(self.coefficients,mask)
        return self.residues[i]

    def output_parity(self,i):return parity(self.cnf,self.residue(i)[1:])

    def add_phase(self,i):
        if i in self.phase_rows:return
        literal=parity(self.cnf,[self.output_parity(i),*(self.phase[j]for j in np.flatnonzero(self.a['A'][i]))],int(self.target[i]))
        self.cnf.clauses.append([-literal]);self.phase_rows.add(i)

    def add_range(self,i):
        if i in self.range_rows:return
        add_range(self.cnf,self.minor_words,self.C[i],self.cap);self.range_rows.add(i)


def run(source,output,*,bits=3,seconds=60,initial_rows=64,fixed_control=False):
    from pysat.solvers import Solver
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=120 or bits not in(2,3)or not 0<=initial_rows<=256:raise ValueError('bounded modular counter synthesis required')
    if output.exists():raise ValueError('fresh immutable modular counter run required')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    if bits-1>=meta['removed_mask'].bit_count():raise ValueError('counter output budget must strictly save states')
    master=CounterMaster(a,meta,bits);cnf=master.cnf
    for i in np.linspace(0,len(a['A'])-1,min(initial_rows,len(a['A'])),dtype=int):master.add_phase(int(i))
    if fixed_control:
        if not meta['control']or bits!=3 or a['A'].shape[1]!=4:raise ValueError('fixed full-range control only')
        full=np.zeros(a['Bfull'].shape[1],dtype=np.int64);full[:4]=[0,4,2,1]
        values=(a['Bfull']@full)[a['count_minor']]
        for word,value in zip(master.minor_words,values):
            for bit,literal in enumerate(word):cnf.clauses.append([literal if int(value)>>bit&1 else-literal])
    result=dict(format='cryptoqubo.modular-word-coupled-count-master.v1',
        status='modular_counter_unresolved_NOT_infeasibility',source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_metadata=meta,counter_bits=bits,fixed_control=fixed_control,initial_phase_rows=sorted(master.phase_rows),
        all_parent_affine_phases_eliminated_by_exact_minor=True,no_coefficient_cap_or_height_guess=True,
        queries=[],range_cuts=[],phase_cuts=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);last_save=time.monotonic();gain=None
    with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True)as sat:
        while time.monotonic()<deadline:
            before=time.monotonic();state=timed_solve(sat,min(8,max(.01,deadline-before)))
            record=dict(SAT_status='SAT'if state is True else'UNSAT'if state is False else'UNKNOWN',SAT_seconds=time.monotonic()-before)
            if state is not True:
                result['queries'].append(record)
                if state is False:
                    result['status']='solver_reported_coupled_counter_UNSAT_REQUIRES_independent_proof'
                    p=output.with_suffix('.drup');p.write_text('\n'.join(sat.get_proof())+'\n');result['proof_sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
                break
            assignment={abs(v):v>0 for v in sat.get_model()}
            literal=lambda v:int(assignment[abs(v)]==(v>0))
            b=np.asarray([sum(literal(v)<<bit for bit,v in enumerate(word))for word in master.minor_words],dtype=np.int64)
            S=master.C@b;h=np.zeros(len(S),dtype=np.int64)
            for bit in range(1,bits):h^=(S>>bit)&1
            r=h^master.target;phi=a['parent_inverse']@r[a['parent_minor']]%2
            bad_phase=np.flatnonzero((a['A']@phi%2)!=r);bad_range=np.flatnonzero((S<0)|(S>master.cap))
            record.update(minor_count_values=b.tolist(),range_violations=len(bad_range),phase_violations=len(bad_phase))
            if not len(bad_phase)and not len(bad_range):
                gain=verify_counter(a,meta,master.M@b,bits);result.update(status='exact_modular_counter_REQUIRES_native_composition',**gain)
                if fixed_control and gain['actual_count_values']!=list(range(8)):raise ValueError('full-range control not exercised')
                result['queries'].append(record);break
            if cnf.top+50000>=cnf.maximum:
                result['status']='modular_counter_CNF_guard_NOT_infeasibility'
                result['queries'].append(record);break
            top=len(cnf.clauses);guarded=False
            try:
                # Low-arity violated inequalities tend to propagate more strongly.
                ranges=sorted(map(int,bad_range),key=lambda i:(np.count_nonzero(master.C[i]),-max(-int(S[i]),int(S[i])-master.cap)))[:4]
                phases=list(map(int,bad_phase[:8]))
                for i in ranges:
                    if i in master.range_rows:raise ValueError('master violated an already asserted exact range')
                    master.add_range(i);result['range_cuts'].append(i)
                for i in phases:
                    if i in master.phase_rows:raise ValueError('master violated an already asserted exact phase')
                    master.add_phase(i);result['phase_cuts'].append(i)
            except MemoryError:
                result['status']='modular_counter_CNF_guard_NOT_infeasibility';guarded=True
            if not guarded:
                for clause in cnf.clauses[top:]:sat.add_clause(clause)
            result['queries'].append(record)
            result.update(seconds=time.monotonic()-started,SAT_variables=cnf.top,SAT_clauses=len(cnf.clauses))
            if time.monotonic()-last_save>=2:atomic_json(output,result);last_save=time.monotonic()
            if guarded:break
    file=output.with_suffix('.cnf')
    with file.open('w')as stream:
        stream.write(f'p cnf {cnf.top} {len(cnf.clauses)}\n')
        for clause in cnf.clauses:stream.write(' '.join(map(str,clause))+' 0\n')
    result.update(seconds=time.monotonic()-started,SAT_variables=cnf.top,SAT_clauses=len(cnf.clauses),
        final_CNF_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),shared_modular_additions=len(master.words.additions),
        full_care_residue_words_built=len(master.residues))
    atomic_json(output,result)
    if meta['control']and gain is None:raise ValueError('positive modular counter control failed')
    print({k:result.get(k)for k in('status','outputs','seconds','SAT_variables','SAT_clauses')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--bits',type=int,default=3);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--initial-rows',type=int,default=64);p.add_argument('--fixed-control',action='store_true')
    a=p.parse_args();run(a.source,a.output,bits=a.bits,seconds=a.seconds,initial_rows=a.initial_rows,fixed_control=a.fixed_control)
