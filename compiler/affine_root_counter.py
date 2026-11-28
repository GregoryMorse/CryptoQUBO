"""Two counted outputs for a4..7input Boolean popcount quotient.

With Boolean integer-affine inputs U_i, t=sum(U_i)-2a-4b and
t(t-1)/2 enforce a+2b=floor(sum(U_i)/2). The polynomial is globally
nonnegative even where the inputs cease to be Boolean. Input forms cost
no new state only when their Boolean domain has actually been certified.
"""
from compiler.affine_root_qubo import adjacent_root_penalty


def binary_counter_columns(columns):
    columns=tuple(columns)
    if not 4<=len(columns)<=7 or any(type(v)is not int or v<0 for v in columns):
        raise ValueError('four to seven finite Boolean truth columns required')
    ones=twos=fours=0
    for value in columns:
        carry=ones&value;ones^=value;high=twos&carry;twos^=carry;fours^=high
    return twos,fours


def counter_penalty(forms,outputs,width):
    forms=tuple((c,tuple(row))for c,row in forms);outputs=tuple(outputs)
    if(len(outputs)!=2 or len(set(outputs))!=2 or not 4<=len(forms)<=7
            or any(type(i)is not int or not 0<=i<width for i in outputs)
            or any(len(row)!=len(forms[0][1])or len(row)>min(outputs)
                or any(type(v)is not int for v in(c,*row))for c,row in forms)):
        raise ValueError('aligned integer-affine4..7inputs and two fresh counted output ports required')
    row=[0]*width
    for _,values in forms:
        for i,v in enumerate(values):row[i]+=v
    row[outputs[0]]=-2;row[outputs[1]]=-4
    return adjacent_root_penalty(sum(c for c,_ in forms),row)
