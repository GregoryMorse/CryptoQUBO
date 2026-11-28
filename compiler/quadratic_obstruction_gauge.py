"""Exact covariance of quadratic row obstructions under z<-z XOR x_i.

Suppose all degree<=2weighted Boolean moments vanish. Only moments of
monomials involving the changed output z can change. Since
z XOR x_i=z+x_i-2zx_i,the new quadratic moments vanish exactly when every
anchored cubic moment M(z*x_i*x_j)vanishes. This transfers a fixed-teacher
certificate,not a general infeasibility claim about different functions.
"""


def anchored_cubic_moments(points,inputs,width,output_axis):
    if not 1<=inputs<width<=48 or not inputs<=output_axis<width:raise ValueError('bounded literal input/output axes required')
    matrix=[[0]*width for _ in range(inputs)]
    for word,weight in points:
        if type(word)is not int or not 0<=word<1<<width or type(weight)is not int:raise ValueError('exact bounded word and integer weight required')
        if not word>>output_axis&1:continue
        bits=[j for j in range(width)if word>>j&1]
        for i in bits:
            if i>=inputs:continue
            for j in bits:matrix[i][j]+=weight
    return tuple(tuple(row)for row in matrix)


def xor_gauge_word(word,input_axis,output_axis):
    if type(word)is not int or word<0 or not 0<=input_axis<output_axis:raise ValueError('literal input below an output axis required')
    return word^((word>>input_axis&1)<<output_axis)


def transfer_certificate(certificate,input_axis,output_axis):
    return dict(positive_rhs=certificate['positive_rhs'],
        inequality_word_weights=[(xor_gauge_word(w,input_axis,output_axis),a)for w,a in certificate['inequality_word_weights']],
        zero_word_weights=[(xor_gauge_word(w,input_axis,output_axis),a)for w,a in certificate['zero_word_weights']])
