from compiler.moment_radix import recover_weights,image_counts


def moments(counts,p,k,center):
    h=center*pow(2,-1,p)%p;den=pow(sum(counts),-1,p)
    return[sum(n*pow((v-h)%p,j,p)for v,n in enumerate(counts))*den%p for j in range(2*k+1)]


def test_moments_construct_unique_thirteen_output_without_basis_search():
    p=13;k=3;counts=[int(any(x*x%p==y for x in range(p)))for y in range(p)];counts[0]+=1
    got,status=recover_weights(moments(counts,p,k,0),p,k,0)
    assert got and got['weights']==[1,3,4]and got['offset']==9
    assert image_counts(got['weights'],got['offset'],p)==counts


def test_tight_43_measure_cannot_be_a_five_cube():
    p=43;k=5;A={x*x%p for x in range(p)};S=A|{(1-x)%p for x in A};counts=[int(y in S)for y in range(p)]
    assert sum(counts)==32
    got,status=recover_weights(moments(counts,p,k,1),p,k,1)
    assert got is None and status!='unsupported_zero_cumulant'
