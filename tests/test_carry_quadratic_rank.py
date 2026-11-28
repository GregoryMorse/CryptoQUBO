from scripts.probe_carry_quadratic_rank import relation_coset,matrix_rows,matrix_code,rank,wedge,gate_bank_for_rowspace


def test_complete_relation_kernel_and_particular_solution_replay_exactly():
    columns=(1,2,3,4,5)
    residual,particular,kernel,dimension=relation_coset(columns,7)
    assert residual==0 and dimension+len(kernel)==len(columns)
    value=lambda code:__import__('functools').reduce(int.__xor__,(v for i,v in enumerate(columns) if code>>i&1),0)
    assert value(particular)==7
    assert all(code and value(code)==0 for code in kernel)
    for bits in range(1<<len(kernel)):
        code=particular
        for i,k in enumerate(kernel):
            if bits>>i&1:code^=k
        assert value(code)==7
    assert relation_coset((1,2),4)[0]!=0


def test_alternating_matrix_rank_and_exterior_product_conversion():
    for width in range(2,6):
        for a in range(1,1<<width):
            for b in range(a+1,1<<width):
                code=wedge(a,b,width);rows=matrix_rows(code,width)
                assert matrix_code(rows)==code and rank(rows)==2
    assert rank(matrix_rows(wedge(1,2,4)^wedge(4,8,4),4))==4


def test_root_gate_bank_recovers_AND_and_majority_planes_in_the_compressed_rowspace():
    roots=[(0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))]
    for code,kind in ((wedge(1,2,3),'and'),(wedge(1,2,3)^wedge(1,4,3)^wedge(2,4,3),'majority')):
        bank,target,summary=gate_bank_for_rowspace(matrix_rows(code,3),roots)
        assert summary['rank']==2 and bank[target]['kind']==kind


def test_exact_truth_function_recognition_accepts_only_integer_affine_roots():
    from scripts.expand_rank_aligned_root_pool import fit_functions
    words=tuple(range(8))
    coordinate=sum((w&1)<<w for w in words)
    parity=sum(((w&1)^((w>>1)&1))<<w for w in words)
    majority=sum((w.bit_count()>=2)<<w for w in words)
    forms,columns,audit=fit_functions(words,3,[coordinate,parity,majority])
    assert audit['complete'] and audit['numeric_solver_used'] is False
    assert forms==[(0,(1,0,0))] and columns==[coordinate]
    # On a constrained care set the same majority function really can
    # become an integer affine root; the omitted global inputs are not
    # silently treated as care assignments.
    care=(0,1,2,4)
    constant=0
    forms,columns,audit=fit_functions(care,3,[constant])
    assert forms==[(0,(0,0,0))]


def test_Walsh_residuals_equal_direct_integer_sum_of_squares_for_every_odd_character():
    import numpy as np
    from scripts.enumerate_boolean_affine_roots_walsh import residual_spectrum,enumerate_roots
    full=tuple(range(8));roots,proof=enumerate_roots(full,3)
    assert set(roots)=={(0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))}
    care=tuple(w|((w.bit_count()>=2)<<3) for w in range(8))
    spectrum,S,chosen,C,D,_=residual_spectrum(care,4)
    for label in range(8):
        v=label|((1^(label.bit_count()&1))<<3)
        character=np.asarray([1-2*((v&w).bit_count()&1) for w in care],dtype=np.int64)
        residual=D*character-S@(C@character[list(chosen)])
        assert int(spectrum[label])==sum(int(r)**2 for r in residual)
    roots,_=enumerate_roots(care,4)
    majority_root=(0,(1,1,1,-2));complement=(1,(-1,-1,-1,2))
    assert min(majority_root,complement) in roots


def test_affine_minor_supports_more_than512care_rows_without_relaxing_exact_inverse_checks():
    from scripts.expand_rank_aligned_root_pool import fit_functions
    words=tuple(range(1024));coordinate=sum((w>>9&1)<<w for w in words)
    forms,columns,audit=fit_functions(words,10,[coordinate])
    assert forms==[(0,(*([0]*9),1))] and columns==[coordinate]
    assert max(audit['exact_minor_rows'])>=512
