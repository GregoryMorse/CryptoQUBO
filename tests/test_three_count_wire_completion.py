from itertools import product
import random
import numpy as np
from compiler.integer_count_range import prepare
from compiler.three_count_wire_completion import linear_space,context,geometry,witness,count_recipes
from compiler.non_dyadic_count_packets import zero_codes


def test_exact_GF2_affine_spaces_match_all_small_assignments():
    rng=random.Random(2130)
    for n in range(1,7):
        for _ in range(20):
            rows=[(rng.randrange(1<<n),rng.randrange(2))for _ in range(rng.randrange(1,10))]
            expected={w for w in range(1<<n)if all(((a&w).bit_count()&1)==b for a,b in rows)}
            result=linear_space(rows,n)
            if not expected:
                assert result['status']=='exact_GF2_contradiction'
            else:
                actual={result['particular']}
                for v in result['nullspace']:actual|={w^v for w in tuple(actual)}
                assert actual==expected


def test_wire_and_output_geometry_matches_all_tiny_words_for_all_gaps():
    B=np.asarray([[w>>j&1 for j in range(2)]for w in range(4)],dtype=np.int64)
    p=prepare(B);old=np.column_stack((B[:,0]*B[:,1],B[:,0],B[:,1]));ctx=context(p,old)
    # These are arbitrary small totals,not claims of source old-count sums.
    for mass,U in((3,np.asarray([1,3,6,8])),(3,np.asarray([0,3,6,9])),(3,np.asarray([4,5,5,6])),(5,np.asarray([0,6,9,15]))):
        for gap in range(2,8):
            result=geometry(ctx,U,gap,total_mass=mass)
            if result['status']=='exact_GF2_affine_space':
                solutions={result['particular']}
                for v in result['nullspace']:solutions|={w^v for w in tuple(solutions)}
            else:solutions=set()
            for word in range(1<<6):
                minor=np.asarray([word>>j&1 for j in range(3)],dtype=np.int64)
                wire=p['C']@minor
                selectors=np.asarray([word>>(3+j)&1 for j in range(3)],dtype=np.int64)
                # Compare the necessary parity geometry even when wire has
                # nonBoolean integer heights. Boolean witnesses are checked below.
                shift=(3*mass-1)//2
                allowed=[tuple(w for w in(0,1)if zero_codes(int(u)+w+gap-shift,(gap,gap+1)))for u in U]
                expected=all(allowed)
                if expected:
                    heights=wire%2
                    expected=all(int(v)in a for v,a in zip(heights,allowed))and((2*(p['numerator']@minor)[0]+sum((p['numerator']@minor)[1:]))%2==1)
                    if expected:
                        output=np.asarray([next(iter({c.bit_count()%2 for c in zero_codes(int(u)+int(w)+gap-shift,(gap,gap+1))}))for u,w in zip(U,heights)])
                        target=old@selectors%2
                        phase=p['numerator']@(target[p['minor_rows']]^output[p['minor_rows']])%2
                        expected=not np.any(output^target^(p['A']@phase%2))
                assert (word in solutions)==bool(expected)
                if word in solutions and selectors.sum()>=3 and np.all((wire==0)|(wire==1)):
                    found=witness(ctx,U,gap,word,total_mass=mass)
                    assert found is not None


def test_adjacent_q3_output_does_not_depend_on_which_admissible_wire_is_chosen():
    for gap in(3,4,5):
        for u in range(10):
            outputs=[]
            for w in(0,1):
                codes=zero_codes(u+w+gap-4,(gap,gap+1))
                if codes:outputs.extend(c.bit_count()%2 for c in codes)
            if outputs:assert set(outputs)=={int(3<=u<=6)}


def test_repeated_count_recipes_include_weighted_counts_without_rechecking_distinct_recipes():
    forms=[[0,3,0,0],[0,0,3,0],[0,0,0,3]]
    all_recipes=count_recipes(forms)
    extra=count_recipes(forms,repeated_only=True)
    assert len(count_recipes([[0,3]]))==2
    def key(f):return min(tuple(f),(9-f[0],*[-v for v in f[1:]]))
    old={key([sum(p[i]for p in parts)for i in range(4)])
         for flips in product((0,1),repeat=3)
         for parts in[[f if not flip else[3-f[0],*[-v for v in f[1:]]]for f,flip in zip(forms,flips)]]}
    assert not old&{tuple(r['total_form'])for r in extra}
    assert old|{tuple(r['total_form'])for r in extra}=={tuple(r['total_form'])for r in all_recipes}
    assert key([0,6,3,0])in{tuple(r['total_form'])for r in extra}
    for recipe in all_recipes:
        parts=[forms[j]if not flip else[3-forms[j][0],*[-v for v in forms[j][1:]]]
               for j,flip in zip(recipe['count_indices'],recipe['count_complements'])]
        assert recipe['total_form']==[sum(p[i]for p in parts)for i in range(4)]


def test_odd_mass_characterization_and_primitive_five_count_recipes():
    for mass in(3,5,7):
        shift=(3*mass-1)//2
        for gap in range(2,8):
            for u,w in product(range(3*mass+1),(0,1)):
                codes=zero_codes(u+w+gap-shift,(gap,gap+1))
                if not codes:continue
                base=int((shift if gap==2 else shift-1)<=u<=shift+2)
                output=base^(w*int(gap==2 and u in(shift-1,shift+2)))
                assert {c.bit_count()%2 for c in codes}=={output}
    forms=[[0,3,0],[0,0,3]]
    lower=count_recipes(forms)
    inherited={min((r['total_form'][0]+3,*r['total_form'][1:]),
                   (12-r['total_form'][0],*[-v for v in r['total_form'][1:]]))for r in lower}
    all_five={tuple(r['total_form'])for r in count_recipes(forms,mass=5)}
    primitive={tuple(r['total_form'])for r in count_recipes(forms,mass=5,primitive=True)}
    assert not inherited&primitive
    assert inherited|primitive==all_five
