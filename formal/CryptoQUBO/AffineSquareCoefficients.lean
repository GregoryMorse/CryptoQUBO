module
public import CryptoQUBO.AffineProduct
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def coefficientZeroAssignment (n : Nat) : Assignment n := fun _ => false
def coefficientOneAssignment {n : Nat} (i : Fin n) : Assignment n :=
  fun k => decide (k=i)
def coefficientTwoAssignment {n : Nat} (i j : Fin n) : Assignment n :=
  fun k => decide (k=i ∨ k=j)

theorem quadratic_coefficient_zero_eval {n : Nat} (q : Quadratic n) :
    q.eval (coefficientZeroAssignment n)=q.constant := by
  change q.constant+sumFn n (fun i => q.linear i*bit false)+
    sumFn n (fun i => sumFn n (fun j =>
      if i.val<j.val then q.pair i j*bit false*bit false else 0))=q.constant
  simp [bit,sumFn_zero]

theorem quadratic_coefficient_one_eval {n : Nat} (q : Quadratic n) (i : Fin n) :
    q.eval (coefficientOneAssignment i)=q.constant+q.linear i := by
  have hl (k : Fin n) : q.linear k*bit (coefficientOneAssignment i k)=
      if k=i then q.linear i else 0 := by
    by_cases hk : k=i <;> simp [coefficientOneAssignment,bit,hk]
  have hp (k l : Fin n) :
      (if k.val<l.val then
        q.pair k l*bit (coefficientOneAssignment i k)*bit (coefficientOneAssignment i l)
        else 0)=0 := by
    by_cases hk : k=i <;> by_cases hl : l=i <;>
      simp_all [coefficientOneAssignment,bit]
  change q.constant+sumFn n (fun k => q.linear k*bit (coefficientOneAssignment i k))+
    sumFn n (fun k => sumFn n (fun l => if k.val<l.val then
      q.pair k l*bit (coefficientOneAssignment i k)*bit (coefficientOneAssignment i l)
      else 0))=_
  simp only [hl,hp,sumFn_single,sumFn_zero,Int.add_zero]

theorem quadratic_coefficient_two_eval {n : Nat} (q : Quadratic n)
    (i j : Fin n) (hij : i.val<j.val) :
    q.eval (coefficientTwoAssignment i j)=
      q.constant+q.linear i+q.linear j+q.pair i j := by
  have hne : i≠j := by intro h; subst j; omega
  have hji : ¬j.val<i.val := by omega
  have hl (k : Fin n) : q.linear k*bit (coefficientTwoAssignment i j k)=
      (if k=i then q.linear i else 0)+(if k=j then q.linear j else 0) := by
    by_cases hki : k=i <;> by_cases hkj : k=j <;>
      simp_all [coefficientTwoAssignment,bit]
  have hp (k l : Fin n) :
      (if k.val<l.val then
        q.pair k l*bit (coefficientTwoAssignment i j k)*bit (coefficientTwoAssignment i j l)
        else 0)=
      (if k=i then if l=j then q.pair i j else 0 else 0) := by
    by_cases hki : k=i <;> by_cases hkj : k=j <;>
      by_cases hli : l=i <;> by_cases hlj : l=j <;>
      simp_all [coefficientTwoAssignment,bit] <;> omega
  have hr (k : Fin n) :
      sumFn n (fun l => if k=i then if l=j then q.pair i j else 0 else 0)=
        if k=i then q.pair i j else 0 := by
    by_cases hk : k=i
    · subst k
      simp only [↓reduceIte,sumFn_single]
    · simp only [hk,↓reduceIte,sumFn_zero]
  change q.constant+sumFn n (fun k => q.linear k*bit (coefficientTwoAssignment i j k))+
    sumFn n (fun k => sumFn n (fun l => if k.val<l.val then
      q.pair k l*bit (coefficientTwoAssignment i j k)*bit (coefficientTwoAssignment i j l)
      else 0))=_
  simp only [hl,hp,hr,sumFn_add,sumFn_single]
  omega

def linearScalarConstant {n : Nat} : LTerm n → Int
  | .constant v => v
  | .linear _ _ => 0
def linearWireCoefficient {n : Nat} (i : Fin n) : LTerm n → Int
  | .constant _ => 0
  | .linear v j => if j=i then v else 0
def affineScalarConstant {n : Nat} (a : Affine n) : Int :=
  (a.map linearScalarConstant).sum
def affineWireCoefficient {n : Nat} (a : Affine n) (i : Fin n) : Int :=
  (a.map (linearWireCoefficient i)).sum

theorem affine_scalar_constant_append {n : Nat} (a b : Affine n) :
    affineScalarConstant (a++b)=affineScalarConstant a+affineScalarConstant b := by
  simp [affineScalarConstant,List.map_append,List.sum_append]

theorem affine_wire_coefficient_append {n : Nat} (a b : Affine n) (i : Fin n) :
    affineWireCoefficient (a++b) i=affineWireCoefficient a i+affineWireCoefficient b i := by
  simp [affineWireCoefficient,List.map_append,List.sum_append]

theorem affine_scalar_constant_scale {n : Nat} (v : Int) (a : Affine n) :
    affineScalarConstant (affineScale v a)=v*affineScalarConstant a := by
  induction a with
  | nil => simp [affineScale,affineScalarConstant]
  | cons t ts ih =>
    change linearScalarConstant (linearTermScale v t)+
      affineScalarConstant (affineScale v ts)=
      v*(linearScalarConstant t+affineScalarConstant ts)
    rw [ih]
    cases t <;> simp [linearTermScale,linearScalarConstant,Int.mul_add]

theorem affine_wire_coefficient_scale {n : Nat} (v : Int) (a : Affine n) (i : Fin n) :
    affineWireCoefficient (affineScale v a) i=v*affineWireCoefficient a i := by
  induction a with
  | nil => simp [affineScale,affineWireCoefficient]
  | cons t ts ih =>
    change linearWireCoefficient i (linearTermScale v t)+
      affineWireCoefficient (affineScale v ts) i=
      v*(linearWireCoefficient i t+affineWireCoefficient ts i)
    rw [ih]
    cases t with
    | constant c => simp [linearTermScale,linearWireCoefficient]
    | linear w j =>
      by_cases hj : j=i <;> simp [linearTermScale,linearWireCoefficient,hj,Int.mul_add]

theorem affine_coefficient_zero_eval {n : Nat} (a : Affine n) :
    affineEval a (coefficientZeroAssignment n)=affineScalarConstant a := by
  induction a with
  | nil => rfl
  | cons t ts ih =>
    change linearTermEval (coefficientZeroAssignment n) t+
      affineEval ts (coefficientZeroAssignment n)=
      linearScalarConstant t+affineScalarConstant ts
    rw [ih]
    cases t <;> simp [linearTermEval,coefficientZeroAssignment,linearScalarConstant,bit]

theorem affine_coefficient_one_eval {n : Nat} (a : Affine n) (i : Fin n) :
    affineEval a (coefficientOneAssignment i)=
      affineScalarConstant a+affineWireCoefficient a i := by
  induction a with
  | nil => simp [affineEval,affineScalarConstant,affineWireCoefficient]
  | cons t ts ih =>
    change linearTermEval (coefficientOneAssignment i) t+
      affineEval ts (coefficientOneAssignment i)=
      (linearScalarConstant t+affineScalarConstant ts)+
        (linearWireCoefficient i t+affineWireCoefficient ts i)
    rw [ih]
    cases t with
    | constant c => simp [linearTermEval,linearScalarConstant,linearWireCoefficient,Int.add_assoc]
    | linear v j =>
      by_cases hj : j=i <;>
        simp [linearTermEval,coefficientOneAssignment,bit,
          linearScalarConstant,linearWireCoefficient,hj] <;> omega

theorem affine_coefficient_two_eval {n : Nat} (a : Affine n)
    (i j : Fin n) (hne : i≠j) :
    affineEval a (coefficientTwoAssignment i j)=
      affineScalarConstant a+affineWireCoefficient a i+affineWireCoefficient a j := by
  induction a with
  | nil => simp [affineEval,affineScalarConstant,affineWireCoefficient]
  | cons t ts ih =>
    change linearTermEval (coefficientTwoAssignment i j) t+
      affineEval ts (coefficientTwoAssignment i j)=
      (linearScalarConstant t+affineScalarConstant ts)+
        (linearWireCoefficient i t+affineWireCoefficient ts i)+
        (linearWireCoefficient j t+affineWireCoefficient ts j)
    rw [ih]
    cases t with
    | constant c => simp [linearTermEval,linearScalarConstant,linearWireCoefficient,Int.add_assoc]
    | linear v k =>
      by_cases hki : k=i <;> by_cases hkj : k=j <;>
        simp_all [linearTermEval,coefficientTwoAssignment,bit,
          linearScalarConstant,linearWireCoefficient] <;> omega

theorem affine_square_constant_coefficient {n : Nat} (a : Affine n) :
    (affineProductQubo a a).constant=affineScalarConstant a*affineScalarConstant a := by
  have h := affineProductQubo_correct a a (coefficientZeroAssignment n)
  rw [quadratic_coefficient_zero_eval,affine_coefficient_zero_eval] at h
  exact h

theorem affine_square_linear_coefficient {n : Nat} (a : Affine n)
    (ha : affineScalarConstant a=0) (i : Fin n) :
    (affineProductQubo a a).linear i=affineWireCoefficient a i*affineWireCoefficient a i := by
  have h := affineProductQubo_correct a a (coefficientOneAssignment i)
  rw [quadratic_coefficient_one_eval,affine_coefficient_one_eval,
    affine_square_constant_coefficient,ha] at h
  simpa only [Int.zero_mul,Int.zero_add] using h

theorem affine_square_pair_coefficient {n : Nat} (a : Affine n)
    (ha : affineScalarConstant a=0) (i j : Fin n) (hij : i.val<j.val) :
    (affineProductQubo a a).pair i j=
      2*(affineWireCoefficient a i*affineWireCoefficient a j) := by
  have hne : i≠j := by intro h; subst j; omega
  have h := affineProductQubo_correct a a (coefficientTwoAssignment i j)
  rw [quadratic_coefficient_two_eval _ _ _ hij,affine_coefficient_two_eval _ _ _ hne,
    affine_square_constant_coefficient,ha,affine_square_linear_coefficient _ ha i,
    affine_square_linear_coefficient _ ha j] at h
  simp only [Int.zero_mul,Int.zero_add,Int.add_mul,Int.mul_add] at h
  have hc : affineWireCoefficient a j*affineWireCoefficient a i=
      affineWireCoefficient a i*affineWireCoefficient a j := Int.mul_comm _ _
  omega

def compiledAffineSquares {n : Nat} : List (Affine n) → Quadratic n
  | [] => quadZero n
  | a::as => quadAdd (affineProductQubo a a) (compiledAffineSquares as)

theorem compiled_affine_squares_eval {n : Nat} (rows : List (Affine n)) (x : Assignment n) :
    (compiledAffineSquares rows).eval x=
      (rows.map (fun a => affineEval a x*affineEval a x)).sum := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero_eval]
  | cons a rows ih =>
    simp only [compiledAffineSquares,quadAdd_eval,affineProductQubo_correct,
      List.map_cons,List.sum_cons,ih]

theorem compiled_affine_squares_constant {n : Nat} (rows : List (Affine n))
    (hrows : ∀ a∈rows,affineScalarConstant a=0) :
    (compiledAffineSquares rows).constant=0 := by
  induction rows with
  | nil => rfl
  | cons a rows ih =>
    have ha := hrows a (by simp)
    have ht := ih (fun b hb => hrows b (by simp [hb]))
    change (affineProductQubo a a).constant+(compiledAffineSquares rows).constant=0
    rw [affine_square_constant_coefficient,ha,ht]
    simp

theorem compiled_affine_squares_linear {n : Nat} (rows : List (Affine n))
    (hrows : ∀ a∈rows,affineScalarConstant a=0) (i : Fin n) :
    (compiledAffineSquares rows).linear i=
      (rows.map (fun a => affineWireCoefficient a i*affineWireCoefficient a i)).sum := by
  induction rows with
  | nil => rfl
  | cons a rows ih =>
    have ha := hrows a (by simp)
    have ht := ih (fun b hb => hrows b (by simp [hb]))
    change (affineProductQubo a a).linear i+(compiledAffineSquares rows).linear i=_
    rw [affine_square_linear_coefficient _ ha,ht]
    rfl

theorem compiled_affine_squares_pair {n : Nat} (rows : List (Affine n))
    (hrows : ∀ a∈rows,affineScalarConstant a=0) (i j : Fin n) (hij : i.val<j.val) :
    (compiledAffineSquares rows).pair i j=
      2*(rows.map (fun a => affineWireCoefficient a i*affineWireCoefficient a j)).sum := by
  induction rows with
  | nil => simp [compiledAffineSquares,quadZero]
  | cons a rows ih =>
    have ha := hrows a (by simp)
    have ht := ih (fun b hb => hrows b (by simp [hb]))
    change (affineProductQubo a a).pair i j+(compiledAffineSquares rows).pair i j=_
    rw [affine_square_pair_coefficient _ ha _ _ hij,ht]
    simp only [List.map_cons,List.sum_cons,Int.mul_add]

end CryptoQUBO
