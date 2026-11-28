module
public import CryptoQUBO.AesInverse34CipherAttainment
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile xorOutputQubo aesMixInverseColumnQubo

def xor19RowResidual {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (r : Fin m) : Affine ((n+m)+4*m) :=
  populationAffine 19 (fun j => inputIndex (n+m) (4*m) (inputIndex n m (lookup r j)))++
    [.linear (-1) (inputIndex (n+m) (4*m) (auxIndex n m r)),
     .linear (-4) (auxIndex (n+m) (4*m) (quboBlockAuxIndex r 0)),
     .linear (-2) (auxIndex (n+m) (4*m) (quboBlockAuxIndex r 1)),
     .linear (-4) (auxIndex (n+m) (4*m) (quboBlockAuxIndex r 2)),
     .linear (-8) (auxIndex (n+m) (4*m) (quboBlockAuxIndex r 3))]

theorem bounded_nine_integer_value (s : Assignment 4) :
    (boundedValue 9 s : Int)=2*bit (s 0)+bit (s 1)+2*bit (s 2)+4*bit (s 3) := by
  change ((natBit (s 1)+2*(natBit (s 2)+2*(natBit (s 3)+2*0))+2*natBit (s 0) : Nat) : Int)=_
  simp only [Int.natCast_add,Int.natCast_mul,natBit_cast]
  ring

theorem xor19_row_residual_eval {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (r : Fin m) (x : Assignment (n+m)) (s : Assignment (4*m)) :
    (xorOutputQubo 19).eval (joinAssignment (fun i => x (quboRowWires lookup r i))
      (quboBlockAuxSlice s r))=
      (affineEval (xor19RowResidual lookup r) (joinAssignment x s))^2 := by
  have hx : (fun i => x (quboRowWires lookup r i))=
      Fin.cases (x (auxIndex n m r)) (fun j => x (inputIndex n m (lookup r j))) := by
    funext i
    refine Fin.cases ?_ (fun j => ?_) i <;> rfl
  have hf : clauseLiteralAssignment (orOutputFlags 19)
      (Fin.cases (x (auxIndex n m r)) (fun j => x (inputIndex n m (lookup r j))))=
      Fin.cases (!(x (auxIndex n m r))) (fun j => x (inputIndex n m (lookup r j))) := by
    funext j
    refine Fin.cases ?_ (fun j => ?_) j
    · cases x (auxIndex n m r) <;> rfl
    · simp [clauseLiteralAssignment,orOutputFlags]
  rw [hx,xorOutputQubo,flip_input_qubo_eval,hf,parityBitsQubo_correct]
  simp only [joinAssignment_input,joinAssignment_aux,population,Fin.cases_zero,
    Fin.cases_succ,Int.natCast_add,natBit_cast]
  change squarePenalty _ (1+2*(boundedValue 9 (quboBlockAuxSlice (a:=4) s r) : Int))=_
  rw [bounded_nine_integer_value]
  have hb : bit (!(x (auxIndex n m r)))=1-bit (x (auxIndex n m r)) := by
    cases x (auxIndex n m r) <;> rfl
  rw [hb]
  simp only [xor19RowResidual,affineEval_append,populationAffine_correct,
    affineEval_cons,affineEval_nil,linearTermEval,joinAssignment_input,joinAssignment_aux,
    quboBlockAuxSlice,squarePenalty,population,Int.natCast_add,natBit_cast]
  ring

theorem population_affine_coefficient_bounds {n : Nat} (k : Nat) (w : Fin k → Fin n) (i : Fin n) :
    0≤affineWireCoefficient (populationAffine k w) i ∧
      affineWireCoefficient (populationAffine k w) i≤(k : Int) := by
  induction k with
  | zero => simp [populationAffine,affineWireCoefficient]
  | succ k ih =>
    have h := ih (fun j => w j.succ)
    simp only [populationAffine,affineWireCoefficient,List.map_cons,List.sum_cons,linearWireCoefficient]
    change 0≤(if w 0=i then 1 else 0)+affineWireCoefficient (populationAffine k (fun j => w j.succ)) i ∧
      (if w 0=i then 1 else 0)+affineWireCoefficient (populationAffine k (fun j => w j.succ)) i≤((k+1 : Nat) : Int)
    split_ifs <;> omega

theorem population_affine_coefficient_outside {n : Nat} (k : Nat) (w : Fin k → Fin n) (i : Fin n)
    (hi : ∀ j, w j≠i) : affineWireCoefficient (populationAffine k w) i=0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have ht := ih (fun j => w j.succ) (fun j => hi j.succ)
    simp only [populationAffine,affineWireCoefficient,List.map_cons,List.sum_cons,linearWireCoefficient]
    change (if w 0=i then 1 else 0)+affineWireCoefficient (populationAffine k (fun j => w j.succ)) i=0
    rw [ht,ite_eq_right (hi 0)]; rfl

theorem xor19_row_residual_coefficient_bound {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (r : Fin m) (i : Fin ((n+m)+4*m)) :
    (affineWireCoefficient (xor19RowResidual lookup r) i).natAbs≤19 := by
  have hp := population_affine_coefficient_bounds 19
    (fun j => inputIndex (n+m) (4*m) (inputIndex n m (lookup r j))) i
  have hr := r.isLt
  unfold xor19RowResidual
  rw [affine_wire_coefficient_append]
  by_cases hi : i.val<n
  · have hnone : ∀ j : Fin 4, (auxIndex (n+m) (4*m) (quboBlockAuxIndex r j))≠i := by
      intro j h; have he := congrArg Fin.val h
      simp only [auxIndex,quboBlockAuxIndex] at he
      omega
    have hout : inputIndex (n+m) (4*m) (auxIndex n m r)≠i := by
      intro h; have he := congrArg Fin.val h
      simp only [inputIndex,auxIndex] at he; omega
    simp only [affineWireCoefficient] at hp
    simp only [affineWireCoefficient,
      List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,linearWireCoefficient,
      ite_eq_right hout,ite_eq_right (hnone 0),ite_eq_right (hnone 1),ite_eq_right (hnone 2),ite_eq_right (hnone 3),Int.add_zero]
    omega
  · have hp0 := population_affine_coefficient_outside 19
      (fun j => inputIndex (n+m) (4*m) (inputIndex n m (lookup r j))) i (by
        intro j h; have he := congrArg Fin.val h
        simp only [inputIndex] at he
        have hj := (lookup r j).isLt
        omega)
    rw [hp0]
    simp only [affineWireCoefficient,
      List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,linearWireCoefficient,
      Fin.ext_iff,inputIndex,auxIndex,quboBlockAuxIndex,Fin.val_mk]
    split_ifs <;> norm_num

def xor19RowResiduals {n m : Nat} (lookup : Fin m → Fin 19 → Fin n) :
    List (Affine ((n+m)+4*m)) := (List.finRange m).map (xor19RowResidual lookup)

theorem xor19_row_residual_no_constant {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (r : Fin m) : affineScalarConstant (xor19RowResidual lookup r)=0 := by
  simp [xor19RowResidual,affineScalarConstant,populationAffine,linearScalarConstant]

theorem xor19_row_residuals_no_constant {n m : Nat} (lookup : Fin m → Fin 19 → Fin n) :
    ∀ a∈xor19RowResiduals lookup, affineScalarConstant a=0 := by
  intro a ha
  obtain ⟨r,_,rfl⟩ := List.mem_map.mp ha
  exact xor19_row_residual_no_constant lookup r

/-- Scalar correspondence with the existing conceptual row generator. -/
theorem xor19_rows_residual_eval {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (z : Assignment ((n+m)+4*m)) :
    (quboRowQubo lookup).eval z=(compiledAffineSquares (xor19RowResiduals lookup)).eval z := by
  let x : Assignment (n+m) := fun j => z (inputIndex (n+m) (4*m) j)
  let s : Assignment (4*m) := fun j => z (auxIndex (n+m) (4*m) j)
  have hz : joinAssignment x s=z := join_assignment_split (n+m) (4*m) z
  have ha : (quboRowQubo lookup).eval (joinAssignment (arity:=n+m) (aux:=4*m) x s)=
      ((List.finRange m).map (fun r => (xorOutputQubo 19).eval
        (joinAssignment (arity:=20) (aux:=4) (fun j => x (quboRowWires lookup r j))
          (quboBlockAuxSlice (a:=4) s r)))).sum :=
    qubo_block_qubo_eval (a:=4) (quboRowWires lookup) (fun _ => xorOutputQubo 19) x s
  rw [hz] at ha
  rw [ha,compiled_affine_squares_eval]
  unfold xor19RowResiduals
  rw [List.map_map]
  apply congrArg (fun xs : List Int => xs.sum)
  apply List.map_congr_left
  intro r _
  exact (xor19_row_residual_eval lookup r x s).trans (by simp only [hz,pow_two,Function.comp_def])

theorem list_integer_uniform_sum_budget {α : Type} (xs : List α) (f : α → Int)
    (b : Nat) (h : ∀ x∈xs, (f x).natAbs≤b) :
    (xs.map f).sum.natAbs≤xs.length*b := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    have hs := Int.natAbs_add_le (f x) (xs.map f).sum
    simp only [List.map_cons,List.sum_cons,List.length_cons,Nat.add_mul,Nat.one_mul]
    omega

theorem list_integer_mul_sum {α : Type} (xs : List α) (f : α → Int) (c : Int) :
    c*(xs.map f).sum=(xs.map (fun x => c*f x)).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp only [List.map_cons,List.sum_cons,Int.mul_add,ih]

/-- A uniform bound for any number of 19-input XOR rows, with arbitrary
repetition in the primary-input map. -/
theorem xor19_rows_linear_bound {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (i : Fin ((n+m)+4*m)) : ((quboRowQubo lookup).linear i).natAbs≤m*361 := by
  rw [(quadratic_eval_coefficient_transport _ _ (xor19_rows_residual_eval lookup)).2.1 i,
    compiled_affine_squares_linear _ (xor19_row_residuals_no_constant lookup)]
  have hb : ∀ a∈xor19RowResiduals lookup,
      (affineWireCoefficient a i*affineWireCoefficient a i).natAbs≤361 := by
    intro a ha
    obtain ⟨r,_,rfl⟩ := List.mem_map.mp ha
    rw [Int.natAbs_mul]
    have h := xor19_row_residual_coefficient_bound lookup r i
    exact Nat.mul_le_mul h h
  have h := list_integer_uniform_sum_budget (xor19RowResiduals lookup) _ 361 hb
  simpa only [xor19RowResiduals,List.length_map,List.length_finRange] using h

/-- Pair contributions are summed before bounding; repeated inputs are not
replaced by zero padding or assumed independent. -/
theorem xor19_rows_pair_bound {n m : Nat} (lookup : Fin m → Fin 19 → Fin n)
    (i j : Fin ((n+m)+4*m)) (hij : i.val<j.val) :
    ((quboRowQubo lookup).pair i j).natAbs≤m*722 := by
  rw [(quadratic_eval_coefficient_transport _ _ (xor19_rows_residual_eval lookup)).2.2 i j hij,
    compiled_affine_squares_pair _ (xor19_row_residuals_no_constant lookup) _ _ hij,
    list_integer_mul_sum]
  have hb : ∀ a∈xor19RowResiduals lookup,
      (2*(affineWireCoefficient a i*affineWireCoefficient a j)).natAbs≤722 := by
    intro a ha
    obtain ⟨r,_,rfl⟩ := List.mem_map.mp ha
    have hi := xor19_row_residual_coefficient_bound lookup r i
    have hj := xor19_row_residual_coefficient_bound lookup r j
    have hi' := Nat.mul_le_mul hi hi
    have hj' := Nat.mul_le_mul hj hj
    have h := integer_square_pair_envelope
      (affineWireCoefficient (xor19RowResidual lookup r) i)
      (affineWireCoefficient (xor19RowResidual lookup r) j)
    simp only [Nat.pow_two,Int.mul_assoc] at h
    omega
  have h := list_integer_uniform_sum_budget (xor19RowResiduals lookup) _ 722 hb
  simpa only [xor19RowResiduals,List.length_map,List.length_finRange] using h

/-- Actual inverse-column bound, including every repeated padded source wire. -/
theorem aes_mix_inverse_column_linear_bound (i : Fin 192) :
    (aesMixInverseColumnQubo.linear i).natAbs≤11552 := by
  unfold aesMixInverseColumnQubo
  exact xor19_rows_linear_bound aesMixInversePaddedInput i

theorem aes_mix_inverse_column_pair_bound (i j : Fin 192) (hij : i.val<j.val) :
    (aesMixInverseColumnQubo.pair i j).natAbs≤23104 := by
  unfold aesMixInverseColumnQubo
  exact xor19_rows_pair_bound aesMixInversePaddedInput i j hij

end CryptoQUBO
