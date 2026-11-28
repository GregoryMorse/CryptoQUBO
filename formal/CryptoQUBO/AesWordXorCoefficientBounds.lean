module
public import CryptoQUBO.AesWordXorQubo
public import CryptoQUBO.AffineSquareCoefficients
public import Mathlib.Data.Fin.VecNotation
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def aesWordXorResidual (r : Fin 32) : Affine 128 :=
  [.linear 1 ⟨r.val,by omega⟩,
   .linear 1 ⟨32+r.val,by omega⟩,
   .linear (-1) ⟨64+r.val,by omega⟩,
   .linear (-2) ⟨96+r.val,by omega⟩]

def aesWordXorResiduals : List (Affine 128) :=
  (List.finRange 32).map aesWordXorResidual

/-- This local four-wire certificate is independent of the number of composed rows. -/
theorem xor_two_local_coefficients :
    (xorOutputQubo 2).constant = 0 ∧
    (∀ i : Fin 4, (xorOutputQubo 2).linear i = if i.val < 3 then 1 else 4) ∧
    (∀ i j : Fin 4, (xorOutputQubo 2).pair i j =
      if i.val < j.val then
        2 * ((if i.val = 0 then -1 else if i.val < 3 then 1 else -2) *
          (if j.val = 0 then -1 else if j.val < 3 then 1 else -2)) else 0) := by
  simp only [Fin.forall_fin_succ]
  decide +kernel

theorem xor_two_local_square (x : Assignment 4) :
    (xorOutputQubo 2).eval x =
      (bit (x 1)+bit (x 2)-bit (x 0)-2*bit (x 3)) *
      (bit (x 1)+bit (x 2)-bit (x 0)-2*bit (x 3)) := by
  have h (a b c d : Bool) :
      (xorOutputQubo 2).eval ![a,b,c,d] =
        (bit b+bit c-bit a-2*bit d)*(bit b+bit c-bit a-2*bit d) := by
    cases a <;> cases b <;> cases c <;> cases d <;> decide +kernel
  have hx : x = ![x 0,x 1,x 2,x 3] := by
    funext i
    rcases i with ⟨v,hv⟩
    have h : v = 0 ∨ v = 1 ∨ v = 2 ∨ v = 3 := by omega
    rcases h with h | h | h | h <;> subst v <;> rfl
  simpa only [← hx] using h (x 0) (x 1) (x 2) (x 3)

theorem aes_word_xor_residual_eval (z : Assignment 128) :
    aesWordXorQubo.eval z = (compiledAffineSquares aesWordXorResiduals).eval z := by
  let x : Assignment 96 := fun i => z (inputIndex 96 32 i)
  let s : Assignment 32 := fun i => z (auxIndex 96 32 i)
  have ha := qubo_block_qubo_eval (quboRowWires aesWordXorRowInput)
    (fun _ => xorOutputQubo 2) x s
  change aesWordXorQubo.eval (joinAssignment x s) = _ at ha
  have hz : joinAssignment x s = z := join_assignment_split 96 32 z
  rw [hz] at ha
  rw [ha, compiled_affine_squares_eval]
  unfold aesWordXorResiduals
  rw [List.map_map]
  apply congrArg (fun xs : List Int => xs.sum)
  apply List.map_congr_left
  intro row _
  change (xorOutputQubo 2).eval
    (joinAssignment (fun i : Fin 3 => x (quboRowWires aesWordXorRowInput row i))
      (quboBlockAuxSlice (a:=1) s row)) = _
  apply (xor_two_local_square _).trans
  have hw0 : quboRowWires aesWordXorRowInput row 0 = ⟨64+row.val,by omega⟩ := rfl
  have hw1 : quboRowWires aesWordXorRowInput row 1 = ⟨row.val,by omega⟩ := rfl
  have hw2 : quboRowWires aesWordXorRowInput row 2 = ⟨32+row.val,by omega⟩ := rfl
  simp [aesWordXorResidual, affineEval, linearTermEval, x, s,
    joinAssignment, hw0, hw1, hw2, quboBlockAuxSlice,
    quboBlockAuxIndex, inputIndex, auxIndex, Int.sub_eq_add_neg,
    Int.add_assoc, Int.neg_mul]

/-- Equality of Boolean energies determines every retained polynomial coefficient. -/
theorem quadratic_eval_coefficient_transport {n : Nat} (q p : Quadratic n)
    (he : ∀ z, q.eval z = p.eval z) :
    q.constant = p.constant ∧ (∀ i, q.linear i = p.linear i) ∧
    (∀ i j, i.val < j.val → q.pair i j = p.pair i j) := by
  have hc := he (coefficientZeroAssignment n)
  rw [quadratic_coefficient_zero_eval, quadratic_coefficient_zero_eval] at hc
  have hl (i : Fin n) : q.linear i = p.linear i := by
    have h := he (coefficientOneAssignment i)
    rw [quadratic_coefficient_one_eval, quadratic_coefficient_one_eval, hc] at h
    omega
  refine ⟨hc,hl,?_⟩
  intro i j hij
  have h := he (coefficientTwoAssignment i j)
  rw [quadratic_coefficient_two_eval _ _ _ hij,
    quadratic_coefficient_two_eval _ _ _ hij,hc,hl i,hl j] at h
  omega

/-- The ordinary compiler stores no coefficients below the strict upper triangle. -/
theorem terms_compile_pair_outside_upper {n : Nat} (ts : List (QTerm n))
    (i j : Fin n) (hij : ¬ i.val < j.val) :
    (termsCompile ts).pair i j = 0 := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    change (termCompile t).pair i j + (termsCompile ts).pair i j = 0
    rw [ih]
    cases t with
    | constant v => rfl
    | linear v k => rfl
    | product v k l =>
      simp only [termCompile]
      split
      · rfl
      · split
        · next h =>
          simp only [quadPair]
          split
          · next e => rcases e with ⟨rfl,rfl⟩; exact False.elim (hij h)
          · rfl
        · next h =>
          simp only [quadPair]
          split
          · next e =>
            rcases e with ⟨rfl,rfl⟩
            have he : j ≠ i := by assumption
            have hn : j.val ≠ i.val := fun e => he (Fin.ext e)
            omega
          · rfl

def aesWordXorResidualWeight (i : Fin 128) : Int :=
  if i.val < 64 then 1 else if i.val < 96 then -1 else -2

theorem aes_word_xor_residual_wire_coefficient (r : Fin 32) (i : Fin 128) :
    affineWireCoefficient (aesWordXorResidual r) i =
      if r.val = i.val % 32 then aesWordXorResidualWeight i else 0 := by
  have hr := r.isLt
  have hi := i.isLt
  simp only [aesWordXorResidual, affineWireCoefficient, List.map_cons,
    List.map_nil, List.sum_cons, List.sum_nil, linearWireCoefficient, Fin.ext_iff,
    aesWordXorResidualWeight]
  split_ifs <;> omega

theorem aes_word_xor_residuals_no_constant :
    ∀ a ∈ aesWordXorResiduals, affineScalarConstant a = 0 := by
  intro a ha
  obtain ⟨r,_,rfl⟩ := List.mem_map.mp ha
  rfl

theorem fin_range_map_sumFn {n : Nat} (f : Fin n → Int) :
    ((List.finRange n).map f).sum = sumFn n f := by
  change ((List.ofFn (fun i : Fin n => i)).map f).sum = _
  rw [List.map_ofFn]
  rfl

theorem aes_word_xor_residual_linear_sum (i : Fin 128) :
    (compiledAffineSquares aesWordXorResiduals).linear i =
      aesWordXorResidualWeight i * aesWordXorResidualWeight i := by
  rw [compiled_affine_squares_linear _ aes_word_xor_residuals_no_constant]
  simp only [aesWordXorResiduals,List.map_map]
  rw [fin_range_map_sumFn]
  simp only [Function.comp_def,aes_word_xor_residual_wire_coefficient]
  let ri : Fin 32 := ⟨i.val%32,Nat.mod_lt _ (by decide)⟩
  have hw (r : Fin 32) :
      (if r.val = i.val%32 then aesWordXorResidualWeight i else 0) *
      (if r.val = i.val%32 then aesWordXorResidualWeight i else 0) =
      if r = ri then aesWordXorResidualWeight i * aesWordXorResidualWeight i else 0 := by
    have hr : r.val = i.val%32 ↔ r = ri := by
      constructor
      · intro h; apply Fin.ext; exact h
      · intro h; exact congrArg Fin.val h
    simp only [hr]
    split <;> simp
  rw [sumFn_congr _ _ _ hw,sumFn_single]

theorem aes_word_xor_residual_pair_sum (i j : Fin 128) (hij : i.val < j.val) :
    (compiledAffineSquares aesWordXorResiduals).pair i j =
      if i.val%32 = j.val%32 then
        2 * (aesWordXorResidualWeight i * aesWordXorResidualWeight j) else 0 := by
  rw [compiled_affine_squares_pair _ aes_word_xor_residuals_no_constant _ _ hij]
  simp only [aesWordXorResiduals,List.map_map]
  rw [fin_range_map_sumFn]
  simp only [Function.comp_def,aes_word_xor_residual_wire_coefficient]
  let ri : Fin 32 := ⟨i.val%32,Nat.mod_lt _ (by decide)⟩
  have hw (r : Fin 32) :
      (if r.val = i.val%32 then aesWordXorResidualWeight i else 0) *
      (if r.val = j.val%32 then aesWordXorResidualWeight j else 0) =
      if r = ri then
        (if i.val%32 = j.val%32 then
          aesWordXorResidualWeight i * aesWordXorResidualWeight j else 0) else 0 := by
    have hr : r.val = i.val%32 ↔ r = ri := by
      constructor
      · intro h; apply Fin.ext; exact h
      · intro h; exact congrArg Fin.val h
    by_cases h : r=ri
    · subst r; simp [ri]
    · have hn : r.val ≠ i.val%32 := fun e => h (hr.mp e)
      simp [h,hn]
  rw [sumFn_congr _ _ _ hw,sumFn_single]
  split <;> simp

/-- The actual 32 disjoint XOR rows have three unit diagonals and one carry diagonal. -/
theorem aes_word_xor_linear_coefficient_layout :
    ∀ i : Fin 128, aesWordXorQubo.linear i = if i.val < 96 then 1 else 4 := by
  intro i
  rw [(quadratic_eval_coefficient_transport _ _ aes_word_xor_residual_eval).2.1 i,
    aes_word_xor_residual_linear_sum]
  unfold aesWordXorResidualWeight
  split_ifs <;> omega

/-- All global pair coefficients, including the zero entries between distinct rows. -/
theorem aes_word_xor_pair_coefficient_layout :
    ∀ i j : Fin 128, aesWordXorQubo.pair i j =
      if i.val < j.val ∧ i.val % 32 = j.val % 32 then
        2 * ((if i.val < 64 then 1 else if i.val < 96 then -1 else -2) *
          (if j.val < 64 then 1 else if j.val < 96 then -1 else -2)) else 0 := by
  intro i j
  by_cases hij : i.val < j.val
  · rw [(quadratic_eval_coefficient_transport _ _ aes_word_xor_residual_eval).2.2 i j hij,
      aes_word_xor_residual_pair_sum _ _ hij]
    simp only [hij,true_and,aesWordXorResidualWeight]
  · have hn := terms_compile_pair_outside_upper
      (quboBlockTerms (quboRowWires aesWordXorRowInput)
        (fun _ : Fin 32 => xorOutputQubo 2)) i j hij
    change aesWordXorQubo.pair i j = 0 at hn
    simp only [hij,false_and,↓reduceIte,hn]

/-- Sharp bounds for the actual composed word gadget; its row supports are disjoint. -/
theorem aes_word_xor_coefficient_bounds_attained :
    (∀ i : Fin 128, (aesWordXorQubo.linear i).natAbs ≤ 4) ∧
    (∀ i j : Fin 128, (aesWordXorQubo.pair i j).natAbs ≤ 4) ∧
    aesWordXorQubo.linear 96 = 4 ∧ aesWordXorQubo.pair 0 96 = -4 := by
  constructor
  · intro i
    rw [aes_word_xor_linear_coefficient_layout]
    split <;> decide
  · constructor
    · intro i j
      rw [aes_word_xor_pair_coefficient_layout]
      split
      · next h =>
        have hi := i.isLt
        have hj := j.isLt
        rcases h with ⟨order,sameRow⟩
        split_ifs <;> first | decide | omega
      · decide
    · constructor
      · rw [aes_word_xor_linear_coefficient_layout]; rfl
      · rw [aes_word_xor_pair_coefficient_layout]; rfl

theorem aes_word_xor_constant_zero : aesWordXorQubo.constant = 0 := by
  rw [(quadratic_eval_coefficient_transport _ _ aes_word_xor_residual_eval).1]
  exact compiled_affine_squares_constant _ aes_word_xor_residuals_no_constant

/-- Twice the symmetric matrix entry, preserving half-integer conventions exactly. -/
def aesWordXorTwiceSymmetricEntry (i j : Fin 128) : Int :=
  if i = j then 2 * aesWordXorQubo.linear i
  else if i.val < j.val then aesWordXorQubo.pair i j else aesWordXorQubo.pair j i

/-- The actual AES word XOR has symmetric maxQ exactly 4, attained at auxiliary 96. -/
theorem aes_word_xor_twice_symmetric_bound_attained :
    (∀ i j : Fin 128, (aesWordXorTwiceSymmetricEntry i j).natAbs ≤ 8) ∧
    aesWordXorTwiceSymmetricEntry 96 96 = 8 := by
  have hb := aes_word_xor_coefficient_bounds_attained
  constructor
  · intro i j
    unfold aesWordXorTwiceSymmetricEntry
    split
    · next h =>
      rw [Int.natAbs_mul]
      exact Nat.mul_le_mul_left 2 (hb.1 i)
    · split
      · exact (hb.2.1 i j).trans (by decide)
      · exact (hb.2.1 j i).trans (by decide)
  · simp only [aesWordXorTwiceSymmetricEntry,↓reduceIte,hb.2.2.1]
    rfl

end CryptoQUBO
