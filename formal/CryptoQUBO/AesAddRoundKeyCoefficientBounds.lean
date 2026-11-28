module
public import CryptoQUBO.AesCipherCoefficientIncidence
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

def aesAddRoundKeyResidual (r : Fin 128) : Affine 512 :=
  [.linear 1 ⟨r.val,by omega⟩,
   .linear 1 ⟨128+r.val,by omega⟩,
   .linear (-1) ⟨256+r.val,by omega⟩,
   .linear (-2) ⟨384+r.val,by omega⟩]

def aesAddRoundKeyResiduals : List (Affine 512) :=
  (List.finRange 128).map aesAddRoundKeyResidual

theorem aes_add_round_key_residual_eval (z : Assignment 512) :
    aesAddRoundKeyQubo.eval z = (compiledAffineSquares aesAddRoundKeyResiduals).eval z := by
  let x : Assignment 384 := fun i => z (inputIndex 384 128 i)
  let s : Assignment 128 := fun i => z (auxIndex 384 128 i)
  have ha := qubo_block_qubo_eval (quboRowWires aesAddRoundKeyRowInput)
    (fun _ => xorOutputQubo 2) x s
  change aesAddRoundKeyQubo.eval (joinAssignment x s) = _ at ha
  have hz : joinAssignment x s = z := join_assignment_split 384 128 z
  rw [hz] at ha
  rw [ha, compiled_affine_squares_eval]
  unfold aesAddRoundKeyResiduals
  rw [List.map_map]
  apply congrArg (fun xs : List Int => xs.sum)
  apply List.map_congr_left
  intro row _
  change (xorOutputQubo 2).eval
    (joinAssignment (fun i : Fin 3 => x (quboRowWires aesAddRoundKeyRowInput row i))
      (quboBlockAuxSlice (a:=1) s row)) = _
  apply (xor_two_local_square _).trans
  have hw0 : quboRowWires aesAddRoundKeyRowInput row 0 = ⟨256+row.val,by omega⟩ := rfl
  have hw1 : quboRowWires aesAddRoundKeyRowInput row 1 = ⟨row.val,by omega⟩ := rfl
  have hw2 : quboRowWires aesAddRoundKeyRowInput row 2 = ⟨128+row.val,by omega⟩ := rfl
  simp [aesAddRoundKeyResidual, affineEval, linearTermEval, x, s,
    joinAssignment, hw0, hw1, hw2, quboBlockAuxSlice,
    quboBlockAuxIndex, inputIndex, auxIndex, Int.sub_eq_add_neg,
    Int.add_assoc, Int.neg_mul]

def aesAddRoundKeyResidualWeight (i : Fin 512) : Int :=
  if i.val < 256 then 1 else if i.val < 384 then -1 else -2

theorem aes_add_round_key_residual_wire_coefficient (r : Fin 128) (i : Fin 512) :
    affineWireCoefficient (aesAddRoundKeyResidual r) i =
      if r.val = i.val % 128 then aesAddRoundKeyResidualWeight i else 0 := by
  have hr := r.isLt
  have hi := i.isLt
  simp only [aesAddRoundKeyResidual, affineWireCoefficient, List.map_cons,
    List.map_nil, List.sum_cons, List.sum_nil, linearWireCoefficient, Fin.ext_iff,
    aesAddRoundKeyResidualWeight]
  split_ifs <;> omega

theorem aes_add_round_key_residuals_no_constant :
    ∀ a ∈ aesAddRoundKeyResiduals, affineScalarConstant a = 0 := by
  intro a ha
  obtain ⟨r,_,rfl⟩ := List.mem_map.mp ha
  rfl

theorem aes_add_round_key_residual_linear_sum (i : Fin 512) :
    (compiledAffineSquares aesAddRoundKeyResiduals).linear i =
      aesAddRoundKeyResidualWeight i * aesAddRoundKeyResidualWeight i := by
  rw [compiled_affine_squares_linear _ aes_add_round_key_residuals_no_constant]
  simp only [aesAddRoundKeyResiduals,List.map_map]
  rw [fin_range_map_sumFn]
  simp only [Function.comp_def,aes_add_round_key_residual_wire_coefficient]
  let ri : Fin 128 := ⟨i.val%128,Nat.mod_lt _ (by decide)⟩
  have hw (r : Fin 128) :
      (if r.val = i.val%128 then aesAddRoundKeyResidualWeight i else 0) *
      (if r.val = i.val%128 then aesAddRoundKeyResidualWeight i else 0) =
      if r = ri then aesAddRoundKeyResidualWeight i * aesAddRoundKeyResidualWeight i else 0 := by
    have hr : r.val = i.val%128 ↔ r = ri := by
      constructor
      · intro h; apply Fin.ext; exact h
      · intro h; exact congrArg Fin.val h
    simp only [hr]
    split <;> simp
  rw [sumFn_congr _ _ _ hw,sumFn_single]

theorem aes_add_round_key_residual_pair_sum (i j : Fin 512) (hij : i.val < j.val) :
    (compiledAffineSquares aesAddRoundKeyResiduals).pair i j =
      if i.val%128 = j.val%128 then
        2 * (aesAddRoundKeyResidualWeight i * aesAddRoundKeyResidualWeight j) else 0 := by
  rw [compiled_affine_squares_pair _ aes_add_round_key_residuals_no_constant _ _ hij]
  simp only [aesAddRoundKeyResiduals,List.map_map]
  rw [fin_range_map_sumFn]
  simp only [Function.comp_def,aes_add_round_key_residual_wire_coefficient]
  let ri : Fin 128 := ⟨i.val%128,Nat.mod_lt _ (by decide)⟩
  have hw (r : Fin 128) :
      (if r.val = i.val%128 then aesAddRoundKeyResidualWeight i else 0) *
      (if r.val = j.val%128 then aesAddRoundKeyResidualWeight j else 0) =
      if r = ri then
        (if i.val%128 = j.val%128 then
          aesAddRoundKeyResidualWeight i * aesAddRoundKeyResidualWeight j else 0) else 0 := by
    have hr : r.val = i.val%128 ↔ r = ri := by
      constructor
      · intro h; apply Fin.ext; exact h
      · intro h; exact congrArg Fin.val h
    by_cases h : r=ri
    · subst r; simp [ri]
    · have hn : r.val ≠ i.val%128 := fun e => h (hr.mp e)
      simp [h,hn]
  rw [sumFn_congr _ _ _ hw,sumFn_single]
  split <;> simp

/-- The actual 128 disjoint XOR rows have three unit diagonals and one carry diagonal. -/
theorem aes_add_round_key_linear_coefficient_layout :
    ∀ i : Fin 512, aesAddRoundKeyQubo.linear i = if i.val < 384 then 1 else 4 := by
  intro i
  rw [(quadratic_eval_coefficient_transport _ _ aes_add_round_key_residual_eval).2.1 i,
    aes_add_round_key_residual_linear_sum]
  unfold aesAddRoundKeyResidualWeight
  split_ifs <;> omega

/-- All global pair coefficients, including the zero entries between distinct rows. -/
theorem aes_add_round_key_pair_coefficient_layout :
    ∀ i j : Fin 512, aesAddRoundKeyQubo.pair i j =
      if i.val < j.val ∧ i.val % 128 = j.val % 128 then
        2 * ((if i.val < 256 then 1 else if i.val < 384 then -1 else -2) *
          (if j.val < 256 then 1 else if j.val < 384 then -1 else -2)) else 0 := by
  intro i j
  by_cases hij : i.val < j.val
  · rw [(quadratic_eval_coefficient_transport _ _ aes_add_round_key_residual_eval).2.2 i j hij,
      aes_add_round_key_residual_pair_sum _ _ hij]
    simp only [hij,true_and,aesAddRoundKeyResidualWeight]
  · have hn := terms_compile_pair_outside_upper
      (quboBlockTerms (quboRowWires aesAddRoundKeyRowInput)
        (fun _ : Fin 128 => xorOutputQubo 2)) i j hij
    change aesAddRoundKeyQubo.pair i j = 0 at hn
    simp only [hij,false_and,↓reduceIte,hn]

/-- All three logical registers have unit diagonal; private carries have diagonal4. -/
theorem aes_add_round_key_logical_diagonal (i : Fin 384) :
    aesAddRoundKeyQubo.linear (inputIndex 384 128 i)=1 := by
  rw [aes_add_round_key_linear_coefficient_layout]
  have h : (inputIndex 384 128 i).val<384 := i.isLt
  simp only [h,↓reduceIte]

/-- Different bits within a logical register have no interaction. -/
theorem aes_add_round_key_same_register_pair_zero (i j : Fin 384)
    (hij : i.val<j.val) (hblock : i.val/128=j.val/128) :
    aesAddRoundKeyQubo.pair (inputIndex 384 128 i) (inputIndex 384 128 j)=0 := by
  have hmod : i.val%128≠j.val%128 := by omega
  rw [aes_add_round_key_pair_coefficient_layout]
  simp only [inputIndex,hmod,and_false,↓reduceIte]

/-- The complete128-row mathematical AddRoundKey gadget has coefficient bounds4/4. -/
theorem aes_add_round_key_coefficient_bounds :
    (∀ i, (aesAddRoundKeyQubo.linear i).natAbs≤4) ∧
    (∀ i j, (aesAddRoundKeyQubo.pair i j).natAbs≤4) := by
  constructor
  · intro i
    rw [aes_add_round_key_linear_coefficient_layout]
    split_ifs <;> decide
  · intro i j
    rw [aes_add_round_key_pair_coefficient_layout]
    split
    · next h =>
      have hi:=i.isLt
      have hj:=j.isLt
      rcases h with ⟨order,sameRow⟩
      split_ifs <;> first | decide | omega
    · decide

attribute [local irreducible] aesAddRoundKeyQubo aesSboxLayerQubo aesMixLayerQubo aesMixInverseColumnQubo
attribute [local irreducible] quboSharedPair quboLiftQubo pullbackPrimaryQubo
attribute [local irreducible] aesSourceInverseNormalRoundLogicalQubo aesSourceInverseLastRoundLogicalQubo
attribute [local irreducible] aesSourceInverseRoundSubLift aesSourceInverseRoundMixLift aesSourceInverseRoundAddLift
attribute [local irreducible] aesSourceInverseLastRoundSubLift aesSourceInverseLastRoundAddLift


theorem lifted_primary_linear_transport {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (i : Fin k) (hinj : Function.Injective w) :
    (quboLiftQubo w q).linear (inputIndex n a (w i))=q.linear (inputIndex k a i) := by
  rw [qubo_lift_eq_primary_pullback]
  exact pullback_primary_linear_at_injective n k a w hinj q i

theorem lifted_primary_linear_outside {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (i : Fin n) (hi : ¬∃ x, w x=i) :
    (quboLiftQubo w q).linear (inputIndex n a i)=0 := by
  rw [qubo_lift_eq_primary_pullback]
  exact pullback_primary_linear_outside_image n k a w q i hi

theorem lifted_primary_pair_transport {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (i j : Fin k) (hinj : Function.Injective w)
    (hij : (w i).val<(w j).val) :
    (quboLiftQubo w q).pair (inputIndex n a (w i)) (inputIndex n a (w j))=
      quadraticCrossCoefficient q (inputIndex k a i) (inputIndex k a j) := by
  rw [qubo_lift_eq_primary_pullback]
  exact pullback_primary_pair_at_injective n k a w hinj q i j hij

theorem lifted_primary_pair_outside {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (i j : Fin n) (hij : i.val<j.val) (hi : ¬∃ x, w x=i) :
    (quboLiftQubo w q).pair (inputIndex n a i) (inputIndex n a j)=0 := by
  rw [qubo_lift_eq_primary_pullback]
  exact pullback_primary_pair_outside_left n k a w q i j hij hi


theorem lifted_primary_linear_at_target {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (x : Fin k) (u : Fin n) (hinj : Function.Injective w) (hu : w x=u) :
    (quboLiftQubo w q).linear (inputIndex n a u)=q.linear (inputIndex k a x) := by
  subst u
  exact lifted_primary_linear_transport w q x hinj

theorem lifted_primary_pair_at_target {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) (x y : Fin k) (u v : Fin n) (hinj : Function.Injective w)
    (hu : w x=u) (hv : w y=v) (huv : u.val<v.val) :
    (quboLiftQubo w q).pair (inputIndex n a u) (inputIndex n a v)=
      quadraticCrossCoefficient q (inputIndex k a x) (inputIndex k a y) := by
  subst u v
  exact lifted_primary_pair_transport w q x y hinj huv

theorem shared_primary_linear_value {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (u : Fin n) (x y : Int)
    (hp : p.linear (inputIndex n a u)=x) (hq : q.linear (inputIndex n b u)=y) :
    (quboSharedPair p q).linear (inputIndex n (a+b) u)=x+y :=
  (shared_pair_logical_linear p q u).trans (congrArg₂ (·+·) hp hq)

theorem shared_primary_pair_value {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (u v : Fin n) (x y : Int) (huv : u.val<v.val)
    (hp : p.pair (inputIndex n a u) (inputIndex n a v)=x)
    (hq : q.pair (inputIndex n b u) (inputIndex n b v)=y) :
    (quboSharedPair p q).pair (inputIndex n (a+b) u) (inputIndex n (a+b) v)=x+y :=
  (shared_pair_logical_pair p q u v huv).trans (congrArg₂ (·+·) hp hq)

/-- ShiftRows is a permutation, so inverse-round AddRoundKey wires stay injective. -/
theorem aes_shift_rows_bit_index_injective : Function.Injective aesShiftRowsBitIndex := by
  intro i j h
  have hv:=congrArg Fin.val h
  simp only [aesShiftRowsBitIndex,aesRectBitIndex,aesShiftColumnIndex,aesRectColumn,aesRectRow,aesRectBit] at hv
  have hi:=i.isLt
  have hj:=j.isLt
  apply Fin.ext
  omega

theorem aes_source_inverse_round_sub_outside_key_output (u : Fin 384) (hu : 128≤u.val) :
    ¬∃ x, aesSourceInverseRoundSubWires x=⟨u.val,by have _h:=u.isLt; omega⟩ := by
  rintro ⟨x,hx⟩
  have hv:=congrArg Fin.val hx
  have hxlt:=x.isLt
  have hult:=u.isLt
  simp only [aesSourceInverseRoundSubWires,aesRoundStateIndex] at hv
  split_ifs at hv <;> simp only at hv <;> omega

theorem aes_source_inverse_round_mix_outside_key_output (u : Fin 384) (hu : 128≤u.val) :
    ¬∃ x, aesSourceInverseRoundMixWires x=⟨u.val,by have _h:=u.isLt; omega⟩ := by
  rintro ⟨x,hx⟩
  have hv:=congrArg Fin.val hx
  have hxlt:=x.isLt
  have hult:=u.isLt
  simp only [aesSourceInverseRoundMixWires,aesRoundStateIndex] at hv
  split_ifs at hv <;> simp only at hv <;> omega

theorem aes_source_inverse_round_add_wires_injective : Function.Injective aesSourceInverseRoundAddWires := by
  intro i j h
  have hv:=congrArg Fin.val h
  have hi:=i.isLt
  have hj:=j.isLt
  simp only [aesSourceInverseRoundAddWires,aesRoundStateIndex] at hv
  split_ifs at hv <;> simp only at hv <;> apply Fin.ext <;> omega

theorem aes_source_inverse_round_add_key_output_preimage (u : Fin 384) (hu : 128≤u.val) :
    aesSourceInverseRoundAddWires ⟨if u.val<256 then u.val else u.val-256,by have _h:=u.isLt; split_ifs <;> omega⟩=
      ⟨u.val,by have _h:=u.isLt; omega⟩ := by
  have hult:=u.isLt
  by_cases h256 : u.val<256
  · apply Fin.ext
    simp only [aesSourceInverseRoundAddWires,Fin.val_mk,h256,↓reduceIte,aesRoundStateIndex]
    split_ifs <;> (simp only; omega)
  · apply Fin.ext
    simp only [aesSourceInverseRoundAddWires,Fin.val_mk,h256,↓reduceIte,aesRoundStateIndex]
    split_ifs <;> (simp only; omega)

theorem aes_source_inverse_normal_round_abstract_key_output_diagonal {byteAux : Nat} (u : Fin 384) (hu : 128≤u.val)
    (qs : Quadratic (256+byteAux*16)) (qm : Quadratic (256+512)) (qa : Quadratic (384+128)) (ha : ∀ x : Fin 384, qa.linear (inputIndex 384 128 x)=1) :
    (quboSharedPair (n:=640) (a:=byteAux*16+512) (b:=128) (quboSharedPair (n:=640) (a:=byteAux*16) (b:=512) (quboLiftQubo aesSourceInverseRoundSubWires qs) (quboLiftQubo aesSourceInverseRoundMixWires qm)) (quboLiftQubo aesSourceInverseRoundAddWires qa)).linear (inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩)=1 := by
  let U : Fin 640 := ⟨u.val,by have h:=u.isLt; omega⟩
  let x : Fin 384 := ⟨if u.val<256 then u.val else u.val-256,by have h:=u.isLt; split_ifs <;> omega⟩
  have hx : aesSourceInverseRoundAddWires x=U := aes_source_inverse_round_add_key_output_preimage u hu
  have hs := lifted_primary_linear_outside aesSourceInverseRoundSubWires qs U (aes_source_inverse_round_sub_outside_key_output u hu)
  have hm := lifted_primary_linear_outside aesSourceInverseRoundMixWires qm U (aes_source_inverse_round_mix_outside_key_output u hu)
  have ha' := (lifted_primary_linear_at_target aesSourceInverseRoundAddWires qa x U aes_source_inverse_round_add_wires_injective hx).trans (ha x)
  have hsm := shared_primary_linear_value _ _ U 0 0 hs hm
  have hsm' : (quboSharedPair (quboLiftQubo aesSourceInverseRoundSubWires qs) (quboLiftQubo aesSourceInverseRoundMixWires qm)).linear (inputIndex 640 (byteAux*16+512) U)=0 := hsm
  exact shared_primary_linear_value _ _ U 0 1 hsm' ha'

theorem aes_source_inverse_normal_round_logical_key_output_diagonal {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u : Fin 384) (hu : 128≤u.val) :
    (aesSourceInverseNormalRoundLogicalQubo byte).linear (inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩)=1 := by
  unfold aesSourceInverseNormalRoundLogicalQubo aesSourceInverseRoundSubLift aesSourceInverseRoundMixLift aesSourceInverseRoundAddLift
  exact aes_source_inverse_normal_round_abstract_key_output_diagonal u hu (aesSboxLayerQubo (a:=byteAux) byte.qubo) (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo) aesAddRoundKeyQubo aes_add_round_key_logical_diagonal

theorem aes_source_inverse_normal_round_abstract_key_output_same_register_pair_zero {byteAux : Nat} (u v : Fin 384) (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val)
    (qs : Quadratic (256+byteAux*16)) (qm : Quadratic (256+512)) (qa : Quadratic (384+128)) (ha : ∀ x y : Fin 384, x.val<y.val → x.val/128=y.val/128 → qa.pair (inputIndex 384 128 x) (inputIndex 384 128 y)=0) :
    (quboSharedPair (n:=640) (a:=byteAux*16+512) (b:=128) (quboSharedPair (n:=640) (a:=byteAux*16) (b:=512) (quboLiftQubo aesSourceInverseRoundSubWires qs) (quboLiftQubo aesSourceInverseRoundMixWires qm)) (quboLiftQubo aesSourceInverseRoundAddWires qa)).pair (inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩)
      (inputIndex 640 ((byteAux*16+512)+128) ⟨v.val,by have _h:=v.isLt; omega⟩)=0 := by
  let U : Fin 640 := ⟨u.val,by have h:=u.isLt; omega⟩
  let x : Fin 384 := ⟨if u.val<256 then u.val else u.val-256,by have h:=u.isLt; split_ifs <;> omega⟩
  have hx : aesSourceInverseRoundAddWires x=U := aes_source_inverse_round_add_key_output_preimage u hu
  let V : Fin 640 := ⟨v.val,by have h:=v.isLt; omega⟩
  let y : Fin 384 := ⟨if v.val<256 then v.val else v.val-256,by have h:=v.isLt; split_ifs <;> omega⟩
  have hy : aesSourceInverseRoundAddWires y=V := aes_source_inverse_round_add_key_output_preimage v (by omega)
  have hs := lifted_primary_pair_outside aesSourceInverseRoundSubWires qs U V huv (aes_source_inverse_round_sub_outside_key_output u hu)
  have hm := lifted_primary_pair_outside aesSourceInverseRoundMixWires qm U V huv (aes_source_inverse_round_mix_outside_key_output u hu)
  have hxy : x.val<y.val := by dsimp only [x,y]; split_ifs <;> omega
  have hxyblock : x.val/128=y.val/128 := by dsimp only [x,y]; split_ifs <;> omega
  have hcross : quadraticCrossCoefficient qa (inputIndex 384 128 x) (inputIndex 384 128 y)=0 := by
    simp only [quadraticCrossCoefficient,inputIndex,hxy,↓reduceIte]
    exact ha x y hxy hxyblock
  have ha' := (lifted_primary_pair_at_target aesSourceInverseRoundAddWires qa x y U V aes_source_inverse_round_add_wires_injective hx hy huv).trans hcross
  have hsm := shared_primary_pair_value _ _ U V 0 0 huv hs hm
  have hsm' : (quboSharedPair (quboLiftQubo aesSourceInverseRoundSubWires qs) (quboLiftQubo aesSourceInverseRoundMixWires qm)).pair (inputIndex 640 (byteAux*16+512) U) (inputIndex 640 (byteAux*16+512) V)=0 := hsm
  exact shared_primary_pair_value _ _ U V 0 0 huv hsm' ha'

theorem aes_source_inverse_normal_round_logical_key_output_same_register_pair_zero {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u v : Fin 384)
    (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesSourceInverseNormalRoundLogicalQubo byte).pair (inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩)
      (inputIndex 640 ((byteAux*16+512)+128) ⟨v.val,by have _h:=v.isLt; omega⟩)=0 := by
  unfold aesSourceInverseNormalRoundLogicalQubo aesSourceInverseRoundSubLift aesSourceInverseRoundMixLift aesSourceInverseRoundAddLift
  exact aes_source_inverse_normal_round_abstract_key_output_same_register_pair_zero u v hu hblock huv (aesSboxLayerQubo (a:=byteAux) byte.qubo) (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo) aesAddRoundKeyQubo aes_add_round_key_same_register_pair_zero

theorem aes_source_inverse_normal_round_key_output_diagonal {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u : Fin 384) (hu : 128≤u.val) :
    (aesSourceInverseNormalRoundQubo byte).linear (inputIndex 384 (256+((byteAux*16+512)+128)) u)=1 := by
  let U : Fin (640+((byteAux*16+512)+128)) := inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 256 ((byteAux*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte)).2.1 U
  have he : reassociatePrimaryWires 384 256 ((byteAux*16+512)+128) U=inputIndex 384 (256+((byteAux*16+512)+128)) u := by
    apply Fin.ext; rfl
  rw [he] at h
  change (aesSourceInverseNormalRoundQubo byte).linear _=_ at h
  rw [h]
  exact aes_source_inverse_normal_round_logical_key_output_diagonal byte u hu

theorem aes_source_inverse_normal_round_key_output_same_register_pair_zero {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u v : Fin 384)
    (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesSourceInverseNormalRoundQubo byte).pair (inputIndex 384 (256+((byteAux*16+512)+128)) u)
      (inputIndex 384 (256+((byteAux*16+512)+128)) v)=0 := by
  let U : Fin (640+((byteAux*16+512)+128)) := inputIndex 640 ((byteAux*16+512)+128) ⟨u.val,by have _h:=u.isLt; omega⟩
  let V : Fin (640+((byteAux*16+512)+128)) := inputIndex 640 ((byteAux*16+512)+128) ⟨v.val,by have _h:=v.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 256 ((byteAux*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte)).2.2 U V huv
  have he : reassociatePrimaryWires 384 256 ((byteAux*16+512)+128) U=inputIndex 384 (256+((byteAux*16+512)+128)) u := by
    apply Fin.ext; rfl
  have hf : reassociatePrimaryWires 384 256 ((byteAux*16+512)+128) V=inputIndex 384 (256+((byteAux*16+512)+128)) v := by
    apply Fin.ext; rfl
  rw [he,hf] at h
  change (aesSourceInverseNormalRoundQubo byte).pair _ _=_ at h
  rw [h]
  exact aes_source_inverse_normal_round_logical_key_output_same_register_pair_zero byte u v hu hblock huv

theorem aes_source_inverse_last_round_sub_outside_key_output (u : Fin 384) (hu : 128≤u.val) :
    ¬∃ x, aesSourceInverseLastRoundSubWires x=⟨u.val,by have _h:=u.isLt; omega⟩ := by
  rintro ⟨x,hx⟩
  have hv:=congrArg Fin.val hx
  have hxlt:=x.isLt
  have hult:=u.isLt
  simp only [aesSourceInverseLastRoundSubWires] at hv
  split_ifs at hv <;> simp only at hv <;> omega

theorem aes_source_inverse_last_round_add_wires_injective : Function.Injective aesSourceInverseLastRoundAddWires := by
  intro i j h
  have hv:=congrArg Fin.val h
  have hi:=i.isLt
  have hj:=j.isLt
  simp only [aesSourceInverseLastRoundAddWires] at hv
  split_ifs at hv <;> simp only at hv <;> try (apply Fin.ext; omega)
  · have he : aesShiftRowsBitIndex ⟨i.val-256,by omega⟩=
        aesShiftRowsBitIndex ⟨j.val-256,by omega⟩ := Fin.ext (by omega)
    have he' := congrArg Fin.val (aes_shift_rows_bit_index_injective he)
    change i.val-256=j.val-256 at he'
    apply Fin.ext
    omega

theorem aes_source_inverse_last_round_add_key_output_preimage (u : Fin 384) (hu : 128≤u.val) :
    aesSourceInverseLastRoundAddWires ⟨if u.val<256 then u.val else u.val-256,by have _h:=u.isLt; split_ifs <;> omega⟩=
      ⟨u.val,by have _h:=u.isLt; omega⟩ := by
  have hult:=u.isLt
  by_cases h256 : u.val<256
  · apply Fin.ext
    simp only [aesSourceInverseLastRoundAddWires,h256,↓reduceIte]
    split_ifs <;> (simp only <;> omega)
  · apply Fin.ext
    simp only [aesSourceInverseLastRoundAddWires,h256,↓reduceIte]
    split_ifs <;> (simp only; omega)

theorem aes_source_inverse_last_round_abstract_key_output_diagonal {byteAux : Nat} (u : Fin 384) (hu : 128≤u.val)
    (qs : Quadratic (256+byteAux*16)) (qa : Quadratic (384+128)) (ha : ∀ x : Fin 384, qa.linear (inputIndex 384 128 x)=1) :
    (quboSharedPair (n:=512) (a:=byteAux*16) (b:=128) (quboLiftQubo aesSourceInverseLastRoundSubWires qs) (quboLiftQubo aesSourceInverseLastRoundAddWires qa)).linear (inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩)=1 := by
  let U : Fin 512 := ⟨u.val,by have h:=u.isLt; omega⟩
  let x : Fin 384 := ⟨if u.val<256 then u.val else u.val-256,by have h:=u.isLt; split_ifs <;> omega⟩
  have hx : aesSourceInverseLastRoundAddWires x=U := aes_source_inverse_last_round_add_key_output_preimage u hu
  have hs := lifted_primary_linear_outside aesSourceInverseLastRoundSubWires qs U (aes_source_inverse_last_round_sub_outside_key_output u hu)
  have ha' := (lifted_primary_linear_at_target aesSourceInverseLastRoundAddWires qa x U aes_source_inverse_last_round_add_wires_injective hx).trans (ha x)
  exact shared_primary_linear_value _ _ U 0 1 hs ha'

theorem aes_source_inverse_last_round_logical_key_output_diagonal {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u : Fin 384) (hu : 128≤u.val) :
    (aesSourceInverseLastRoundLogicalQubo byte).linear (inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩)=1 := by
  unfold aesSourceInverseLastRoundLogicalQubo aesSourceInverseLastRoundSubLift aesSourceInverseLastRoundAddLift
  exact aes_source_inverse_last_round_abstract_key_output_diagonal u hu (aesSboxLayerQubo (a:=byteAux) byte.qubo) aesAddRoundKeyQubo aes_add_round_key_logical_diagonal

theorem aes_source_inverse_last_round_abstract_key_output_same_register_pair_zero {byteAux : Nat} (u v : Fin 384) (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val)
    (qs : Quadratic (256+byteAux*16)) (qa : Quadratic (384+128)) (ha : ∀ x y : Fin 384, x.val<y.val → x.val/128=y.val/128 → qa.pair (inputIndex 384 128 x) (inputIndex 384 128 y)=0) :
    (quboSharedPair (n:=512) (a:=byteAux*16) (b:=128) (quboLiftQubo aesSourceInverseLastRoundSubWires qs) (quboLiftQubo aesSourceInverseLastRoundAddWires qa)).pair (inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩)
      (inputIndex 512 (byteAux*16+128) ⟨v.val,by have _h:=v.isLt; omega⟩)=0 := by
  let U : Fin 512 := ⟨u.val,by have h:=u.isLt; omega⟩
  let x : Fin 384 := ⟨if u.val<256 then u.val else u.val-256,by have h:=u.isLt; split_ifs <;> omega⟩
  have hx : aesSourceInverseLastRoundAddWires x=U := aes_source_inverse_last_round_add_key_output_preimage u hu
  let V : Fin 512 := ⟨v.val,by have h:=v.isLt; omega⟩
  let y : Fin 384 := ⟨if v.val<256 then v.val else v.val-256,by have h:=v.isLt; split_ifs <;> omega⟩
  have hy : aesSourceInverseLastRoundAddWires y=V := aes_source_inverse_last_round_add_key_output_preimage v (by omega)
  have hs := lifted_primary_pair_outside aesSourceInverseLastRoundSubWires qs U V huv (aes_source_inverse_last_round_sub_outside_key_output u hu)
  have hxy : x.val<y.val := by dsimp only [x,y]; split_ifs <;> omega
  have hxyblock : x.val/128=y.val/128 := by dsimp only [x,y]; split_ifs <;> omega
  have hcross : quadraticCrossCoefficient qa (inputIndex 384 128 x) (inputIndex 384 128 y)=0 := by
    simp only [quadraticCrossCoefficient,inputIndex,hxy,↓reduceIte]
    exact ha x y hxy hxyblock
  have ha' := (lifted_primary_pair_at_target aesSourceInverseLastRoundAddWires qa x y U V aes_source_inverse_last_round_add_wires_injective hx hy huv).trans hcross
  exact shared_primary_pair_value _ _ U V 0 0 huv hs ha'

theorem aes_source_inverse_last_round_logical_key_output_same_register_pair_zero {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u v : Fin 384)
    (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesSourceInverseLastRoundLogicalQubo byte).pair (inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩)
      (inputIndex 512 (byteAux*16+128) ⟨v.val,by have _h:=v.isLt; omega⟩)=0 := by
  unfold aesSourceInverseLastRoundLogicalQubo aesSourceInverseLastRoundSubLift aesSourceInverseLastRoundAddLift
  exact aes_source_inverse_last_round_abstract_key_output_same_register_pair_zero u v hu hblock huv (aesSboxLayerQubo (a:=byteAux) byte.qubo) aesAddRoundKeyQubo aes_add_round_key_same_register_pair_zero

theorem aes_source_inverse_last_round_key_output_diagonal {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u : Fin 384) (hu : 128≤u.val) :
    (aesSourceInverseLastRoundQubo byte).linear (inputIndex 384 (128+(byteAux*16+128)) u)=1 := by
  let U : Fin (512+(byteAux*16+128)) := inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 128 (byteAux*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte)).2.1 U
  have he : reassociatePrimaryWires 384 128 (byteAux*16+128) U=inputIndex 384 (128+(byteAux*16+128)) u := by
    apply Fin.ext; rfl
  rw [he] at h
  change (aesSourceInverseLastRoundQubo byte).linear _=_ at h
  rw [h]
  exact aes_source_inverse_last_round_logical_key_output_diagonal byte u hu

theorem aes_source_inverse_last_round_key_output_same_register_pair_zero {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (u v : Fin 384)
    (hu : 128≤u.val) (hblock : u.val/128=v.val/128) (huv : u.val<v.val) :
    (aesSourceInverseLastRoundQubo byte).pair (inputIndex 384 (128+(byteAux*16+128)) u)
      (inputIndex 384 (128+(byteAux*16+128)) v)=0 := by
  let U : Fin (512+(byteAux*16+128)) := inputIndex 512 (byteAux*16+128) ⟨u.val,by have _h:=u.isLt; omega⟩
  let V : Fin (512+(byteAux*16+128)) := inputIndex 512 (byteAux*16+128) ⟨v.val,by have _h:=v.isLt; omega⟩
  have h := (existential_primary_coefficient_transport 384 128 (byteAux*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte)).2.2 U V huv
  have he : reassociatePrimaryWires 384 128 (byteAux*16+128) U=inputIndex 384 (128+(byteAux*16+128)) u := by
    apply Fin.ext; rfl
  have hf : reassociatePrimaryWires 384 128 (byteAux*16+128) V=inputIndex 384 (128+(byteAux*16+128)) v := by
    apply Fin.ext; rfl
  rw [he,hf] at h
  change (aesSourceInverseLastRoundQubo byte).pair _ _=_ at h
  rw [h]
  exact aes_source_inverse_last_round_logical_key_output_same_register_pair_zero byte u v hu hblock huv

theorem aes_source_inverse_cipher_local_key_output_coefficients {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (r : Fin (aesRoundCount size+1)) :
    let c := aesSourceInverseCipherRoundLocalConstraint byte size r
    (∀ u : Fin 384, 128≤u.val → c.qubo.linear (inputIndex 384 c.auxiliaryCount u)=1) ∧
    (∀ u v : Fin 384, 128≤u.val → u.val/128=v.val/128 → u.val<v.val →
      c.qubo.pair (inputIndex 384 c.auxiliaryCount u) (inputIndex 384 c.auxiliaryCount v)=0) := by
  let P (c : CompiledConstraint 384) : Prop :=
    (∀ u : Fin 384, 128≤u.val → c.qubo.linear (inputIndex 384 c.auxiliaryCount u)=1) ∧
    (∀ u v : Fin 384, 128≤u.val → u.val/128=v.val/128 → u.val<v.val →
      c.qubo.pair (inputIndex 384 c.auxiliaryCount u) (inputIndex 384 c.auxiliaryCount v)=0)
  change P (aesSourceInverseCipherRoundLocalConstraint byte size r)
  by_cases h0 : r.val=0
  · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesInitialAddRoundKeyConstraint := by
      unfold aesSourceInverseCipherRoundLocalConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    constructor
    · intro u _
      exact aes_add_round_key_logical_diagonal u
    · intro u v _ hb huv
      exact aes_add_round_key_same_register_pair_zero u v huv hb
  · by_cases hl : r.val=aesRoundCount size
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseLastRoundConstraint byte := by
        unfold aesSourceInverseCipherRoundLocalConstraint
        rw [ite_eq_right h0,ite_eq_left hl]
      apply (congrArg P hc).mpr
      exact ⟨aes_source_inverse_last_round_key_output_diagonal byte,
        aes_source_inverse_last_round_key_output_same_register_pair_zero byte⟩
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseNormalRoundConstraint byte := by
        unfold aesSourceInverseCipherRoundLocalConstraint
        rw [ite_eq_right h0,ite_eq_right hl]
      apply (congrArg P hc).mpr
      exact ⟨aes_source_inverse_normal_round_key_output_diagonal byte,
        aes_source_inverse_normal_round_key_output_same_register_pair_zero byte⟩

end CryptoQUBO
