module
public import CryptoQUBO.OlderPackedRawVectors
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def olderPackedCoefficientLower {n m : Nat} (C : Int) : OlderPackedCoefficientSlot n m → Int
  | .inr (.inr (.inr (.inr (.inr _)))) => 0
  | _ => -C

def olderPackedCoefficientUpper {n m : Nat} (C : Int) : OlderPackedCoefficientSlot n m → Int
  | .inr (.inr (.inr (.inr (.inr _)))) => 2*C
  | _ => C

def olderPackedSplitBox {n m : Nat} (C : Int) (q : Quadratic (n+m)) : Prop :=
  ∀ s,olderPackedCoefficientLower C s≤olderPackedCoefficientValue q s ∧
    olderPackedCoefficientValue q s≤olderPackedCoefficientUpper C s

theorem older_packed_split_box_exact {n m : Nat} (C : Int) (q : Quadratic (n+m)) :
    olderPackedSplitBox C q ↔ OlderSynthesisCoefficientBox C q := by
  rw [older_synthesis_box_components]
  constructor
  · intro h
    refine ⟨?_,?_,h (.inr (.inr (.inr (.inr (.inr ())))))⟩
    · intro i
      refine Fin.addCases ?_ ?_ i
      · intro i
        exact h (.inl i)
      · intro j
        exact h (.inr (.inr (.inr (.inl j))))
    · intro i
      refine Fin.addCases ?_ ?_ i
      · intro i j
        refine Fin.addCases ?_ ?_ j
        · intro j hij
          exact h (.inr (.inl ⟨(i,j),by simpa only [Fin.lt_def,Fin.val_castAdd] using hij⟩))
        · intro j _
          exact h (.inr (.inr (.inl (j,i))))
      · intro i j
        refine Fin.addCases ?_ ?_ j
        · intro j hij
          simp only [Fin.lt_def,Fin.val_natAdd,Fin.val_castAdd] at hij
          omega
        · intro j hij
          exact h (.inr (.inr (.inr (.inr (.inl ⟨(i,j),by simpa only [Fin.lt_def,Fin.val_natAdd,Nat.add_lt_add_iff_left] using hij⟩)))))
  · rintro ⟨hl,hp,hc⟩ s
    rcases s with i|p|ji|j|p|u
    · exact hl _
    · exact hp _ _ (by simpa only [Fin.lt_def,Fin.val_castAdd] using p.2)
    · exact hp _ _ (by simp only [Fin.lt_def,Fin.val_castAdd,Fin.val_natAdd];omega)
    · exact hl _
    · exact hp _ _ (by simpa only [Fin.lt_def,Fin.val_natAdd,Nat.add_lt_add_iff_left] using p.2)
    · exact hc

def olderPackedRawLower {n m : Nat} (C : Int) : OlderPackedRawSlot n m → Int
  | .inl c => olderPackedCoefficientLower C c
  | .inr (.inl _) => 0
  | .inr (.inr (.inl _)) => 0
  | _ => -C

def olderPackedRawUpper {n m : Nat} (C : Int) : OlderPackedRawSlot n m → Int
  | .inl c => olderPackedCoefficientUpper C c
  | .inr (.inl _) => 1
  | .inr (.inr (.inl _)) => 1
  | _ => C

def olderPackedRawBounds {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int) : Prop :=
  ∀ s,olderPackedRawLower C s≤r s ∧ r s≤olderPackedRawUpper C s

def olderPackedProductBounds {n m : Nat} (C : Int) (v : OlderPackedProducts n m) : Prop :=
  (∀ p j,-C≤v.cross p j ∧ v.cross p j≤C) ∧
  (∀ x j,-C≤v.linear x j ∧ v.linear x j≤C) ∧
  (∀ x p,-C≤v.pair x p ∧ v.pair x p≤C) ∧
  (∀ x p,-C≤v.left x p ∧ v.left x p≤C) ∧
  (∀ x p,-C≤v.right x p ∧ v.right x p≤C)

theorem older_packed_raw_bounds_binary {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBounds C r) : olderPackedRawBinary r :=
  ⟨fun x j=>hr (.inr (.inl (x,j))),fun x p=>hr (.inr (.inr (.inl (x,p))))⟩

theorem older_packed_raw_bounds_q {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBounds C r) : OlderSynthesisCoefficientBox C (olderPackedRawQ r) := by
  apply (older_packed_split_box_exact C _).mp
  intro s
  rw [older_packed_raw_decoded_coefficient]
  exact hr (.inl s)

theorem older_packed_raw_bounds_products {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBounds C r) : olderPackedProductBounds C (olderPackedRawProducts r) :=
  ⟨fun p j=>hr (.inr (.inr (.inr (.inl (p,j))))),
   fun x j=>hr (.inr (.inr (.inr (.inr (.inl (x,j)))))),
   fun x p=>hr (.inr (.inr (.inr (.inr (.inr (.inl (x,p))))))),
   fun x p=>hr (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),0)))))))),
   fun x p=>hr (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),1))))))))⟩

theorem older_packed_raw_bounds_value {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawBounds C (olderPackedRawValue q g v) ↔
      OlderSynthesisCoefficientBox C q ∧ olderPackedProductBounds C v := by
  constructor
  · intro hr
    refine ⟨(older_packed_split_box_exact C q).mp (fun s=>hr (.inl s)),?_,?_,?_,?_,?_⟩
    · intro p j;exact hr (.inr (.inr (.inr (.inl (p,j)))))
    · intro x j;exact hr (.inr (.inr (.inr (.inr (.inl (x,j))))))
    · intro x p;exact hr (.inr (.inr (.inr (.inr (.inr (.inl (x,p)))))))
    · intro x p;exact hr (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),0))))))))
    · intro x p;exact hr (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),1))))))))
  · rintro ⟨hq,hc,hl,hp,hs,ht⟩ s
    rcases s with c|t|p|c|t|p|e|z
    · exact (older_packed_split_box_exact C q).mpr hq c
    · change 0≤bit (g t.2 t.1) ∧ bit (g t.2 t.1)≤1
      cases g t.2 t.1 <;> simp [bit]
    · change 0≤bit (v.conjunction p.1 p.2) ∧ bit (v.conjunction p.1 p.2)≤1
      cases v.conjunction p.1 p.2 <;> simp [bit]
    · exact hc c.1 c.2
    · exact hl t.1 t.2
    · exact hp p.1 p.2
    · rcases e with ⟨⟨x,p⟩,side⟩
      fin_cases side
      · exact hs x p
      · exact ht x p
    · exact Fin.elim0 z

theorem older_packed_raw_bounds_decode_exact {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int) :
    olderPackedRawBounds C r ↔ olderPackedRawBinary r ∧
      OlderSynthesisCoefficientBox C (olderPackedRawQ r) ∧ olderPackedProductBounds C (olderPackedRawProducts r) := by
  constructor
  · intro hr
    exact ⟨older_packed_raw_bounds_binary C r hr,older_packed_raw_bounds_q C r hr,older_packed_raw_bounds_products C r hr⟩
  · rintro ⟨hb,hq,hp⟩
    have h := (older_packed_raw_bounds_value C _ (olderPackedRawG r) _).mpr ⟨hq,hp⟩
    rwa [older_packed_raw_value_decode r hb] at h

theorem older_packed_boolean_product_bound (C c : Int) (b : Bool)
    (hl : -C≤c) (hu : c≤C) : -C≤c*bit b ∧ c*bit b≤C := by
  cases b <;> simp only [bit,Bool.false_eq_true,↓reduceIte,mul_zero,mul_one]
  · omega
  · exact ⟨hl,hu⟩

theorem older_packed_product_rows_bounds {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (hq : OlderSynthesisCoefficientBox C q) (g : Fin m → Assignment n → Bool)
    (v : OlderPackedProducts n m) (hv : olderPackedRows C q g v) : olderPackedProductBounds C v := by
  obtain ⟨_,hc,hl,hp,hs,ht⟩ := (older_packed_rows_exact C q hq g v).mp hv
  obtain ⟨ql,qp,_⟩ := (older_synthesis_box_components C q).mp hq
  have pairB (p : OlderJointPair m) : -C≤q.pair (p.1.1.natAdd n) (p.1.2.natAdd n) ∧
      q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)≤C :=
    qp _ _ (by simpa only [Fin.lt_def,Fin.val_natAdd,Nat.add_lt_add_iff_left] using p.2)
  refine ⟨?_,?_,?_,?_,?_⟩
  · intro p j
    rw [hc]
    have hb := qp (p.1.2.castAdd m) (j.natAdd n) (by simp only [Fin.lt_def,Fin.val_castAdd,Fin.val_natAdd];omega)
    exact older_packed_boolean_product_bound C _ _ hb.1 hb.2
  · intro x j
    rw [hl]
    exact older_packed_boolean_product_bound C _ _ (ql _).1 (ql _).2
  · intro x p
    rw [hp,mul_assoc,← older_joint_bit_and]
    exact older_packed_boolean_product_bound C _ _ (pairB p).1 (pairB p).2
  · intro x p
    rw [hs]
    exact older_packed_boolean_product_bound C _ _ (pairB p).1 (pairB p).2
  · intro x p
    rw [ht]
    exact older_packed_boolean_product_bound C _ _ (pairB p).1 (pairB p).2

def olderPackedRawMcCormick (C c s z : Int) : Prop :=
  -z-C*s≤0 ∧ -z+C*s+c≤C ∧ z-C*s≤0 ∧ z+C*s-c≤C

def olderPackedRawTable {n m : Nat} (r : OlderPackedRawSlot n m → Int) (x : Assignment n) (j : Fin m) : Int :=
  r (.inr (.inl (x,j)))
def olderPackedRawConjunction {n m : Nat} (r : OlderPackedRawSlot n m → Int) (x : Assignment n) (p : OlderJointPair m) : Int :=
  r (.inr (.inr (.inl (x,p))))
def olderPackedRawCross {n m : Nat} (r : OlderPackedRawSlot n m → Int) (p : OlderPackedActive n) (j : Fin m) : Int :=
  r (.inr (.inr (.inr (.inl (p,j)))))
def olderPackedRawLinear {n m : Nat} (r : OlderPackedRawSlot n m → Int) (x : Assignment n) (j : Fin m) : Int :=
  r (.inr (.inr (.inr (.inr (.inl (x,j))))))
def olderPackedRawPair {n m : Nat} (r : OlderPackedRawSlot n m → Int) (x : Assignment n) (p : OlderJointPair m) : Int :=
  r (.inr (.inr (.inr (.inr (.inr (.inl (x,p)))))))
def olderPackedRawExtra {n m : Nat} (r : OlderPackedRawSlot n m → Int) (x : Assignment n) (p : OlderJointPair m) (side : Fin 2) : Int :=
  r (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),side))))))))

def olderPackedRawProductRows {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int) : Prop :=
  (∀ (x : Assignment n) (p : OlderJointPair m),olderPackedRawConjunction r x p≤olderPackedRawTable r x p.1.1 ∧
    olderPackedRawConjunction r x p≤olderPackedRawTable r x p.1.2 ∧
    olderPackedRawTable r x p.1.1+olderPackedRawTable r x p.1.2-1≤olderPackedRawConjunction r x p) ∧
  (∀ (p : OlderPackedActive n) (j : Fin m),olderPackedRawMcCormick C
    (r (.inl (.inr (.inr (.inl (j,p.1.2)))))) (olderPackedRawTable r p.1.1 j) (olderPackedRawCross r p j)) ∧
  (∀ (x : Assignment n) (j : Fin m),olderPackedRawMcCormick C
    (r (.inl (.inr (.inr (.inr (.inl j)))))) (olderPackedRawTable r x j) (olderPackedRawLinear r x j)) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m),olderPackedRawMcCormick C
    (r (.inl (.inr (.inr (.inr (.inr (.inl p))))))) (olderPackedRawConjunction r x p) (olderPackedRawPair r x p)) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m),olderPackedRawMcCormick C
    (r (.inl (.inr (.inr (.inr (.inr (.inl p))))))) (olderPackedRawTable r x p.1.1) (olderPackedRawExtra r x p 0)) ∧
  (∀ (x : Assignment n) (p : OlderJointPair m),olderPackedRawMcCormick C
    (r (.inl (.inr (.inr (.inr (.inr (.inl p))))))) (olderPackedRawTable r x p.1.2) (olderPackedRawExtra r x p 1))

theorem older_packed_raw_q_cross {n m : Nat} (r : OlderPackedRawSlot n m → Int) (i : Fin n) (j : Fin m) :
    (olderPackedRawQ r).pair (i.castAdd m) (j.natAdd n)=r (.inl (.inr (.inr (.inl (j,i))))) :=
  older_packed_raw_decoded_coefficient r (.inr (.inr (.inl (j,i))))

theorem older_packed_raw_q_linear {n m : Nat} (r : OlderPackedRawSlot n m → Int) (j : Fin m) :
    (olderPackedRawQ r).linear (j.natAdd n)=r (.inl (.inr (.inr (.inr (.inl j))))) :=
  older_packed_raw_decoded_coefficient r (.inr (.inr (.inr (.inl j))))

theorem older_packed_raw_q_pair {n m : Nat} (r : OlderPackedRawSlot n m → Int) (p : OlderJointPair m) :
    (olderPackedRawQ r).pair (p.1.1.natAdd n) (p.1.2.natAdd n)=r (.inl (.inr (.inr (.inr (.inr (.inl p)))))) :=
  older_packed_raw_decoded_coefficient r (.inr (.inr (.inr (.inr (.inl p)))))

theorem older_packed_raw_table_bit {n m : Nat} (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBinary r) (x : Assignment n) (j : Fin m) :
    bit (olderPackedRawG r j x)=olderPackedRawTable r x j :=
  older_packed_raw_bool_inverse _ (hr.1 x j).1 (hr.1 x j).2

theorem older_packed_raw_conjunction_bit {n m : Nat} (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBinary r) (x : Assignment n) (p : OlderJointPair m) :
    bit ((olderPackedRawProducts r).conjunction x p)=olderPackedRawConjunction r x p :=
  older_packed_raw_bool_inverse _ (hr.2 x p).1 (hr.2 x p).2

theorem older_packed_raw_product_rows_decode {n m : Nat} (C : Int) (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBinary r) : olderPackedRawProductRows C r ↔
      olderPackedRows C (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r) := by
  simp only [olderPackedRawProductRows,olderPackedRows,OlderJointMcCormick,
    older_packed_raw_q_cross,older_packed_raw_q_linear,older_packed_raw_q_pair,
    older_packed_raw_table_bit r hr,older_packed_raw_conjunction_bit r hr,olderPackedRawMcCormick]
  rfl

theorem older_packed_raw_product_rows_value {n m : Nat} (C : Int) (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawProductRows C (olderPackedRawValue q g v) ↔ olderPackedRows C q g v := by
  simp only [olderPackedRawProductRows,olderPackedRawTable,olderPackedRawConjunction,
    olderPackedRawCross,olderPackedRawLinear,olderPackedRawPair,olderPackedRawExtra,
    olderPackedRawValue,olderPackedCoefficientValue,olderPackedRawMcCormick,
    olderPackedRows,OlderJointMcCormick]
  simp

def olderPackedRawSemanticRows {n m : Nat} (f : Assignment n → Bool) (r : OlderPackedRawSlot n m → Int) : Prop :=
  (∀ x : Assignment n,f x=true → olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false))
    ((olderPackedRawSlots n m).map r)=0) ∧
  (∀ x : Assignment n,f x=false → 1≤olderPackedListDot (olderPackedSemanticRow x (fun _ : Fin m=>false))
    ((olderPackedRawSlots n m).map r)) ∧
  (∀ (x : Assignment n) (mask : Assignment m),mask≠(fun _=>false) →
    olderSynthesisViolation f x≤olderPackedListDot (olderPackedSemanticRow x mask) ((olderPackedRawSlots n m).map r))

theorem older_packed_raw_semantic_rows_value {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawSemanticRows f (olderPackedRawValue q g v) ↔ olderPackedArraySemanticRows q f g v := by
  simp only [olderPackedRawSemanticRows,older_packed_raw_value_list,olderPackedArraySemanticRows]
  constructor
  · rintro ⟨hz,hb,ha⟩
    refine ⟨hz,?_⟩
    intro x mask
    by_cases hm : mask=(fun _=>false)
    · subst mask
      cases hf : f x
      · simpa [olderSynthesisViolation,hf,bit] using hb x hf
      · rw [hz x hf]
        simp [olderSynthesisViolation,hf,bit]
    · exact ha x mask hm
  · rintro ⟨hz,ha⟩
    refine ⟨hz,?_,fun x mask _=>ha x mask⟩
    intro x hf
    simpa [olderSynthesisViolation,hf,bit] using ha x (fun _=>false)

theorem older_packed_raw_semantic_rows_decode {n m : Nat} (f : Assignment n → Bool)
    (r : OlderPackedRawSlot n m → Int) (hr : olderPackedRawBinary r) :
    olderPackedRawSemanticRows f r ↔ olderPackedArraySemanticRows (olderPackedRawQ r) f
      (olderPackedRawG r) (olderPackedRawProducts r) := by
  have h := older_packed_raw_semantic_rows_value (olderPackedRawQ r) f (olderPackedRawG r) (olderPackedRawProducts r)
  rwa [older_packed_raw_value_decode r hr] at h

def olderPackedRawZeroChoice {n m : Nat} (f : Assignment n → Bool) (r : OlderPackedRawSlot n m → Int) : Prop :=
  ∀ x j,f x=false → olderPackedRawTable r x j=0

theorem older_packed_raw_zero_choice_value {n m : Nat} (q : Quadratic (n+m))
    (f : Assignment n → Bool) (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawZeroChoice f (olderPackedRawValue q g v) ↔ ∀ x j,f x=false → g j x=false := by
  simp only [olderPackedRawZeroChoice,olderPackedRawTable,olderPackedRawValue]
  have h (b : Bool) : bit b=0 ↔ b=false := by cases b <;> simp [bit]
  simp only [h]

theorem older_packed_raw_zero_choice_decode {n m : Nat} (f : Assignment n → Bool)
    (r : OlderPackedRawSlot n m → Int) (hr : olderPackedRawBinary r) :
    olderPackedRawZeroChoice f r ↔ ∀ x j,f x=false → olderPackedRawG r j x=false := by
  have h := older_packed_raw_zero_choice_value (olderPackedRawQ r) f (olderPackedRawG r) (olderPackedRawProducts r)
  rwa [older_packed_raw_value_decode r hr] at h

def olderPackedRawIntegerProgram {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : Prop :=
  olderPackedRawBounds C (olderPackedRawUnpack v) ∧
  olderPackedRawProductRows C (olderPackedRawUnpack v) ∧
  olderPackedRawSemanticRows f (olderPackedRawUnpack v) ∧
  olderPackedRawZeroChoice f (olderPackedRawUnpack v)

theorem older_packed_raw_program_decode {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) (hv : olderPackedRawIntegerProgram C f v) :
    let r := olderPackedRawUnpack v
    OlderSynthesisCoefficientBox C (olderPackedRawQ r) ∧
      olderPackedRows C (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r) ∧
      olderPackedArraySemanticRows (olderPackedRawQ r) f (olderPackedRawG r) (olderPackedRawProducts r) ∧
      (∀ x j,f x=false → olderPackedRawG r j x=false) ∧
      List.ofFn v=olderPackedSemanticValues (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r) := by
  obtain ⟨hb,hp,hs,hz⟩ := hv
  have hr := older_packed_raw_bounds_binary C _ hb
  exact ⟨older_packed_raw_bounds_q C _ hb,(older_packed_raw_product_rows_decode C _ hr).mp hp,
    (older_packed_raw_semantic_rows_decode f _ hr).mp hs,(older_packed_raw_zero_choice_decode f _ hr).mp hz,
    older_packed_raw_vector_reconstruction v hr⟩

theorem older_packed_raw_program_construct {n m : Nat} (C : Int) (f : Assignment n → Bool)
    (q : Quadratic (n+m)) (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m)
    (hq : OlderSynthesisCoefficientBox C q) (hp : olderPackedRows C q g v)
    (hs : olderPackedArraySemanticRows q f g v) (hz : ∀ x j,f x=false → g j x=false) :
    olderPackedRawIntegerProgram C f (olderPackedRawPack (olderPackedRawValue q g v)) := by
  unfold olderPackedRawIntegerProgram
  rw [older_packed_raw_unpack_pack]
  exact ⟨(older_packed_raw_bounds_value C q g v).mpr ⟨hq,older_packed_product_rows_bounds C q hq g v hp⟩,
    (older_packed_raw_product_rows_value C q g v).mpr hp,
    (older_packed_raw_semantic_rows_value q f g v).mpr hs,
    (older_packed_raw_zero_choice_value q f g v).mpr hz⟩

theorem older_packed_raw_integer_program_encoding {n m : Nat} (C : Int) (f : Assignment n → Bool) :
    (∃ v : Fin (olderPackedPhysicalWidths n m).sum → Int,olderPackedRawIntegerProgram C f v) ↔
      ∃ q : Quadratic (n+m),OlderSynthesisCoefficientBox C q ∧
        Encodes (fun x s=>q.eval (olderSynthesisJoin x s)) (fun x=>f x=true) := by
  rw [← older_packed_array_bounded_encoding_complete C f]
  constructor
  · rintro ⟨v,hv⟩
    obtain ⟨hq,hp,hs,hz,_⟩ := older_packed_raw_program_decode C f v hv
    exact ⟨_,_,_,hq,hp,hs,hz⟩
  · rintro ⟨q,g,v,hq,hp,hs,hz⟩
    exact ⟨_,older_packed_raw_program_construct C f q g v hq hp hs hz⟩

end CryptoQUBO
