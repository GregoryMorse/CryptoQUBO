module
public import CryptoQUBO.AesKeyWordMergedDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo
attribute [local irreducible] towerForward4Qubo towerForward4Terms towerForward4Blocks

/-- Bounds survive arbitrary injective wire renaming,including reversed coefficient order. -/
theorem reindexed_quadratic_pair_bound {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic k) (b : Nat)
    (hq : ∀ u v, u.val<v.val → (q.pair u v).natAbs≤b)
    (i j : Fin n) (hij : i.val<j.val) :
    ((termsCompile (reindexTerms w (quadraticTermList q))).pair i j).natAbs≤b := by
  by_cases hi : ∃ u, w u=i
  · obtain ⟨u,rfl⟩ := hi
    by_cases hj : ∃ v, w v=j
    · obtain ⟨v,rfl⟩ := hj
      rw [reindexed_quadratic_pair_at _ hw _ _ _ hij]
      have hne : u≠v := by intro h; subst v; omega
      have hv : u.val≠v.val := fun h => hne (Fin.ext h)
      unfold quadraticCrossCoefficient
      split_ifs with h
      · exact hq _ _ h
      · exact hq _ _ (by omega)
    · rw [reindexed_quadratic_pair_outside_right _ _ _ _ hij hj]
      simp
  · rw [reindexed_quadratic_pair_outside_left _ _ _ _ hij hi]
    simp

/-- Shared endpoints add;an identically zero second contribution prevents a doubled bound. -/
theorem disjoint_reindexed_pair_bound {n k l : Nat}
    (w : Fin k → Fin n) (v : Fin l → Fin n)
    (hw : Function.Injective w) (hv : Function.Injective v)
    (p : Quadratic k) (q : Quadratic l) (b : Nat)
    (hp : ∀ u t, u.val<t.val → (p.pair u t).natAbs≤b)
    (hq : ∀ u t, u.val<t.val → (q.pair u t).natAbs≤b)
    (hz : ∀ u t x y, w u=v x → w t=v y →
      (v x).val<(v y).val → quadraticCrossCoefficient q x y=0)
    (i j : Fin n) (hij : i.val<j.val) :
    ((termsCompile (reindexTerms w (quadraticTermList p) ++
      reindexTerms v (quadraticTermList q))).pair i j).natAbs≤b := by
  rw [terms_compile_pair_append]
  by_cases h0 : (termsCompile (reindexTerms w (quadraticTermList p))).pair i j=0
  · rw [h0,Int.zero_add]
    exact reindexed_quadratic_pair_bound v hv q b hq i j hij
  · have hi : ∃ u, w u=i := by
      by_contra h
      exact h0 (reindexed_quadratic_pair_outside_left w p i j hij h)
    have hj : ∃ t, w t=j := by
      by_contra h
      exact h0 (reindexed_quadratic_pair_outside_right w p i j hij h)
    have hzero : (termsCompile (reindexTerms v (quadraticTermList q))).pair i j=0 := by
      by_cases hix : ∃ x, v x=i
      · obtain ⟨x,hx⟩ := hix
        by_cases hjy : ∃ y, v y=j
        · obtain ⟨y,hy⟩ := hjy
          obtain ⟨u,hu⟩ := hi
          obtain ⟨t,ht⟩ := hj
          have ho : (v x).val<(v y).val := by rw [hx,hy]; exact hij
          rw [←hx,←hy,reindexed_quadratic_pair_at _ hv _ _ _ ho]
          exact hz u t x y (hu.trans hx.symm) (ht.trans hy.symm) ho
        · exact reindexed_quadratic_pair_outside_right v q i j hij hjy
      · exact reindexed_quadratic_pair_outside_left v q i j hij hix
    rw [hzero,Int.add_zero]
    exact reindexed_quadratic_pair_bound w hw p b hp i j hij

/-- Actual composed wire maps of the key-word byte and XOR components. -/
def aesKeyWordByteFullWires (a : Nat) : Fin (64+a) → Fin (128+(a+32)) :=
  fun i => familyLeftWires 128 a 32 (quboLiftWires aesKeyWordTempWires i)

def aesKeyWordXorFullWires (a : Nat) : Fin 128 → Fin (128+(a+32)) :=
  fun i => familyTailWires 128 a 32 (quboLiftWires aesKeyWordXorWires i)

theorem aes_key_word_byte_full_wire_value (a : Nat) (i : Fin (64+a)) :
    (aesKeyWordByteFullWires a i).val=if i.val<32 then i.val else i.val+64 := by
  unfold aesKeyWordByteFullWires familyLeftWires
  by_cases hi : i.val<64
  · simp only [quboLiftWires,dite_eq_left hi,inputIndex]
    rw [aes_key_word_temp_wire_value]
  · have hn : ¬i.val<32 := by omega
    simp only [quboLiftWires,dite_eq_right hi,auxIndex,hn,↓reduceIte]
    omega

theorem aes_key_word_xor_full_wire_value (a : Nat) (i : Fin 128) :
    (aesKeyWordXorFullWires a i).val=
      if i.val<32 then 32+i.val else if i.val<64 then 64+i.val
      else if i.val<96 then i.val else a+32+i.val := by
  unfold aesKeyWordXorFullWires
  by_cases hi : i.val<96
  · have hl : (aesKeyWordXorWires ⟨i.val,hi⟩).val<128 := (aesKeyWordXorWires _).isLt
    simp only [quboLiftWires,dite_eq_left hi,familyTailWires,inputIndex,dite_eq_left hl]
    rw [aes_key_word_xor_wire_value]
    simp only [hi,↓reduceIte]
  · have h32 : ¬i.val<32 := by omega
    have h64 : ¬i.val<64 := by omega
    have hn : ¬128+(i.val-96)<128 := by omega
    simp only [quboLiftWires,dite_eq_right hi,familyTailWires,auxIndex,dite_eq_right hn,
      hi,h32,h64,↓reduceIte]
    omega

theorem aes_key_word_byte_full_wires_injective (a : Nat) :
    Function.Injective (aesKeyWordByteFullWires a) := by
  intro i j h
  have hv := congrArg Fin.val h
  rw [aes_key_word_byte_full_wire_value,aes_key_word_byte_full_wire_value] at hv
  apply Fin.ext
  split_ifs at hv <;> omega

theorem aes_key_word_xor_full_wires_injective (a : Nat) :
    Function.Injective (aesKeyWordXorFullWires a) := by
  intro i j h
  have hv := congrArg Fin.val h
  rw [aes_key_word_xor_full_wire_value,aes_key_word_xor_full_wire_value] at hv
  have hi := i.isLt
  have hj := j.isLt
  apply Fin.ext
  split_ifs at hv <;> omega

/-- The full images meet only at temporary bits,never at either private block. -/
theorem aes_key_word_full_wire_overlap (a : Nat) (i : Fin (64+a)) (j : Fin 128)
    (h : aesKeyWordByteFullWires a i=aesKeyWordXorFullWires a j) :
    32≤i.val ∧ i.val<64 ∧ j.val=i.val := by
  have hv := congrArg Fin.val h
  rw [aes_key_word_byte_full_wire_value,aes_key_word_xor_full_wire_value] at hv
  have hi := i.isLt
  have hj := j.isLt
  split_ifs at hv <;> omega

theorem aes_key_word_full_overlap_pair_zero (a : Nat)
    (u t : Fin (64+a)) (x y : Fin 128)
    (hx : aesKeyWordByteFullWires a u=aesKeyWordXorFullWires a x)
    (hy : aesKeyWordByteFullWires a t=aesKeyWordXorFullWires a y)
    (hxy : (aesKeyWordXorFullWires a x).val<(aesKeyWordXorFullWires a y).val) :
    quadraticCrossCoefficient aesWordXorQubo x y=0 := by
  obtain ⟨hu0,hu1,hux⟩ := aes_key_word_full_wire_overlap a u x hx
  obtain ⟨ht0,ht1,hty⟩ := aes_key_word_full_wire_overlap a t y hy
  rw [aes_key_word_xor_full_wire_value,aes_key_word_xor_full_wire_value] at hxy
  have hx0 : ¬x.val<32 := by omega
  have hx1 : x.val<64 := by omega
  have hy0 : ¬y.val<32 := by omega
  have hy1 : y.val<64 := by omega
  simp only [hx0,hx1,hy0,hy1,↓reduceIte] at hxy
  have horder : x.val<y.val := by omega
  have h := aes_word_xor_temporary_pair_zero
    (⟨x.val-32,by omega⟩ : Fin 32) ⟨y.val-32,by omega⟩ (by change x.val-32<y.val-32; omega)
  have hex : inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32
      (⟨x.val-32,by omega⟩ : Fin 32)))=x := by
    apply Fin.ext; simp only [inputIndex,auxIndex]; omega
  have hey : inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32
      (⟨y.val-32,by omega⟩ : Fin 32)))=y := by
    apply Fin.ext; simp only [inputIndex,auxIndex]; omega
  rw [hex,hey] at h
  simpa only [quadraticCrossCoefficient,horder,↓reduceIte] using h

/-- Full source energy identity;canonical compilation does not change either contribution. -/
theorem aes_key_word_core_full_reindex_eval (a : Nat) (q : Quadratic (64+a))
    (z : Assignment (128+(a+32))) :
    (aesKeyWordCoreQubo q).eval z=
      (termsCompile (reindexTerms (aesKeyWordByteFullWires a) (quadraticTermList q) ++
        reindexTerms (aesKeyWordXorFullWires a) (quadraticTermList aesWordXorQubo))).eval z := by
  simp only [aesKeyWordCoreQubo,quboSharedPair,quboLiftQubo,termsCompile_correct,
    append_terms_eval,reindex_terms_eval,quadratic_term_list_eval,
    aesKeyWordByteFullWires,aesKeyWordXorFullWires]

/-- The actual merged pair bound is the larger component bound,not their sum. -/
theorem aes_key_word_core_pair_bound (a b : Nat) (q : Quadratic (64+a))
    (hb : 4≤b) (hq : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤b)
    (i j : Fin (128+(a+32))) (hij : i.val<j.val) :
    ((aesKeyWordCoreQubo q).pair i j).natAbs≤b := by
  have he := (quadratic_eval_coefficient_transport _ _
    (aes_key_word_core_full_reindex_eval a q)).2.2 i j hij
  rw [he]
  apply disjoint_reindexed_pair_bound _ _ (aes_key_word_byte_full_wires_injective a)
    (aes_key_word_xor_full_wires_injective a) q aesWordXorQubo b hq
  · intro u v huv
    exact Nat.le_trans ((aes_word_xor_coefficient_bounds_attained).2.1 u v) hb
  · exact aes_key_word_full_overlap_pair_zero a
  · exact hij

theorem aes_key_word_flat_pair_bound (a b : Nat) (q : Quadratic (64+a))
    (h : ∀ i j, i.val<j.val → ((aesKeyWordCoreQubo q).pair i j).natAbs≤b)
    (i j : Fin (96+(32+(a+32)))) (hij : i.val<j.val) :
    ((aesKeyWordFlatQubo q).pair i j).natAbs≤b := by
  let u : Fin (128+(a+32)) := ⟨i.val,by have hi := i.isLt; omega⟩
  let v : Fin (128+(a+32)) := ⟨j.val,by have hj := j.isLt; omega⟩
  have hu : reassociatePrimaryWires 96 32 (a+32) u=i := by apply Fin.ext; rfl
  have hv : reassociatePrimaryWires 96 32 (a+32) v=j := by apply Fin.ext; rfl
  have huv : u.val<v.val := hij
  have ht := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.2 u v huv
  change (aesKeyWordFlatQubo q).pair (reassociatePrimaryWires 96 32 (a+32) u)
    (reassociatePrimaryWires 96 32 (a+32) v)=_ at ht
  rw [hu,hv] at ht
  rw [ht]
  exact h u v huv

theorem tower_forward4_msb_key_word_core_pair_bound (c : Assignment 32)
    (i j : Fin (128+(94*4+32))) (hij : i.val<j.val) :
    ((aesKeyWordCoreQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair i j).natAbs≤98 := by
  have hq (u v : Fin (64+94*4)) (huv : u.val<v.val) :
      ((aesRotSubConstantQubo
        (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).pair u v).natAbs≤98 := by
    have hne : u≠v := by intro he; subst v; omega
    have h := (tower_forward4_msb_rot_rcon_twice_symmetric_maximum c).1 u v
    simpa only [hne,huv,↓reduceIte] using h
  exact aes_key_word_core_pair_bound (94*4) 98 _ (by decide) hq i j hij

theorem tower_forward4_msb_key_word_flat_pair_bound (c : Assignment 32)
    (i j : Fin (96+(32+(94*4+32)))) (hij : i.val<j.val) :
    ((aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair i j).natAbs≤98 := by
  exact aes_key_word_flat_pair_bound (94*4) 98 _
    (tower_forward4_msb_key_word_core_pair_bound c) i j hij

/-- Exact sharp symmetric maxQ49 for the actual nonlinear key-word core,all Rcon words. -/
theorem tower_forward4_msb_key_word_core_twice_symmetric_maximum (c : Assignment 32) :
    (∀ i j : Fin (128+(94*4+32)),
      (if i=j then 2*(aesKeyWordCoreQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear i
       else if i.val<j.val then (aesKeyWordCoreQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair i j
       else (aesKeyWordCoreQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair j i).natAbs≤98) ∧
    2*(aesKeyWordCoreQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear
      (auxIndex 128 (94*4+32) (inputIndex (94*4) 32 66))=98 := by
  exact coefficient_twice_symmetric_bound_attained (128+(94*4+32)) 49 _
    (tower_forward4_msb_key_word_core_diagonal_bound c)
    (tower_forward4_msb_key_word_core_pair_bound c) _
    (tower_forward4_msb_key_word_core_diagonal_attained c)

/-- Existential classification preserves the full sharp matrix bound and attaining entry. -/
theorem tower_forward4_msb_key_word_flat_twice_symmetric_maximum (c : Assignment 32) :
    (∀ i j : Fin (96+(32+(94*4+32))),
      (if i=j then 2*(aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear i
       else if i.val<j.val then (aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair i j
       else (aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).pair j i).natAbs≤98) ∧
    2*(aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c)).linear
      (auxIndex 96 (32+(94*4+32)) (auxIndex 32 (94*4+32) (inputIndex (94*4) 32 66)))=98 := by
  exact coefficient_twice_symmetric_bound_attained (96+(32+(94*4+32))) 49 _
    (tower_forward4_msb_key_word_flat_diagonal_bound c)
    (tower_forward4_msb_key_word_flat_pair_bound c) _
    (tower_forward4_msb_key_word_flat_diagonal_attained c)

/-- Canonical upper-triangle compilers are extensionally determined by Boolean energy. -/
theorem compiled_quadratics_eq_of_eval {n : Nat} (ts us : List (QTerm n))
    (he : ∀ z, (termsCompile ts).eval z=(termsCompile us).eval z) :
    termsCompile ts=termsCompile us := by
  obtain ⟨hc,hl,hp⟩ := quadratic_eval_coefficient_transport _ _ he
  have hpall : (termsCompile ts).pair=(termsCompile us).pair := by
    funext i j
    by_cases hij : i.val<j.val
    · exact hp i j hij
    · rw [terms_compile_pair_outside_upper _ _ _ hij,terms_compile_pair_outside_upper _ _ _ hij]
  cases hts : termsCompile ts with
  | mk c l p =>
    cases hus : termsCompile us with
    | mk d m q =>
      simp only [hts,hus] at hc hl hpall
      have hlall : l=m := funext hl
      subst d
      subst m
      subst q
      rfl

/-- Reuse the accepted energy bridge;no saved term list or fixture is recalculated. -/
theorem tower_forward4_algorithm_qubo_eq_accepted_source :
    termsCompile (towerSourceProgramTerms towerForward4Blocks)=towerForward4Qubo := by
  unfold towerForward4Qubo
  refine compiled_quadratics_eq_of_eval (towerSourceProgramTerms towerForward4Blocks) towerForward4Terms ?_
  intro z
  have h := tower_forward4_source_program_eval z
  unfold towerForward4Qubo at h
  rw [termsCompile_correct] at h
  rw [termsCompile_correct,termsCompile_correct]
  exact h.symm

attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/-- Opaque transport keeps closed compiler bodies folded while preserving the full property. -/
theorem quadratic_sharp_bound_transport {n : Nat} (b : Nat) (p q : Quadratic n)
    (w : Fin n) (he : p=q)
    (h : (∀ i j : Fin n,
      (if i=j then 2*p.linear i else if i.val<j.val then p.pair i j else p.pair j i).natAbs≤2*b) ∧
      2*p.linear w=2*(b : Int)) :
    (∀ i j : Fin n,
      (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i).natAbs≤2*b) ∧
      2*q.linear w=2*(b : Int) := by
  subst q
  exact h

theorem aes_key_word_flat_qubo_congr {a : Nat} (p q : Quadratic (16+a))
    (h : p=q) (c : Assignment 32) :
    aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo p) c)=
      aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo q) c) := by
  rw [h]

/-- The accepted source interface inherits the mathematical key-word bound by substitution. -/
theorem tower_forward4_accepted_msb_key_word_flat_twice_symmetric_maximum (c : Assignment 32) :
    (∀ i j : Fin (96+(32+(94*4+32))),
      (if i=j then 2*(aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo towerForward4Qubo) c)).linear i
       else if i.val<j.val then (aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo towerForward4Qubo) c)).pair i j
       else (aesKeyWordFlatQubo (aesRotSubConstantQubo
          (aesLsbToMsbQubo towerForward4Qubo) c)).pair j i).natAbs≤98) ∧
    2*(aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo towerForward4Qubo) c)).linear
      (auxIndex 96 (32+(94*4+32)) (auxIndex 32 (94*4+32) (inputIndex (94*4) 32 66)))=98 := by
  exact quadratic_sharp_bound_transport 49
    (aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c))
    (aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo towerForward4Qubo) c))
    (auxIndex 96 (32+(94*4+32)) (auxIndex 32 (94*4+32) (inputIndex (94*4) 32 66)))
    (aes_key_word_flat_qubo_congr (a:=94)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks)) towerForward4Qubo
      tower_forward4_algorithm_qubo_eq_accepted_source c)
    (tower_forward4_msb_key_word_flat_twice_symmetric_maximum c)

end CryptoQUBO
