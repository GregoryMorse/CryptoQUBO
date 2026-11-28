module
public import CryptoQUBO.AesKeyScheduleFullDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
set_option maxErrors 1
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo
attribute [local irreducible] towerForward4Qubo towerForward4Terms towerForward4Blocks

/-- Base/base and output/output pairs vanish; only previous inputs may couple within a word. -/
theorem aes_key_word_core_nonprevious_same_block_pair_zero {a : Nat} (q : Quadratic (64+a))
    (u v : Fin 96) (hu : 32≤u.val) (hblock : u.val/32=v.val/32) (huv : u.val<v.val) :
    (aesKeyWordCoreQubo q).pair (inputIndex 128 (a+32) ⟨u.val,by omega⟩)
      (inputIndex 128 (a+32) ⟨v.val,by have _h:=v.isLt; omega⟩)=0 := by
  let U : Fin 128 := ⟨u.val,by have h:=u.isLt; omega⟩
  let V : Fin 128 := ⟨v.val,by have h:=v.isLt; omega⟩
  have ho : U.val<V.val := huv
  change (aesKeyWordCoreQubo q).pair (inputIndex 128 (a+32) U) (inputIndex 128 (a+32) V)=0
  rw [aesKeyWordCoreQubo,shared_pair_logical_pair _ _ _ _ ho,
    qubo_lift_eq_primary_pullback,qubo_lift_eq_primary_pullback]
  have hout : ¬∃ x, aesKeyWordTempWires x=U := by
    rintro ⟨x,hx⟩
    have h := congrArg Fin.val hx
    rw [aes_key_word_temp_wire_value] at h
    have hxlt:=x.isLt
    have hult:=u.isLt
    change (if x.val<32 then x.val else x.val+64)=u.val at h
    split_ifs at h <;> omega
  rw [pullback_primary_pair_outside_left _ _ _ _ _ _ _ ho hout,Int.zero_add]
  let x : Fin 96 := ⟨if u.val<64 then u.val-32 else u.val,by have h:=u.isLt; split_ifs <;> omega⟩
  let y : Fin 96 := ⟨if v.val<64 then v.val-32 else v.val,by have h:=v.isLt; split_ifs <;> omega⟩
  have hx : aesKeyWordXorWires x=U := by
    apply Fin.ext
    rw [aes_key_word_xor_wire_value]
    dsimp only [x,U]
    have h:=u.isLt
    split_ifs <;> omega
  have hy : aesKeyWordXorWires y=V := by
    apply Fin.ext
    rw [aes_key_word_xor_wire_value]
    dsimp only [y,V]
    have h:=v.isLt
    split_ifs <;> omega
  have hp := pullback_primary_pair_at_injective 128 96 32 aesKeyWordXorWires
    aes_key_word_xor_wires_injective aesWordXorQubo x y (by rw [hx,hy]; exact ho)
  rw [hx,hy] at hp
  rw [hp]
  have hmod : x.val%32≠y.val%32 := by
    dsimp only [x,y]
    have h1:=u.isLt
    have h2:=v.isLt
    split_ifs <;> omega
  unfold quadraticCrossCoefficient
  split_ifs <;> rw [aes_word_xor_pair_coefficient_layout] <;>
    simp only [inputIndex,hmod,Ne.symm hmod,and_false,↓reduceIte]

theorem aes_key_word_flat_nonprevious_same_block_pair_zero {a : Nat} (q : Quadratic (64+a))
    (u v : Fin 96) (hu : 32≤u.val) (hblock : u.val/32=v.val/32) (huv : u.val<v.val) :
    (aesKeyWordFlatQubo q).pair (inputIndex 96 (32+(a+32)) u)
      (inputIndex 96 (32+(a+32)) v)=0 := by
  let U : Fin (128+(a+32)) := ⟨u.val,by have h:=u.isLt; omega⟩
  let V : Fin (128+(a+32)) := ⟨v.val,by have h:=v.isLt; omega⟩
  have ht := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.2 U V huv
  have hu' : reassociatePrimaryWires 96 32 (a+32) U=inputIndex 96 (32+(a+32)) u := by apply Fin.ext; rfl
  have hv' : reassociatePrimaryWires 96 32 (a+32) V=inputIndex 96 (32+(a+32)) v := by apply Fin.ext; rfl
  change (aesKeyWordFlatQubo q).pair _ _=_ at ht
  rw [hu',hv'] at ht
  rw [ht]
  exact aes_key_word_core_nonprevious_same_block_pair_zero q u v hu hblock huv

attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/-- Every actual branch has zero nonprevious within-word pairs. -/
theorem aes_key_generated_nonprevious_same_block_pair_zero {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (k : Nat) (u v : Fin 96)
    (hu : 32≤u.val) (hblock : u.val/32=v.val/32) (huv : u.val<v.val) :
    (aesKeyGeneratedWordConstraint q he size k).qubo.pair
      (inputIndex 96 (aesKeyGeneratedWordConstraint q he size k).auxiliaryCount u)
      (inputIndex 96 (aesKeyGeneratedWordConstraint q he size k).auxiliaryCount v)=0 := by
  let P : CompiledConstraint 96 → Prop := fun c =>
    c.qubo.pair (inputIndex 96 c.auxiliaryCount u) (inputIndex 96 c.auxiliaryCount v)=0
  change P (aesKeyGeneratedWordConstraint q he size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint q he size k=
        aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    exact aes_key_word_flat_nonprevious_same_block_pair_zero _ u v hu hblock huv
  · by_cases hsub : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordConstraint q he size k=aesKeySubWordConstraint q he := by
        unfold aesKeyGeneratedWordConstraint
        rw [ite_eq_right h0,ite_eq_left hsub]
      apply (congrArg P hc).mpr
      exact aes_key_word_flat_nonprevious_same_block_pair_zero _ u v hu hblock huv
    · have hc : aesKeyGeneratedWordConstraint q he size k=aesKeyPlainWordConstraint := by
        unfold aesKeyGeneratedWordConstraint
        rw [ite_eq_right h0,ite_eq_right hsub]
      apply (congrArg P hc).mpr
      change aesWordXorQubo.pair (inputIndex 96 32 u) (inputIndex 96 32 v)=0
      rw [aes_word_xor_pair_coefficient_layout]
      have hmod : u.val%32≠v.val%32 := by omega
      simp only [inputIndex,hmod,and_false,↓reduceIte]

theorem aes_key_generated_same_word_nonzero_previous {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (k : Nat) (u v : Fin 96) (hne : u≠v)
    (hblock : u.val/32=v.val/32)
    (hn : quadraticCrossCoefficient (aesKeyGeneratedWordConstraint q he size k).qubo
      (inputIndex 96 _ u) (inputIndex 96 _ v)≠0) : u.val<32 := by
  by_contra hu
  have hu' : 32≤u.val := by omega
  have hv' : 32≤v.val := by omega
  have hne' : u.val≠v.val := fun h => hne (Fin.ext h)
  by_cases ho : u.val<v.val
  · have hz := aes_key_generated_nonprevious_same_block_pair_zero q he size k u v hu' hblock ho
    exact hn (by simpa only [quadraticCrossCoefficient,inputIndex,ho,↓reduceIte] using hz)
  · have hz := aes_key_generated_nonprevious_same_block_pair_zero q he size k v u hv' hblock.symm (by omega)
    exact hn (by simpa only [quadraticCrossCoefficient,inputIndex,ho,↓reduceIte] using hz)

/-- A nonzero renamed logical pair has two distinct actual local endpoints. -/
theorem pullback_primary_nonzero_pair_endpoints {n k m : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+m)) (i j : Fin n) (hij : i.val<j.val)
    (hn : (pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (inputIndex n m j)≠0) :
    ∃ u v : Fin k, w u=i ∧ w v=j ∧ u≠v ∧
      quadraticCrossCoefficient q (inputIndex k m u) (inputIndex k m v)≠0 := by
  have hi : ∃ u, w u=i := by
    by_contra h
    exact hn (pullback_primary_pair_outside_left n k m w q i j hij h)
  have hj : ∃ v, w v=j := by
    by_contra h
    exact hn (pullback_primary_pair_outside_right n k m w q i j hij h)
  obtain ⟨u,hu⟩ := hi
  obtain ⟨v,hv⟩ := hj
  have ho : (w u).val<(w v).val := by rw [hu,hv]; exact hij
  have hp := pullback_primary_pair_at_injective n k m w hw q u v ho
  rw [hu,hv] at hp
  refine ⟨u,v,hu,hv,?_,?_⟩
  · intro h; subst v; omega
  · exact fun h => hn (hp.trans h)

/-- Even same-word pairs have one possible nonzero owner, the previous-input entry. -/
theorem aes_key_schedule_generated_nonzero_pair_unique {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (e f : AesSourceKeyGroupEntry size)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val)
    (he0 : (aesKeyScheduleWordConstraint q he size e).qubo.pair (inputIndex _ _ i) (inputIndex _ _ j)≠0)
    (hf0 : (aesKeyScheduleWordConstraint q he size f).qubo.pair (inputIndex _ _ i) (inputIndex _ _ j)≠0) :
    aesSourceKeyGroupIndex size e=aesSourceKeyGroupIndex size f := by
  obtain ⟨u,v,hu,hv,huv,hn⟩ := pullback_primary_nonzero_pair_endpoints
    (aesKeyScheduleWordWires size e) (aes_key_schedule_word_wires_injective size e)
    (aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size e)).qubo i j hij he0
  obtain ⟨x,y,hx,hy,hxy,hm⟩ := pullback_primary_nonzero_pair_endpoints
    (aesKeyScheduleWordWires size f) (aes_key_schedule_word_wires_injective size f)
    (aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size f)).qubo i j hij hf0
  by_cases hword : i.val/32=j.val/32
  · have huvblock : u.val/32=v.val/32 := by
      by_contra h
      have hsep := aes_key_schedule_word_wire_word_separation size e u v h
      rw [hu,hv] at hsep
      exact hsep hword
    have hxyblock : x.val/32=y.val/32 := by
      by_contra h
      have hsep := aes_key_schedule_word_wire_word_separation size f x y h
      rw [hx,hy] at hsep
      exact hsep hword
    have hup := aes_key_generated_same_word_nonzero_previous q he size _ u v huv huvblock hn
    have hxp := aes_key_generated_same_word_nonzero_previous q he size _ x y hxy hxyblock hm
    have heix := aes_key_schedule_word_wire_exact_role size e u i hu
    have hfix := aes_key_schedule_word_wire_exact_role size f x i hx
    simp only [hup,hxp,↓reduceIte] at heix hfix
    omega
  · exact aes_key_schedule_distinct_word_pair_unique size e f (i.val/32) (j.val/32) (by omega)
      (aes_key_schedule_incident_word_cases size e i ⟨u,hu⟩)
      (aes_key_schedule_incident_word_cases size e j ⟨v,hv⟩)
      (aes_key_schedule_incident_word_cases size f i ⟨x,hx⟩)
      (aes_key_schedule_incident_word_cases size f j ⟨y,hy⟩)

/-- A sum with unique nonzero source index retains the component bound. -/
theorem nodup_nonzero_index_sum_bound {α : Type} (ls : List α) (ix : α → Nat)
    (hn : (ls.map ix).Nodup) (f : α → Int) (b : Nat)
    (hb : ∀ e∈ls, (f e).natAbs≤b)
    (hu : ∀ e∈ls, ∀ t∈ls, f e≠0 → f t≠0 → ix e=ix t) :
    (ls.map f).sum.natAbs≤b := by
  by_cases hx : ∃ e∈ls, f e≠0
  · obtain ⟨e,he,he0⟩ := hx
    have hbudget : ∀ t∈ls, (f t).natAbs≤if ix t=ix e then b else 0 := by
      intro t ht
      by_cases ht0 : f t=0
      · rw [ht0]; exact Nat.zero_le _
      · rw [ite_eq_left (hu t ht e he ht0 he0)]
        exact hb t ht
    exact (list_diagonal_budget_sum ls f _ hbudget).trans
      (nodup_index_budget_sum ls ix hn (ix e) b)
  · have hz : (ls.map f).sum=0 := by
      apply List.sum_eq_zero
      intro z hz
      obtain ⟨e,he,rfl⟩ := List.mem_map.mp hz
      by_contra h
      exact hx ⟨e,he,h⟩
    rw [hz]
    exact Nat.zero_le _

theorem quadratic_upper_pair_bound_of_twice_symmetric_bound {n : Nat} (q : Quadratic n)
    (b : Nat) (h : ∀ i j : Fin n,
      (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i).natAbs≤b)
    (i j : Fin n) (hij : i.val<j.val) : (q.pair i j).natAbs≤b := by
  have hn : i≠j := by intro h; subst j; omega
  simpa only [hn,hij,↓reduceIte] using h i j

theorem aes_key_generated_pair_bound {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (b : Nat) (hb : 4≤b)
    (hrot : ∀ c i j, i.val<j.val →
      ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤b)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) :
    ∀ i j : Fin (96+(aesKeyGeneratedWordConstraint q he size k).auxiliaryCount),
      i.val<j.val → ((aesKeyGeneratedWordConstraint q he size k).qubo.pair i j).natAbs≤b := by
  have hn : ¬6<aesKeyWords size := by rcases hs with rfl | rfl <;> decide
  let P : CompiledConstraint 96 → Prop := fun c => ∀ i j : Fin (96+c.auxiliaryCount),
    i.val<j.val → (c.qubo.pair i j).natAbs≤b
  change P (aesKeyGeneratedWordConstraint q he size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint q he size k=
        aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    exact hrot _
  · have hsub : ¬(6<aesKeyWords size ∧ k%aesKeyWords size=4) := fun h => hn h.1
    have hc : aesKeyGeneratedWordConstraint q he size k=aesKeyPlainWordConstraint := by
      unfold aesKeyGeneratedWordConstraint
      rw [ite_eq_right h0,ite_eq_right hsub]
    apply (congrArg P hc).mpr
    intro i j _
    exact (aes_word_xor_coefficient_bounds_attained.2.1 i j).trans hb

theorem tower_forward4_generated_pair_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) :
    ∀ i j : Fin (96+(aesKeyGeneratedWordConstraint (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).auxiliaryCount),
      i.val<j.val → ((aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo)
        he size k).qubo.pair i j).natAbs≤98 := by
  exact aes_key_generated_pair_bound (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he 98 (by decide)
    (fun c => quadratic_upper_pair_bound_of_twice_symmetric_bound
      (aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c))
      98 (tower_forward4_accepted_msb_key_word_flat_twice_symmetric_maximum c).1) size hs k

/-- Injective logical pullback preserves an arbitrary upper-pair bound. -/
theorem pullback_primary_logical_pair_bound {n k m : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+m)) (b : Nat)
    (hb : ∀ u v, u.val<v.val → (q.pair u v).natAbs≤b)
    (i j : Fin n) (hij : i.val<j.val) :
    ((pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (inputIndex n m j)).natAbs≤b := by
  by_cases hz : (pullbackPrimaryQubo n k m w q).pair (inputIndex n m i) (inputIndex n m j)=0
  · rw [hz]; exact Nat.zero_le _
  · obtain ⟨u,v,hu,hv,hne,_⟩ := pullback_primary_nonzero_pair_endpoints w hw q i j hij hz
    have hp := pullback_primary_pair_at_injective n k m w hw q u v (by rw [hu,hv]; exact hij)
    rw [hu,hv] at hp
    rw [hp]
    have hne' : u.val≠v.val := fun h => hne (Fin.ext h)
    unfold quadraticCrossCoefficient
    split_ifs with ho
    · exact hb _ _ ho
    · exact hb _ _ (by simp only [inputIndex] at ho ⊢; omega)

/-- Each actual logical pair has at most one nonzero source owner, including within-word pairs. -/
theorem tower_forward4_key_schedule_merged_logical_pair_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤98 := by
  rw [constraint_family_logical_pair_sum _ _ _ hij]
  simp only [aesKeyScheduleConstraints,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  apply nodup_nonzero_index_sum_bound _ (aesSourceKeyGroupIndex size) hn _ 98
  · intro e _
    exact pullback_primary_logical_pair_bound (aesKeyScheduleWordWires size e)
      (aes_key_schedule_word_wires_injective size e)
      (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo)
        he size (aesSourceKeyGroupIndex size e)).qubo 98
      (tower_forward4_generated_pair_bound he size hs (aesSourceKeyGroupIndex size e)) i j hij
  · intro e _ f _ he0 hf0
    exact aes_key_schedule_generated_nonzero_pair_unique (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size e f i j hij he0 hf0

theorem constraint_family_mixed_pair_bound_general {n : Nat} (cs : List (CompiledConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i : Fin n, ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ b) :
    ∀ i : Fin n, ∀ j : Fin (constraintFamilyAuxiliaryCount cs),
      ((constraintFamilyQubo cs).pair (inputIndex n _ i) (auxIndex n _ j)).natAbs ≤ b := by
  induction cs with
  | nil => intro i j; exact Fin.elim0 j
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (constraintFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (constraintFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_
    · intro j
      simp only [hc]
      rw [constraint_family_mixed_pair_head]
      exact hb c (by simp) i j
    · intro j
      simp only [ht]
      rw [constraint_family_mixed_pair_tail]
      exact ih (fun d hd => hb d (by simp [hd])) i j

theorem constraint_family_auxiliary_pair_bound_general {n : Nat} (cs : List (CompiledConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ b) :
    ∀ i j : Fin (constraintFamilyAuxiliaryCount cs), i.val<j.val →
      ((constraintFamilyQubo cs).pair (auxIndex n _ i) (auxIndex n _ j)).natAbs ≤ b := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    have hc (u : Fin c.auxiliaryCount) : Fin.castAdd (constraintFamilyAuxiliaryCount cs) u =
        inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    have ht (u : Fin (constraintFamilyAuxiliaryCount cs)) : Fin.natAdd c.auxiliaryCount u =
        auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
    intro i
    refine Fin.addCases ?_ ?_ i
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        simp only [hc]
        rw [constraint_family_auxiliary_pair_head _ _ _ _ huv]
        exact hb c (by simp) u v huv
      · intro v _
        simp only [hc,ht]
        rw [constraint_family_cross_owner_pair_zero]
        exact Nat.zero_le b
    · intro u j
      refine Fin.addCases ?_ ?_ j
      · intro v huv
        have hv := v.isLt
        change c.auxiliaryCount+u.val<v.val at huv
        omega
      · intro v huv
        have huv' : u.val<v.val := by change c.auxiliaryCount+u.val<c.auxiliaryCount+v.val at huv; omega
        simp only [ht]
        rw [constraint_family_auxiliary_pair_tail _ _ _ _ huv']
        exact ih (fun d hd => hb d (by simp [hd])) u v huv'


theorem pullback_compiled_constraint_private_pair_bounds_general {n k : Nat}
    (w : Fin k → Fin n) (hw : Function.Injective w) (c : CompiledConstraint k) (b : Nat)
    (hb : ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤b) :
    (∀ i : Fin n, ∀ j : Fin (pullbackCompiledConstraint w c).auxiliaryCount,
      ((pullbackCompiledConstraint w c).qubo.pair (inputIndex n _ i) (auxIndex n _ j)).natAbs≤b) ∧
    (∀ i j : Fin (pullbackCompiledConstraint w c).auxiliaryCount, i.val<j.val →
      ((pullbackCompiledConstraint w c).qubo.pair (auxIndex n _ i) (auxIndex n _ j)).natAbs≤b) := by
  constructor
  · intro i j
    change Fin c.auxiliaryCount at j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (inputIndex n _ i) (auxIndex n _ j)).natAbs≤b
    by_cases hi : ∃ u, w u=i
    · obtain ⟨u,rfl⟩ := hi
      rw [pullback_primary_mixed_pair_at_injective _ _ _ _ hw]
      exact hb _ _ (by have h:=u.isLt; simp only [inputIndex,auxIndex]; omega)
    · rw [pullback_primary_mixed_pair_outside _ _ _ _ _ _ _ hi]
      exact Nat.zero_le b
  · intro i j hij
    change Fin c.auxiliaryCount at i j
    change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).pair
      (auxIndex n _ i) (auxIndex n _ j)).natAbs≤b
    rw [pullback_primary_auxiliary_pair n k c.auxiliaryCount w c.qubo i j hij]
    exact hb _ _ (by simp only [auxIndex]; omega)

theorem tower_forward4_key_schedule_constraint_private_pair_bounds
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (c : CompiledConstraint (aesExpandedWordCount size*32))
    (hc : c∈aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size) :
    (∀ i : Fin (aesExpandedWordCount size*32), ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs≤98) ∧
    (∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs≤98) := by
  obtain ⟨e,_,rfl⟩ := List.mem_map.mp hc
  exact pullback_compiled_constraint_private_pair_bounds_general (aesKeyScheduleWordWires size e)
    (aes_key_schedule_word_wires_injective size e)
    (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo)
      he size (aesSourceKeyGroupIndex size e)) 98
    (tower_forward4_generated_pair_bound he size hs (aesSourceKeyGroupIndex size e))

theorem tower_forward4_key_schedule_merged_mixed_pair_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (i : Fin (aesExpandedWordCount size*32))
    (j : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size))) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs≤98 := by
  exact constraint_family_mixed_pair_bound_general _ 98
    (fun c hc => (tower_forward4_key_schedule_constraint_private_pair_bounds he size hs c hc).1) i j

theorem tower_forward4_key_schedule_merged_auxiliary_pair_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (i j : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size))) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs≤98 := by
  exact constraint_family_auxiliary_pair_bound_general _ 98
    (fun c hc => (tower_forward4_key_schedule_constraint_private_pair_bounds he size hs c hc).2) i j hij

/-- All upper pairs of the actual merged family, including every shared logical case. -/
theorem tower_forward4_key_schedule_merged_full_pair_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i j : Fin (aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      i.val<j.val → ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair i j).natAbs≤98 := by
  intro i j
  have hc (u : Fin (aesExpandedWordCount size*32)) :
      Fin.castAdd (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)) u=inputIndex _ _ u := rfl
  have ht (u : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size))) :
      Fin.natAdd (aesExpandedWordCount size*32) u=auxIndex _ _ u := rfl
  refine Fin.addCases ?_ ?_ i
  · intro u
    refine Fin.addCases ?_ ?_ j
    · intro v huv
      simp only [hc]
      exact tower_forward4_key_schedule_merged_logical_pair_bound he size hs u v huv
    · intro v _
      simp only [hc,ht]
      exact tower_forward4_key_schedule_merged_mixed_pair_bound he size hs u v
  · intro u
    refine Fin.addCases ?_ ?_ j
    · intro v huv
      have hv:=v.isLt
      change aesExpandedWordCount size*32+u.val<v.val at huv
      omega
    · intro v huv
      have huv' : u.val<v.val := by
        change aesExpandedWordCount size*32+u.val<aesExpandedWordCount size*32+v.val at huv
        omega
      simp only [ht]
      exact tower_forward4_key_schedule_merged_auxiliary_pair_bound he size hs u v huv'

/-- Sharp symmetric maxQ49 for the actual complete basis4 AES128/192 key schedule. -/
theorem tower_forward4_key_schedule_merged_twice_symmetric_maximum
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    (∀ i j : Fin (aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      (if i=j then 2*(constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
          (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear i
       else if i.val<j.val then (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
          (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair i j
       else (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
          (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).pair j i).natAbs≤98) ∧
    (∃ i, 2*(constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear i=98) := by
  obtain ⟨w,hw⟩ := (tower_forward4_key_schedule_merged_diagonal_bound_attained he size hs).2
  have h := coefficient_twice_symmetric_bound_attained _ 49
    (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size))
    (tower_forward4_key_schedule_merged_full_diagonal_bound he size hs)
    (tower_forward4_key_schedule_merged_full_pair_bound he size hs) w hw
  exact ⟨h.1,⟨w,h.2⟩⟩

end CryptoQUBO
