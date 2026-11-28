module
public import CryptoQUBO.AesRconCoefficientFormula
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

theorem reindexed_quadratic_eq_pullback_zero {n k : Nat} (w : Fin k → Fin n)
    (q : Quadratic k) :
    termsCompile (reindexTerms w (quadraticTermList q))=pullbackPrimaryQubo n k 0 w q := by
  have hw : pullbackPrimaryWires n k 0 w=w := by
    funext i
    have hi : i.val<k := i.isLt
    simp only [pullbackPrimaryWires,dite_eq_left hi,inputIndex]
    rfl
  unfold pullbackPrimaryQubo
  rw [hw]

theorem reindexed_quadratic_linear_at {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic k) (i : Fin k) :
    (termsCompile (reindexTerms w (quadraticTermList q))).linear (w i)=q.linear i := by
  rw [reindexed_quadratic_eq_pullback_zero]
  exact pullback_primary_linear_at_injective n k 0 w hw q i

theorem reindexed_quadratic_linear_outside {n k : Nat} (w : Fin k → Fin n)
    (q : Quadratic k) (i : Fin n) (hi : ¬∃ u, w u=i) :
    (termsCompile (reindexTerms w (quadraticTermList q))).linear i=0 := by
  rw [reindexed_quadratic_eq_pullback_zero]
  exact pullback_primary_linear_outside_image n k 0 w q i hi

theorem reindexed_quadratic_pair_at {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic k) (i j : Fin k)
    (hij : (w i).val<(w j).val) :
    (termsCompile (reindexTerms w (quadraticTermList q))).pair (w i) (w j)=
      quadraticCrossCoefficient q i j := by
  rw [reindexed_quadratic_eq_pullback_zero]
  exact pullback_primary_pair_at_injective n k 0 w hw q i j hij

theorem reindexed_quadratic_pair_outside_left {n k : Nat} (w : Fin k → Fin n)
    (q : Quadratic k) (i j : Fin n) (hij : i.val<j.val) (hi : ¬∃ u, w u=i) :
    (termsCompile (reindexTerms w (quadraticTermList q))).pair i j=0 := by
  rw [reindexed_quadratic_eq_pullback_zero]
  exact pullback_primary_pair_outside_left n k 0 w q i j hij hi

theorem reindexed_quadratic_pair_outside_right {n k : Nat} (w : Fin k → Fin n)
    (q : Quadratic k) (i j : Fin n) (hij : i.val<j.val) (hj : ¬∃ u, w u=j) :
    (termsCompile (reindexTerms w (quadraticTermList q))).pair i j=0 := by
  rw [reindexed_quadratic_eq_pullback_zero]
  exact pullback_primary_pair_outside_right n k 0 w q i j hij hj

theorem terms_compile_linear_flatMap {α : Type} {n : Nat} (ls : List α)
    (ts : α → List (QTerm n)) (i : Fin n) :
    (termsCompile (ls.flatMap ts)).linear i=
      (ls.map (fun x => (termsCompile (ts x)).linear i)).sum := by
  induction ls with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.flatMap_cons,terms_compile_linear_append,List.map_cons,List.sum_cons,ih]

theorem terms_compile_pair_flatMap {α : Type} {n : Nat} (ls : List α)
    (ts : α → List (QTerm n)) (i j : Fin n) :
    (termsCompile (ls.flatMap ts)).pair i j=
      (ls.map (fun x => (termsCompile (ts x)).pair i j)).sum := by
  induction ls with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.flatMap_cons,terms_compile_pair_append,List.map_cons,List.sum_cons,ih]

theorem aes_word_sbox_wire_value (slot : Fin 4) (i : Fin 16) :
    (aesWordSboxWires slot i).val=if i.val<8 then 8*slot.val+(7-i.val)
      else 32+8*slot.val+(15-i.val) := by
  simp only [aesWordSboxWires]
  split
  · rfl
  · simp only [auxIndex,aesSourceStoredIndex]
    omega

/-- Byte input/output wires belong to exactly one byte slot,including bit reversal. -/
theorem aes_word_sbox_wires_joint_injective (s t : Fin 4) (i j : Fin 16)
    (h : aesWordSboxWires s i=aesWordSboxWires t j) : s=t ∧ i=j := by
  have hv := congrArg Fin.val h
  rw [aes_word_sbox_wire_value,aes_word_sbox_wire_value] at hv
  have hs := s.isLt
  have ht := t.isLt
  have hi := i.isLt
  have hj := j.isLt
  split_ifs at hv <;> constructor <;> apply Fin.ext <;> omega

/-- Private byte auxiliaries also retain a unique slot and local coordinate. -/
theorem aes_word_sbox_full_wires_joint_injective (a : Nat) (s t : Fin 4)
    (i j : Fin (16+a))
    (h : quboBlockWires (a:=a) aesWordSboxWires s i=quboBlockWires aesWordSboxWires t j) :
    s=t ∧ i=j := by
  have hi := i.isLt
  have hj := j.isLt
  by_cases hi16 : i.val<16
  · by_cases hj16 : j.val<16
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_left hi16,dite_eq_left hj16,inputIndex] at hv
      have he : aesWordSboxWires s ⟨i.val,hi16⟩=aesWordSboxWires t ⟨j.val,hj16⟩ := Fin.ext hv
      obtain ⟨hst,hij⟩ := aes_word_sbox_wires_joint_injective s t _ _ he
      exact ⟨hst,Fin.ext (congrArg (fun u : Fin 16 => u.val) hij)⟩
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_left hi16,dite_eq_right hj16,inputIndex,auxIndex] at hv
      have hl := (aesWordSboxWires s ⟨i.val,hi16⟩).isLt
      omega
  · by_cases hj16 : j.val<16
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_right hi16,dite_eq_left hj16,inputIndex,auxIndex] at hv
      have hl := (aesWordSboxWires t ⟨j.val,hj16⟩).isLt
      omega
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_right hi16,dite_eq_right hj16,auxIndex] at hv
      have he : quboBlockAuxIndex s (⟨i.val-16,by omega⟩ : Fin a)=
          quboBlockAuxIndex t (⟨j.val-16,by omega⟩ : Fin a) := by
        apply Fin.ext
        omega
      obtain ⟨hst,hij⟩ := qubo_block_aux_index_injective s t _ _ he
      refine ⟨hst,Fin.ext ?_⟩
      have he : i.val-16=j.val-16 := congrArg (fun u : Fin a => u.val) hij
      omega


theorem aes_word_sbox_full_wires_injective (a : Nat) (s : Fin 4) :
    Function.Injective (quboBlockWires (a:=a) aesWordSboxWires s) := by
  intro i j h
  exact (aes_word_sbox_full_wires_joint_injective a s s i j h).2

theorem aes_word_sbox_other_slot_outside (a : Nat) (s t : Fin 4) (hst : s≠t)
    (i : Fin (16+a)) :
    ¬∃ j, quboBlockWires (a:=a) aesWordSboxWires t j=quboBlockWires aesWordSboxWires s i := by
  rintro ⟨j,hj⟩
  exact hst (aes_word_sbox_full_wires_joint_injective a t s j i hj).1.symm

/-- The actual word compiler is a coefficient sum of its four byte polynomial lifts. -/
theorem aes_word_sbox_linear_sum {a : Nat} (q : Quadratic (16+a)) (i : Fin (64+a*4)) :
    (aesWordSboxQubo q).linear i=
      ((List.finRange 4).map (fun s =>
        (termsCompile (reindexTerms (quboBlockWires (a:=a) aesWordSboxWires s)
          (quadraticTermList q))).linear i)).sum := by
  exact terms_compile_linear_flatMap _ _ _

theorem aes_word_sbox_pair_sum {a : Nat} (q : Quadratic (16+a)) (i j : Fin (64+a*4)) :
    (aesWordSboxQubo q).pair i j=
      ((List.finRange 4).map (fun s =>
        (termsCompile (reindexTerms (quboBlockWires (a:=a) aesWordSboxWires s)
          (quadraticTermList q))).pair i j)).sum := by
  exact terms_compile_pair_flatMap _ _ _ _

/-- Every actual byte-slot diagonal is copied exactly,without overlap multiplicity. -/
theorem aes_word_sbox_linear_at_byte {a : Nat} (q : Quadratic (16+a))
    (s : Fin 4) (i : Fin (16+a)) :
    (aesWordSboxQubo q).linear (quboBlockWires (a:=a) aesWordSboxWires s i)=q.linear i := by
  rw [aes_word_sbox_linear_sum]
  have hterm (t : Fin 4) :
      (termsCompile (reindexTerms (quboBlockWires (a:=a) aesWordSboxWires t)
        (quadraticTermList q))).linear (quboBlockWires (a:=a) aesWordSboxWires s i)=
        if t=s then q.linear i else 0 := by
    by_cases h : t=s
    · subst t
      rw [reindexed_quadratic_linear_at _ (aes_word_sbox_full_wires_injective a s)]
      simp only [↓reduceIte]
    · rw [reindexed_quadratic_linear_outside _ _ _
        (aes_word_sbox_other_slot_outside a s t (Ne.symm h) i)]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => hterm t)]
  change sumFn 4 (fun t => if t=s then q.linear i else 0)=q.linear i
  exact sumFn_single _ _ _

/-- Pairs in one byte slot keep their local coefficient,with reversal handled exactly. -/
theorem aes_word_sbox_pair_at_byte {a : Nat} (q : Quadratic (16+a))
    (s : Fin 4) (i j : Fin (16+a))
    (hij : (quboBlockWires (a:=a) aesWordSboxWires s i).val<
      (quboBlockWires aesWordSboxWires s j).val) :
    (aesWordSboxQubo q).pair (quboBlockWires (a:=a) aesWordSboxWires s i)
      (quboBlockWires aesWordSboxWires s j)=quadraticCrossCoefficient q i j := by
  rw [aes_word_sbox_pair_sum]
  have hterm (t : Fin 4) :
      (termsCompile (reindexTerms (quboBlockWires (a:=a) aesWordSboxWires t)
        (quadraticTermList q))).pair (quboBlockWires (a:=a) aesWordSboxWires s i)
        (quboBlockWires aesWordSboxWires s j)=
        if t=s then quadraticCrossCoefficient q i j else 0 := by
    by_cases h : t=s
    · subst t
      rw [reindexed_quadratic_pair_at _ (aes_word_sbox_full_wires_injective a s) _ _ _ hij]
      simp only [↓reduceIte]
    · rw [reindexed_quadratic_pair_outside_left _ _ _ _ hij
        (aes_word_sbox_other_slot_outside a s t (Ne.symm h) i)]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => hterm t)]
  change sumFn 4 (fun t => if t=s then quadraticCrossCoefficient q i j else 0)=_
  exact sumFn_single _ _ _

/-- No coefficient connects distinct byte slots,even for private byte auxiliaries. -/
theorem aes_word_sbox_cross_byte_pair_zero {a : Nat} (q : Quadratic (16+a))
    (s t : Fin 4) (hst : s≠t) (i j : Fin (16+a))
    (hij : (quboBlockWires (a:=a) aesWordSboxWires s i).val<
      (quboBlockWires aesWordSboxWires t j).val) :
    (aesWordSboxQubo q).pair (quboBlockWires (a:=a) aesWordSboxWires s i)
      (quboBlockWires aesWordSboxWires t j)=0 := by
  rw [aes_word_sbox_pair_sum]
  have hterm (u : Fin 4) :
      (termsCompile (reindexTerms (quboBlockWires (a:=a) aesWordSboxWires u)
        (quadraticTermList q))).pair (quboBlockWires (a:=a) aesWordSboxWires s i)
        (quboBlockWires aesWordSboxWires t j)=0 := by
    by_cases hu : u=s
    · subst u
      exact reindexed_quadratic_pair_outside_right _ _ _ _ hij
        (aes_word_sbox_other_slot_outside a t s (Ne.symm hst) j)
    · exact reindexed_quadratic_pair_outside_left _ _ _ _ hij
        (aes_word_sbox_other_slot_outside a s u (Ne.symm hu) i)
  simp only [List.map_congr_left (fun u _ => hterm u)]
  change sumFn 4 (fun _ => 0)=0
  exact sumFn_zero _


/-- The four byte images cover every actual word variable,including the a=0 boundary. -/
theorem aes_word_sbox_full_wires_cover (a : Nat) (i : Fin (64+a*4)) :
    ∃ s : Fin 4, ∃ u : Fin (16+a), quboBlockWires (a:=a) aesWordSboxWires s u=i := by
  have hi := i.isLt
  by_cases h32 : i.val<32
  · let s : Fin 4 := ⟨i.val/8,by omega⟩
    let u : Fin (16+a) := ⟨7-i.val%8,by omega⟩
    have hu : u.val<16 := by dsimp only [u]; omega
    refine ⟨s,u,?_⟩
    apply Fin.ext
    simp only [quboBlockWires,dite_eq_left hu,inputIndex]
    rw [aes_word_sbox_wire_value]
    dsimp only [s,u]
    split_ifs <;> omega
  · by_cases h64 : i.val<64
    · let s : Fin 4 := ⟨(i.val-32)/8,by omega⟩
      let u : Fin (16+a) := ⟨15-(i.val-32)%8,by omega⟩
      have hu : u.val<16 := by dsimp only [u]; omega
      refine ⟨s,u,?_⟩
      apply Fin.ext
      simp only [quboBlockWires,dite_eq_left hu,inputIndex]
      rw [aes_word_sbox_wire_value]
      dsimp only [s,u]
      split_ifs <;> omega
    · have ha : 0<a := by omega
      have hb : i.val-64<a*4 := by omega
      let s : Fin 4 := ⟨(i.val-64)/a,(Nat.div_lt_iff_lt_mul ha).mpr (by omega)⟩
      let u : Fin (16+a) := ⟨16+(i.val-64)%a,by have h:=Nat.mod_lt (i.val-64) ha; omega⟩
      have hu : ¬u.val<16 := by dsimp only [u]; omega
      have hd := Nat.div_add_mod (i.val-64) a
      refine ⟨s,u,?_⟩
      apply Fin.ext
      simp only [quboBlockWires,dite_eq_right hu,auxIndex,quboBlockAuxIndex,s,u]
      omega


/-- The actual four-byte word has precisely the byte polynomial's diagonal values. -/
theorem aes_word_sbox_diagonal_values_exact {a : Nat} (q : Quadratic (16+a)) (v : Int) :
    (∃ i, (aesWordSboxQubo q).linear i=v) ↔ ∃ u, q.linear u=v := by
  constructor
  · rintro ⟨i,hi⟩
    obtain ⟨s,u,rfl⟩ := aes_word_sbox_full_wires_cover a i
    rw [aes_word_sbox_linear_at_byte] at hi
    exact ⟨u,hi⟩
  · rintro ⟨u,hu⟩
    refine ⟨quboBlockWires (a:=a) aesWordSboxWires 0 u,?_⟩
    rw [aes_word_sbox_linear_at_byte]
    exact hu

end CryptoQUBO
