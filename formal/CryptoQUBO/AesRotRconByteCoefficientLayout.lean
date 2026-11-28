module
public import CryptoQUBO.AesWordByteCoefficientLayout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

theorem qubo_lift_full_wires_injective {n k a : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) : Function.Injective (quboLiftWires (a:=a) w) := by
  intro i j h
  have hi := i.isLt
  have hj := j.isLt
  have hv := congrArg Fin.val h
  by_cases hik : i.val<k
  · by_cases hjk : j.val<k
    · simp only [quboLiftWires,dite_eq_left hik,dite_eq_left hjk,inputIndex] at hv
      have he : w ⟨i.val,hik⟩=w ⟨j.val,hjk⟩ := Fin.ext hv
      exact Fin.ext (congrArg (fun u : Fin k => u.val) (hw he))
    · simp only [quboLiftWires,dite_eq_left hik,dite_eq_right hjk,inputIndex,auxIndex] at hv
      have hl := (w ⟨i.val,hik⟩).isLt
      omega
  · by_cases hjk : j.val<k
    · simp only [quboLiftWires,dite_eq_right hik,dite_eq_left hjk,inputIndex,auxIndex] at hv
      have hl := (w ⟨j.val,hjk⟩).isLt
      omega
    · simp only [quboLiftWires,dite_eq_right hik,dite_eq_right hjk,auxIndex] at hv
      apply Fin.ext
      omega

/-- The existing finite64 input-only rotation is a permutation. -/
theorem aes_rot_word_sbox_wires_bijective :
    Function.Bijective aesRotWordSboxWires := by
  change (∀ i j, aesRotWordSboxWires i=aesRotWordSboxWires j → i=j) ∧
    (∀ j, ∃ i, aesRotWordSboxWires i=j)
  constructor <;> decide +kernel

def aesRotRconByteWires (a : Nat) (s : Fin 4) : Fin (16+a) → Fin (64+a*4) :=
  fun u => quboLiftWires aesRotWordSboxWires (quboBlockWires (a:=a) aesWordSboxWires s u)

theorem aes_rot_rcon_byte_wires_joint_injective (a : Nat) (s t : Fin 4)
    (i j : Fin (16+a)) (h : aesRotRconByteWires a s i=aesRotRconByteWires a t j) :
    s=t ∧ i=j := by
  have he := qubo_lift_full_wires_injective aesRotWordSboxWires
    aes_rot_word_sbox_wires_bijective.1 h
  exact aes_word_sbox_full_wires_joint_injective a s t i j he

theorem aes_rot_rcon_byte_wires_injective (a : Nat) (s : Fin 4) :
    Function.Injective (aesRotRconByteWires a s) := by
  intro i j h
  exact (aes_rot_rcon_byte_wires_joint_injective a s s i j h).2

def aesRotRconFullFlags (a : Nat) (c : Assignment 32) : Assignment (64+a*4) :=
  joinAssignment (aesWordOutputFlipFlags c) (coefficientZeroAssignment (a*4))

/-- Each byte's actual Rcon mask is the global output mask restricted to its full wire image. -/
def aesRotRconByteQubo {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) (s : Fin 4) :
    Quadratic (16+a) :=
  termsCompile (complementTerms (fun u => aesRotRconFullFlags a c (aesRotRconByteWires a s u))
    (quadraticTermList q))

def aesRotRconByteAssemblyTerms {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) :
    List (QTerm (64+a*4)) :=
  (List.finRange 4).flatMap (fun s =>
    reindexTerms (aesRotRconByteWires a s) (quadraticTermList (aesRotRconByteQubo q c s)))

/-- Rotation and Rcon distribute over the actual four byte polynomials,including constants. -/
theorem aes_rot_rcon_byte_assembly_eval {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (z : Assignment (64+a*4)) :
    (aesRotSubConstantQubo q c).eval z=
      (termsCompile (aesRotRconByteAssemblyTerms q c)).eval z := by
  rw [aesRotSubConstantQubo,aesWordOutputFlipQubo,flipInputQubo,termsCompile_correct,
    complement_terms_eval,quadratic_term_list_eval]
  rw [aesRotWordSboxQubo,quboLiftQubo,termsCompile_correct,reindex_terms_eval,quadratic_term_list_eval,
    aesWordSboxQubo,quboBlockQubo,termsCompile_correct,quboBlockTerms,flatmap_terms_eval]
  rw [termsCompile_correct,aesRotRconByteAssemblyTerms,flatmap_terms_eval]
  congr 1
  apply List.map_congr_left
  intro s _
  rw [reindex_terms_eval,quadratic_term_list_eval,reindex_terms_eval,quadratic_term_list_eval,
    aesRotRconByteQubo,termsCompile_correct,complement_terms_eval,quadratic_term_list_eval]
  rfl

theorem aes_rot_rcon_byte_linear_sum {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (i : Fin (64+a*4)) :
    (aesRotSubConstantQubo q c).linear i=
      ((List.finRange 4).map (fun s =>
        (termsCompile (reindexTerms (aesRotRconByteWires a s)
          (quadraticTermList (aesRotRconByteQubo q c s)))).linear i)).sum := by
  rw [(quadratic_eval_coefficient_transport _ _ (aes_rot_rcon_byte_assembly_eval q c)).2.1]
  exact terms_compile_linear_flatMap _ _ _

theorem aes_rot_rcon_byte_pair_sum {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (i j : Fin (64+a*4)) (hij : i.val<j.val) :
    (aesRotSubConstantQubo q c).pair i j=
      ((List.finRange 4).map (fun s =>
        (termsCompile (reindexTerms (aesRotRconByteWires a s)
          (quadraticTermList (aesRotRconByteQubo q c s)))).pair i j)).sum := by
  rw [(quadratic_eval_coefficient_transport _ _ (aes_rot_rcon_byte_assembly_eval q c)).2.2 i j hij]
  exact terms_compile_pair_flatMap _ _ _ _


theorem aes_rot_word_output_flags_invariant (c : Assignment 32) :
    (fun i => aesWordOutputFlipFlags c (aesRotWordSboxWires i))=aesWordOutputFlipFlags c := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesRotWordSboxWires,dite_eq_left hi,aesWordOutputFlipFlags,joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [aesRotWordSboxWires,dite_eq_right hi]

def aesRotRconLocalByteFlags (c : Assignment 32) (s : Fin 4) : Assignment 16 :=
  fun i => aesWordOutputFlipFlags c (aesWordSboxWires s i)

theorem aes_rot_rcon_byte_flags_exact (a : Nat) (c : Assignment 32) (s : Fin 4) :
    (fun u => aesRotRconFullFlags a c (aesRotRconByteWires a s u))=
      joinAssignment (aesRotRconLocalByteFlags c s) (coefficientZeroAssignment a) := by
  have hr := qubo_lift_wires_join (a:=a*4) aesRotWordSboxWires
    (aesWordOutputFlipFlags c) (coefficientZeroAssignment (a*4))
  rw [aes_rot_word_output_flags_invariant] at hr
  have hb := qubo_block_wires_join (a:=a) aesWordSboxWires s
    (aesWordOutputFlipFlags c) (coefficientZeroAssignment (a*4))
  funext u
  change joinAssignment (aesWordOutputFlipFlags c) (coefficientZeroAssignment (a*4))
    (quboLiftWires aesRotWordSboxWires (quboBlockWires (a:=a) aesWordSboxWires s u))=_
  rw [congrFun hr (quboBlockWires (a:=a) aesWordSboxWires s u)]
  exact congrFun hb u

theorem aes_rot_rcon_local_byte_qubo_exact {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (s : Fin 4) :
    aesRotRconByteQubo q c s=flipInputQubo 16 a (aesRotRconLocalByteFlags c s) q := by
  unfold aesRotRconByteQubo
  rw [aes_rot_rcon_byte_flags_exact]
  rfl

/-- Each actual Rcon word diagonal is exactly its locally flipped byte diagonal. -/
theorem aes_rot_rcon_linear_at_byte {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (s : Fin 4) (i : Fin (16+a)) :
    (aesRotSubConstantQubo q c).linear (aesRotRconByteWires a s i)=
      (flipInputQubo 16 a (aesRotRconLocalByteFlags c s) q).linear i := by
  rw [aes_rot_rcon_byte_linear_sum]
  have hterm (t : Fin 4) :
      (termsCompile (reindexTerms (aesRotRconByteWires a t)
        (quadraticTermList (aesRotRconByteQubo q c t)))).linear (aesRotRconByteWires a s i)=
        if t=s then (aesRotRconByteQubo q c s).linear i else 0 := by
    by_cases h : t=s
    · subst t
      rw [reindexed_quadratic_linear_at _ (aes_rot_rcon_byte_wires_injective a s)]
      simp only [↓reduceIte]
    · have ho : ¬∃ u, aesRotRconByteWires a t u=aesRotRconByteWires a s i := by
        rintro ⟨u,hu⟩
        exact h (aes_rot_rcon_byte_wires_joint_injective a t s u i hu).1
      rw [reindexed_quadratic_linear_outside _ _ _ ho]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => hterm t)]
  change sumFn 4 (fun t => if t=s then (aesRotRconByteQubo q c s).linear i else 0)=_
  rw [sumFn_single,aes_rot_rcon_local_byte_qubo_exact]

/-- Within-byte Rcon pairs copy the exact locally flipped coefficient. -/
theorem aes_rot_rcon_pair_at_byte {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (s : Fin 4) (i j : Fin (16+a))
    (hij : (aesRotRconByteWires a s i).val<(aesRotRconByteWires a s j).val) :
    (aesRotSubConstantQubo q c).pair (aesRotRconByteWires a s i) (aesRotRconByteWires a s j)=
      quadraticCrossCoefficient (flipInputQubo 16 a (aesRotRconLocalByteFlags c s) q) i j := by
  rw [aes_rot_rcon_byte_pair_sum _ _ _ _ hij]
  have hterm (t : Fin 4) :
      (termsCompile (reindexTerms (aesRotRconByteWires a t)
        (quadraticTermList (aesRotRconByteQubo q c t)))).pair
        (aesRotRconByteWires a s i) (aesRotRconByteWires a s j)=
        if t=s then quadraticCrossCoefficient (aesRotRconByteQubo q c s) i j else 0 := by
    by_cases h : t=s
    · subst t
      rw [reindexed_quadratic_pair_at _ (aes_rot_rcon_byte_wires_injective a s) _ _ _ hij]
      simp only [↓reduceIte]
    · have ho : ¬∃ u, aesRotRconByteWires a t u=aesRotRconByteWires a s i := by
        rintro ⟨u,hu⟩
        exact h (aes_rot_rcon_byte_wires_joint_injective a t s u i hu).1
      rw [reindexed_quadratic_pair_outside_left _ _ _ _ hij ho]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => hterm t)]
  change sumFn 4 (fun t => if t=s then quadraticCrossCoefficient (aesRotRconByteQubo q c s) i j else 0)=_
  rw [sumFn_single,aes_rot_rcon_local_byte_qubo_exact]


theorem aes_rot_rcon_cross_byte_pair_zero {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (s t : Fin 4) (hst : s≠t) (i j : Fin (16+a))
    (hij : (aesRotRconByteWires a s i).val<(aesRotRconByteWires a t j).val) :
    (aesRotSubConstantQubo q c).pair (aesRotRconByteWires a s i) (aesRotRconByteWires a t j)=0 := by
  rw [aes_rot_rcon_byte_pair_sum _ _ _ _ hij]
  have hterm (u : Fin 4) :
      (termsCompile (reindexTerms (aesRotRconByteWires a u)
        (quadraticTermList (aesRotRconByteQubo q c u)))).pair
        (aesRotRconByteWires a s i) (aesRotRconByteWires a t j)=0 := by
    by_cases hu : u=s
    · subst u
      apply reindexed_quadratic_pair_outside_right _ _ _ _ hij
      rintro ⟨v,hv⟩
      exact hst (aes_rot_rcon_byte_wires_joint_injective a s t v j hv).1
    · apply reindexed_quadratic_pair_outside_left _ _ _ _ hij
      rintro ⟨v,hv⟩
      exact hu (aes_rot_rcon_byte_wires_joint_injective a u s v i hv).1
  simp only [List.map_congr_left (fun u _ => hterm u)]
  change sumFn 4 (fun _ => 0)=0
  exact sumFn_zero _

theorem aes_rot_rcon_byte_wires_cover (a : Nat) (i : Fin (64+a*4)) :
    ∃ s : Fin 4, ∃ u : Fin (16+a), aesRotRconByteWires a s u=i := by
  have hfull : ∃ v, quboLiftWires (a:=a*4) aesRotWordSboxWires v=i := by
    by_cases hi : i.val<64
    · obtain ⟨v,hv⟩ := aes_rot_word_sbox_wires_bijective.2 ⟨i.val,hi⟩
      refine ⟨inputIndex 64 (a*4) v,?_⟩
      have hv' := congrArg (fun u : Fin 64 => u.val) hv
      have hw : quboLiftWires (a:=a*4) aesRotWordSboxWires (inputIndex 64 (a*4) v)=
          inputIndex 64 (a*4) (aesRotWordSboxWires v) := by
        unfold quboLiftWires
        split
        · rfl
        · next h => exact False.elim (h v.isLt)
      rw [hw]
      exact Fin.ext hv' 
    · refine ⟨i,?_⟩
      apply Fin.ext
      simp only [quboLiftWires,dite_eq_right hi,auxIndex]
      omega
  obtain ⟨v,hv⟩ := hfull
  obtain ⟨s,u,hu⟩ := aes_word_sbox_full_wires_cover a v
  refine ⟨s,u,?_⟩
  change quboLiftWires aesRotWordSboxWires (quboBlockWires (a:=a) aesWordSboxWires s u)=i
  rw [hu,hv]

theorem aes_rot_rcon_local_flags_input (c : Assignment 32) (s : Fin 4) (i : Fin 8) :
    aesRotRconLocalByteFlags c s (inputIndex 8 8 i)=false := by
  unfold aesRotRconLocalByteFlags aesWordSboxWires
  split
  · exact joinAssignment_input (fun _ => false) c _
  · next h => exact False.elim (h i.isLt)

theorem aes_rot_rcon_local_flags_output (c : Assignment 32) (s : Fin 4) (i : Fin 8) :
    aesRotRconLocalByteFlags c s (auxIndex 8 8 i)=
      c (aesSourceStoredIndex s ⟨7-i.val,by omega⟩) := by
  unfold aesRotRconLocalByteFlags aesWordSboxWires
  split
  · next h => have hi := i.isLt; simp only [auxIndex] at h; omega
  · rw [aesWordOutputFlipFlags,joinAssignment_aux]
    congr 2
    apply Fin.ext
    simp only [auxIndex]
    omega

/-- Full Rcon-word diagonal values come from the four small,locally flipped byte polynomials. -/
theorem aes_rot_rcon_diagonal_values_exact {a : Nat} (q : Quadratic (16+a))
    (c : Assignment 32) (v : Int) :
    (∃ i, (aesRotSubConstantQubo q c).linear i=v) ↔
      ∃ s : Fin 4, ∃ u, (flipInputQubo 16 a (aesRotRconLocalByteFlags c s) q).linear u=v := by
  constructor
  · rintro ⟨i,hi⟩
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
    rw [aes_rot_rcon_linear_at_byte] at hi
    exact ⟨s,u,hi⟩
  · rintro ⟨s,u,hu⟩
    refine ⟨aesRotRconByteWires a s u,?_⟩
    rw [aes_rot_rcon_linear_at_byte]
    exact hu

end CryptoQUBO
