module
public import CryptoQUBO.CurrentOrParagraph
public import CryptoQUBO.ManuscriptEq19Characterization
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

theorem current_paired_nonpower_capacity (cap : Nat)
    (notPower : ∀ width : Nat, cap≠2^width) :
    cap<2^ceilLog2 cap := by
  have hc:=ceilLog2_capacity cap
  have hn:=notPower (ceilLog2 cap)
  omega

theorem current_paired_register_noninjective (cap width : Nat)
    (decode : Assignment width → Int)
    (range : ∀ s, 1≤decode s ∧ decode s≤(cap : Int))
    (excess : cap<2^width) :
    ∃ s t : Assignment width, s≠t ∧ decode s=decode t := by
  classical
  let value (s : Assignment width) : Fin cap :=
    ⟨(decode s-1).toNat,by have h:=range s; omega⟩
  by_contra hn
  have hi : Function.Injective value := by
    intro s t h
    have hv:=congrArg Fin.val h
    change (decode s-1).toNat=(decode t-1).toNat at hv
    have hs:=range s
    have ht:=range t
    have he : decode s=decode t := by omega
    by_contra hst
    exact hn ⟨s,t,hst,he⟩
  have card:=Fintype.card_le_of_injective value hi
  rw [Fintype.card_fin,current_parity_assignment_card] at card
  omega

theorem current_paired_relaxed_register_duplicates (cap : Nat) (positive : 0<cap)
    (notPower : ∀ width : Nat, cap≠2^width) :
    ∃ s t : Assignment (ceilLog2 cap), s≠t ∧
      1+(boundedValue (cap-1) s : Int)=1+(boundedValue (cap-1) t : Int) := by
  apply current_paired_register_noninjective cap (ceilLog2 cap)
    (fun s => 1+(boundedValue (cap-1) s : Int))
  · intro s
    have hb:=boundedValue_bound (cap-1) s
    omega
  · exact current_paired_nonpower_capacity cap notPower

theorem current_paired_duplicate_roots (m : Nat) (decode : Assignment m → Int)
    (s t : Assignment m) (hst : s≠t) (he : decode s=decode t) :
    s≠t ∧ (2*decode s-1=2*decode t-1 ∧ 2*decode s=2*decode t) := by
  exact ⟨hst,by rw [he]; exact ⟨rfl,rfl⟩⟩

theorem current_paired_power_register_unique (width : Nat) :
    Function.Injective (manuscriptEq14 width) := by
  intro s t h
  apply binaryValue_injective width s t
  rw [manuscript_eq14_matches_register,manuscript_eq14_matches_register] at h
  omega

theorem current_paired_singleton_unique (s t : Assignment 0) :
    manuscriptEq14 0 s=1 ∧ s=t := by
  refine ⟨manuscript_eq14_zero_width s,?_⟩
  funext i
  exact Fin.elim0 i

theorem current_paired_literal_integer (n : Nat) {A : Type} (f g : A → Int)
    (x : Assignment n) (s : A) :
    manuscriptEq19Energy n f g x s=
      ((∑ i : Fin n,bit (x i))-f s)*((∑ i : Fin n,bit (x i))-g s) := by
  rw [manuscriptEq19Energy,current_parity_population_literal]

theorem current_paired_affine_compiler_literal (n m : Nat) (f g : Affine m)
    (x : Assignment n) (s : Assignment m) :
    (manuscriptEq19AffineQubo n m f g).eval (joinAssignment x s)=
      ((∑ i : Fin n,bit (x i))-affineEval f s)*
      ((∑ i : Fin n,bit (x i))-affineEval g s) := by
  rw [manuscript_eq19_affine_qubo_join,current_paired_literal_integer]

def currentPairedF1 : Affine 3 :=
  [.constant 1,.linear 2 0,.linear 3 1,.linear 5 2]
def currentPairedF2 : Affine 3 :=
  [.constant 2,.linear 1 0,.linear 2 1,.linear 5 2]

theorem current_paired_F1_printed (s : Assignment 3) :
    affineEval currentPairedF1 s=5*bit (s 2)+3*bit (s 1)+2*bit (s 0)+1 := by
  simp [currentPairedF1,affineEval,linearTermEval]
  ring

theorem current_paired_F2_printed (s : Assignment 3) :
    affineEval currentPairedF2 s=5*bit (s 2)+2*bit (s 1)+bit (s 0)+2 := by
  simp [currentPairedF2,affineEval,linearTermEval]
  ring

theorem current_paired_F1_source (s : Assignment 3) :
    affineEval currentPairedF1 s=correctedOrExampleF1 (s 0) (s 1) (s 2) := by
  rw [current_paired_F1_printed]
  rfl

theorem current_paired_F2_source (s : Assignment 3) :
    affineEval currentPairedF2 s=correctedOrExampleF2 (s 0) (s 1) (s 2) := by
  rw [current_paired_F2_printed]
  rfl

theorem current_paired_example_source_energy (p : Int) (s : Assignment 3) :
    (p-affineEval currentPairedF1 s)*(p-affineEval currentPairedF2 s)=
      correctedOrExampleEnergy p (s 0) (s 1) (s 2) := by
  rw [current_paired_F1_source,current_paired_F2_source]
  rfl

theorem current_paired_example_root_gap :
    manuscriptRootPairGap (affineEval currentPairedF1) (affineEval currentPairedF2) := by
  intro s
  obtain ⟨h1,h2⟩:=correctedOrExample_roots_adjacent (s 0) (s 1) (s 2)
  rw [←current_paired_F1_source,←current_paired_F2_source] at h1 h2
  constructor <;> omega

theorem current_paired_example_positive :
    manuscriptPositiveRootPair (affineEval currentPairedF1) (affineEval currentPairedF2) := by
  intro s
  rw [current_paired_F1_printed,current_paired_F2_printed]
  have h0:=bit_nonnegative (s 0)
  have h1:=bit_nonnegative (s 1)
  have h2:=bit_nonnegative (s 2)
  constructor <;> omega

theorem current_paired_example_root_coverage :
    manuscriptOrRootCoverage 10 (affineEval currentPairedF1) (affineEval currentPairedF2) := by
  intro p hp hpn
  obtain ⟨a,b,c,hz⟩:=(correctedOrExample_encodes_population ⟨p,by omega⟩).mpr hp
  let s : Assignment 3 := Fin.cases a (Fin.cases b (Fin.cases c Fin.elim0))
  have he : correctedOrExampleEnergy (p : Int) (s 0) (s 1) (s 2)=0 := hz
  rw [←current_paired_example_source_energy] at he
  have hr:=(manuscript_eq19_integer_roots_zero _ _ _).mp he
  exact ⟨s,hr.elim (fun h => Or.inl h.symm) (fun h => Or.inr h.symm)⟩

theorem current_paired_example_compiled_OR :
    Encodes (fun (x : Assignment 10) (s : Assignment 3) =>
      (manuscriptEq19AffineQubo 10 3 currentPairedF1 currentPairedF2).eval (joinAssignment x s))
      (fun x => disjunction 10 x=true) := by
  exact manuscript_eq19_affine_or_encodes 10 3 _ _ current_paired_example_root_gap
    current_paired_example_positive current_paired_example_root_coverage

theorem current_paired_example_false_zero_retained :
    publishedAlternativeOr 0 false false false=0 ∧
    correctedOrExampleEnergy 0 false false false=2 := by decide

theorem current_paired_example_coefficient_variation :
    ([2,3,5] : List Int)≠[2,4,2] ∧ ([1,2,5] : List Int)≠[2,4,2] ∧
    1+(4-1-(∑ i : Fin 2,2^i.val))=1 ∧
    1+(5-1-(∑ i : Fin 2,2^i.val))=2 := by decide

theorem current_paired_example_F1_duplicate_witnesses :
    ∃ s t : Assignment 3, s≠t ∧
      affineEval currentPairedF1 s=affineEval currentPairedF1 t := by
  let s : Assignment 3 := Fin.cases false (Fin.cases false (Fin.cases true Fin.elim0))
  let t : Assignment 3 := Fin.cases true (Fin.cases true (Fin.cases false Fin.elim0))
  refine ⟨s,t,?_,?_⟩
  · intro h
    have he:=congrFun h 0
    contradiction
  · decide

theorem current_paired_canonical_cap5_roots (s : Assignment 3) :
    2*(manuscriptEq15 2 5 s : Int)-1=1+2*bit (s 0)+4*bit (s 1)+2*bit (s 2) ∧
    2*(manuscriptEq15 2 5 s : Int)=2+2*bit (s 0)+4*bit (s 1)+2*bit (s 2) := by
  have he:=manuscript_eq15_signed_literal 2 5 (by decide) (manuscriptSplitHighest 2 s)
  change (manuscriptEq15 2 5 s : Int)=_ at he
  simp [manuscriptSplitHighest,Fin.sum_univ_succ] at he
  rw [he]
  constructor <;> ring

end CryptoQUBO
