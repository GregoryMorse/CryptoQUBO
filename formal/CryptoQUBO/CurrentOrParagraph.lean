module
public import CryptoQUBO.CurrentParitySource
@[expose] public section
namespace CryptoQUBO
open scoped BigOperators

theorem current_OR_ceil_log_positive (n : Nat) (hn : 2≤n) : 1≤ceilLog2 n := by
  have hc:=ceilLog2_capacity n
  by_cases hz : ceilLog2 n=0
  · rw [hz] at hc
    simp only [Nat.pow_zero] at hc
    omega
  · omega

theorem current_OR_half_capacity_iff (n width : Nat) :
    (n+1)/2≤2^width ↔ n≤2^(width+1) := by
  have hp:=power_two_positive width
  simp only [Nat.pow_succ]
  omega

theorem current_OR_one_bit_saving (n : Nat) (hn : 2≤n) :
    ceilLog2 ((n+1)/2)+1=ceilLog2 n := by
  have positive:=current_OR_ceil_log_positive n hn
  have full:=ceilLog2_capacity n
  have half:=ceilLog2_capacity ((n+1)/2)
  have hl:=ceilLog2_least n (ceilLog2 ((n+1)/2)+1)
    ((current_OR_half_capacity_iff _ _).mp half)
  have hd : n≤2^((ceilLog2 n-1)+1) := by
    have he : (ceilLog2 n-1)+1=ceilLog2 n := by omega
    rw [he]
    exact full
  have hu:=ceilLog2_least ((n+1)/2) (ceilLog2 n-1)
    ((current_OR_half_capacity_iff _ _).mpr hd)
  omega

theorem current_OR_singleton_no_saving :
    ceilLog2 1=0 ∧ ceilLog2 ((1+1)/2)=0 ∧
    ¬(ceilLog2 ((1+1)/2)+1=ceilLog2 1) := by decide

theorem current_OR_zero_widths :
    ceilLog2 0=0 ∧ ceilLog2 ((0+1)/2)=0 := by decide

def currentOrSquareQubo (n : Nat) : Quadratic (n+registerWidth (n-1)) :=
  let d:=affineDifference (populationAffine n (inputIndex n (registerWidth (n-1))))
    ([LTerm.constant 1] ++ boundedAffine (n-1) (auxIndex n (registerWidth (n-1))))
  affineProductQubo d d

theorem current_OR_square_compiler_literal (n : Nat) (x : Assignment n)
    (s : Assignment (registerWidth (n-1))) :
    (currentOrSquareQubo n).eval (joinAssignment x s)=
      ((∑ i : Fin n,bit (x i))-(1+(boundedValue (n-1) s : Int)))^2 := by
  simp only [currentOrSquareQubo,affineProductQubo_correct,affineDifference_eval,
    populationAffine_correct,boundedAffine_correct,joinAssignment_input,joinAssignment_aux,
    affineEval_append,affineEval_cons,affineEval_nil,linearTermEval]
  rw [current_parity_population_literal]
  ring

theorem current_OR_square_encoding (n : Nat) :
    Encodes (fun (x : Assignment n) (s : Assignment (registerWidth (n-1))) =>
      (currentOrSquareQubo n).eval (joinAssignment x s))
      (fun x => disjunction n x=true) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤(currentOrSquareQubo n).eval (joinAssignment x s)
    rw [current_OR_square_compiler_literal,←current_parity_population_literal]
    exact squarePenalty_nonnegative _ _
  · intro x
    rw [←population_positive_iff]
    have hb:=population_bound n x
    constructor
    · rintro ⟨s,hs⟩
      change (currentOrSquareQubo n).eval (joinAssignment x s)=0 at hs
      rw [current_OR_square_compiler_literal,←current_parity_population_literal] at hs
      have he:=(squarePenalty_zero_iff (population n x : Int)
        (1+(boundedValue (n-1) s : Int))).mp hs
      omega
    · intro hp
      obtain ⟨s,hs⟩:=boundedValue_covers (n-1) (population n x-1) (by omega)
      refine ⟨s,?_⟩
      change (currentOrSquareQubo n).eval (joinAssignment x s)=0
      rw [current_OR_square_compiler_literal,←current_parity_population_literal,hs]
      have he : (population n x : Int)-(1+(population n x-1 : Nat))=0 := by omega
      rw [he]
      decide

theorem current_OR_empty_constant (x : Assignment 0) (s : Assignment 0) :
    disjunction 0 x=false ∧ (currentOrSquareQubo 0).eval (joinAssignment x s)=1 := by
  constructor
  · rfl
  · rw [current_OR_square_compiler_literal]
    simp [boundedValue]

theorem current_OR_compiled_width_saving (n : Nat) (hn : 2≤n) :
    registerWidth ((n-1)/2)+1=registerWidth (n-1) ∧
    (n+registerWidth ((n-1)/2))+1=n+registerWidth (n-1) := by
  have he:=(current_parity_half_cap_width n (by omega)).2
  have hs:=current_OR_one_bit_saving n hn
  rw [he]
  change ceilLog2 ((n+1)/2)+1=ceilLog2 n ∧ _
  constructor
  · exact hs
  · change (n+ceilLog2 ((n+1)/2))+1=n+ceilLog2 n
    omega

/-- The competitors have two arbitrary integer roots per auxiliary assignment. -/
theorem current_OR_two_root_capacity_lower (n width : Nat)
    (f g : Assignment width → Int)
    (covers : ∀ t : Fin n, ∃ s, f s=(t.val+1 : Nat) ∨ g s=(t.val+1 : Nat)) :
    ceilLog2 ((n+1)/2)≤width := by
  classical
  let decode (y : Assignment width × Bool) : Int := if y.2 then f y.1 else g y.1
  have hc : ∀ t : Fin n, ∃ y, decode y=(t.val+1 : Nat) := by
    intro t
    obtain ⟨s,hs⟩:=covers t
    rcases hs with hs | hs
    · exact ⟨(s,true),hs⟩
    · exact ⟨(s,false),hs⟩
  let pick (t : Fin n) : Assignment width × Bool := Classical.choose (hc t)
  have hp (t : Fin n) : decode (pick t)=(t.val+1 : Nat) := Classical.choose_spec (hc t)
  have hi : Function.Injective pick := by
    intro a b h
    have hd:=congrArg decode h
    rw [hp,hp] at hd
    apply Fin.ext
    omega
  have card:=Fintype.card_le_of_injective pick hi
  rw [Fintype.card_fin,Fintype.card_prod,current_parity_assignment_card,Fintype.card_bool] at card
  apply ceilLog2_least
  apply (current_OR_half_capacity_iff _ _).mpr
  simpa only [Nat.pow_succ] using card

theorem current_OR_two_root_capacity_attained (n : Nat) (hn : 1≤n) :
    ∃ f g : Assignment (ceilLog2 ((n+1)/2)) → Int,
      (∀ s, 1≤f s ∧ g s=f s+1) ∧
      (∀ t : Fin n, ∃ s, f s=(t.val+1 : Nat) ∨ g s=(t.val+1 : Nat)) := by
  obtain ⟨decode,range,cover⟩:=current_parity_register_capacity_attained ((n+1)/2) (by omega)
  refine ⟨fun s => 2*decode s-1,fun s => 2*decode s,?_,?_⟩
  · intro s
    have hr:=range s
    dsimp only
    omega
  · intro t
    have ht:=t.isLt
    obtain ⟨u,hu,hb,hz⟩:=(correctedOrPairedEnergy_encodes n (t.val+1) (by omega)).mpr (by omega)
    let v : Fin ((n+1)/2) := ⟨u-1,by omega⟩
    obtain ⟨s,hs⟩:=cover v
    have he : decode s=(u : Int) := by
      change decode s=(u-1+1 : Nat) at hs
      omega
    have hr:=(correctedOrPairedEnergy_zero_iff _ _).mp hz
    refine ⟨s,?_⟩
    dsimp only
    rw [he]
    omega

theorem current_OR_two_distinct_roots (t : Int) :
    2*t-1≠2*t ∧ ∀ p : Int, correctedOrPairedEnergy p t=0 ↔ p=2*t-1 ∨ p=2*t := by
  exact ⟨by omega,fun p => correctedOrPairedEnergy_zero_iff p t⟩

theorem current_OR_population_interval_example :
    ∃ q : Quadratic 2,
      Encodes (fun (x : Assignment 2) (s : Assignment 0) => q.eval (joinAssignment x s))
        (fun x => population 2 x≤1) := by
  simpa [ceilLog2,registerWidth] using rangeEncodingTheorem 2 0 1 (by decide) (by decide)

theorem current_OR_shifted_scalar_register_lower (cap width : Nat) (lower : Int)
    (decode : Assignment width → Int)
    (covers : ∀ t : Fin cap, ∃ s, decode s=lower+(t.val : Int)) :
    ceilLog2 cap≤width := by
  apply current_parity_register_lower_bound cap width (fun s => decode s-lower+1)
  intro t
  obtain ⟨s,hs⟩:=covers t
  exact ⟨s,by rw [hs]; omega⟩

theorem current_OR_paired_target_cap_least (n cap : Nat)
    (covers : ∀ p : Nat, 1≤p → p≤n →
      ∃ t : Nat, 1≤t ∧ t≤cap ∧ (p=2*t-1 ∨ p=2*t)) :
    (n+1)/2≤cap := by
  by_cases hn : 1≤n
  · obtain ⟨t,ht,hu,hz⟩:=covers n hn (Nat.le_refl _)
    omega
  · omega

end CryptoQUBO
