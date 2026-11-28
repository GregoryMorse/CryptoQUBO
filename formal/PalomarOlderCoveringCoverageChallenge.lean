module
public import Std

/-! For every population target from zero through n - 1, a subset
of the actual descending weight list attains the target or one below it.
The descending loop agrees with the corrected constructive weight recurrence. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem power_two_positive (width : Nat) : 0 < 2 ^ width := by
  induction width with
  | zero => decide
  | succ width ih => simp only [Nat.pow_succ]; omega

theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) := by
  by_cases htwo : 2 ≤ value
  · have hq : 0 < value / 2 := by omega
    obtain ⟨hl, hu⟩ := log2_power_bracket (value / 2) hq
    have he : value.log2 = (value / 2).log2 + 1 := by
      rw [Nat.log2_def, ite_eq_left htwo]
    rw [he]
    simp only [Nat.pow_succ] at hu ⊢
    omega
  · have h1 : value = 1 := by omega
    subst value
    decide
decreasing_by exact Nat.log2_terminates _ htwo

def doublingWeights : Nat → Nat → List Nat
  | 0,_ => []
  | m+1,w => w :: doublingWeights m (2*w)

def correctedCoveringWeights : Nat → Nat → Nat → List Nat
  | 0,_,_ => []
  | m+1,w,c =>
    if c ≤ w then (w+c) :: doublingWeights m (2*w)
    else (2*w) :: correctedCoveringWeights m (2*w) (c-w)

theorem doubling_weights_length (m w : Nat) :
    (doublingWeights m w).length = m := by
  induction m generalizing w with
  | zero => rfl
  | succ m ih => simp [doublingWeights,ih]

theorem corrected_covering_weights_length (m w c : Nat) :
    (correctedCoveringWeights m w c).length = m := by
  induction m generalizing w c with
  | zero => rfl
  | succ m ih =>
    by_cases h : c ≤ w <;>
      simp [correctedCoveringWeights,h,doubling_weights_length,ih]

theorem corrected_covering_weights_permutation (m w c : Nat)
    (hm : 0 < m) (hc : c ≤ w*(2^m-1)) :
    List.Perm (correctedCoveringWeights m w c)
      ((w+c) :: doublingWeights (m-1) (2*w)) := by
  induction m generalizing w c with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      have hcw : c ≤ w := by simpa using hc
      simp [correctedCoveringWeights,hcw,doublingWeights]
    | succ m =>
      by_cases hcw : c ≤ w
      · simp [correctedCoveringWeights,hcw]
      · have hc' : c-w ≤ (2*w)*(2^(m+1)-1) := by
          have hpos := power_two_positive (m+1)
          simp only [Nat.pow_succ] at hc hpos ⊢
          rw [Nat.mul_sub] at hc ⊢
          simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
          omega
        have ht := ih (2*w) (c-w) (by omega) hc'
        have he : 2*w+(c-w) = w+c := by omega
        rw [he] at ht
        simp only [correctedCoveringWeights,hcw,ite_false,Nat.add_sub_cancel,doublingWeights]
        exact (List.Perm.cons (2*w) ht).trans (List.Perm.swap _ _ _)

theorem doubling_weights_sum (m w : Nat) :
    (doublingWeights m w).sum = w*(2^m-1) := by
  induction m generalizing w with
  | zero => simp [doublingWeights]
  | succ m ih =>
    simp only [doublingWeights,List.sum_cons,ih]
    have hp := power_two_positive m
    have hk : 1+2*(2^m-1) = 2^(m+1)-1 := by
      rw [Nat.pow_succ]
      omega
    calc
      w+(2*w)*(2^m-1) = w*(1+2*(2^m-1)) := by
        simp [Nat.mul_add,Nat.mul_assoc,Nat.mul_comm]
      _ = w*(2^(m+1)-1) := by rw [hk]

theorem corrected_covering_weights_sum (m w c : Nat)
    (hm : 0 < m) (hc : c ≤ w*(2^m-1)) :
    (correctedCoveringWeights m w c).sum = w*(2^m-1)+c := by
  have hp := corrected_covering_weights_permutation m w c hm hc
  have hs := hp.sum_nat
  rw [List.sum_cons,doubling_weights_sum] at hs
  have hm' : m-1+1 = m := by omega
  have hpow : 2^m = 2^(m-1)*2 := by
    calc
      2^m = 2^(m-1+1) := by rw [hm']
      _ = 2^(m-1)*2 := Nat.pow_succ ..
  have hpos := power_two_positive (m-1)
  have hk : 1+2*(2^(m-1)-1) = 2^m-1 := by omega
  calc
    (correctedCoveringWeights m w c).sum =
      w+c+(2*w)*(2^(m-1)-1) := hs
    _ = w*(1+2*(2^(m-1)-1))+c := by
      simp only [Nat.mul_add,Nat.mul_one,Nat.mul_assoc,Nat.mul_comm]
      omega
    _ = w*(2^m-1)+c := by rw [hk]

theorem corrected_covering_weight_loop (n : Nat) (hn : 3 ≤ n) :
    (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)).length =
      (n-1).log2 ∧
    List.Perm (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2))
      ((n-2^(n-1).log2) :: doublingWeights ((n-1).log2-1) 2) ∧
    (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)).sum = n-2 := by
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  have hc : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by
    simp only [Nat.pow_succ] at hu
    omega
  have hp := corrected_covering_weights_permutation (n-1).log2 1
    (n-1-2^(n-1).log2) hm hc
  have hs := corrected_covering_weights_sum (n-1).log2 1
    (n-1-2^(n-1).log2) hm hc
  have he : 1+(n-1-2^(n-1).log2) = n-2^(n-1).log2 := by omega
  rw [he] at hp
  exact ⟨corrected_covering_weights_length _ _ _,hp,by omega⟩

theorem corrected_covering_capacity_after_carry (m w c : Nat)
    (hc : c ≤ w*(2^(m+1)-1)) :
    c-w ≤ (2*w)*(2^m-1) := by
  have hpos := power_two_positive m
  simp only [Nat.pow_succ] at hc
  rw [Nat.mul_sub] at hc ⊢
  simp only [Nat.mul_one,Nat.mul_assoc,Nat.mul_left_comm,Nat.mul_comm] at hc ⊢
  omega

def CoveringSelection : List Nat → Nat → Prop
  | [],v => v = 0
  | w::ws,v => CoveringSelection ws v ∨
      ∃ t, CoveringSelection ws t ∧ v = w+t

theorem covering_selection_permutation (ws vs : List Nat) (h : List.Perm ws vs) :
    ∀ v, CoveringSelection ws v ↔ CoveringSelection vs v := by
  induction h with
  | nil => intro v; rfl
  | cons w h ih =>
    intro v
    simp only [CoveringSelection]
    constructor
    · rintro (hv | ⟨t,ht,he⟩)
      · exact Or.inl ((ih v).mp hv)
      · exact Or.inr ⟨t,(ih t).mp ht,he⟩
    · rintro (hv | ⟨t,ht,he⟩)
      · exact Or.inl ((ih v).mpr hv)
      · exact Or.inr ⟨t,(ih t).mpr ht,he⟩
  | swap a b ws =>
    intro v
    simp only [CoveringSelection]
    constructor
    · rintro ((hv | ⟨t,ht,he⟩) | ⟨t,(ht | ⟨u,hu,he'⟩),he⟩)
      · exact Or.inl (Or.inl hv)
      · exact Or.inr ⟨t,Or.inl ht,he⟩
      · exact Or.inl (Or.inr ⟨t,ht,he⟩)
      · exact Or.inr ⟨b+u,Or.inr ⟨u,hu,rfl⟩,by omega⟩
    · rintro ((hv | ⟨t,ht,he⟩) | ⟨t,(ht | ⟨u,hu,he'⟩),he⟩)
      · exact Or.inl (Or.inl hv)
      · exact Or.inr ⟨t,Or.inl ht,he⟩
      · exact Or.inl (Or.inr ⟨t,ht,he⟩)
      · exact Or.inr ⟨a+u,Or.inr ⟨u,hu,rfl⟩,by omega⟩
  | trans h1 h2 ih1 ih2 => intro v; exact (ih1 v).trans (ih2 v)

theorem covering_doubling_selection (m w t : Nat) (ht : t < 2^m) :
    CoveringSelection (doublingWeights m w) (w*t) := by
  induction m generalizing w t with
  | zero =>
    have hz : t = 0 := by simpa using ht
    subst t
    simp [doublingWeights,CoveringSelection]
  | succ m ih =>
    have hq : t/2 < 2^m := by
      simp only [Nat.pow_succ] at ht
      omega
    have htail := ih (2*w) (t/2) hq
    simp only [doublingWeights,CoveringSelection]
    by_cases hr : t%2 = 0
    · apply Or.inl
      have he : t = 2*(t/2) := by omega
      have he' : w*t = (2*w)*(t/2) := by
        calc
          w*t = w*(2*(t/2)) := congrArg (fun z => w*z) he
          _ = (2*w)*(t/2) := by simp only [Nat.mul_comm,Nat.mul_left_comm]
      rwa [← he'] at htail
    · apply Or.inr
      refine ⟨(2*w)*(t/2),htail,?_⟩
      have he : t = 1+2*(t/2) := by omega
      calc
        w*t = w*(1+2*(t/2)) := congrArg (fun z => w*z) he
        _ = w+(2*w)*(t/2) := by
          simp only [Nat.mul_add,Nat.mul_one,Nat.mul_comm,Nat.mul_left_comm]

theorem covering_canonical_adjacent_coverage (k a v : Nat)
    (ha : a ≤ 2*2^k)
    (hv : v ≤ a+2*(2^k-1)+1) :
    ∃ t, CoveringSelection (a::doublingWeights k 2) t ∧ (v=t ∨ v=t+1) := by
  have hp := power_two_positive k
  by_cases hs : v < 2*2^k
  · have hq : v/2 < 2^k := by omega
    refine ⟨2*(v/2),Or.inl (covering_doubling_selection k 2 (v/2) hq),?_⟩
    omega
  · have hq : (v-a)/2 < 2^k := by omega
    refine ⟨a+2*((v-a)/2),
      Or.inr ⟨2*((v-a)/2),covering_doubling_selection k 2 ((v-a)/2) hq,rfl⟩,?_⟩
    omega

theorem older_corrected_covering_selection (n v : Nat) (hn : 3 ≤ n)
    (hv : v ≤ n-1) :
    ∃ t, CoveringSelection
      (correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)) t ∧
      (v=t ∨ v=t+1) := by
  obtain ⟨hl,hu⟩ := log2_power_bracket (n-1) (by omega)
  have hm : 0 < (n-1).log2 := by
    rw [Nat.log2_def,ite_eq_left (by omega)]
    omega
  have he : (n-1).log2-1+1 = (n-1).log2 := by omega
  have hpow : 2^((n-1).log2) = 2*2^((n-1).log2-1) := by
    calc
      2^((n-1).log2) = 2^((n-1).log2-1+1) := congrArg (fun z => 2^z) he.symm
      _ = 2*2^((n-1).log2-1) := by simp only [Nat.pow_succ,Nat.mul_comm]
  have hp := power_two_positive ((n-1).log2-1)
  obtain ⟨t,ht,heq⟩ := covering_canonical_adjacent_coverage
    ((n-1).log2-1) (n-2^(n-1).log2) v (by
      simp only [Nat.pow_succ] at hu
      omega) (by omega)
  have hperm := (corrected_covering_weight_loop n hn).2.1
  exact ⟨t,(covering_selection_permutation _ _ hperm t).mpr ht,heq⟩

def olderComputedCoveringWeights (n : Nat) : List Nat :=
  correctedCoveringWeights (n-1).log2 1 (n-1-2^(n-1).log2)

theorem older_computed_covering_auxiliary_count (n : Nat) :
    (olderComputedCoveringWeights n).length = (n-1).log2 :=
  corrected_covering_weights_length _ _ _

def OlderCoveringSourceState := List Nat × Nat × Nat

def olderCoveringSourceStep (s : OlderCoveringSourceState) : OlderCoveringSourceState :=
  if s.2.2 = 0 then s else
    let w := s.1.getD s.2.1 0
    if w < s.2.2 then
      (s.1.set s.2.1 (2*w), s.2.1-1, s.2.2-w)
    else
      (s.1.set s.2.1 (w+s.2.2), s.2.1, 0)

def olderCoveringSourceRun : Nat → OlderCoveringSourceState → OlderCoveringSourceState
  | 0,s => s
  | fuel+1,s =>
    if s.2.2 = 0 then s else olderCoveringSourceRun fuel (olderCoveringSourceStep s)

def OlderCoveringSourceSafe : Nat → OlderCoveringSourceState → Prop
  | 0,s => s.2.2 = 0
  | fuel+1,s => s.2.2 = 0 ∨
    (s.2.1 < s.1.length ∧
      (s.1.getD s.2.1 0 < s.2.2 → 0 < s.2.1) ∧
      OlderCoveringSourceSafe fuel (olderCoveringSourceStep s))

def olderCoveringSourceInitial (n : Nat) : OlderCoveringSourceState :=
  (((List.range (n-1).log2).reverse.map (fun i => 2^i)),
    (n-1).log2-1, n-1-2^(n-1).log2)

def olderCoveringSourceWeights (n : Nat) : List Nat :=
  (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).1

theorem older_covering_doubling_power_range (m w : Nat) :
    doublingWeights m w = (List.range m).map (fun i => w*2^i) := by
  induction m generalizing w with
  | zero => rfl
  | succ m ih =>
    simp only [doublingWeights, ih, List.range_succ_eq_map, List.map_cons,
      List.map_map, Nat.pow_zero, Nat.mul_one]
    congr 1
    apply List.map_congr_left
    intro i _
    simp [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm]

theorem older_covering_source_run_stopped (fuel : Nat) (s : OlderCoveringSourceState)
    (hs : s.2.2 = 0) : olderCoveringSourceRun fuel s = s := by
  cases fuel <;> simp [olderCoveringSourceRun, hs]

theorem older_covering_source_safe_stopped (fuel : Nat) (s : OlderCoveringSourceState)
    (hs : s.2.2 = 0) : OlderCoveringSourceSafe fuel s := by
  cases fuel <;> simp [OlderCoveringSourceSafe, hs]

theorem older_covering_source_run_model (m w c : Nat) (tail : List Nat)
    (hw : 0 < w) (hc : c ≤ w*(2^m-1)) :
    OlderCoveringSourceSafe m ((doublingWeights m w).reverse ++ tail, m-1, c) ∧
    (olderCoveringSourceRun m ((doublingWeights m w).reverse ++ tail, m-1, c)).1 =
      (correctedCoveringWeights m w c).reverse ++ tail ∧
    (olderCoveringSourceRun m ((doublingWeights m w).reverse ++ tail, m-1, c)).2.2 = 0 := by
  induction m generalizing w c tail with
  | zero =>
    have hc0 : c = 0 := by simpa using hc
    subst c
    simp [OlderCoveringSourceSafe, olderCoveringSourceRun, doublingWeights,
      correctedCoveringWeights]
  | succ m ih =>
    let xs := (doublingWeights m (2*w)).reverse
    let s : OlderCoveringSourceState := (xs ++ w::tail, m, c)
    have hrepr : ((doublingWeights (m+1) w).reverse ++ tail, m+1-1, c) = s := by
      simp [s, xs, doublingWeights, List.reverse_cons, List.append_assoc]
    simp only [hrepr]
    by_cases hc0 : c = 0
    · subst c
      simp [OlderCoveringSourceSafe, olderCoveringSourceRun, s, xs,
        correctedCoveringWeights, List.reverse_cons, List.append_assoc]
    · have hlen : xs.length = m := by simp [xs, doubling_weights_length]
      have hread : s.1.getD s.2.1 0 = w := by
        simp [s, ← hlen]
      have hidx : s.2.1 < s.1.length := by simp [s, hlen]
      by_cases hcw : c ≤ w
      · let post : OlderCoveringSourceState := (xs ++ (w+c)::tail, m, 0)
        have hstep : olderCoveringSourceStep s = post := by
          simp [olderCoveringSourceStep, hc0, s, post,
            show ¬ w < c by omega, ← hlen]
          rfl
        have hrun : olderCoveringSourceRun (m+1) s = post := by
          change (if c = 0 then s else olderCoveringSourceRun m (olderCoveringSourceStep s)) = post
          rw [ite_eq_right hc0, hstep, older_covering_source_run_stopped m post rfl]
        refine ⟨Or.inr ⟨hidx, ?_, ?_⟩, ?_, ?_⟩
        · intro hcarry
          rw [hread] at hcarry
          change w < c at hcarry
          omega
        · rw [hstep]
          exact older_covering_source_safe_stopped m post rfl
        · simp [hrun, post, xs, correctedCoveringWeights, hcw,
            List.reverse_cons, List.append_assoc]
        · simp [hrun, post]
      · have hcarry : w < c := by omega
        have hm : 0 < m := by
          by_cases hm0 : m = 0
          · simp [hm0] at hc
            omega
          · omega
        have hcnext := corrected_covering_capacity_after_carry m w c hc
        let next : OlderCoveringSourceState := (xs ++ (2*w)::tail, m-1, c-w)
        have hnext := ih (2*w) (c-w) ((2*w)::tail) (by omega) hcnext
        have hstep : olderCoveringSourceStep s = next := by
          simp [olderCoveringSourceStep, hc0, s, next, hcarry, ← hlen]
          rfl
        have hrun : olderCoveringSourceRun (m+1) s = olderCoveringSourceRun m next := by
          change (if c = 0 then s else olderCoveringSourceRun m (olderCoveringSourceStep s)) = _
          rw [ite_eq_right hc0, hstep]
        refine ⟨Or.inr ⟨hidx, by intro _; exact hm, ?_⟩, ?_, ?_⟩
        · rw [hstep]
          exact hnext.1
        · simpa [hrun, next, xs, correctedCoveringWeights, hcw,
            List.reverse_cons, List.append_assoc] using hnext.2.1
        · simpa [hrun, next, xs] using hnext.2.2

theorem older_covering_source_initial_reverse (n : Nat) :
    olderCoveringSourceInitial n =
      ((doublingWeights (n-1).log2 1).reverse, (n-1).log2-1, n-1-2^(n-1).log2) := by
  simp [olderCoveringSourceInitial, older_covering_doubling_power_range, List.map_reverse]
  rfl

theorem older_covering_source_loop_contract (n : Nat) (hn : 3 ≤ n) :
    OlderCoveringSourceSafe (n-1).log2 (olderCoveringSourceInitial n) ∧
    (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).2.2 = 0 ∧
    olderCoveringSourceWeights n = (olderComputedCoveringWeights n).reverse ∧
    (olderCoveringSourceWeights n).length = (n-1).log2 ∧
    (olderCoveringSourceWeights n).sum = n-2 := by
  obtain ⟨hl, hu⟩ := log2_power_bracket (n-1) (by omega)
  have hc : n-1-2^(n-1).log2 ≤ 1*(2^(n-1).log2-1) := by
    simp only [Nat.pow_succ] at hu
    omega
  have h := older_covering_source_run_model (n-1).log2 1
    (n-1-2^(n-1).log2) [] (by omega) hc
  have hs : OlderCoveringSourceSafe (n-1).log2 (olderCoveringSourceInitial n) := by
    simpa [older_covering_source_initial_reverse] using h.1
  have hz : (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).2.2 = 0 := by
    simpa [older_covering_source_initial_reverse] using h.2.2
  have hw : olderCoveringSourceWeights n = (olderComputedCoveringWeights n).reverse := by
    simpa [olderCoveringSourceWeights, older_covering_source_initial_reverse,
      olderComputedCoveringWeights] using h.2.1
  refine ⟨hs, hz, hw, ?_, ?_⟩
  · rw [hw, List.length_reverse, older_computed_covering_auxiliary_count]
  · rw [hw, List.sum_reverse]
    exact (corrected_covering_weight_loop n hn).2.2

theorem older_covering_source_coverage (n v : Nat) (hn : 3 ≤ n) (hv : v ≤ n-1) :
    ∃ t, CoveringSelection (olderCoveringSourceWeights n) t ∧ (v=t ∨ v=t+1) := by
  obtain ⟨t, ht, he⟩ := older_corrected_covering_selection n v hn hv
  refine ⟨t, ?_, he⟩
  rw [(older_covering_source_loop_contract n hn).2.2.1]
  exact (covering_selection_permutation _ _ (List.reverse_perm _) t).mpr ht

end CryptoQUBO
