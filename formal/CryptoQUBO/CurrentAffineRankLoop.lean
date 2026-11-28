module
public import CryptoQUBO.CurrentAffineBasisTransform
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- One finite execution of the original highest-bit XOR reduction. -/
inductive CurrentAffineRankReduction (keys : Finset Nat) (values : Nat → Nat) : Nat → Nat → Prop where
  | stop : (v : Nat) → CurrentAffineRankReduction keys values v v
  | step : ∀ {v r : Nat}, v≠0 → v.log2∈keys →
      CurrentAffineRankReduction keys values (v ^^^ values v.log2) r →
      CurrentAffineRankReduction keys values v r

/-- Dictionary insertion preserves all old entries; source inserts only absent pivots. -/
def currentAffineRankInsert (values : Nat → Nat) (pivot row : Nat) : Nat → Nat :=
  fun i => if i=pivot then row else values i

/-- Successful source executions, including dependent and zero input masks. -/
inductive CurrentAffineRankTrace : List Nat → Finset Nat → (Nat → Nat) → Prop where
  | empty : CurrentAffineRankTrace [] ∅ (fun _ => 0)
  | zero : ∀ {rows : List Nat} {keys : Finset Nat} {values : Nat → Nat} {v : Nat},
      CurrentAffineRankTrace rows keys values →
      CurrentAffineRankReduction keys values v 0 →
      CurrentAffineRankTrace (rows++[v]) keys values
  | insert : ∀ {rows : List Nat} {keys : Finset Nat} {values : Nat → Nat} {v r : Nat},
      CurrentAffineRankTrace rows keys values →
      CurrentAffineRankReduction keys values v r →
      r≠0 → r.log2∉keys →
      CurrentAffineRankTrace (rows++[v]) (insert r.log2 keys)
        (currentAffineRankInsert values r.log2 r)

def currentAffineRankInvariant (width : Nat) (keys : Finset Nat) (values : Nat → Nat) : Prop :=
  ∀ i,i∈keys → i<width ∧ values i≠0 ∧ (values i).log2=i

theorem current_affine_rank_reduction_bound {width : Nat} {keys : Finset Nat}
    {values : Nat → Nat} {v r : Nat}
    (trace : CurrentAffineRankReduction keys values v r)
    (bound : ∀ i,i∈keys → values i<2^width) (hv : v<2^width) : r<2^width := by
  induction trace with
  | stop => exact hv
  | step nonzero present rest ih =>
    exact ih (Nat.xor_lt_two_pow hv (bound _ present))

theorem current_affine_rank_reduction_eval {keys : Finset Nat} {values : Nat → Nat}
    {v r : Nat} (trace : CurrentAffineRankReduction keys values v r)
    (eval : Nat → Bool) (add : ∀ a b,eval (a ^^^ b)=Bool.xor (eval a) (eval b))
    (zero : ∀ i,i∈keys → eval (values i)=false) : eval r=eval v := by
  induction trace with
  | stop => rfl
  | step nonzero present rest ih => rw [ih,add,zero _ present,Bool.xor_false]

theorem current_affine_rank_trace_invariant {rows : List Nat} {keys : Finset Nat}
    {values : Nat → Nat} (trace : CurrentAffineRankTrace rows keys values)
    (width : Nat) (bound : ∀ v,v∈rows → v<2^width) :
    currentAffineRankInvariant width keys values := by
  induction trace with
  | empty => simp [currentAffineRankInvariant]
  | @zero rows keys values v before reduction ih =>
    exact ih (fun a ha => bound a (List.mem_append_left _ ha))
  | @insert rows keys values v r before reduction nonzero absent ih =>
    have old := ih (fun a ha => bound a (List.mem_append_left _ ha))
    have rb : r<2^width := current_affine_rank_reduction_bound reduction
      (fun i hi => (Nat.log2_lt (old i hi).2.1).mp (by rw [(old i hi).2.2];exact (old i hi).1))
      (bound v (by simp))
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · simp only [currentAffineRankInsert,ite_true]
      exact ⟨(Nat.log2_lt nonzero).mpr rb,nonzero,True.intro⟩
    · have ne : i≠r.log2 := by intro h;subst i;exact absent hi
      simpa only [currentAffineRankInsert,ite_eq_right ne] using old i hi

theorem current_affine_rank_trace_eval {rows : List Nat} {keys : Finset Nat}
    {values : Nat → Nat} (trace : CurrentAffineRankTrace rows keys values)
    (eval : Nat → Bool) (add : ∀ a b,eval (a ^^^ b)=Bool.xor (eval a) (eval b))
    (inputs : ∀ v,v∈rows → eval v=false) : ∀ i,i∈keys → eval (values i)=false := by
  induction trace with
  | empty => simp
  | @zero rows keys values v before reduction ih =>
    exact ih (fun a ha => inputs a (List.mem_append_left _ ha))
  | @insert rows keys values v r before reduction nonzero absent ih =>
    have old := ih (fun a ha => inputs a (List.mem_append_left _ ha))
    have hr : eval r=false := (current_affine_rank_reduction_eval reduction eval add old).trans
      (inputs v (by simp))
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · simpa [currentAffineRankInsert] using hr
    · by_cases he : i=r.log2
      · simpa only [currentAffineRankInsert,ite_eq_left he] using hr
      · simpa only [currentAffineRankInsert,ite_eq_right he] using old i hi

theorem current_affine_rank_full_keys {width : Nat} {keys : Finset Nat}
    {values : Nat → Nat} (inv : currentAffineRankInvariant width keys values)
    (full : keys.card=width) : keys=Finset.range width := by
  apply Finset.eq_of_subset_of_card_le
  · intro i hi;exact Finset.mem_range.mpr (inv i hi).1
  · simp [full]

/-- Highest-bit cancellation is strictly decreasing, including arbitrary-width masks. -/
theorem current_affine_rank_xor_decreases {v row : Nat} (nonzero : v≠0)
    (rowNonzero : row≠0) (pivot : row.log2=v.log2) : v ^^^ row<v := by
  apply Nat.lt_of_testBit v.log2
  · have hr : row.testBit v.log2=true := by rw [← pivot];exact Nat.testBit_log2 rowNonzero
    simp only [Nat.testBit_xor,Nat.testBit_log2 nonzero,hr];rfl
  · exact Nat.testBit_log2 nonzero
  · intro j hj
    have hv : v.testBit j=false := Nat.testBit_lt_two_pow
      (lt_of_lt_of_le Nat.lt_log2_self (Nat.pow_le_pow_of_le (by decide) (by omega)))
    have hr : row.testBit j=false := Nat.testBit_lt_two_pow
      (lt_of_lt_of_le Nat.lt_log2_self (Nat.pow_le_pow_of_le (by decide) (by omega)))
    simp [Nat.testBit_xor,hv,hr]

/-- Full original rank-loop acceptance eliminates every bounded linear residual. -/
theorem current_affine_rank_trace_full_sound {rows : List Nat} {keys : Finset Nat}
    {values : Nat → Nat} (trace : CurrentAffineRankTrace rows keys values)
    (width : Nat) (bound : ∀ v,v∈rows → v<2^width) (full : keys.card=width)
    (eval : Nat → Bool) (zero : eval 0=false)
    (add : ∀ a b,eval (a ^^^ b)=Bool.xor (eval a) (eval b))
    (inputs : ∀ v,v∈rows → eval v=false) : ∀ v,v<2^width → eval v=false := by
  have inv := current_affine_rank_trace_invariant trace width bound
  have cover := current_affine_rank_full_keys inv full
  have stored := current_affine_rank_trace_eval trace eval add inputs
  intro v
  induction v using Nat.strong_induction_on with
  | h v ih =>
    intro hv
    by_cases hz : v=0
    · simpa [hz] using zero
    have hp : v.log2∈keys := by rw [cover];exact Finset.mem_range.mpr ((Nat.log2_lt hz).mpr hv)
    have hi := inv _ hp
    have dec : v ^^^ values v.log2<v := current_affine_rank_xor_decreases hz hi.2.1 hi.2.2
    have he := ih _ dec (lt_trans dec hv)
    rw [add,stored _ hp,Bool.xor_false] at he
    exact he

/-- Total highest-bit reducer: each source while-step strictly decreases its Nat mask. -/
def currentAffineRankReduce (width : Nat) (keys : Finset Nat) (values : Nat → Nat)
    (inv : currentAffineRankInvariant width keys values) (v : Nat) : Nat :=
  if _hz : v=0 then 0 else
  if _hp : v.log2∈keys then
    currentAffineRankReduce width keys values inv (v ^^^ values v.log2)
  else v
termination_by v
decreasing_by exact current_affine_rank_xor_decreases _hz (inv _ _hp).2.1 (inv _ _hp).2.2

theorem current_affine_rank_reduce_trace (width : Nat) (keys : Finset Nat) (values : Nat → Nat)
    (inv : currentAffineRankInvariant width keys values) (v : Nat) :
    CurrentAffineRankReduction keys values v (currentAffineRankReduce width keys values inv v) := by
  induction v using Nat.strong_induction_on with
  | h v ih =>
    rw [currentAffineRankReduce]
    split
    · rename_i hz
      subst v
      exact CurrentAffineRankReduction.stop 0
    · rename_i hz
      split
      · rename_i hp
        exact CurrentAffineRankReduction.step hz hp (ih _
          (current_affine_rank_xor_decreases hz (inv _ hp).2.1 (inv _ hp).2.2))
      · exact CurrentAffineRankReduction.stop v

theorem current_affine_rank_reduce_stops (width : Nat) (keys : Finset Nat) (values : Nat → Nat)
    (inv : currentAffineRankInvariant width keys values) (v : Nat) :
    let r := currentAffineRankReduce width keys values inv v
    r=0 ∨ r.log2∉keys := by
  induction v using Nat.strong_induction_on with
  | h v ih =>
    dsimp only
    rw [currentAffineRankReduce]
    split
    · exact Or.inl rfl
    · rename_i hz
      split
      · rename_i hp
        exact ih _ (current_affine_rank_xor_decreases hz (inv _ hp).2.1 (inv _ hp).2.2)
      · rename_i hp
        exact Or.inr hp

/-- Every bounded input list has a terminating complete outer-loop trace. -/
theorem current_affine_rank_trace_exists (width : Nat) (rows : List Nat)
    (bound : ∀ v,v∈rows → v<2^width) :
    ∃ keys values,CurrentAffineRankTrace rows keys values := by
  induction rows using List.reverseRecOn with
  | nil => exact ⟨∅,fun _ => 0,CurrentAffineRankTrace.empty⟩
  | append_singleton rows v ih =>
    obtain ⟨keys,values,trace⟩ := ih (fun a ha => bound a (List.mem_append_left _ ha))
    have inv := current_affine_rank_trace_invariant trace width
      (fun a ha => bound a (List.mem_append_left _ ha))
    have reduction := current_affine_rank_reduce_trace width keys values inv v
    rcases current_affine_rank_reduce_stops width keys values inv v with hz | hp
    · rw [hz] at reduction
      exact ⟨keys,values,CurrentAffineRankTrace.zero trace reduction⟩
    · by_cases hz : currentAffineRankReduce width keys values inv v=0
      · rw [hz] at reduction
        exact ⟨keys,values,CurrentAffineRankTrace.zero trace reduction⟩
      · exact ⟨_,_,CurrentAffineRankTrace.insert trace reduction hz hp⟩

/-- Exact finite bit-mask dot product; no fixed machine-word width. -/
def currentAffineMaskParity : Nat → Nat → (Nat → Bool) → Bool
  | 0,_,_ => false
  | width+1,mask,value => Bool.xor (currentAffineMaskParity width mask value)
      (mask.testBit width && value width)

theorem current_affine_mask_parity_zero (width : Nat) (value : Nat → Bool) :
    currentAffineMaskParity width 0 value=false := by
  induction width with
  | zero => rfl
  | succ width ih => simp [currentAffineMaskParity,ih]

theorem current_affine_mask_parity_xor (width a b : Nat) (value : Nat → Bool) :
    currentAffineMaskParity width (a ^^^ b) value=Bool.xor
      (currentAffineMaskParity width a value) (currentAffineMaskParity width b value) := by
  induction width with
  | zero => rfl
  | succ width ih =>
    simp only [currentAffineMaskParity,ih,Nat.testBit_xor]
    cases currentAffineMaskParity width a value <;> cases currentAffineMaskParity width b value <;>
      cases a.testBit width <;> cases b.testBit width <;> cases value width <;> rfl

theorem current_affine_mask_parity_unit (width i : Nat) (value : Nat → Bool) :
    currentAffineMaskParity width (2^i) value=if i<width then value i else false := by
  induction width with
  | zero => simp [currentAffineMaskParity]
  | succ width ih =>
    rw [currentAffineMaskParity,ih,Nat.testBit_two_pow]
    by_cases he : i=width
    · subst i;simp
    · by_cases hi : i<width
      · simp [he,hi,Nat.lt_succ_of_lt hi]
      · have hn : ¬i<width+1 := by omega
        simp [he,hi,hn]

/-- Original full-rank guard soundness for arbitrary-width Boolean residual vectors. -/
theorem current_affine_rank_guard_residual_zero {rows : List Nat} {keys : Finset Nat}
    {values : Nat → Nat} (trace : CurrentAffineRankTrace rows keys values)
    (width : Nat) (bound : ∀ v,v∈rows → v<2^width) (full : keys.card=width)
    (residual : Nat → Bool)
    (inputs : ∀ v,v∈rows → currentAffineMaskParity width v residual=false) :
    ∀ i,i<width → residual i=false := by
  have hz := current_affine_rank_trace_full_sound trace width bound full
    (fun v => currentAffineMaskParity width v residual)
    (current_affine_mask_parity_zero width residual)
    (fun a b => current_affine_mask_parity_xor width a b residual) inputs
  intro i hi
  have hp : 2^i<2^width := Nat.pow_lt_pow_right (by decide) hi
  have h := hz (2^i) hp
  simpa only [current_affine_mask_parity_unit,ite_eq_left hi] using h

theorem current_affine_mask_parity_zero_vector (width mask : Nat) (value : Nat → Bool)
    (zero : ∀ i,i<width → value i=false) : currentAffineMaskParity width mask value=false := by
  induction width with
  | zero => rfl
  | succ width ih =>
    rw [currentAffineMaskParity,ih (fun i hi => zero i (Nat.lt_succ_of_lt hi)),zero width (by omega)]
    simp only [Bool.and_false,Bool.xor_false]

theorem current_affine_rank_guard_zero_iff {rows : List Nat} {keys : Finset Nat}
    {values : Nat → Nat} (trace : CurrentAffineRankTrace rows keys values)
    (width : Nat) (bound : ∀ v,v∈rows → v<2^width) (full : keys.card=width)
    (residual : Nat → Bool) :
    (∀ v,v∈rows → currentAffineMaskParity width v residual=false) ↔
      ∀ i,i<width → residual i=false := by
  constructor
  · exact current_affine_rank_guard_residual_zero trace width bound full residual
  · intro hz v _
    exact current_affine_mask_parity_zero_vector width v residual hz

end CryptoQUBO
