module
public import CryptoQUBO.CurrentPesCallerState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesNameLengthBound (used : List String) : Nat :=
  used.foldr (fun s n => max s.length n) 0

def pesFreshNameFuel (used : List String) (candidate : String) : Nat → String
  | 0 => candidate
  | fuel+1 => if candidate ∈ used then
      pesFreshNameFuel used (candidate.push '_') fuel else candidate

def pesFreshName (used : List String) (candidate : String) : String :=
  pesFreshNameFuel used candidate (pesNameLengthBound used + 1)

theorem current_pes_fresh_length_bound (used : List String) (s : String)
    (hs : s ∈ used) : s.length ≤ pesNameLengthBound used := by
  induction used with
  | nil => simp at hs
  | cons u us ih =>
    rcases List.mem_cons.mp hs with he | hm
    · subst s; exact le_max_left _ _
    · exact le_trans (ih hm) (le_max_right _ _)

theorem current_pes_fresh_fuel_unused (used : List String) (candidate : String)
    (fuel : Nat) (h : ∀ s ∈ used, s.length < candidate.length + fuel) :
    pesFreshNameFuel used candidate fuel ∉ used := by
  induction fuel generalizing candidate with
  | zero =>
    intro hm
    have hb := h candidate hm
    simp at hb
  | succ fuel ih =>
    by_cases hm : candidate ∈ used
    · simp only [pesFreshNameFuel, hm, ↓reduceIte]
      apply ih
      intro s hs
      have hb := h s hs
      simp only [String.length_push]
      omega
    · simpa [pesFreshNameFuel, hm] using hm

theorem current_pes_fresh_unused (used : List String) (candidate : String) :
    pesFreshName used candidate ∉ used := by
  apply current_pes_fresh_fuel_unused
  intro s hs
  have hb := current_pes_fresh_length_bound used s hs
  omega

theorem current_pes_fresh_fuel_preserves_free (used : List String) (candidate : String)
    (fuel : Nat) (hm : candidate ∉ used) :
    pesFreshNameFuel used candidate fuel = candidate := by
  cases fuel <;> simp [pesFreshNameFuel, hm]

theorem current_pes_fresh_preserves_free (used : List String) (candidate : String)
    (hm : candidate ∉ used) : pesFreshName used candidate = candidate := by
  exact current_pes_fresh_fuel_preserves_free used candidate _ hm

theorem current_pes_fresh_sequential_distinct (used : List String) (a b : String) :
    pesFreshName (pesFreshName used a :: used) b ≠ pesFreshName used a := by
  have hf := current_pes_fresh_unused (pesFreshName used a :: used) b
  intro he
  apply hf
  simp [he]

inductive PesFreshNameLoop (used : List String) : String → String → Prop
  | stop (candidate : String) (h : candidate ∉ used) :
      PesFreshNameLoop used candidate candidate
  | step (candidate result : String) (h : candidate ∈ used)
      (tail : PesFreshNameLoop used (candidate.push '_') result) :
      PesFreshNameLoop used candidate result

theorem current_pes_fresh_fuel_loop (used : List String) (candidate : String)
    (fuel : Nat) (h : ∀ s ∈ used, s.length < candidate.length + fuel) :
    PesFreshNameLoop used candidate (pesFreshNameFuel used candidate fuel) := by
  induction fuel generalizing candidate with
  | zero =>
    apply PesFreshNameLoop.stop
    intro hm
    have hb := h candidate hm
    simp at hb
  | succ fuel ih =>
    by_cases hm : candidate ∈ used
    · simp only [pesFreshNameFuel, hm, ↓reduceIte]
      apply PesFreshNameLoop.step candidate _ hm
      apply ih
      intro s hs
      have hb := h s hs
      simp only [String.length_push]
      omega
    · simpa [pesFreshNameFuel, hm] using PesFreshNameLoop.stop candidate hm

theorem current_pes_fresh_loop_terminates (used : List String) (candidate : String) :
    PesFreshNameLoop used candidate (pesFreshName used candidate) := by
  apply current_pes_fresh_fuel_loop
  intro s hs
  have hb := current_pes_fresh_length_bound used s hs
  omega

theorem current_pes_fresh_loop_unique (used : List String) (candidate a b : String)
    (ha : PesFreshNameLoop used candidate a) (hb : PesFreshNameLoop used candidate b) :
    a = b := by
  induction ha with
  | stop candidate h =>
    cases hb with
    | stop => rfl
    | step _ _ hm _ => exact False.elim (h hm)
  | step candidate result h tail ih =>
    cases hb with
    | stop _ hm => exact False.elim (hm h)
    | step _ _ _ ht => exact ih ht

theorem current_pes_fresh_loop_exact (used : List String) (candidate result : String) :
    PesFreshNameLoop used candidate result ↔ result = pesFreshName used candidate := by
  constructor
  · intro h
    exact current_pes_fresh_loop_unique used candidate result _ h
      (current_pes_fresh_loop_terminates used candidate)
  · intro h
    rw [h]
    exact current_pes_fresh_loop_terminates used candidate

def pesFreshNameBlock (used : List String) : List String → List String
  | [] => []
  | candidate :: rest =>
      let name := pesFreshName used candidate
      name :: pesFreshNameBlock (name :: used) rest

theorem current_pes_fresh_block_length (used candidates : List String) :
    (pesFreshNameBlock used candidates).length = candidates.length := by
  induction candidates generalizing used with
  | nil => rfl
  | cons c cs ih => simp [pesFreshNameBlock, ih]

theorem current_pes_fresh_block_disjoint (used candidates : List String) :
    ∀ name ∈ pesFreshNameBlock used candidates, name ∉ used := by
  induction candidates generalizing used with
  | nil => simp [pesFreshNameBlock]
  | cons c cs ih =>
    intro name hn
    simp only [pesFreshNameBlock, List.mem_cons] at hn
    rcases hn with he | ht
    · subst name
      exact current_pes_fresh_unused used c
    · have hf := ih (pesFreshName used c :: used) name ht
      intro hu
      exact hf (List.mem_cons_of_mem _ hu)

theorem current_pes_fresh_block_nodup (used candidates : List String) :
    (pesFreshNameBlock used candidates).Nodup := by
  induction candidates generalizing used with
  | nil => simp [pesFreshNameBlock]
  | cons c cs ih =>
    simp only [pesFreshNameBlock, List.nodup_cons]
    constructor
    · intro hm
      have hf := current_pes_fresh_block_disjoint (pesFreshName used c :: used) cs
        (pesFreshName used c) hm
      exact hf (List.mem_cons_self)
    · exact ih _

def pesFreshAuxLabels {m : Nat} (used : List String) (candidates : Fin m → String)
    (j : Fin m) : String :=
  (pesFreshNameBlock used (List.ofFn candidates)).get
    ⟨j.val, by rw [current_pes_fresh_block_length, List.length_ofFn]; exact j.isLt⟩

theorem current_pes_fresh_aux_injective {m : Nat} (used : List String)
    (candidates : Fin m → String) : Function.Injective (pesFreshAuxLabels used candidates) := by
  intro i j he
  have hi := List.nodup_iff_injective_get.mp
    (current_pes_fresh_block_nodup used (List.ofFn candidates))
  have hv := congrArg Fin.val (hi he)
  exact Fin.ext hv

theorem current_pes_fresh_aux_disjoint {m : Nat} (used : List String)
    (candidates : Fin m → String) (j : Fin m) : pesFreshAuxLabels used candidates j ∉ used := by
  apply current_pes_fresh_block_disjoint used (List.ofFn candidates)
  exact List.get_mem _ _

noncomputable def pesFreshNamedExtend {m : Nat} (used : List String)
    (candidates : Fin m → String) (original : String → Bool) (bits : Assignment m)
    (name : String) : Bool :=
  if h : ∃ j, pesFreshAuxLabels used candidates j = name then bits (Classical.choose h)
  else original name

theorem current_pes_fresh_named_extend_aux {m : Nat} (used : List String)
    (candidates : Fin m → String) (original : String → Bool) (bits : Assignment m)
    (j : Fin m) :
    pesFreshNamedExtend used candidates original bits (pesFreshAuxLabels used candidates j) = bits j := by
  classical
  have h : ∃ i, pesFreshAuxLabels used candidates i = pesFreshAuxLabels used candidates j := ⟨j, rfl⟩
  have he : Classical.choose h = j :=
    current_pes_fresh_aux_injective used candidates (Classical.choose_spec h)
  simp [pesFreshNamedExtend, h, he]

theorem current_pes_fresh_named_extend_used {m : Nat} (used : List String)
    (candidates : Fin m → String) (original : String → Bool) (bits : Assignment m)
    (name : String) (hn : name ∈ used) :
    pesFreshNamedExtend used candidates original bits name = original name := by
  classical
  have h : ¬∃ j, pesFreshAuxLabels used candidates j = name := by
    rintro ⟨j, he⟩
    exact current_pes_fresh_aux_disjoint used candidates j (he.symm ▸ hn)
  simp [pesFreshNamedExtend, h]

def pesFreshNamedOutputEnergy {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String)
    (inputs : Fin k → String) (output : String) (isXor : Bool) (x : String → Bool) : Int :=
  pesProducerActualEnergy (k+1)
    (population (k+1) (pesCallerOutputRow isXor (fun i => x (inputs i)) (x output)))
    (fun j => x (pesFreshAuxLabels used candidates j))

theorem current_pes_fresh_named_output_zero_set {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String)
    (inputs : Fin k → String) (output : String) (isXor : Bool) (original : String → Bool)
    (hi : ∀ i, inputs i ∈ used) (ho : output ∈ used) :
    (∃ x : String → Bool, (∀ name ∈ used, x name = original name) ∧
      pesFreshNamedOutputEnergy used candidates inputs output isXor x = 0) ↔
      pesCallerOutputRelation isXor (fun i => original (inputs i)) (original output) := by
  constructor
  · rintro ⟨x, hp, hz⟩
    have hin : (fun i => x (inputs i)) = (fun i => original (inputs i)) := by
      funext i; exact hp _ (hi i)
    have hout := hp output ho
    unfold pesFreshNamedOutputEnergy at hz
    rw [hin, hout] at hz
    exact (current_pes_caller_output_zero_set isXor _ _).mp ⟨_, hz⟩
  · intro hr
    obtain ⟨bits, hb⟩ := (current_pes_caller_output_zero_set isXor _ _).mpr hr
    let x := pesFreshNamedExtend used candidates original bits
    have hp : ∀ name ∈ used, x name = original name := by
      intro name hn; exact current_pes_fresh_named_extend_used used candidates original bits name hn
    have hin : (fun i => x (inputs i)) = (fun i => original (inputs i)) := by
      funext i; exact hp _ (hi i)
    have haux : (fun j => x (pesFreshAuxLabels used candidates j)) = bits := by
      funext j; exact current_pes_fresh_named_extend_aux used candidates original bits j
    refine ⟨x, hp, ?_⟩
    unfold pesFreshNamedOutputEnergy
    rw [hin, hp output ho, haux]
    exact hb

end CryptoQUBO
