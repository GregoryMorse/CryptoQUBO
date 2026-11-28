module
public import CryptoQUBO.CurrentCnfNussleinMixedAssembly
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeSourceRow (isXor : Bool) (inputs : List String) (output : String) : List (Bool × String) :=
  inputs.map (fun name => (false,name))++[(isXor,output)]
def cnfPreludeSourceEqualityCandidate (counter : Int) : String := "a"++toString counter
def cnfPreludeSourceNfCandidate (n : Nat) (counter : Int) (i : Fin (pesProducerWidth n)) : String :=
  "a"++toString (counter+(i.val : Int))

def cnfPreludeSourceRowOperations (limit : Option Nat) (fuel : Nat)
    (state : PesTaggedCallerState) (C : List (Bool × String)) : Option (List PesLiteralCallerOperation) :=
  match limit with
  | none => some [.nf (pesLiteralNfCall C (cnfPreludeSourceNfCandidate C.length state.counter))]
  | some bound =>
    if bound<C.length then
      match fuel with
      | 0 => none
      | fuel+1 =>
        let first := pesLiteralLoopPair state C bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate
        (cnfPreludeSourceRowOperations (some bound) fuel (pesLiteralCallerRun state first)
          (pesLiteralLoopResidual state C bound cnfPreludeSourceEqualityCandidate)).map (fun rest => first++rest)
    else some [.nf (pesLiteralNfCall C (cnfPreludeSourceNfCandidate C.length state.counter))]

theorem current_cnf_prelude_source_row_length (isXor : Bool) (inputs : List String) (output : String) :
    (cnfPreludeSourceRow isXor inputs output).length=inputs.length+1 := by simp [cnfPreludeSourceRow]

theorem current_cnf_prelude_source_row_reserved (isXor : Bool) (inputs : List String) (output : String)
    (used : List String) (hi : ∀ name∈inputs,name∈used) (ho : output∈used) :
    ∀ p∈cnfPreludeSourceRow isXor inputs output,p.2∈used := by
  intro p hp
  rcases List.mem_append.mp hp with h | h
  · obtain ⟨name,hn,rfl⟩ := List.mem_map.mp h
    exact hi name hn
  · have he : p=(isXor,output) := List.mem_singleton.mp h
    subst p
    exact ho

theorem current_cnf_prelude_source_none (fuel : Nat) (state : PesTaggedCallerState) (C : List (Bool × String)) :
    cnfPreludeSourceRowOperations none fuel state C=
      some [.nf (pesLiteralNfCall C (cnfPreludeSourceNfCandidate C.length state.counter))] := by
  cases fuel <;> rfl

theorem current_cnf_prelude_source_trace (bound fuel : Nat) (state : PesTaggedCallerState)
    (C : List (Bool × String)) (operations : List PesLiteralCallerOperation)
    (h : cnfPreludeSourceRowOperations (some bound) fuel state C=some operations) :
    PesLiteralParityTrace bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate state C operations := by
  induction fuel generalizing state C operations with
  | zero =>
    by_cases hb : bound<C.length
    · simp [cnfPreludeSourceRowOperations,hb] at h
    · simp only [cnfPreludeSourceRowOperations,hb,↓reduceIte,Option.some.injEq] at h
      subst operations
      exact .stop state C (by omega)
  | succ fuel ih =>
    by_cases hb : bound<C.length
    · simp only [cnfPreludeSourceRowOperations,hb,↓reduceIte] at h
      obtain ⟨rest,hr,he⟩ := Option.map_eq_some_iff.mp h
      subst operations
      exact .split state C rest hb (ih _ _ _ hr)
    · simp only [cnfPreludeSourceRowOperations,hb,↓reduceIte,Option.some.injEq] at h
      subst operations
      exact .stop state C (by omega)

theorem current_cnf_prelude_source_total (bound fuel : Nat) (hb : 3≤bound)
    (state : PesTaggedCallerState) (C : List (Bool × String)) (hf : C.length≤fuel) :
    ∃ operations,cnfPreludeSourceRowOperations (some bound) fuel state C=some operations := by
  induction fuel generalizing state C with
  | zero =>
    have hn : ¬bound<C.length := by omega
    simp [cnfPreludeSourceRowOperations,hn]
  | succ fuel ih =>
    by_cases hn : bound<C.length
    · have hd : (pesLiteralLoopResidual state C bound cnfPreludeSourceEqualityCandidate).length≤fuel := by
        simp only [pesLiteralLoopResidual,List.length_append,List.length_drop,List.length_singleton]
        omega
      obtain ⟨rest,hr⟩ := ih (pesLiteralCallerRun state
        (pesLiteralLoopPair state C bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate)) _ hd
      exact ⟨pesLiteralLoopPair state C bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate++rest,
        by simp only [cnfPreludeSourceRowOperations,hn,↓reduceIte,hr,Option.map_some]⟩
    · simp [cnfPreludeSourceRowOperations,hn]

end CryptoQUBO
