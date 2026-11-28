module
public import CryptoQUBO.CurrentPesProducerPacket
public import CryptoQUBO.CurrentPesCallerState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesCallerSignedCount (C : List (Bool × String)) (sol : String → Bool) : Nat :=
  (C.map (fun v=>if v.1 then 1-natBit (sol v.2) else natBit (sol v.2))).sum

def pesCallerCountReconstruct (metadata : PesCallerCountMetadata) (sol : String → Bool) : Bool :=
  decide (pesCallerSignedCount metadata.literals sol∈metadata.counts)

theorem current_pes_reconstruction_signed_bit (flag value : Bool) :
    (if flag then 1-natBit value else natBit value)=natBit (Bool.xor value flag) := by
  cases flag <;> cases value <;> rfl

theorem current_pes_reconstruction_integer_bit (flag value : Bool) :
    ((if flag then 1-natBit value else natBit value) : Nat)=
      natBit (Bool.xor value flag) ∧
    (if flag then 1-bit value else bit value)=bit (Bool.xor value flag) := by
  cases flag <;> cases value <;> decide

theorem current_pes_reconstruction_count_literal (C : List (Bool × String)) (sol : String → Bool) :
    pesCallerSignedCount C sol=(C.map (fun v=>natBit (Bool.xor (sol v.2) v.1))).sum := by
  simp only [pesCallerSignedCount,current_pes_reconstruction_signed_bit]

theorem current_pes_reconstruction_count_population {n : Nat} (flags : Assignment n)
    (wires : Fin n → String) (sol : String → Bool) :
    pesCallerSignedCount (List.ofFn (fun i=>(flags i,wires i))) sol=
      population n (fun i=>Bool.xor (sol (wires i)) (flags i)) := by
  rw [current_pes_reconstruction_count_literal,population_sum]
  simp [List.map_ofFn,Function.comp_def]

theorem current_pes_reconstruction_metadata_literal (C : List (Bool × String))
    (covers : Finset Nat) (sol : String → Bool) :
    pesCallerCountReconstruct ⟨C,1,covers⟩ sol=decide (pesCallerSignedCount C sol∈covers) := by rfl

theorem current_pes_reconstruction_cover_population {n : Nat} (flags : Assignment n)
    (wires : Fin n → String) (sol : String → Bool) (j : Fin (pesProducerWidth n)) :
    pesCallerCountReconstruct ⟨List.ofFn (fun i=>(flags i,wires i)),1,pesProducerReturnedSet n j⟩ sol=
      decide (population n (fun i=>Bool.xor (sol (wires i)) (flags i))∈pesProducerReturnedSet n j) := by
  rw [pesCallerCountReconstruct,current_pes_reconstruction_count_population]

theorem current_pes_reconstruction_zero_root {n : Nat} (hn : 1≤n) (flags : Assignment n)
    (wires : Fin n → String) (sol : String → Bool)
    (ho : population n (fun i=>Bool.xor (sol (wires i)) (flags i))%2=1) :
    pesProducerActualEnergy n (population n (fun i=>Bool.xor (sol (wires i)) (flags i)))
      (fun j=>pesCallerCountReconstruct
        ⟨List.ofFn (fun i=>(flags i,wires i)),1,pesProducerReturnedSet n j⟩ sol)=0 := by
  simp_rw [current_pes_reconstruction_cover_population]
  have hp:=population_bound n (fun i=>Bool.xor (sol (wires i)) (flags i))
  exact current_pes_returned_reconstructs_odd_root n _ hn (by omega) hp ho

def pesCallerMixedTrace (coeffs : List Int) : List (Nat × Nat) → Nat → Nat × List ((Nat × Nat) × Int)
  | [],idx => (idx,[])
  | pair::pairs,idx =>
    let rest:=pesCallerMixedTrace coeffs pairs (idx+1)
    (rest.1,(pair,coeffs[idx]?.getD 0)::rest.2)

theorem current_pes_caller_mixidx_progress (coeffs : List Int) (pairs : List (Nat × Nat)) (idx : Nat) :
    (pesCallerMixedTrace coeffs pairs idx).1=idx+pairs.length := by
  induction pairs generalizing idx with
  | nil => simp [pesCallerMixedTrace]
  | cons p pairs ih => simp [pesCallerMixedTrace,ih];omega

theorem current_pes_caller_mixidx_trace (coeffs : List Int) (pairs : List (Nat × Nat)) (idx : Nat) :
    (pesCallerMixedTrace coeffs pairs idx).2=
      (pairs.zipIdx idx).map (fun p=>(p.1,coeffs[p.2]?.getD 0)) := by
  induction pairs generalizing idx with
  | nil => simp [pesCallerMixedTrace]
  | cons p pairs ih => simp [pesCallerMixedTrace,List.zipIdx_cons,ih]

theorem current_pes_caller_mixidx_terminal (n : Nat) :
    (pesCallerMixedTrace (pesProducerRawMixedList n)
      (pesProducerRawPairStream (pesProducerWidth n)) 0).1=
      pesProducerWidth n*(pesProducerWidth n-1)/2 := by
  rw [current_pes_caller_mixidx_progress,current_pes_packet_pair_length];omega

theorem current_pes_caller_mixidx_safe (n idx : Nat)
    (hi : idx<(pesProducerRawPairStream (pesProducerWidth n)).length) :
    idx<(pesProducerRawMixedList n).length := by
  simpa [pesProducerRawMixedList] using hi

theorem current_pes_caller_mixidx_literal_lookup (n idx : Nat) :
    (pesProducerRawMixedList n)[idx]?=
      ((pesProducerRawPairStream (pesProducerWidth n))[idx]?).map (fun p=>
        (pesProducerRawSubvars n)[p.1]?.getD 0*(pesProducerRawSubvars n)[p.2]?.getD 0/2) := by
  exact current_pes_packet_mixidx_lookup n idx

theorem current_pes_caller_mixidx_calls_exact (n : Nat) :
    (pesCallerMixedTrace (pesProducerRawMixedList n)
      (pesProducerRawPairStream (pesProducerWidth n)) 0).2=
      (pesProducerRawPairStream (pesProducerWidth n)).map (fun p=>
        (p,(pesProducerRawSubvars n)[p.1]?.getD 0*(pesProducerRawSubvars n)[p.2]?.getD 0/2)) := by
  rw [current_pes_caller_mixidx_trace]
  apply List.ext_getElem
  · simp
  · intro i hi hj
    simp only [List.length_map,List.length_zipIdx] at hi
    simp [pesProducerRawMixedList,hi]

theorem current_pes_caller_mixidx_source_pair_safe (n idx : Nat) (hn : 1≤n)
    (hi : idx<(pesProducerRawPairStream (pesProducerWidth n)).length) :
    let p:=(pesProducerRawPairStream (pesProducerWidth n))[idx]
    p.1<(pesProducerRawSubvars n).length ∧ p.2<(pesProducerRawSubvars n).length := by
  exact current_pes_packet_subvar_lookup_safe n hn _ _ (List.getElem_mem hi)

end CryptoQUBO
