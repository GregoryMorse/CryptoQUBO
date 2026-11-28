module
public import CryptoQUBO.CurrentIlpEnumeratedSourceProvider
public import CryptoQUBO.OlderPackedBackendReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem current_ilp_backend_big_value_snoc (n : Nat) (u : Assignment n) (b : Bool) :
    olderSourceBigValue (n+1) (Fin.snoc u b)=2*olderSourceBigValue n u+natBit b := by
  induction n with
  | zero => simp [olderSourceBigValue,Fin.snoc_zero]
  | succ n ih =>
    have he : u=Fin.cons (u 0) (Fin.tail u) := (Fin.cons_self_tail u).symm
    rw [he,←Fin.cons_snoc_eq_snoc_cons]
    change 2^(n+1)*natBit (u 0)+olderSourceBigValue (n+1) (Fin.snoc (Fin.tail u) b)=
      2*(2^n*natBit (u 0)+olderSourceBigValue n (Fin.tail u))+natBit b
    rw [ih,pow_succ]
    ring

theorem current_ilp_truth_index_backend (n : Nat) (u : Assignment n) :
    cnfNaryTruthIndex n u=olderSourceBigValue n u := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have he : u=Fin.snoc (Fin.init u) (u (Fin.last n)) := (Fin.snoc_init_self u).symm
    rw [he,current_ilp_truth_index_snoc,current_ilp_backend_big_value_snoc,ih]

theorem current_ilp_backend_assignments (n : Nat) :
    olderSourceAssignments n=List.ofFn (fun row : Fin (2^n) => cnfNaryTruthDecode n row.val) := by
  apply List.ext_getElem (by simp [older_source_assignments_length])
  intro i hi hi'
  have h := older_source_assignment_numeric_index n ⟨i,hi⟩
  change olderSourceBigValue n (olderSourceAssignments n)[i]=i at h
  rw [←current_ilp_truth_index_backend] at h
  have hd := current_cnf_nary_truth_decode_index n (olderSourceAssignments n)[i]
  rw [h] at hd
  simpa only [List.getElem_ofFn] using hd.symm

theorem current_ilp_backend_indexed_assignments (n : Nat) :
    olderSourceIndexedFrom 0 (olderSourceAssignments n)=
      List.ofFn (fun row : Fin (2^n) => (row.val,cnfNaryTruthDecode n row.val)) := by
  apply List.ext_getElem (by simp [older_source_indexed_length,older_source_assignments_length])
  intro i hi hi'
  have hb : i<(olderSourceAssignments n).length := by
    simpa only [older_source_indexed_length] using hi
  have h := older_source_indexed_get 0 (olderSourceAssignments n) ⟨i,hb⟩
  simpa [current_ilp_backend_assignments,List.get_eq_getElem] using h

theorem current_ilp_backend_source_code (n m : Nat) (values : List Int) (j : Fin m) :
    ilpAllsubsSourceCode n m values j=olderPackedBackendOutputWord (n:=n) values j := by
  unfold olderPackedBackendOutputWord
  rw [current_ilp_backend_indexed_assignments,List.map_ofFn,List.sum_ofFn]
  unfold ilpAllsubsSourceCode
  apply Finset.sum_congr rfl
  intro row _
  have hs : olderSynthesisSlotCount (n+m)=(n+m)*(n+m+1)/2 := by
    have h := older_synthesis_twice_slot_count (n+m)
    omega
  simp only [Function.comp_def,olderPackedBackendTableIndex,←current_ilp_truth_index_backend,
    current_ilp_truth_index_decode,hs,Int.shiftLeft_eq',Nat.cast_pow,Nat.cast_ofNat]

theorem current_ilp_checked_candidate_bits {n m : Nat} (C : Int) (coeff : Option Int)
    (known strong : List Int) (subs : Option (List (Assignment n → Bool)))
    (f : Assignment n → Bool) (values : List Int)
    (h : olderPackedCandidateCheck (m:=m) C coeff known strong subs f values=true)
    (u : Assignment n) :
    ilpFunctionBits (fun j => (ilpAllsubsSourceCode n m values j).toNat) u=
      olderSynthesisChosen (olderPackedRawG
        (olderPackedRawUnpack (olderPackedCandidateVector (n:=n) (m:=m) values))) u := by
  funext j
  change (ilpAllsubsSourceCode n m values j).toNat.testBit (cnfNaryTruthIndex n u)=_
  rw [current_ilp_backend_source_code,current_ilp_truth_index_backend]
  exact older_packed_backend_output_word_bits C coeff known strong subs f values h j u

theorem current_ilp_backend_reconstruct (n m : Nat) (values : List Int) :
    olderPackedBackendReconstruct n m values=
      (values.take ((n+m)*(n+m+1)/2+1),
        (List.finRange m).map (fun j => ilpAllsubsSourceCode n m values j)) := by
  unfold olderPackedBackendReconstruct
  have hs : olderSynthesisSlotCount (n+m)=(n+m)*(n+m+1)/2 := by
    have h := older_synthesis_twice_slot_count (n+m)
    omega
  simp only [hs,current_ilp_backend_source_code]

end CryptoQUBO
