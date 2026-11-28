module
public import CryptoQUBO.CurrentIlpFullSourceProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpProductInputs : (n : Nat) → List (Assignment n)
  | 0 => [fun i => Fin.elim0 i]
  | n+1 => (ilpProductInputs n).flatMap fun u => [Fin.snoc (α := fun _ : Fin (n+1) => Bool) u false,Fin.snoc (α := fun _ : Fin (n+1) => Bool) u true]

theorem current_ilp_truth_index_snoc (n : Nat) (u : Assignment n) (b : Bool) :
    cnfNaryTruthIndex (n+1) (Fin.snoc (α := fun _ : Fin (n+1) => Bool) u b)=2*cnfNaryTruthIndex n u+natBit b := by
  simp only [cnfNaryTruthIndex,List.ofFn_succ']
  have he : (fun i : Fin n => Fin.snoc (α := fun _ : Fin (n+1) => Bool) u b i.castSucc)=u := by funext i; simp
  rw [he]
  simp only [List.concat_eq_append,List.foldl_concat,Fin.snoc_last]
  cases b <;> rfl

theorem current_ilp_truth_index_decode (n : Nat) (row : Fin (2^n)) :
    cnfNaryTruthIndex n (cnfNaryTruthDecode n row.val)=row.val := by
  obtain ⟨u,hu⟩ := (current_ilp_truth_encode_bijective n).2 row
  rw [←hu]
  simp only [ilpTruthEncode,current_cnf_nary_truth_decode_index]

theorem current_ilp_product_inputs_length (n : Nat) :
    (ilpProductInputs n).length=2^n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [ilpProductInputs,List.length_flatMap,ih,pow_succ,Nat.mul_comm]

theorem current_ilp_product_inputs_exact (n : Nat) :
    ilpProductInputs n=List.ofFn (fun row : Fin (2^n) => cnfNaryTruthDecode n row.val) := by
  induction n with
  | zero =>
    simp only [ilpProductInputs,List.ofFn_succ,List.ofFn_zero,List.cons.injEq,and_true]
    funext i
    exact Fin.elim0 i
  | succ n ih =>
    have hp (u : Assignment n) : [Fin.snoc (α := fun _ : Fin (n+1) => Bool) u false,Fin.snoc (α := fun _ : Fin (n+1) => Bool) u true]=
        List.ofFn (fun b : Fin 2 => Fin.snoc (α := fun _ : Fin (n+1) => Bool) u (decide (b.val=1))) := by
      simp [List.ofFn_succ]
    have he : ilpProductInputs (n+1)=
        (List.ofFn fun row : Fin (2^n) => List.ofFn fun b : Fin 2 =>
          Fin.snoc (α := fun _ : Fin (n+1) => Bool) (cnfNaryTruthDecode n row.val) (decide (b.val=1))).flatten := by
      simp only [ilpProductInputs,ih,hp,List.flatMap_def,List.map_ofFn,Function.comp_def]
    apply List.ext_getElem (by rw [current_ilp_product_inputs_length]; simp)
    intro k hk hk'
    have hb : k<2^(n+1) := by simpa only [current_ilp_product_inputs_length] using hk
    have hdiv : k/2<2^n := by rw [pow_succ] at hb; omega
    let row : Fin (2^n) := ⟨k/2,hdiv⟩
    let b : Fin 2 := ⟨k%2,by omega⟩
    have hpos := current_ilp_flat_uniform_position 2 (2^n)
      (fun r j => Fin.snoc (α := fun _ : Fin (n+1) => Bool) (cnfNaryTruthDecode n r.val) (decide (j.val=1))) row b
    have heq : row.val*2+b.val=k := by dsimp [row,b]; omega
    rw [heq,←he] at hpos
    have hidx : cnfNaryTruthIndex (n+1)
        (Fin.snoc (α := fun _ : Fin (n+1) => Bool) (cnfNaryTruthDecode n row.val) (decide (b.val=1)))=k := by
      rw [current_ilp_truth_index_snoc,current_ilp_truth_index_decode]
      have hbit : natBit (decide (b.val=1))=b.val := by
        have hb := b.isLt
        have he : b.val=0 ∨ b.val=1 := by omega
        rcases he with he | he <;> simp [he,natBit]
      rw [hbit]
      omega
    have hd := current_cnf_nary_truth_decode_index (n+1)
      (Fin.snoc (α := fun _ : Fin (n+1) => Bool) (cnfNaryTruthDecode n row.val) (decide (b.val=1)))
    rw [hidx] at hd
    have hget := (List.getElem?_eq_some_iff.mp hpos).choose_spec
    rw [hget,List.getElem_ofFn]
    exact hd.symm

theorem current_ilp_product_inputs_get (n : Nat) (row : Fin (2^n)) :
    (ilpProductInputs n)[row.val]?=some (cnfNaryTruthDecode n row.val) := by
  rw [current_ilp_product_inputs_exact]
  simp

theorem current_ilp_product_enumerate (n : Nat) :
    (ilpProductInputs n).zipIdx=
      List.ofFn (fun row : Fin (2^n) => (cnfNaryTruthDecode n row.val,row.val)) := by
  rw [current_ilp_product_inputs_exact]
  apply List.ext_getElem (by simp)
  intro i hi hi'
  simp

theorem current_ilp_product_loop_all (n : Nat) (P : Nat → Assignment n → Prop) :
    (∀ p ∈ (ilpProductInputs n).zipIdx,P p.2 p.1) ↔
      ∀ row : Fin (2^n),P row.val (cnfNaryTruthDecode n row.val) := by
  rw [current_ilp_product_enumerate]
  simp only [List.mem_ofFn,forall_exists_index,forall_apply_eq_imp_iff]

end CryptoQUBO
