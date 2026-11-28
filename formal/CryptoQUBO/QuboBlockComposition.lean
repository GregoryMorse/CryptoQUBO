module
public import CryptoQUBO.IndexedFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
  ⟨a*block.val+i.val,by
    have hi := i.isLt
    have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
    simp only [Nat.mul_add,Nat.mul_one] at hb
    omega⟩

def quboBlockAuxSlice {m a : Nat} (s : Assignment (a*m)) (block : Fin m) : Assignment a :=
  fun i => s (quboBlockAuxIndex block i)

def quboBlockAuxPack {m a : Nat} (s : Fin m → Assignment a) : Assignment (a*m) :=
  fun j => if ha : 0<a then
    s ⟨j.val/a,by
      apply (Nat.div_lt_iff_lt_mul ha).mpr
      simpa only [Nat.mul_comm] using j.isLt⟩
      ⟨j.val%a,Nat.mod_lt _ ha⟩
  else false

theorem qubo_block_aux_slice_pack {m a : Nat} (s : Fin m → Assignment a)
    (block : Fin m) :
    quboBlockAuxSlice (quboBlockAuxPack s) block=s block := by
  funext i
  have ha : 0<a := by have hi := i.isLt; omega
  have hd : (quboBlockAuxIndex block i).val/a=block.val := by
    change (a*block.val+i.val)/a=block.val
    rw [Nat.add_comm,Nat.add_mul_div_left _ _ ha,Nat.div_eq_of_lt i.isLt,Nat.zero_add]
  have hm : (quboBlockAuxIndex block i).val%a=i.val := by
    change (a*block.val+i.val)%a=i.val
    rw [Nat.mul_add_mod_self_left,Nat.mod_eq_of_lt i.isLt]
  simp only [quboBlockAuxSlice,quboBlockAuxPack,dite_eq_left ha]
  congr 1 <;> apply Fin.ext
  · exact hd
  · exact hm

theorem qubo_block_aux_index_injective {m a : Nat} (b c : Fin m) (i j : Fin a)
    (h : quboBlockAuxIndex b i=quboBlockAuxIndex c j) : b=c ∧ i=j := by
  have ha : 0<a := by have hi := i.isLt; omega
  have hd := congrArg (fun x : Fin (a*m) => x.val/a) h
  have hm := congrArg (fun x : Fin (a*m) => x.val%a) h
  change (a*b.val+i.val)/a=(a*c.val+j.val)/a at hd
  simp only [Nat.add_comm (a*b.val) i.val,Nat.add_comm (a*c.val) j.val,
    Nat.add_mul_div_left _ _ ha,Nat.div_eq_of_lt i.isLt,Nat.div_eq_of_lt j.isLt,
    Nat.zero_add] at hd
  change (a*b.val+i.val)%a=(a*c.val+j.val)%a at hm
  simp only [Nat.mul_add_mod_self_left,Nat.mod_eq_of_lt i.isLt,
    Nat.mod_eq_of_lt j.isLt] at hm
  exact ⟨Fin.ext hd,Fin.ext hm⟩

def quboBlockWires {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) : Fin (k+a) → Fin (n+a*m) :=
  fun i => if hi : i.val<k then inputIndex n (a*m) (wire block ⟨i.val,hi⟩)
    else auxIndex n (a*m) (quboBlockAuxIndex block
      ⟨i.val-k,by have hib := i.isLt; omega⟩)

theorem qubo_block_wires_join {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) (x : Assignment n) (s : Assignment (a*m)) :
    (fun i => joinAssignment x s (quboBlockWires wire block i))=
      joinAssignment (fun i => x (wire block i)) (quboBlockAuxSlice s block) := by
  funext i
  by_cases hi : i.val<k
  · simp only [quboBlockWires,dite_eq_left hi,joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [quboBlockWires,dite_eq_right hi,joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi,quboBlockAuxSlice]

def quboBlockTerms {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : List (QTerm (n+a*m)) :=
  (List.finRange m).flatMap (fun block =>
    reindexTerms (quboBlockWires wire block) (quadraticTermList (q block)))

def quboBlockQubo {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) : Quadratic (n+a*m) :=
  termsCompile (quboBlockTerms wire q)

theorem qubo_block_qubo_eval {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (x : Assignment n) (s : Assignment (a*m)) :
    (quboBlockQubo wire q).eval (joinAssignment x s)=
      ((List.finRange m).map (fun block =>
        (q block).eval (joinAssignment (fun i => x (wire block i))
          (quboBlockAuxSlice s block)))).sum := by
  rw [quboBlockQubo,termsCompile_correct,quboBlockTerms,flatmap_terms_eval]
  congr 1
  apply List.map_congr_left
  intro block _
  rw [reindex_terms_eval,qubo_block_wires_join,quadratic_term_list_eval]

theorem qubo_block_qubo_nonnegative {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a))
    (hn : ∀ block z, 0≤(q block).eval z) (x : Assignment n) (s : Assignment (a*m)) :
    0≤(quboBlockQubo wire q).eval (joinAssignment x s) := by
  rw [qubo_block_qubo_eval]
  apply list_sum_nonnegative
  intro value hv
  obtain ⟨block,_,he⟩ := List.mem_map.mp hv
  subst value
  exact hn block _

theorem qubo_block_qubo_zero_iff {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a))
    (hn : ∀ block z, 0≤(q block).eval z) (x : Assignment n) (s : Assignment (a*m)) :
    (quboBlockQubo wire q).eval (joinAssignment x s)=0 ↔
      ∀ block, (q block).eval (joinAssignment (fun i => x (wire block i))
        (quboBlockAuxSlice s block))=0 := by
  rw [qubo_block_qubo_eval]
  have hz := list_sum_zero_iff
    ((List.finRange m).map (fun block => (q block).eval
      (joinAssignment (fun i => x (wire block i)) (quboBlockAuxSlice s block))))
    (by
      intro value hv
      obtain ⟨block,_,he⟩ := List.mem_map.mp hv
      subst value
      exact hn block _)
  constructor
  · intro h block
    exact hz.mp h _ (List.mem_map.mpr ⟨block,List.mem_finRange block,rfl⟩)
  · intro h
    apply hz.mpr
    intro value hv
    obtain ⟨block,_,he⟩ := List.mem_map.mp hv
    subst value
    exact h block

theorem qubo_block_qubo_encodes {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (relation : Fin m → Assignment k → Prop)
    (he : ∀ block, Encodes
      (fun (x : Assignment k) (s : Assignment a) => (q block).eval (joinAssignment x s))
      (relation block)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (a*m)) =>
        (quboBlockQubo wire q).eval (joinAssignment x s))
      (fun x => ∀ block, relation block (fun i => x (wire block i))) := by
  have hn : ∀ block z, 0≤(q block).eval z := by
    intro block z
    let x : Assignment k := fun i => z (inputIndex k a i)
    let s : Assignment a := fun i => z (auxIndex k a i)
    have hz : joinAssignment x s=z := join_assignment_split k a z
    rw [←hz]
    exact (he block).nonnegative x s
  refine ⟨qubo_block_qubo_nonnegative wire q hn,?_⟩
  intro x
  constructor
  · rintro ⟨s,hz⟩ block
    have hb := (qubo_block_qubo_zero_iff wire q hn x s).mp hz block
    exact ((he block).zero_iff _).mp ⟨quboBlockAuxSlice s block,hb⟩
  · intro hr
    classical
    have hw : ∀ block, ∃ s : Assignment a,
        (q block).eval (joinAssignment (fun i => x (wire block i)) s)=0 :=
      fun block => ((he block).zero_iff _).mpr (hr block)
    let s : Fin m → Assignment a := fun block => Classical.choose (hw block)
    refine ⟨quboBlockAuxPack s,(qubo_block_qubo_zero_iff wire q hn x _).mpr ?_⟩
    intro block
    rw [qubo_block_aux_slice_pack]
    exact Classical.choose_spec (hw block)

theorem qubo_block_qubo_global_nonnegative {n m k a : Nat}
    (wire : Fin m → Fin k → Fin n) (q : Fin m → Quadratic (k+a))
    (hn : ∀ block z, 0≤(q block).eval z) (z : Assignment (n+a*m)) :
    0≤(quboBlockQubo wire q).eval z := by
  have hz := join_assignment_split n (a*m) z
  rw [←hz]
  exact qubo_block_qubo_nonnegative wire q hn _ _

end CryptoQUBO
