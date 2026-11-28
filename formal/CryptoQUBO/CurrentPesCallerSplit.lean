module
public import CryptoQUBO.CurrentPesCallerState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesSplitPopulation (values : List Bool) : Nat := (values.map natBit).sum

def pesSplitFirstRow (front : List Bool) (eq : Bool) : List Bool := (!eq)::front

def pesSplitResidualRow (tail : List Bool) (eq : Bool) : List Bool := tail++[eq]

theorem current_pes_split_population_append (front tail : List Bool) :
    pesSplitPopulation (front++tail)=pesSplitPopulation front+pesSplitPopulation tail := by
  simp [pesSplitPopulation,List.map_append,List.sum_append]

theorem current_pes_split_first_population (front : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitFirstRow front eq)=natBit (!eq)+pesSplitPopulation front := by
  simp [pesSplitFirstRow,pesSplitPopulation]

theorem current_pes_split_residual_population (tail : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitResidualRow tail eq)=pesSplitPopulation tail+natBit eq := by
  simp [pesSplitResidualRow,pesSplitPopulation]

theorem current_pes_split_odd_equivalence (front tail : List Bool) :
    pesSplitPopulation (front++tail)%2=1 ↔
      ∃ eq : Bool, pesSplitPopulation (pesSplitFirstRow front eq)%2=1 ∧
        pesSplitPopulation (pesSplitResidualRow tail eq)%2=1 := by
  rw [current_pes_split_population_append]
  constructor
  · intro h
    by_cases hp : pesSplitPopulation front%2=1
    · refine ⟨true,?_,?_⟩ <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] <;> omega
    · refine ⟨false,?_,?_⟩ <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] <;> omega
  · rintro ⟨eq,hp,ht⟩
    cases eq <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] at hp ht <;> omega

theorem current_pes_split_witness_value (front : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitFirstRow front eq)%2=1 ↔
      eq=decide (pesSplitPopulation front%2=1) := by
  cases eq <;> rw [current_pes_split_first_population] <;>
    simp [natBit] <;> omega

/-- Python C[:limit-1], with negative slice bounds counted from the end. -/
def pesSplitPythonCut (len : Nat) (limit : Int) : Nat :=
  if 1≤limit then min len (limit.toNat-1) else len-(1-limit).toNat

def pesSplitPythonPrefix {α : Type} (C : List α) (limit : Int) : List α :=
  C.take (pesSplitPythonCut C.length limit)

def pesSplitPythonTail {α : Type} (C : List α) (limit : Int) : List α :=
  C.drop (pesSplitPythonCut C.length limit)

theorem current_pes_split_python_cut_bound (len : Nat) (limit : Int) :
    pesSplitPythonCut len limit≤len := by
  unfold pesSplitPythonCut;split <;> omega

theorem current_pes_split_python_partition {α : Type} (C : List α) (limit : Int) :
    pesSplitPythonPrefix C limit++pesSplitPythonTail C limit=C := by
  exact List.take_append_drop _ C

theorem current_pes_split_python_prefix_length {α : Type} (C : List α) (limit : Int) :
    (pesSplitPythonPrefix C limit).length=pesSplitPythonCut C.length limit := by
  simp [pesSplitPythonPrefix,List.length_take,Nat.min_eq_left (current_pes_split_python_cut_bound C.length limit)]

theorem current_pes_split_python_residual_length {α : Type} (C : List α) (limit : Int) (eq : α) :
    (pesSplitPythonTail C limit++[eq]).length=C.length-pesSplitPythonCut C.length limit+1 := by
  simp [pesSplitPythonTail]

theorem current_pes_split_python_odd_equivalence (C : List Bool) (limit : Int) :
    pesSplitPopulation C%2=1 ↔
      ∃ eq : Bool, pesSplitPopulation (pesSplitFirstRow (pesSplitPythonPrefix C limit) eq)%2=1 ∧
        pesSplitPopulation (pesSplitResidualRow (pesSplitPythonTail C limit) eq)%2=1 := by
  have h:=current_pes_split_odd_equivalence (pesSplitPythonPrefix C limit) (pesSplitPythonTail C limit)
  simpa only [current_pes_split_python_partition] using h

theorem current_pes_split_positive_cut (len limit : Nat) (hl : 1≤limit) (hloop : limit<len) :
    pesSplitPythonCut len (limit : Int)=limit-1 := by
  simp [pesSplitPythonCut,hl,Nat.min_eq_right (by omega : limit-1≤len)]

theorem current_pes_split_valid_descent {α : Type} (C : List α) (limit : Nat)
    (hl : 3≤limit) (hloop : limit<C.length) (eq : α) :
    (pesSplitPythonTail C (limit : Int)++[eq]).length<C.length := by
  rw [current_pes_split_python_residual_length,current_pes_split_positive_cut C.length limit (by omega) hloop]
  omega

theorem current_pes_split_valid_first_length {α : Type} (C : List α) (limit : Nat)
    (hl : 1≤limit) (hloop : limit<C.length) (eq : α) :
    (eq::pesSplitPythonPrefix C (limit : Int)).length=limit := by
  rw [List.length_cons,current_pes_split_python_prefix_length,current_pes_split_positive_cut C.length limit hl hloop]
  omega

theorem current_pes_split_limit_two_length {α : Type} (C : List α) (hloop : 2<C.length) (eq : α) :
    (pesSplitPythonTail C 2++[eq]).length=C.length := by
  have hc:=current_pes_split_positive_cut C.length 2 (by omega) hloop
  norm_num at hc
  rw [current_pes_split_python_residual_length,hc]
  omega

theorem current_pes_split_limit_one_length {α : Type} (C : List α) (eq : α) :
    (pesSplitPythonTail C 1++[eq]).length=C.length+1 := by
  simp [pesSplitPythonTail,pesSplitPythonCut]

theorem current_pes_split_limit_zero_cut (len : Nat) :
    pesSplitPythonCut len 0=len-1 := by simp [pesSplitPythonCut]

theorem current_pes_split_canonical_first_odd (front : List Bool) :
    pesSplitPopulation (pesSplitFirstRow front (decide (pesSplitPopulation front%2=1)))%2=1 := by
  exact (current_pes_split_witness_value front _).mpr rfl

def pesSplitRows (limit : Nat) (hl : 3≤limit) (C : List Bool) : List (List Bool) :=
  if h : limit<C.length then
    let front:=pesSplitPythonPrefix C (limit : Int)
    let eq:=decide (pesSplitPopulation front%2=1)
    pesSplitFirstRow front eq :: pesSplitRows limit hl (pesSplitResidualRow (pesSplitPythonTail C (limit : Int)) eq)
  else [C]
termination_by C.length
decreasing_by
  exact current_pes_split_valid_descent C limit hl h _

theorem current_pes_split_all_rows_bounded (limit : Nat) (hl : 3≤limit) (C : List Bool) :
    ∀ row∈pesSplitRows limit hl C, row.length≤limit := by
  induction C using pesSplitRows.induct limit hl with
  | case1 C h front eq ih =>
    rw [pesSplitRows];simp only [dif_pos h,List.mem_cons]
    intro row hr
    rcases hr with hr|hr
    · subst row
      have he:=current_pes_split_valid_first_length C limit (by omega) h
        (!(decide (pesSplitPopulation (pesSplitPythonPrefix C (limit : Int))%2=1)))
      simpa [pesSplitFirstRow] using he.le
    · exact ih row hr
  | case2 C h =>
    rw [pesSplitRows];simp only [dif_neg h,List.mem_singleton]
    intro row hr;subst row;omega

theorem current_pes_split_canonical_residual_odd (front tail : List Bool) :
    pesSplitPopulation (pesSplitResidualRow tail (decide (pesSplitPopulation front%2=1)))%2=1 ↔
      pesSplitPopulation (front++tail)%2=1 := by
  constructor
  · intro h
    exact (current_pes_split_odd_equivalence front tail).mpr
      ⟨_,current_pes_split_canonical_first_odd front,h⟩
  · intro h
    obtain ⟨eq,hfirst,hres⟩:=(current_pes_split_odd_equivalence front tail).mp h
    have he:=(current_pes_split_witness_value front eq).mp hfirst
    simpa only [he] using hres

theorem current_pes_split_all_rows_odd_iff (limit : Nat) (hl : 3≤limit) (C : List Bool) :
    (∀ row∈pesSplitRows limit hl C, pesSplitPopulation row%2=1) ↔ pesSplitPopulation C%2=1 := by
  induction C using pesSplitRows.induct limit hl with
  | case1 C h front eq ih =>
    rw [pesSplitRows]
    simp only [dif_pos h,List.forall_mem_cons,current_pes_split_canonical_first_odd,true_and]
    rw [ih,current_pes_split_canonical_residual_odd,current_pes_split_python_partition]
  | case2 C h =>
    rw [pesSplitRows]
    simp only [dif_neg h,List.forall_mem_singleton]

def pesSplitStoredCounts (limit : Int) : Finset Nat :=
  (List.range' 1 (limit.toNat/2) 2).toFinset

theorem current_pes_split_stored_counts_member (limit : Int) (p : Nat) :
    p∈pesSplitStoredCounts limit ↔ p<limit.toNat ∧ p%2=1 := by
  simp only [pesSplitStoredCounts,List.mem_toFinset,List.mem_range']
  constructor
  · rintro ⟨i,hi,hp⟩;omega
  · rintro ⟨hp,ho⟩
    exact ⟨p/2,by omega,by omega⟩

theorem current_pes_split_population_bound (values : List Bool) :
    pesSplitPopulation values≤values.length := by
  induction values with
  | nil => simp [pesSplitPopulation]
  | cons v vs ih =>
    cases v <;> simp [pesSplitPopulation,natBit] at ih ⊢ <;> omega

theorem current_pes_split_stored_witness (C : List Bool) (limit : Nat)
    (hl : 1≤limit) (hloop : limit<C.length) :
    decide (pesSplitPopulation (pesSplitPythonPrefix C (limit : Int))∈pesSplitStoredCounts (limit : Int))=
      decide (pesSplitPopulation (pesSplitPythonPrefix C (limit : Int))%2=1) := by
  have hb:=current_pes_split_population_bound (pesSplitPythonPrefix C (limit : Int))
  rw [current_pes_split_python_prefix_length,current_pes_split_positive_cut C.length limit hl hloop] at hb
  have hp : pesSplitPopulation (pesSplitPythonPrefix C (limit : Int))<limit := by omega
  simp [current_pes_split_stored_counts_member,hp]

/-- Canonical integer normalization of a Python slice stop. -/
def pesSplitNormalizedStop (len : Nat) (stop : Int) : Nat :=
  if 0≤stop then min len stop.toNat else (max 0 ((len : Int)+stop)).toNat

theorem current_pes_split_negative_stop (len : Nat) (stop : Int) (hs : stop<0) :
    (max 0 ((len : Int)+stop)).toNat=len-(-stop).toNat := by
  omega

theorem current_pes_split_python_normalization (len : Nat) (limit : Int) :
    pesSplitPythonCut len limit=pesSplitNormalizedStop len (limit-1) := by
  unfold pesSplitPythonCut pesSplitNormalizedStop
  by_cases hl : 1≤limit
  · have hs : 0≤limit-1 := by omega
    simp only [if_pos hl,if_pos hs]
    have ht : (limit-1).toNat=limit.toNat-1 := by omega
    rw [ht]
  · have hs : limit-1<0 := by omega
    simp only [if_neg hl,if_neg (by omega : ¬0≤limit-1)]
    rw [current_pes_split_negative_stop len (limit-1) hs]
    congr 2;omega

def pesSplitOptionalRows (limit : Option Nat)
    (valid : ∀ n∈limit,3≤n) (C : List Bool) : List (List Bool) :=
  match limit with
  | none => [C]
  | some n => pesSplitRows n (valid n (by simp)) C

theorem current_pes_split_optional_none (C : List Bool) :
    pesSplitOptionalRows none (by simp) C=[C] := by rfl

theorem current_pes_split_optional_odd_iff (limit : Option Nat)
    (valid : ∀ n∈limit,3≤n) (C : List Bool) :
    (∀ row∈pesSplitOptionalRows limit valid C,pesSplitPopulation row%2=1) ↔
      pesSplitPopulation C%2=1 := by
  cases limit with
  | none => simp [pesSplitOptionalRows]
  | some n => exact current_pes_split_all_rows_odd_iff n _ C

end CryptoQUBO
