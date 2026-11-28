module
public import CryptoQUBO.OlderPackedBackendReturn
public import Mathlib.Data.Rat.Floor
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact rational interpretation of Python's no-ndigits nearest/ties-even rule.
-- Finite backend floats need an independently justified rational interpretation;
-- this definition does not assert anything about a solver or custom __round__.
def olderPackedPythonRound (x : ℚ) : Int :=
  let k := Int.floor x
  if x-(k : ℚ)<1/2 then k
  else if 1/2<x-(k : ℚ) then k+1
  else if k%2=0 then k else k+1

def olderPackedPythonRoundedCandidate (values : List ℚ) : List Int :=
  values.map olderPackedPythonRound

def olderPackedPythonRoundedInOrder {N : Nat} (order : Equiv.Perm (Fin N))
    (values : Fin N → ℚ) : List Int :=
  List.ofFn (fun i=>olderPackedPythonRound (values (order i)))

theorem older_packed_python_round_error (x : ℚ) :
    |x-(olderPackedPythonRound x : ℚ)|≤1/2 := by
  have hl := Int.floor_le x
  have hu := Int.lt_floor_add_one x
  unfold olderPackedPythonRound
  dsimp only
  split_ifs with hlow hhigh heven
  all_goals rw [abs_le];constructor <;> push_cast <;> linarith

theorem older_packed_python_round_of_close (x : ℚ) (z : Int)
    (h : |x-(z : ℚ)|<1/2) : olderPackedPythonRound x=z := by
  obtain ⟨hl,hu⟩ := abs_le.mp (older_packed_python_round_error x)
  obtain ⟨hlz,huz⟩ := abs_lt.mp h
  have h1 : ((z-1 : Int) : ℚ)<(olderPackedPythonRound x : ℚ) := by push_cast;linarith
  have h2 : (olderPackedPythonRound x : ℚ)<((z+1 : Int) : ℚ) := by push_cast;linarith
  have hi1 : z-1<olderPackedPythonRound x := by exact_mod_cast h1
  have hi2 : olderPackedPythonRound x<z+1 := by exact_mod_cast h2
  omega

theorem older_packed_python_round_int (z : Int) : olderPackedPythonRound (z : ℚ)=z := by
  apply older_packed_python_round_of_close
  simp

theorem older_packed_python_round_tie (z : Int) :
    olderPackedPythonRound ((z : ℚ)+1/2)=if z%2=0 then z else z+1 := by
  have hf : Int.floor ((z : ℚ)+1/2)=z := Int.floor_eq_iff.mpr ⟨by linarith,by linarith⟩
  unfold olderPackedPythonRound
  dsimp only
  rw [hf]
  have hd : (z : ℚ)+1/2-(z : ℚ)=1/2 := by ring
  rw [hd]
  simp

theorem older_packed_python_round_tie_even (z : Int) :
    olderPackedPythonRound ((z : ℚ)+1/2)%2=0 := by
  rw [older_packed_python_round_tie]
  split_ifs with h <;> omega

theorem older_packed_python_round_half_examples :
    olderPackedPythonRound (1/2)=0 ∧ olderPackedPythonRound (-1/2)=0 ∧
      olderPackedPythonRound (3/2)=2 ∧ olderPackedPythonRound (-3/2)= -2 := by
  norm_num [olderPackedPythonRound]

theorem older_packed_python_round_closed_half_not_sufficient :
    |(1/2 : ℚ)-(1 : ℚ)|≤1/2 ∧ olderPackedPythonRound (1/2)≠1 := by
  norm_num [older_packed_python_round_half_examples.1]

theorem older_packed_python_round_not_equality_preserving :
    (2 : ℚ)*(1/2)=1 ∧ (2 : Int)*olderPackedPythonRound (1/2)≠1 := by
  norm_num [older_packed_python_round_half_examples.1]

theorem older_packed_python_rounded_length (values : List ℚ) :
    (olderPackedPythonRoundedCandidate values).length=values.length := by
  simp [olderPackedPythonRoundedCandidate]

theorem older_packed_python_rounded_integer_list (values : List Int) :
    olderPackedPythonRoundedCandidate (values.map (fun z=>(z : ℚ)))=values := by
  induction values with
  | nil => rfl
  | cons z zs ih =>
    change olderPackedPythonRound (z : ℚ)::olderPackedPythonRoundedCandidate (zs.map (fun a=>(a : ℚ)))=z::zs
    rw [older_packed_python_round_int,ih]

theorem older_packed_python_rounded_ofFn {N : Nat} (values : Fin N → ℚ) :
    olderPackedPythonRoundedCandidate (List.ofFn values)=
      List.ofFn (fun i=>olderPackedPythonRound (values i)) := by
  simp [olderPackedPythonRoundedCandidate,List.map_ofFn,Function.comp_def]

theorem older_packed_python_rounded_near_vector {N : Nat} (values : Fin N → ℚ) (v : Fin N → Int)
    (h : ∀ i,|values i-(v i : ℚ)|<1/2) :
    olderPackedPythonRoundedCandidate (List.ofFn values)=List.ofFn v := by
  rw [older_packed_python_rounded_ofFn]
  congr 1
  funext i
  exact older_packed_python_round_of_close _ _ (h i)

theorem older_packed_python_order_near_vector {N : Nat} (order : Equiv.Perm (Fin N))
    (values : Fin N → ℚ) (v : Fin N → Int) (h : ∀ i,|values i-(v i : ℚ)|<1/2) :
    olderPackedPythonRoundedInOrder order values=List.ofFn (fun i=>v (order i)) := by
  unfold olderPackedPythonRoundedInOrder
  congr 1
  funext i
  exact older_packed_python_round_of_close _ _ (h (order i))

theorem older_packed_python_order_identity {N : Nat} (values : Fin N → ℚ) :
    olderPackedPythonRoundedInOrder (Equiv.refl _) values=
      olderPackedPythonRoundedCandidate (List.ofFn values) := by
  rw [older_packed_python_rounded_ofFn]
  rfl

-- A literal complete default source model demonstrates the need for slot order.
theorem older_packed_python_permuted_model_rejected :
    olderPackedCandidateCheck (n:=1) (m:=0) 2 none [] [] none (fun x=>x 0) [-1,1]=true ∧
      olderPackedCandidateCheck (n:=1) (m:=0) 2 none [] [] none (fun x=>x 0) [1,-1]=false := by
  decide

end CryptoQUBO
