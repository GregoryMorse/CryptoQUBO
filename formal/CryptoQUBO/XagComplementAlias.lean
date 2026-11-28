module
public import CryptoQUBO.CircuitLocalGates
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

-- Source primary order: x0, x1, y0; complemented terminal AND output.
def xagComplementAliasLiteralQubo : Quadratic (3+0) :=
  termsCompile [.constant 1,.product 1 0 1,.product (-2) 0 2,
    .product (-2) 1 2,.product 3 2 2]

theorem xag_complement_alias_literal_eval (z : Assignment 3) :
    xagComplementAliasLiteralQubo.eval z = 1+rosenberg (z 0) (z 1) (z 2) := by
  rw [xagComplementAliasLiteralQubo,termsCompile_correct]
  cases ha : z 0 <;> cases hb : z 1 <;> cases hy : z 2 <;>
    simp [termsEval,termEval,rosenberg,bit,ha,hb,hy]

theorem xag_complement_alias_literal_positive (z : Assignment 3) :
    0 < xagComplementAliasLiteralQubo.eval z := by
  rw [xag_complement_alias_literal_eval]
  have h := (rosenberg_correct (z 0) (z 1) (z 2)).1
  omega

theorem xag_complement_alias_literal_no_zero (z : Assignment 3) :
    xagComplementAliasLiteralQubo.eval z ≠ 0 := by
  have h := xag_complement_alias_literal_positive z
  omega

theorem xag_complement_alias_literal_not_encodes :
    ¬ Encodes
      (fun (z : Assignment 3) (s : Assignment 0) =>
        xagComplementAliasLiteralQubo.eval (joinAssignment z s))
      (fun z => z 2 = (!(z 0 && z 1))) := by
  intro he
  let z : Assignment 3 := Fin.cases false (Fin.cases false (Fin.cases true Fin.elim0))
  have hz : z 2 = (!(z 0 && z 1)) := by rfl
  obtain ⟨s,hs⟩ := (he.zero_iff z).mpr hz
  exact xag_complement_alias_literal_no_zero (joinAssignment z s) hs

def xagComplementAliasCorrectedQubo : Quadratic (3+0) :=
  termsCompile [.constant 3,.linear (-2) 0,.linear (-2) 1,.linear (-3) 2,
    .product 1 0 1,.product 2 0 2,.product 2 1 2]

theorem xag_complement_alias_corrected_eval (z : Assignment 3) :
    xagComplementAliasCorrectedQubo.eval z = rosenberg (z 0) (z 1) (!(z 2)) := by
  rw [xagComplementAliasCorrectedQubo,termsCompile_correct]
  cases ha : z 0 <;> cases hb : z 1 <;> cases hy : z 2 <;>
    simp [termsEval,termEval,rosenberg,bit,ha,hb,hy]

theorem xag_complement_alias_corrected_encodes :
    Encodes
      (fun (z : Assignment 3) (s : Assignment 0) =>
        xagComplementAliasCorrectedQubo.eval (joinAssignment z s))
      (fun z => z 2 = (!(z 0 && z 1))) := by
  refine ⟨?_,?_⟩
  · intro z s
    change 0 ≤ xagComplementAliasCorrectedQubo.eval (joinAssignment z s)
    rw [join_zero_assignment,xag_complement_alias_corrected_eval]
    exact (rosenberg_correct (z 0) (z 1) (!(z 2))).1
  · intro z
    simp only [join_zero_assignment,xag_complement_alias_corrected_eval]
    have hc := (rosenberg_correct (z 0) (z 1) (!(z 2))).2
    have hr : (!(z 2)) = (z 0 && z 1) ↔ z 2 = (!(z 0 && z 1)) := by
      cases z 2 <;> cases z 0 <;> cases z 1 <;> decide
    constructor
    · rintro ⟨_,h⟩
      exact hr.mp (hc.mp h)
    · intro h
      exact ⟨fun _ => false,hc.mpr (hr.mpr h)⟩

end CryptoQUBO
