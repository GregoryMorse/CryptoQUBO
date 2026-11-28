module
public import CryptoQUBO.CurrentWffCompressionPlan
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive CurrentWffMakePlan where
  | done : CurrentWffTree → CurrentWffMakePlan
  | compress : CurrentWffBinary → CurrentWffTree → CurrentWffTree → CurrentWffMakePlan

def currentWffIsNeg : CurrentWffTree → Bool
  | .negate _ => true
  | _ => false

-- Projected from all ten actual constructor ASTs by the restricted builder.
def currentWffMakePlan (tag : CurrentWffBinary) (a b : CurrentWffTree) : CurrentWffMakePlan :=
  match tag with
  | .conjunction =>
    if (a = (.constant false)) then .done (.constant false)
    else
      if (a = (.constant true)) then .done b
      else
        if (b = (.constant false)) then .done (.constant false)
        else
          if (b = (.constant true)) then .done a
          else
            if (a = b) then .done a
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant false)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .nor (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .cnimply (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .nimply a (currentWffNegate b)
                    else
                      .compress .conjunction a b
  | .nand =>
    if (a = (.constant false)) then .done (.constant true)
    else
      if (a = (.constant true)) then .done (currentWffNegate b)
      else
        if (b = (.constant false)) then .done (.constant true)
        else
          if (b = (.constant true)) then .done (currentWffNegate a)
          else
            if (a = b) then .done (currentWffNegate a)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant true)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .disjunction (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .cimply (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .imply a (currentWffNegate b)
                    else
                      .compress .nand a b
  | .disjunction =>
    if (a = (.constant false)) then .done b
    else
      if (a = (.constant true)) then .done (.constant true)
      else
        if (b = (.constant false)) then .done a
        else
          if (b = (.constant true)) then .done (.constant true)
          else
            if (a = b) then .done a
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant true)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .nand (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .imply (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .cimply a (currentWffNegate b)
                    else
                      .compress .disjunction a b
  | .nor =>
    if (a = (.constant false)) then .done (currentWffNegate b)
    else
      if (a = (.constant true)) then .done (.constant false)
      else
        if (b = (.constant false)) then .done (currentWffNegate a)
        else
          if (b = (.constant true)) then .done (.constant false)
          else
            if (a = b) then .done (currentWffNegate a)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant false)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .conjunction (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .nimply (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .cnimply a (currentWffNegate b)
                    else
                      .compress .nor a b
  | .nimply =>
    if (a = (.constant false)) then .done (.constant false)
    else
      if (a = (.constant true)) then .done (currentWffNegate b)
      else
        if (b = (.constant false)) then .done a
        else
          if (b = (.constant true)) then .done (.constant false)
          else
            if (a = b) then .done (.constant false)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done a
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .cnimply (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .nor (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .conjunction a (currentWffNegate b)
                    else
                      .compress .nimply a b
  | .imply =>
    if (a = (.constant false)) then .done (.constant true)
    else
      if (a = (.constant true)) then .done b
      else
        if (b = (.constant false)) then .done (currentWffNegate a)
        else
          if (b = (.constant true)) then .done (.constant true)
          else
            if (a = b) then .done (.constant true)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done b
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .cimply (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .disjunction (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .nand a (currentWffNegate b)
                    else
                      .compress .imply a b
  | .cnimply =>
    if (a = (.constant false)) then .done b
    else
      if (a = (.constant true)) then .done (.constant false)
      else
        if (b = (.constant false)) then .done (.constant false)
        else
          if (b = (.constant true)) then .done (currentWffNegate a)
          else
            if (a = b) then .done (.constant false)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done b
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .nimply (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .conjunction (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .nor a (currentWffNegate b)
                    else
                      .compress .cnimply a b
  | .cimply =>
    if (a = (.constant false)) then .done (currentWffNegate b)
    else
      if (a = (.constant true)) then .done (.constant true)
      else
        if (b = (.constant false)) then .done (.constant true)
        else
          if (b = (.constant true)) then .done a
          else
            if (a = b) then .done (.constant true)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done a
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .imply (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .nand (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .disjunction a (currentWffNegate b)
                    else
                      .compress .cimply a b
  | .parity =>
    if (a = (.constant false)) then .done b
    else
      if (a = (.constant true)) then .done (currentWffNegate b)
      else
        if (b = (.constant false)) then .done a
        else
          if (b = (.constant true)) then .done (currentWffNegate a)
          else
            if (a = b) then .done (.constant false)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant true)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .parity (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .xnor (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .xnor a (currentWffNegate b)
                    else
                      .compress .parity a b
  | .xnor =>
    if (a = (.constant false)) then .done (currentWffNegate b)
    else
      if (a = (.constant true)) then .done b
      else
        if (b = (.constant false)) then .done (currentWffNegate a)
        else
          if (b = (.constant true)) then .done a
          else
            if (a = b) then .done (.constant true)
            else
              if ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b)) then .done (.constant false)
              else
                if ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true)) then .compress .xnor (currentWffNegate a) (currentWffNegate b)
                else
                  if (currentWffIsNeg a = true) then .compress .parity (currentWffNegate a) b
                  else
                    if (currentWffIsNeg b = true) then .compress .parity a (currentWffNegate b)
                    else
                      .compress .xnor a b

def currentWffMakePlanValue (assignment : Nat → Bool) : CurrentWffMakePlan → Bool
  | .done result => currentWffTreeValue assignment result
  | .compress tag a b => currentWffBinaryValue tag
      (currentWffTreeValue assignment a) (currentWffTreeValue assignment b)

theorem current_wff_make_plan_value_conjunction (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .conjunction a b) =
      currentWffBinaryValue .conjunction (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,currentWffTreeValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,currentWffTreeValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_nand (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .nand a b) =
      currentWffBinaryValue .nand (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,currentWffTreeValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,current_wff_negate_value]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,currentWffTreeValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,current_wff_negate_value]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,current_wff_negate_value]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_disjunction (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .disjunction a b) =
      currentWffBinaryValue .disjunction (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,currentWffTreeValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,currentWffTreeValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_nor (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .nor a b) =
      currentWffBinaryValue .nor (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,current_wff_negate_value]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,currentWffTreeValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,current_wff_negate_value]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,currentWffTreeValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,current_wff_negate_value]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_nimply (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .nimply a b) =
      currentWffBinaryValue .nimply (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,currentWffTreeValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,current_wff_negate_value]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,currentWffTreeValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_imply (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .imply a b) =
      currentWffBinaryValue .imply (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,currentWffTreeValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,current_wff_negate_value]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,currentWffTreeValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_cnimply (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .cnimply a b) =
      currentWffBinaryValue .cnimply (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,currentWffTreeValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,currentWffTreeValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,current_wff_negate_value]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_cimply (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .cimply a b) =
      currentWffBinaryValue .cimply (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,current_wff_negate_value]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,currentWffTreeValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,currentWffTreeValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_parity (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .parity a b) =
      currentWffBinaryValue .parity (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue,current_wff_negate_value]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue,current_wff_negate_value]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value_xnor (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan .xnor a b) =
      currentWffBinaryValue .xnor (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  have ha0 : a = .constant false → currentWffTreeValue assignment a = false := fun h => congrArg _ h
  have ha1 : a = .constant true → currentWffTreeValue assignment a = true := fun h => congrArg _ h
  have hb0 : b = .constant false → currentWffTreeValue assignment b = false := fun h => congrArg _ h
  have hb1 : b = .constant true → currentWffTreeValue assignment b = true := fun h => congrArg _ h
  have heq : a = b → currentWffTreeValue assignment a = currentWffTreeValue assignment b :=
    fun h => congrArg _ h
  have hneg : a = currentWffNegate b ∨ currentWffNegate a = b →
      currentWffTreeValue assignment a = !(currentWffTreeValue assignment b) := by
    intro h
    rcases h with h | h
    · simpa only [current_wff_negate_value] using congrArg (currentWffTreeValue assignment) h
    · have hv := congrArg (currentWffTreeValue assignment) h
      simp only [current_wff_negate_value] at hv
      rw [← hv,Bool.not_not]
  unfold currentWffMakePlan
  by_cases h0 : (a = (.constant false))
  · simp only [h0]
    have hc := ha0 h0
    clear ha0 ha1 hb0 hb1 heq hneg h0
    simp only [currentWffMakePlanValue,currentWffTreeValue]
    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
      simp_all [currentWffBinaryValue,current_wff_negate_value]
  · simp only [h0]
    by_cases h1 : (a = (.constant true))
    · simp only [h1]
      have hc := ha1 h1
      clear ha0 ha1 hb0 hb1 heq hneg h0 h1
      simp only [currentWffMakePlanValue,currentWffTreeValue]
      all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
        simp_all [currentWffBinaryValue]
    · simp only [h1]
      by_cases h2 : (b = (.constant false))
      · simp only [h2]
        have hc := hb0 h2
        clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2
        simp only [currentWffMakePlanValue,currentWffTreeValue]
        all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
          simp_all [currentWffBinaryValue,current_wff_negate_value]
      · simp only [h2]
        by_cases h3 : (b = (.constant true))
        · simp only [h3]
          have hc := hb1 h3
          clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3
          simp only [currentWffMakePlanValue,currentWffTreeValue]
          all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
            simp_all [currentWffBinaryValue]
        · simp only [h3]
          by_cases h4 : (a = b)
          · simp only [h4]
            have hc := heq h4
            clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4
            simp only [currentWffMakePlanValue]
            all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
              simp_all [currentWffBinaryValue,currentWffTreeValue]
          · simp only [h4]
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5]
              have hc := hneg h5
              clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5
              simp only [currentWffMakePlanValue]
              all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                simp_all [currentWffBinaryValue,currentWffTreeValue]
            · simp only [h5]
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6]
                clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6
                simp only [currentWffMakePlanValue]
                all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                  simp_all [currentWffBinaryValue,current_wff_negate_value]
              · simp only [h6]
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7]
                  clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7
                  simp only [currentWffMakePlanValue]
                  all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                    simp_all [currentWffBinaryValue,current_wff_negate_value]
                · simp only [h7]
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue,current_wff_negate_value]
                  · simp only [h8]
                    clear ha0 ha1 hb0 hb1 heq hneg h0 h1 h2 h3 h4 h5 h6 h7 h8
                    simp only [currentWffMakePlanValue]
                    all_goals cases hv : currentWffTreeValue assignment a <;> cases hw : currentWffTreeValue assignment b <;>
                      simp_all [currentWffBinaryValue]

theorem current_wff_make_plan_value (tag : CurrentWffBinary) (a b : CurrentWffTree)
    (assignment : Nat → Bool) :
    currentWffMakePlanValue assignment (currentWffMakePlan tag a b) =
      currentWffBinaryValue tag (currentWffTreeValue assignment a) (currentWffTreeValue assignment b) := by
  cases tag with
  | conjunction => exact current_wff_make_plan_value_conjunction a b assignment
  | nor => exact current_wff_make_plan_value_nor a b assignment
  | nimply => exact current_wff_make_plan_value_nimply a b assignment
  | cnimply => exact current_wff_make_plan_value_cnimply a b assignment
  | disjunction => exact current_wff_make_plan_value_disjunction a b assignment
  | nand => exact current_wff_make_plan_value_nand a b assignment
  | imply => exact current_wff_make_plan_value_imply a b assignment
  | cimply => exact current_wff_make_plan_value_cimply a b assignment
  | parity => exact current_wff_make_plan_value_parity a b assignment
  | xnor => exact current_wff_make_plan_value_xnor a b assignment

theorem current_wff_neg_strip_weight (e : CurrentWffTree) (h : currentWffIsNeg e = true) :
    currentWffTreeWeight (currentWffNegate e) ≤ currentWffTreeWeight e := by
  cases e <;> simp_all [currentWffIsNeg,currentWffNegate,currentWffTreeWeight]

theorem current_wff_make_plan_operand_weight_conjunction (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .conjunction a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_nand (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .nand a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_disjunction (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .disjunction a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_nor (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .nor a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_nimply (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .nimply a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_imply (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .imply a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_cnimply (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .cnimply a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_cimply (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .cimply a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_parity (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .parity a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight_xnor (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan .xnor a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  unfold currentWffMakePlan at h
  by_cases h0 : (a = (.constant false))
  · simp only [h0] at h
    all_goals cases h
  · simp only [h0] at h
    by_cases h1 : (a = (.constant true))
    · simp only [h1] at h
      all_goals cases h
    · simp only [h1] at h
      by_cases h2 : (b = (.constant false))
      · simp only [h2] at h
        all_goals cases h
      · simp only [h2] at h
        by_cases h3 : (b = (.constant true))
        · simp only [h3] at h
          all_goals cases h
        · simp only [h3] at h
          by_cases h4 : (a = b)
          · simp only [h4] at h
            all_goals cases h
          · simp only [h4] at h
            by_cases h5 : ((a = (currentWffNegate b)) ∨ ((currentWffNegate a) = b))
            · simp only [h5] at h
              all_goals cases h
            · simp only [h5] at h
              by_cases h6 : ((currentWffIsNeg a = true) ∧ (currentWffIsNeg b = true))
              · simp only [h6] at h
                obtain ⟨hna,hnb⟩ := h6
                have ha := current_wff_neg_strip_weight a hna
                have hb := current_wff_neg_strip_weight b hnb
                obtain ⟨_,rfl,rfl⟩ := h
                omega
              · simp only [h6] at h
                by_cases h7 : (currentWffIsNeg a = true)
                · simp only [h7] at h
                  have ha := current_wff_neg_strip_weight a h7
                  obtain ⟨_,rfl,rfl⟩ := h
                  omega
                · simp only [h7] at h
                  by_cases h8 : (currentWffIsNeg b = true)
                  · simp only [h8] at h
                    have hb := current_wff_neg_strip_weight b h8
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega
                  · simp only [h8] at h
                    obtain ⟨_,rfl,rfl⟩ := h
                    omega

theorem current_wff_make_plan_operand_weight (tag : CurrentWffBinary) (a b c d : CurrentWffTree)
    (nextTag : CurrentWffBinary) (h : currentWffMakePlan tag a b = .compress nextTag c d) :
    currentWffTreeWeight c + currentWffTreeWeight d ≤ currentWffTreeWeight a + currentWffTreeWeight b := by
  cases tag with
  | conjunction => exact current_wff_make_plan_operand_weight_conjunction a b c d nextTag h
  | nor => exact current_wff_make_plan_operand_weight_nor a b c d nextTag h
  | nimply => exact current_wff_make_plan_operand_weight_nimply a b c d nextTag h
  | cnimply => exact current_wff_make_plan_operand_weight_cnimply a b c d nextTag h
  | disjunction => exact current_wff_make_plan_operand_weight_disjunction a b c d nextTag h
  | nand => exact current_wff_make_plan_operand_weight_nand a b c d nextTag h
  | imply => exact current_wff_make_plan_operand_weight_imply a b c d nextTag h
  | cimply => exact current_wff_make_plan_operand_weight_cimply a b c d nextTag h
  | parity => exact current_wff_make_plan_operand_weight_parity a b c d nextTag h
  | xnor => exact current_wff_make_plan_operand_weight_xnor a b c d nextTag h

end CryptoQUBO
