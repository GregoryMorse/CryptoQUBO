module
public import CryptoQUBO.OlderTableCore
@[expose] public section
namespace CryptoQUBO

-- Generated from the pinned primary LaTeX by scripts/export_older_tables.py.
-- Source sparsity optimality is a separate proof obligation.
set_option linter.unusedVariables false

-- tbl:opt3sat, literal row 1; truth mask 254.
def olderOptimalClause01Predicate (a b c : Bool) : Bool := ((a || b) || c)
def olderOptimalClause01Witness (a b c : Bool) : Bool := (a || b)
def olderOptimalClause01Literal (a b c s : Bool) : Int := ((-1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + (1)
def olderOptimalClause01Terms : List (QTerm 4) := [QTerm.linear (-1) 2, QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.constant 1]
def olderOptimalClause01Qubo : Quadratic 4 := termsCompile olderOptimalClause01Terms

theorem olderOptimalClause01_literal_correct (a b c s : Bool) :
    olderOptimalClause01Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause01Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause01_literal_certificate :
    TernaryTableCertificate olderOptimalClause01Literal olderOptimalClause01Predicate olderOptimalClause01Witness := by decide

theorem olderOptimalClause01_predicate_mask (a b c : Bool) :
    olderOptimalClause01Predicate a b c = ternaryTruth 254 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause01_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause01Qubo) (ternaryTablePredicate olderOptimalClause01Predicate) := by
  exact ternary_table_encodes olderOptimalClause01_literal_correct olderOptimalClause01_literal_certificate

theorem olderOptimalClause01_witness (a b c : Bool) (h : olderOptimalClause01Predicate a b c = true) :
    olderOptimalClause01Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause01Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause01_literal_correct olderOptimalClause01_literal_certificate a b c h

theorem olderOptimalClause01_one_auxiliary : ternaryOneAuxiliary 254 := by
  exact ternary_table_one_auxiliary olderOptimalClause01_encodes olderOptimalClause01_predicate_mask

theorem olderOptimalClause01_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 254 := by
  exact ⟨olderOptimalClause01_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause01_coefficient_metrics :
    quboSupportSize olderOptimalClause01Qubo = 5 ∧
    quboCoefficientBound olderOptimalClause01Qubo = 1 ∧
    olderOptimalClause01Qubo.constant = 1 := by decide

theorem olderOptimalClause01_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause01Literal olderOptimalClause01Predicate olderOptimalClause01Witness := by decide

theorem olderOptimalClause01_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause01Qubo)
      (fun x => if olderOptimalClause01Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause01_literal_correct olderOptimalClause01_unit_cost_certificate

-- tbl:opt3sat, literal row 2; truth mask 253.
def olderOptimalClause02Predicate (a b c : Bool) : Bool := ((a || b) || (!c))
def olderOptimalClause02Witness (a b c : Bool) : Bool := (a || b)
def olderOptimalClause02Literal (a b c s : Bool) : Int := ((1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderOptimalClause02Terms : List (QTerm 4) := [QTerm.linear 1 2, QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderOptimalClause02Qubo : Quadratic 4 := termsCompile olderOptimalClause02Terms

theorem olderOptimalClause02_literal_correct (a b c s : Bool) :
    olderOptimalClause02Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause02Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause02_literal_certificate :
    TernaryTableCertificate olderOptimalClause02Literal olderOptimalClause02Predicate olderOptimalClause02Witness := by decide

theorem olderOptimalClause02_predicate_mask (a b c : Bool) :
    olderOptimalClause02Predicate a b c = ternaryTruth 253 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause02_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause02Qubo) (ternaryTablePredicate olderOptimalClause02Predicate) := by
  exact ternary_table_encodes olderOptimalClause02_literal_correct olderOptimalClause02_literal_certificate

theorem olderOptimalClause02_witness (a b c : Bool) (h : olderOptimalClause02Predicate a b c = true) :
    olderOptimalClause02Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause02Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause02_literal_correct olderOptimalClause02_literal_certificate a b c h

theorem olderOptimalClause02_one_auxiliary : ternaryOneAuxiliary 253 := by
  exact ternary_table_one_auxiliary olderOptimalClause02_encodes olderOptimalClause02_predicate_mask

theorem olderOptimalClause02_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 253 := by
  exact ⟨olderOptimalClause02_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause02_coefficient_metrics :
    quboSupportSize olderOptimalClause02Qubo = 6 ∧
    quboCoefficientBound olderOptimalClause02Qubo = 1 ∧
    olderOptimalClause02Qubo.constant = 0 := by decide

theorem olderOptimalClause02_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause02Literal olderOptimalClause02Predicate olderOptimalClause02Witness := by decide

theorem olderOptimalClause02_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause02Qubo)
      (fun x => if olderOptimalClause02Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause02_literal_correct olderOptimalClause02_unit_cost_certificate

-- tbl:opt3sat, literal row 3; truth mask 251.
def olderOptimalClause03Predicate (a b c : Bool) : Bool := ((a || (!b)) || c)
def olderOptimalClause03Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause03Literal (a b c s : Bool) : Int := ((1) * bit b) + ((-1) * bit b * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderOptimalClause03Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderOptimalClause03Qubo : Quadratic 4 := termsCompile olderOptimalClause03Terms

theorem olderOptimalClause03_literal_correct (a b c s : Bool) :
    olderOptimalClause03Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause03Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause03_literal_certificate :
    TernaryTableCertificate olderOptimalClause03Literal olderOptimalClause03Predicate olderOptimalClause03Witness := by decide

theorem olderOptimalClause03_predicate_mask (a b c : Bool) :
    olderOptimalClause03Predicate a b c = ternaryTruth 251 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause03_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause03Qubo) (ternaryTablePredicate olderOptimalClause03Predicate) := by
  exact ternary_table_encodes olderOptimalClause03_literal_correct olderOptimalClause03_literal_certificate

theorem olderOptimalClause03_witness (a b c : Bool) (h : olderOptimalClause03Predicate a b c = true) :
    olderOptimalClause03Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause03Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause03_literal_correct olderOptimalClause03_literal_certificate a b c h

theorem olderOptimalClause03_one_auxiliary : ternaryOneAuxiliary 251 := by
  exact ternary_table_one_auxiliary olderOptimalClause03_encodes olderOptimalClause03_predicate_mask

theorem olderOptimalClause03_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 251 := by
  exact ⟨olderOptimalClause03_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause03_coefficient_metrics :
    quboSupportSize olderOptimalClause03Qubo = 6 ∧
    quboCoefficientBound olderOptimalClause03Qubo = 1 ∧
    olderOptimalClause03Qubo.constant = 0 := by decide

theorem olderOptimalClause03_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause03Literal olderOptimalClause03Predicate olderOptimalClause03Witness := by decide

theorem olderOptimalClause03_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause03Qubo)
      (fun x => if olderOptimalClause03Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause03_literal_correct olderOptimalClause03_unit_cost_certificate

-- tbl:opt3sat, literal row 4; truth mask 239.
def olderOptimalClause04Predicate (a b c : Bool) : Bool := (((!a) || b) || c)
def olderOptimalClause04Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause04Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderOptimalClause04Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderOptimalClause04Qubo : Quadratic 4 := termsCompile olderOptimalClause04Terms

theorem olderOptimalClause04_literal_correct (a b c s : Bool) :
    olderOptimalClause04Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause04Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause04_literal_certificate :
    TernaryTableCertificate olderOptimalClause04Literal olderOptimalClause04Predicate olderOptimalClause04Witness := by decide

theorem olderOptimalClause04_predicate_mask (a b c : Bool) :
    olderOptimalClause04Predicate a b c = ternaryTruth 239 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause04_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause04Qubo) (ternaryTablePredicate olderOptimalClause04Predicate) := by
  exact ternary_table_encodes olderOptimalClause04_literal_correct olderOptimalClause04_literal_certificate

theorem olderOptimalClause04_witness (a b c : Bool) (h : olderOptimalClause04Predicate a b c = true) :
    olderOptimalClause04Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause04Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause04_literal_correct olderOptimalClause04_literal_certificate a b c h

theorem olderOptimalClause04_one_auxiliary : ternaryOneAuxiliary 239 := by
  exact ternary_table_one_auxiliary olderOptimalClause04_encodes olderOptimalClause04_predicate_mask

theorem olderOptimalClause04_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 239 := by
  exact ⟨olderOptimalClause04_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause04_coefficient_metrics :
    quboSupportSize olderOptimalClause04Qubo = 6 ∧
    quboCoefficientBound olderOptimalClause04Qubo = 1 ∧
    olderOptimalClause04Qubo.constant = 0 := by decide

theorem olderOptimalClause04_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause04Literal olderOptimalClause04Predicate olderOptimalClause04Witness := by decide

theorem olderOptimalClause04_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause04Qubo)
      (fun x => if olderOptimalClause04Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause04_literal_correct olderOptimalClause04_unit_cost_certificate

-- tbl:opt3sat, literal row 5; truth mask 247.
def olderOptimalClause05Predicate (a b c : Bool) : Bool := ((a || (!b)) || (!c))
def olderOptimalClause05Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause05Literal (a b c s : Bool) : Int := ((1) * bit b * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderOptimalClause05Terms : List (QTerm 4) := [QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderOptimalClause05Qubo : Quadratic 4 := termsCompile olderOptimalClause05Terms

theorem olderOptimalClause05_literal_correct (a b c s : Bool) :
    olderOptimalClause05Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause05Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause05_literal_certificate :
    TernaryTableCertificate olderOptimalClause05Literal olderOptimalClause05Predicate olderOptimalClause05Witness := by decide

theorem olderOptimalClause05_predicate_mask (a b c : Bool) :
    olderOptimalClause05Predicate a b c = ternaryTruth 247 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause05_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause05Qubo) (ternaryTablePredicate olderOptimalClause05Predicate) := by
  exact ternary_table_encodes olderOptimalClause05_literal_correct olderOptimalClause05_literal_certificate

theorem olderOptimalClause05_witness (a b c : Bool) (h : olderOptimalClause05Predicate a b c = true) :
    olderOptimalClause05Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause05Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause05_literal_correct olderOptimalClause05_literal_certificate a b c h

theorem olderOptimalClause05_one_auxiliary : ternaryOneAuxiliary 247 := by
  exact ternary_table_one_auxiliary olderOptimalClause05_encodes olderOptimalClause05_predicate_mask

theorem olderOptimalClause05_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 247 := by
  exact ⟨olderOptimalClause05_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause05_coefficient_metrics :
    quboSupportSize olderOptimalClause05Qubo = 5 ∧
    quboCoefficientBound olderOptimalClause05Qubo = 2 ∧
    olderOptimalClause05Qubo.constant = 0 := by decide

theorem olderOptimalClause05_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause05Literal olderOptimalClause05Predicate olderOptimalClause05Witness := by decide

theorem olderOptimalClause05_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause05Qubo)
      (fun x => if olderOptimalClause05Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause05_literal_correct olderOptimalClause05_unit_cost_certificate

-- tbl:opt3sat, literal row 6; truth mask 223.
def olderOptimalClause06Predicate (a b c : Bool) : Bool := (((!a) || b) || (!c))
def olderOptimalClause06Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause06Literal (a b c s : Bool) : Int := ((1) * bit a * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderOptimalClause06Terms : List (QTerm 4) := [QTerm.product 1 0 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderOptimalClause06Qubo : Quadratic 4 := termsCompile olderOptimalClause06Terms

theorem olderOptimalClause06_literal_correct (a b c s : Bool) :
    olderOptimalClause06Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause06Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause06_literal_certificate :
    TernaryTableCertificate olderOptimalClause06Literal olderOptimalClause06Predicate olderOptimalClause06Witness := by decide

theorem olderOptimalClause06_predicate_mask (a b c : Bool) :
    olderOptimalClause06Predicate a b c = ternaryTruth 223 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause06_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause06Qubo) (ternaryTablePredicate olderOptimalClause06Predicate) := by
  exact ternary_table_encodes olderOptimalClause06_literal_correct olderOptimalClause06_literal_certificate

theorem olderOptimalClause06_witness (a b c : Bool) (h : olderOptimalClause06Predicate a b c = true) :
    olderOptimalClause06Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause06Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause06_literal_correct olderOptimalClause06_literal_certificate a b c h

theorem olderOptimalClause06_one_auxiliary : ternaryOneAuxiliary 223 := by
  exact ternary_table_one_auxiliary olderOptimalClause06_encodes olderOptimalClause06_predicate_mask

theorem olderOptimalClause06_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 223 := by
  exact ⟨olderOptimalClause06_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause06_coefficient_metrics :
    quboSupportSize olderOptimalClause06Qubo = 5 ∧
    quboCoefficientBound olderOptimalClause06Qubo = 2 ∧
    olderOptimalClause06Qubo.constant = 0 := by decide

theorem olderOptimalClause06_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause06Literal olderOptimalClause06Predicate olderOptimalClause06Witness := by decide

theorem olderOptimalClause06_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause06Qubo)
      (fun x => if olderOptimalClause06Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause06_literal_correct olderOptimalClause06_unit_cost_certificate

-- tbl:opt3sat, literal row 7; truth mask 191.
def olderOptimalClause07Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || c)
def olderOptimalClause07Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause07Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderOptimalClause07Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderOptimalClause07Qubo : Quadratic 4 := termsCompile olderOptimalClause07Terms

theorem olderOptimalClause07_literal_correct (a b c s : Bool) :
    olderOptimalClause07Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause07Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause07_literal_certificate :
    TernaryTableCertificate olderOptimalClause07Literal olderOptimalClause07Predicate olderOptimalClause07Witness := by decide

theorem olderOptimalClause07_predicate_mask (a b c : Bool) :
    olderOptimalClause07Predicate a b c = ternaryTruth 191 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause07_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause07Qubo) (ternaryTablePredicate olderOptimalClause07Predicate) := by
  exact ternary_table_encodes olderOptimalClause07_literal_correct olderOptimalClause07_literal_certificate

theorem olderOptimalClause07_witness (a b c : Bool) (h : olderOptimalClause07Predicate a b c = true) :
    olderOptimalClause07Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause07Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause07_literal_correct olderOptimalClause07_literal_certificate a b c h

theorem olderOptimalClause07_one_auxiliary : ternaryOneAuxiliary 191 := by
  exact ternary_table_one_auxiliary olderOptimalClause07_encodes olderOptimalClause07_predicate_mask

theorem olderOptimalClause07_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 191 := by
  exact ⟨olderOptimalClause07_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause07_coefficient_metrics :
    quboSupportSize olderOptimalClause07Qubo = 5 ∧
    quboCoefficientBound olderOptimalClause07Qubo = 2 ∧
    olderOptimalClause07Qubo.constant = 0 := by decide

theorem olderOptimalClause07_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause07Literal olderOptimalClause07Predicate olderOptimalClause07Witness := by decide

theorem olderOptimalClause07_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause07Qubo)
      (fun x => if olderOptimalClause07Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause07_literal_correct olderOptimalClause07_unit_cost_certificate

-- tbl:opt3sat, literal row 8; truth mask 127.
def olderOptimalClause08Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || (!c))
def olderOptimalClause08Witness (a b c : Bool) : Bool := (a && b)
def olderOptimalClause08Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderOptimalClause08Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderOptimalClause08Qubo : Quadratic 4 := termsCompile olderOptimalClause08Terms

theorem olderOptimalClause08_literal_correct (a b c s : Bool) :
    olderOptimalClause08Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderOptimalClause08Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderOptimalClause08_literal_certificate :
    TernaryTableCertificate olderOptimalClause08Literal olderOptimalClause08Predicate olderOptimalClause08Witness := by decide

theorem olderOptimalClause08_predicate_mask (a b c : Bool) :
    olderOptimalClause08Predicate a b c = ternaryTruth 127 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderOptimalClause08_encodes :
    Encodes (ternaryTableEnergy olderOptimalClause08Qubo) (ternaryTablePredicate olderOptimalClause08Predicate) := by
  exact ternary_table_encodes olderOptimalClause08_literal_correct olderOptimalClause08_literal_certificate

theorem olderOptimalClause08_witness (a b c : Bool) (h : olderOptimalClause08Predicate a b c = true) :
    olderOptimalClause08Qubo.eval (ternaryAuxiliaryAssignment a b c (olderOptimalClause08Witness a b c)) = 0 := by
  exact ternary_table_witness olderOptimalClause08_literal_correct olderOptimalClause08_literal_certificate a b c h

theorem olderOptimalClause08_one_auxiliary : ternaryOneAuxiliary 127 := by
  exact ternary_table_one_auxiliary olderOptimalClause08_encodes olderOptimalClause08_predicate_mask

theorem olderOptimalClause08_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 127 := by
  exact ⟨olderOptimalClause08_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderOptimalClause08_coefficient_metrics :
    quboSupportSize olderOptimalClause08Qubo = 5 ∧
    quboCoefficientBound olderOptimalClause08Qubo = 1 ∧
    olderOptimalClause08Qubo.constant = 0 := by decide

theorem olderOptimalClause08_unit_cost_certificate :
    TernaryUnitCostCertificate olderOptimalClause08Literal olderOptimalClause08Predicate olderOptimalClause08Witness := by decide

theorem olderOptimalClause08_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderOptimalClause08Qubo)
      (fun x => if olderOptimalClause08Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderOptimalClause08_literal_correct olderOptimalClause08_unit_cost_certificate

end CryptoQUBO
