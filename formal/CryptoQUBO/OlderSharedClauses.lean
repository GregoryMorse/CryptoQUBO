module
public import CryptoQUBO.OlderTableCore
@[expose] public section
namespace CryptoQUBO

-- Generated from the pinned primary LaTeX by scripts/export_older_tables.py.
-- Source sparsity optimality is a separate proof obligation.
set_option linter.unusedVariables false

-- tbl:avg3sat, literal row 1; truth mask 254.
def olderSharedClause01Predicate (a b c : Bool) : Bool := ((a || b) || c)
def olderSharedClause01Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause01Literal (a b c s : Bool) : Int := ((-1) * bit b) + ((-1) * bit c) + ((1) * bit b * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((1) * bit c * bit s) + (1)
def olderSharedClause01Terms : List (QTerm 4) := [QTerm.linear (-1) 1, QTerm.linear (-1) 2, QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3, QTerm.constant 1]
def olderSharedClause01Qubo : Quadratic 4 := termsCompile olderSharedClause01Terms

theorem olderSharedClause01_literal_correct (a b c s : Bool) :
    olderSharedClause01Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause01Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause01_literal_certificate :
    TernaryTableCertificate olderSharedClause01Literal olderSharedClause01Predicate olderSharedClause01Witness := by decide

theorem olderSharedClause01_predicate_mask (a b c : Bool) :
    olderSharedClause01Predicate a b c = ternaryTruth 254 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause01_encodes :
    Encodes (ternaryTableEnergy olderSharedClause01Qubo) (ternaryTablePredicate olderSharedClause01Predicate) := by
  exact ternary_table_encodes olderSharedClause01_literal_correct olderSharedClause01_literal_certificate

theorem olderSharedClause01_witness (a b c : Bool) (h : olderSharedClause01Predicate a b c = true) :
    olderSharedClause01Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause01Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause01_literal_correct olderSharedClause01_literal_certificate a b c h

theorem olderSharedClause01_one_auxiliary : ternaryOneAuxiliary 254 := by
  exact ternary_table_one_auxiliary olderSharedClause01_encodes olderSharedClause01_predicate_mask

theorem olderSharedClause01_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 254 := by
  exact ⟨olderSharedClause01_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause01_coefficient_metrics :
    quboSupportSize olderSharedClause01Qubo = 6 ∧
    quboCoefficientBound olderSharedClause01Qubo = 1 ∧
    olderSharedClause01Qubo.constant = 1 := by decide

theorem olderSharedClause01_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause01Literal olderSharedClause01Predicate olderSharedClause01Witness := by decide

theorem olderSharedClause01_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause01Qubo)
      (fun x => if olderSharedClause01Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause01_literal_correct olderSharedClause01_unit_cost_certificate

-- tbl:avg3sat, literal row 2; truth mask 253.
def olderSharedClause02Predicate (a b c : Bool) : Bool := ((a || b) || (!c))
def olderSharedClause02Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause02Literal (a b c s : Bool) : Int := ((1) * bit c) + ((-1) * bit b * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderSharedClause02Terms : List (QTerm 4) := [QTerm.linear 1 2, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderSharedClause02Qubo : Quadratic 4 := termsCompile olderSharedClause02Terms

theorem olderSharedClause02_literal_correct (a b c s : Bool) :
    olderSharedClause02Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause02Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause02_literal_certificate :
    TernaryTableCertificate olderSharedClause02Literal olderSharedClause02Predicate olderSharedClause02Witness := by decide

theorem olderSharedClause02_predicate_mask (a b c : Bool) :
    olderSharedClause02Predicate a b c = ternaryTruth 253 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause02_encodes :
    Encodes (ternaryTableEnergy olderSharedClause02Qubo) (ternaryTablePredicate olderSharedClause02Predicate) := by
  exact ternary_table_encodes olderSharedClause02_literal_correct olderSharedClause02_literal_certificate

theorem olderSharedClause02_witness (a b c : Bool) (h : olderSharedClause02Predicate a b c = true) :
    olderSharedClause02Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause02Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause02_literal_correct olderSharedClause02_literal_certificate a b c h

theorem olderSharedClause02_one_auxiliary : ternaryOneAuxiliary 253 := by
  exact ternary_table_one_auxiliary olderSharedClause02_encodes olderSharedClause02_predicate_mask

theorem olderSharedClause02_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 253 := by
  exact ⟨olderSharedClause02_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause02_coefficient_metrics :
    quboSupportSize olderSharedClause02Qubo = 6 ∧
    quboCoefficientBound olderSharedClause02Qubo = 1 ∧
    olderSharedClause02Qubo.constant = 0 := by decide

theorem olderSharedClause02_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause02Literal olderSharedClause02Predicate olderSharedClause02Witness := by decide

theorem olderSharedClause02_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause02Qubo)
      (fun x => if olderSharedClause02Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause02_literal_correct olderSharedClause02_unit_cost_certificate

-- tbl:avg3sat, literal row 3; truth mask 251.
def olderSharedClause03Predicate (a b c : Bool) : Bool := ((a || (!b)) || c)
def olderSharedClause03Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause03Literal (a b c s : Bool) : Int := ((1) * bit b) + ((-1) * bit a * bit b) + ((1) * bit a * bit c) + ((-1) * bit b * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderSharedClause03Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.product (-1) 0 1, QTerm.product 1 0 2, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderSharedClause03Qubo : Quadratic 4 := termsCompile olderSharedClause03Terms

theorem olderSharedClause03_literal_correct (a b c s : Bool) :
    olderSharedClause03Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause03Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause03_literal_certificate :
    TernaryTableCertificate olderSharedClause03Literal olderSharedClause03Predicate olderSharedClause03Witness := by decide

theorem olderSharedClause03_predicate_mask (a b c : Bool) :
    olderSharedClause03Predicate a b c = ternaryTruth 251 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause03_encodes :
    Encodes (ternaryTableEnergy olderSharedClause03Qubo) (ternaryTablePredicate olderSharedClause03Predicate) := by
  exact ternary_table_encodes olderSharedClause03_literal_correct olderSharedClause03_literal_certificate

theorem olderSharedClause03_witness (a b c : Bool) (h : olderSharedClause03Predicate a b c = true) :
    olderSharedClause03Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause03Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause03_literal_correct olderSharedClause03_literal_certificate a b c h

theorem olderSharedClause03_one_auxiliary : ternaryOneAuxiliary 251 := by
  exact ternary_table_one_auxiliary olderSharedClause03_encodes olderSharedClause03_predicate_mask

theorem olderSharedClause03_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 251 := by
  exact ⟨olderSharedClause03_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause03_coefficient_metrics :
    quboSupportSize olderSharedClause03Qubo = 8 ∧
    quboCoefficientBound olderSharedClause03Qubo = 1 ∧
    olderSharedClause03Qubo.constant = 0 := by decide

theorem olderSharedClause03_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause03Literal olderSharedClause03Predicate olderSharedClause03Witness := by decide

theorem olderSharedClause03_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause03Qubo)
      (fun x => if olderSharedClause03Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause03_literal_correct olderSharedClause03_unit_cost_certificate

-- tbl:avg3sat, literal row 4; truth mask 239.
def olderSharedClause04Predicate (a b c : Bool) : Bool := (((!a) || b) || c)
def olderSharedClause04Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause04Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit b) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderSharedClause04Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderSharedClause04Qubo : Quadratic 4 := termsCompile olderSharedClause04Terms

theorem olderSharedClause04_literal_correct (a b c s : Bool) :
    olderSharedClause04Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause04Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause04_literal_certificate :
    TernaryTableCertificate olderSharedClause04Literal olderSharedClause04Predicate olderSharedClause04Witness := by decide

theorem olderSharedClause04_predicate_mask (a b c : Bool) :
    olderSharedClause04Predicate a b c = ternaryTruth 239 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause04_encodes :
    Encodes (ternaryTableEnergy olderSharedClause04Qubo) (ternaryTablePredicate olderSharedClause04Predicate) := by
  exact ternary_table_encodes olderSharedClause04_literal_correct olderSharedClause04_literal_certificate

theorem olderSharedClause04_witness (a b c : Bool) (h : olderSharedClause04Predicate a b c = true) :
    olderSharedClause04Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause04Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause04_literal_correct olderSharedClause04_literal_certificate a b c h

theorem olderSharedClause04_one_auxiliary : ternaryOneAuxiliary 239 := by
  exact ternary_table_one_auxiliary olderSharedClause04_encodes olderSharedClause04_predicate_mask

theorem olderSharedClause04_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 239 := by
  exact ⟨olderSharedClause04_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause04_coefficient_metrics :
    quboSupportSize olderSharedClause04Qubo = 6 ∧
    quboCoefficientBound olderSharedClause04Qubo = 1 ∧
    olderSharedClause04Qubo.constant = 0 := by decide

theorem olderSharedClause04_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause04Literal olderSharedClause04Predicate olderSharedClause04Witness := by decide

theorem olderSharedClause04_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause04Qubo)
      (fun x => if olderSharedClause04Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause04_literal_correct olderSharedClause04_unit_cost_certificate

-- tbl:avg3sat, literal row 5; truth mask 247.
def olderSharedClause05Predicate (a b c : Bool) : Bool := ((a || (!b)) || (!c))
def olderSharedClause05Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause05Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit b) + ((-1) * bit a * bit c) + ((1) * bit b * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((1) * bit c * bit s)
def olderSharedClause05Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 2, QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]
def olderSharedClause05Qubo : Quadratic 4 := termsCompile olderSharedClause05Terms

theorem olderSharedClause05_literal_correct (a b c s : Bool) :
    olderSharedClause05Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause05Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause05_literal_certificate :
    TernaryTableCertificate olderSharedClause05Literal olderSharedClause05Predicate olderSharedClause05Witness := by decide

theorem olderSharedClause05_predicate_mask (a b c : Bool) :
    olderSharedClause05Predicate a b c = ternaryTruth 247 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause05_encodes :
    Encodes (ternaryTableEnergy olderSharedClause05Qubo) (ternaryTablePredicate olderSharedClause05Predicate) := by
  exact ternary_table_encodes olderSharedClause05_literal_correct olderSharedClause05_literal_certificate

theorem olderSharedClause05_witness (a b c : Bool) (h : olderSharedClause05Predicate a b c = true) :
    olderSharedClause05Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause05Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause05_literal_correct olderSharedClause05_literal_certificate a b c h

theorem olderSharedClause05_one_auxiliary : ternaryOneAuxiliary 247 := by
  exact ternary_table_one_auxiliary olderSharedClause05_encodes olderSharedClause05_predicate_mask

theorem olderSharedClause05_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 247 := by
  exact ⟨olderSharedClause05_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause05_coefficient_metrics :
    quboSupportSize olderSharedClause05Qubo = 7 ∧
    quboCoefficientBound olderSharedClause05Qubo = 1 ∧
    olderSharedClause05Qubo.constant = 0 := by decide

theorem olderSharedClause05_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause05Literal olderSharedClause05Predicate olderSharedClause05Witness := by decide

theorem olderSharedClause05_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause05Qubo)
      (fun x => if olderSharedClause05Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause05_literal_correct olderSharedClause05_unit_cost_certificate

-- tbl:avg3sat, literal row 6; truth mask 223.
def olderSharedClause06Predicate (a b c : Bool) : Bool := (((!a) || b) || (!c))
def olderSharedClause06Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause06Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit b) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((1) * bit c * bit s)
def olderSharedClause06Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 1, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]
def olderSharedClause06Qubo : Quadratic 4 := termsCompile olderSharedClause06Terms

theorem olderSharedClause06_literal_correct (a b c s : Bool) :
    olderSharedClause06Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause06Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause06_literal_certificate :
    TernaryTableCertificate olderSharedClause06Literal olderSharedClause06Predicate olderSharedClause06Witness := by decide

theorem olderSharedClause06_predicate_mask (a b c : Bool) :
    olderSharedClause06Predicate a b c = ternaryTruth 223 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause06_encodes :
    Encodes (ternaryTableEnergy olderSharedClause06Qubo) (ternaryTablePredicate olderSharedClause06Predicate) := by
  exact ternary_table_encodes olderSharedClause06_literal_correct olderSharedClause06_literal_certificate

theorem olderSharedClause06_witness (a b c : Bool) (h : olderSharedClause06Predicate a b c = true) :
    olderSharedClause06Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause06Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause06_literal_correct olderSharedClause06_literal_certificate a b c h

theorem olderSharedClause06_one_auxiliary : ternaryOneAuxiliary 223 := by
  exact ternary_table_one_auxiliary olderSharedClause06_encodes olderSharedClause06_predicate_mask

theorem olderSharedClause06_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 223 := by
  exact ⟨olderSharedClause06_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause06_coefficient_metrics :
    quboSupportSize olderSharedClause06Qubo = 5 ∧
    quboCoefficientBound olderSharedClause06Qubo = 1 ∧
    olderSharedClause06Qubo.constant = 0 := by decide

theorem olderSharedClause06_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause06Literal olderSharedClause06Predicate olderSharedClause06Witness := by decide

theorem olderSharedClause06_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause06Qubo)
      (fun x => if olderSharedClause06Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause06_literal_correct olderSharedClause06_unit_cost_certificate

-- tbl:avg3sat, literal row 7; truth mask 191.
def olderSharedClause07Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || c)
def olderSharedClause07Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause07Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((1) * bit c * bit s)
def olderSharedClause07Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product 1 2 3]
def olderSharedClause07Qubo : Quadratic 4 := termsCompile olderSharedClause07Terms

theorem olderSharedClause07_literal_correct (a b c s : Bool) :
    olderSharedClause07Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause07Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause07_literal_certificate :
    TernaryTableCertificate olderSharedClause07Literal olderSharedClause07Predicate olderSharedClause07Witness := by decide

theorem olderSharedClause07_predicate_mask (a b c : Bool) :
    olderSharedClause07Predicate a b c = ternaryTruth 191 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause07_encodes :
    Encodes (ternaryTableEnergy olderSharedClause07Qubo) (ternaryTablePredicate olderSharedClause07Predicate) := by
  exact ternary_table_encodes olderSharedClause07_literal_correct olderSharedClause07_literal_certificate

theorem olderSharedClause07_witness (a b c : Bool) (h : olderSharedClause07Predicate a b c = true) :
    olderSharedClause07Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause07Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause07_literal_correct olderSharedClause07_literal_certificate a b c h

theorem olderSharedClause07_one_auxiliary : ternaryOneAuxiliary 191 := by
  exact ternary_table_one_auxiliary olderSharedClause07_encodes olderSharedClause07_predicate_mask

theorem olderSharedClause07_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 191 := by
  exact ⟨olderSharedClause07_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause07_coefficient_metrics :
    quboSupportSize olderSharedClause07Qubo = 5 ∧
    quboCoefficientBound olderSharedClause07Qubo = 1 ∧
    olderSharedClause07Qubo.constant = 0 := by decide

theorem olderSharedClause07_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause07Literal olderSharedClause07Predicate olderSharedClause07Witness := by decide

theorem olderSharedClause07_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause07Qubo)
      (fun x => if olderSharedClause07Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause07_literal_correct olderSharedClause07_unit_cost_certificate

-- tbl:avg3sat, literal row 8; truth mask 127.
def olderSharedClause08Predicate (a b c : Bool) : Bool := (((!a) || (!b)) || (!c))
def olderSharedClause08Witness (a b c : Bool) : Bool := (a && (!b))
def olderSharedClause08Literal (a b c s : Bool) : Int := ((1) * bit a * bit c) + ((-1) * bit a * bit s) + ((1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderSharedClause08Terms : List (QTerm 4) := [QTerm.product 1 0 2, QTerm.product (-1) 0 3, QTerm.product 1 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderSharedClause08Qubo : Quadratic 4 := termsCompile olderSharedClause08Terms

theorem olderSharedClause08_literal_correct (a b c s : Bool) :
    olderSharedClause08Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderSharedClause08Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderSharedClause08_literal_certificate :
    TernaryTableCertificate olderSharedClause08Literal olderSharedClause08Predicate olderSharedClause08Witness := by decide

theorem olderSharedClause08_predicate_mask (a b c : Bool) :
    olderSharedClause08Predicate a b c = ternaryTruth 127 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderSharedClause08_encodes :
    Encodes (ternaryTableEnergy olderSharedClause08Qubo) (ternaryTablePredicate olderSharedClause08Predicate) := by
  exact ternary_table_encodes olderSharedClause08_literal_correct olderSharedClause08_literal_certificate

theorem olderSharedClause08_witness (a b c : Bool) (h : olderSharedClause08Predicate a b c = true) :
    olderSharedClause08Qubo.eval (ternaryAuxiliaryAssignment a b c (olderSharedClause08Witness a b c)) = 0 := by
  exact ternary_table_witness olderSharedClause08_literal_correct olderSharedClause08_literal_certificate a b c h

theorem olderSharedClause08_one_auxiliary : ternaryOneAuxiliary 127 := by
  exact ternary_table_one_auxiliary olderSharedClause08_encodes olderSharedClause08_predicate_mask

theorem olderSharedClause08_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 127 := by
  exact ⟨olderSharedClause08_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderSharedClause08_coefficient_metrics :
    quboSupportSize olderSharedClause08Qubo = 5 ∧
    quboCoefficientBound olderSharedClause08Qubo = 1 ∧
    olderSharedClause08Qubo.constant = 0 := by decide

theorem olderSharedClause08_unit_cost_certificate :
    TernaryUnitCostCertificate olderSharedClause08Literal olderSharedClause08Predicate olderSharedClause08Witness := by decide

theorem olderSharedClause08_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderSharedClause08Qubo)
      (fun x => if olderSharedClause08Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderSharedClause08_literal_correct olderSharedClause08_unit_cost_certificate

end CryptoQUBO
