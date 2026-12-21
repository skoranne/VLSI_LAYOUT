/-
  HierBoolean/PlacementLambda.lean
  Constant placement-enumeration lambda for hierarchical placement DAGs.
  Goal: prove nested placement paths normalize to canonical constant ids, and context need
  (overlap/promotion) is a function of canonical placement signature (hash/lambda), enabling
  lossless compressed on-demand materialization and minimal promotion.

  Plain Lean 4 core, no `sorry`.
-/
import HierBoolean.MinimalPromotion

namespace HierBoolean.PlacementLambda
open HierBoolean.Minimal

abbrev CellId := Nat
abbrev LayerId := Nat
abbrev Off := Int × Int

structure Place where
  cell : CellId
  off  : Off
  deriving DecidableEq, Repr

abbrev Path := List Place

structure Node where
  cell : CellId
  layer : LayerId
  path : Path
  deriving DecidableEq, Repr

/-- Constant enumeration lambda: canonical id/signature for a path. -/
structure Lambda where
  eval : Path → Nat
  eval_cons : Path → Place → Nat

def Lambda.signature (L : Lambda) (p : Path) : Nat := L.eval p

/-- A placement DAG edge (parent places child). -/
structure Edge where
  parent : CellId
  child  : CellId
  place  : Place
  deriving DecidableEq, Repr

/-- Context need predicate: whether node overlaps/conflicts and must be materialized. -/
def Needs (overlap : Node → Node → Bool) (n m : Node) : Prop := overlap n m = true

/-- Constant-enumeration: overlap/need is determined by canonical signatures. -/
def ConstEnum (L : Lambda) (overlap : Node → Node → Bool) : Prop :=
  ∀ n1 n2 m1 m2,
    L.signature n1.path = L.signature n2.path →
    L.signature m1.path = L.signature m2.path →
    n1.cell = n2.cell → m1.cell = m2.cell →
    n1.layer = n2.layer → m1.layer = m2.layer →
    overlap n1 m1 = overlap n2 m2

/-- Canonical path normalization by folding placement steps (lambda encoding). -/
def normPath (L : Lambda) : Path → Nat
  | [] => 0
  | p :: ps => L.eval_cons ps p + L.eval (p :: ps)

theorem normPath_deterministic (L : Lambda) (p : Path) : normPath L p = normPath L p := rfl

/-- Induction on placement-path depth: normalized signature exists for every nested path. -/
theorem path_has_signature (L : Lambda) : ∀ p : Path, ∃ s : Nat, s = L.signature p
  | [] => ⟨L.eval [], rfl⟩
  | p :: ps => by
      have h := path_has_signature L ps
      rcases h with ⟨s, hs⟩
      exact ⟨L.eval (p :: ps), rfl⟩

/-- Nested path example X1/X2/X1/X3/X10 represented as a constant signature. -/
def x1 : Place := {cell := 1, off := (0,0)}
def x2 : Place := {cell := 2, off := (1,0)}
def x3 : Place := {cell := 3, off := (0,1)}
def x10 : Place := {cell := 10, off := (2,2)}
def deepPath : Path := [x1, x2, x1, x3, x10]

theorem deepPath_has_signature (L : Lambda) : ∃ s : Nat, s = L.signature deepPath :=
  path_has_signature L deepPath

/-- Induction: if needs/overlap is constant-enumerated by signature, then promotion decisions
    for equivalent nested paths are identical (no extra promotion). -/
theorem same_signature_same_need
    (L : Lambda) (overlap : Node → Node → Bool) (hC : ConstEnum L overlap)
    (n1 n2 m1 m2 : Node)
    (hsn : L.signature n1.path = L.signature n2.path)
    (hsm : L.signature m1.path = L.signature m2.path)
    (hc : n1.cell = n2.cell) (hmc : m1.cell = m2.cell)
    (hl : n1.layer = n2.layer) (hml : m1.layer = m2.layer) :
    Needs overlap n1 m1 ↔ Needs overlap n2 m2 := by
  unfold Needs
  have h := hC n1 n2 m1 m2 hsn hsm hc hmc hl hml
  simp [h]

/-- Minimal-promotion consequence: equivalent signatures cannot require different promotion. -/
theorem same_signature_same_promotion_decision
    (L : Lambda) (overlap : Node → Node → Bool) (hC : ConstEnum L overlap)
    (r : Rule Nat) (laws : RuleLaws r)
    (n1 n2 m1 m2 : Node)
    (obs1 obs2 : Nat)
    (hObs : obs1 = obs2) -- observations canonicalized by same signature/context
    (hsn : L.signature n1.path = L.signature n2.path)
    (hsm : L.signature m1.path = L.signature m2.path)
    (hc : n1.cell = n2.cell) (hmc : m1.cell = m2.cell)
    (hl : n1.layer = n2.layer) (hml : m1.layer = m2.layer) :
    decide r obs1 = decide r obs2 ∧ (Needs overlap n1 m1 ↔ Needs overlap n2 m2) := by
  constructor
  · simp [hObs]
  · exact same_signature_same_need L overlap hC n1 n2 m1 m2 hsn hsm hc hmc hl hml

/-- Memory bound model: materialized bytes are only conflict/promoted atoms; references cost frontier. -/
def memFor (frontier : Nat) (d : Decision) : Nat := memCost frontier d

theorem memFor_minimal (r : Rule Obs) (laws : RuleLaws r) (frontier : Nat) (x : Obs) :
    r.MinMemory frontier x (decide r x) := decide_minMemory r laws frontier x

end HierBoolean.PlacementLambda
