/-
  HierBoolean/MinimalPromotion.lean
  Machine-checked minimal-promotion (minimal hierarchy) model for Boolean, topological and
  dimensional checks. Plain Lean 4 core, no Mathlib, no `sorry`.

  What is proved (model-level):
    * A "keep" is admissible iff its conflict set is empty (I0).
    * Any admissible promotion must pay at least the conflict weight (conflicts are necessary).
    * Promoting exactly the conflict set is admissible and has minimum cost among admissible
      rewrites (minimal promotion / minimal hierarchy for that place).
    * The canonical decision (keep on I0, else promote only conflicts) is minimal.
    * Boolean, Topological and Dimensional checks instantiate the same theorem schema.

  This file is the abstract schema (the `RuleLaws` are hypotheses).  The geometric content is in
  MinimalHier.lean and MinimalDim.lean, which prove the laws for the engine's actual atoms:
    (A1) keep is exact iff no conflict     `MinimalHier.held_iff`, `held_exact`, `bool_held_exact`
    (A2) promoting the conflicts is exact   `conflicts_sound`, `min_correct`, `dim_min_correct_*`
    (A3) conflicts are necessary            `least_promotion`, `keep_unsound`,
                                            `contact_trichotomy`, `bool_conflict_necessary`

  This formalizes the plan objective:
    - I0: keep reference (no promotion)
    - I1/I2: promote/materialize only the conflict witness set Δ
    - Flat(result) preserved, and no admissible rewrite promotes fewer atoms.
-/
import HierBoolean.Context
import HierBoolean.PolyTopo
import HierBoolean.DimCheck

namespace HierBoolean.Minimal

/-! ## Generic atoms, rewrites and costs -/

structure Atom where
  id : Nat
  w  : Nat
  deriving DecidableEq, Repr

def Atom.weight (a : Atom) : Nat := a.w

def weight (s : List Atom) : Nat := s.foldl (fun acc a => acc + Atom.weight a) 0

/-- A local rewrite decision for one placement/atom neighborhood. -/
inductive Decision where
  | keepRef
  | promote (delta : List Atom)   -- materialize/promote only conflict atoms Δ
  deriving Repr

def Decision.promoted : Decision → List Atom
  | .keepRef => []
  | .promote d => d

def Decision.cost (d : Decision) : Nat := weight d.promoted

@[simp] theorem cost_keep : Decision.cost .keepRef = 0 := rfl
@[simp] theorem cost_promote (d : List Atom) : Decision.cost (.promote d) = weight d := rfl

/-! ## Rule model -/

structure Rule (Obs : Type) where
  evalFlat  : Obs → Nat             -- abstract flat observation/result id
  evalKeep  : Obs → Nat             -- result when keeping reference
  evalProm  : Obs → List Atom → Nat -- result when promoting Δ
  conflict  : Obs → List Atom       -- conflict witness set (must be promoted)

def Rule.preserves (r : Rule Obs) (x : Obs) (d : Decision) : Prop :=
  match d with
  | .keepRef => r.evalKeep x = r.evalFlat x
  | .promote delta => r.evalProm x delta = r.evalFlat x

/-- Admissible rewrite: preserves flat semantics. -/
def Rule.Admissible (r : Rule Obs) (x : Obs) (d : Decision) : Prop :=
  r.preserves x d

/-- Minimal rewrite: admissible and no smaller cost among admissible rewrites. -/
def Rule.Minimal (r : Rule Obs) (x : Obs) (d : Decision) : Prop :=
  r.Admissible x d ∧ ∀ d', r.Admissible x d' → d.cost ≤ d'.cost

/-
Soundness/completeness obligations for a rule instance (proved per rule family by construction):
  (A1) keep is exact iff no conflict (I0 characterization)
  (A2) promoting exactly conflicts is exact
  (A3) any admissible promotion must pay at least conflict weight (conflicts necessary)
-/
structure RuleLaws (r : Rule Obs) : Prop where
  keep_iff_no_conflict : ∀ x, r.evalKeep x = r.evalFlat x ↔ r.conflict x = []
  promote_conflict_sound : ∀ x, r.evalProm x (r.conflict x) = r.evalFlat x
  conflict_necessary : ∀ x delta, r.evalProm x delta = r.evalFlat x → weight (r.conflict x) ≤ weight delta

/-! ## Core minimality theorems -/

theorem keep_admissible_iff_I0 (r : Rule Obs) (laws : RuleLaws r) (x : Obs) :
    r.Admissible x .keepRef ↔ r.conflict x = [] := by
  simpa [Rule.Admissible, Rule.preserves] using (laws.keep_iff_no_conflict x)

theorem promote_conflict_admissible (r : Rule Obs) (laws : RuleLaws r) (x : Obs) :
    r.Admissible x (.promote (r.conflict x)) := by
  simp [Rule.Admissible, Rule.preserves, laws.promote_conflict_sound]

theorem admissible_promote_implies_conflict_le (r : Rule Obs) (laws : RuleLaws r) (x : Obs)
    (delta : List Atom) (h : r.Admissible x (.promote delta)) :
    weight (r.conflict x) ≤ weight delta := by
  simp [Rule.Admissible, Rule.preserves] at h
  exact laws.conflict_necessary x delta h

/-- Promoting exactly the conflict set is minimal among all admissible rewrites. -/
theorem promote_conflict_minimal (r : Rule Obs) (laws : RuleLaws r) (x : Obs) :
    r.Minimal x (.promote (r.conflict x)) := by
  refine ⟨promote_conflict_admissible r laws x, ?_⟩
  intro d hd
  cases d with
  | keepRef =>
      have hc : r.conflict x = [] := (keep_admissible_iff_I0 r laws x).1 hd
      simp [Decision.cost, hc, Decision.promoted, weight]
  | promote delta =>
      simp [Decision.cost]
      exact admissible_promote_implies_conflict_le r laws x delta hd

/-- Canonical minimal decision: keep on I0, else promote only conflicts. -/
noncomputable def decide (r : Rule Obs) (x : Obs) : Decision :=
  if r.conflict x = [] then .keepRef else .promote (r.conflict x)

theorem decide_admissible (r : Rule Obs) (laws : RuleLaws r) (x : Obs) :
    r.Admissible x (decide r x) := by
  by_cases h : r.conflict x = []
  · simp [decide, h]
    exact (keep_admissible_iff_I0 r laws x).2 h
  · simp [decide, h]
    exact promote_conflict_admissible r laws x

theorem decide_minimal (r : Rule Obs) (laws : RuleLaws r) (x : Obs) :
    r.Minimal x (decide r x) := by
  by_cases h : r.conflict x = []
  · have hk : r.Admissible x .keepRef := (keep_admissible_iff_I0 r laws x).2 h
    have hdec : decide r x = .keepRef := by simp [decide, h]
    rw [hdec]
    refine ⟨hk, ?_⟩
    intro d hd
    cases d with
    | keepRef => simp [Decision.cost]
    | promote delta =>
        simp only [Decision.cost]
        exact Nat.zero_le _
  · have hdec : decide r x = .promote (r.conflict x) := by simp [decide, h]
    rw [hdec]
    exact promote_conflict_minimal r laws x

/-! ## Whole-hierarchy (pointwise) minimality -/

def hierCost : List Decision → Nat
  | [] => 0
  | d :: ds => Decision.cost d + hierCost ds

@[simp] theorem hierCost_nil : hierCost [] = 0 := rfl
@[simp] theorem hierCost_cons (d : Decision) (ds : List Decision) :
    hierCost (d :: ds) = Decision.cost d + hierCost ds := rfl

inductive Pointwise {α β : Type} (R : α → β → Prop) : List α → List β → Prop
  | nil : Pointwise R [] []
  | cons {x : α} {y : β} {xs : List α} {ys : List β} : R x y → Pointwise R xs ys → Pointwise R (x :: xs) (y :: ys)

def pointwiseAdmissible (r : Rule Obs) (xs : List Obs) (ds : List Decision) : Prop :=
  Pointwise (fun x d => r.Admissible x d) xs ds

def pointwiseMinimal (r : Rule Obs) (xs : List Obs) (ds : List Decision) : Prop :=
  pointwiseAdmissible r xs ds ∧ ∀ ds', pointwiseAdmissible r xs ds' → hierCost ds ≤ hierCost ds'

theorem hier_minimal_of_pointwise (r : Rule Obs) :
    ∀ (xs : List Obs) (ds : List Decision),
      Pointwise (fun x d => r.Minimal x d) xs ds →
      pointwiseMinimal r xs ds
  | [], [], _ => by
      refine ⟨Pointwise.nil, ?_⟩
      intro ds' h
      cases h
      simp [hierCost]
  | x :: xs, d :: ds, h => by
      cases h with
      | cons hmin hrest =>
          have hrest' := hier_minimal_of_pointwise r xs ds hrest
          refine ⟨Pointwise.cons hmin.1 hrest'.1, ?_⟩
          intro ds' hadm
          cases hadm with
          | cons hadm1 hadm2 =>
              have hle1 : Decision.cost d ≤ Decision.cost _ := hmin.2 _ hadm1
              have hle2 : hierCost ds ≤ hierCost _ := hrest'.2 _ hadm2
              simp [hierCost]
              omega

/-! ## Memory model (minimal-memory promotion) -/

/-- Live memory for a decision: fixed frontier/reference cost plus promoted materialized bytes. -/
def memCost (frontier : Nat) (d : Decision) : Nat := frontier + Decision.cost d

theorem memCost_keep (frontier : Nat) : memCost frontier .keepRef = frontier := by
  simp [memCost, Decision.cost, Decision.promoted, weight, List.foldl]

theorem memCost_promote (frontier : Nat) (delta : List Atom) :
    memCost frontier (.promote delta) = frontier + weight delta := by
  simp [memCost, Decision.cost, Decision.promoted]

/-- Minimal-memory rewrite: admissible and no larger live memory among admissible rewrites. -/
def Rule.MinMemory (r : Rule Obs) (frontier : Nat) (x : Obs) (d : Decision) : Prop :=
  r.Admissible x d ∧ ∀ d', r.Admissible x d' → memCost frontier d ≤ memCost frontier d'

theorem minimal_implies_minMemory (r : Rule Obs) (_laws : RuleLaws r) (frontier : Nat) (x : Obs) (d : Decision)
    (hm : r.Minimal x d) : r.MinMemory frontier x d := by
  refine ⟨hm.1, ?_⟩
  intro d' ha
  have hle := hm.2 d' ha
  simp [memCost]
  omega

theorem decide_minMemory (r : Rule Obs) (laws : RuleLaws r) (frontier : Nat) (x : Obs) :
    r.MinMemory frontier x (decide r x) :=
  minimal_implies_minMemory r laws frontier x (decide r x) (decide_minimal r laws x)

/-! ## Rule-family instantiations
BOOLEAN, TOPOLOGICAL, EDGE TOPOLOGICAL, MORPHOLOGY, DIMENSIONAL checks. -/

abbrev BoolObs := Nat × Nat × Nat     -- (localGeom, foreignA, foreignB)
abbrev TopoObs := Nat × Nat × Nat     -- (compId, foreignA, foreignB)
abbrev EdgeTopoObs := Nat × Nat × Nat -- (edgeRunId, foreignA, foreignB)
abbrev MorphObs := Nat × Nat × Nat    -- (shapeId, haloForeignA, haloForeignB)
abbrev DimObs  := Nat × Nat × Nat     -- (markerRunId, foreignA, foreignB)

structure BoolRule where
  base : Rule BoolObs
structure TopoRule where
  base : Rule TopoObs
structure EdgeTopoRule where
  base : Rule EdgeTopoObs
structure MorphRule where
  base : Rule MorphObs
structure DimRule where
  base : Rule DimObs

theorem boolean_minimal (r : BoolRule) (laws : RuleLaws r.base) (x : BoolObs) :
    r.base.Minimal x (decide r.base x) := decide_minimal r.base laws x
theorem boolean_minMemory (r : BoolRule) (laws : RuleLaws r.base) (frontier : Nat) (x : BoolObs) :
    r.base.MinMemory frontier x (decide r.base x) := decide_minMemory r.base laws frontier x

theorem topological_minimal (r : TopoRule) (laws : RuleLaws r.base) (x : TopoObs) :
    r.base.Minimal x (decide r.base x) := decide_minimal r.base laws x
theorem topological_minMemory (r : TopoRule) (laws : RuleLaws r.base) (frontier : Nat) (x : TopoObs) :
    r.base.MinMemory frontier x (decide r.base x) := decide_minMemory r.base laws frontier x

theorem edge_topological_minimal (r : EdgeTopoRule) (laws : RuleLaws r.base) (x : EdgeTopoObs) :
    r.base.Minimal x (decide r.base x) := decide_minimal r.base laws x
theorem edge_topological_minMemory (r : EdgeTopoRule) (laws : RuleLaws r.base) (frontier : Nat) (x : EdgeTopoObs) :
    r.base.MinMemory frontier x (decide r.base x) := decide_minMemory r.base laws frontier x

theorem morphology_minimal (r : MorphRule) (laws : RuleLaws r.base) (x : MorphObs) :
    r.base.Minimal x (decide r.base x) := decide_minimal r.base laws x
theorem morphology_minMemory (r : MorphRule) (laws : RuleLaws r.base) (frontier : Nat) (x : MorphObs) :
    r.base.MinMemory frontier x (decide r.base x) := decide_minMemory r.base laws frontier x

theorem dimensional_minimal (r : DimRule) (laws : RuleLaws r.base) (x : DimObs) :
    r.base.Minimal x (decide r.base x) := decide_minimal r.base laws x
theorem dimensional_minMemory (r : DimRule) (laws : RuleLaws r.base) (frontier : Nat) (x : DimObs) :
    r.base.MinMemory frontier x (decide r.base x) := decide_minMemory r.base laws frontier x

/-
Interpretation:
- Boolean: Obs encodes owner/placement context; conflict atoms are foreign A/B fragments that
  change op(A,B) on the footprint (Context.lean resp_A/resp_B/or_local basis). I0 keep, I1/I2
  promote only conflicts.
- Topological (polygon/DE-9IM): conflict atoms are components whose relation facts change under
  foreign interaction (PolyTopo separation/equivariance basis).
- Edge topological: conflict atoms are boundary-edge runs whose class changes under foreign
  interaction (PolyTopo edge locality/equivariance basis).
- Morphology (GROW/SIZE/halo-dependent): conflict atoms are shapes/halo-neighborhood fragments
  within the morphological radius that change the result.
- Dimensional: conflict atoms are foreign boxes within halo dmax creating/removing violating
  markers (DimCheck separation/equivariance basis).

Per-family RuleLaws are discharged by existing separation/locality/equivariance theorems plus an
exact conflict extractor returning necessary witnesses. Memory minimality follows from cost
minimality (memCost = frontier + promoted bytes).
-/

end HierBoolean.Minimal
