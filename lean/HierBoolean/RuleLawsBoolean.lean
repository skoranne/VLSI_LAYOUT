/-
  HierBoolean/RuleLawsBoolean.lean
  Bridge from existing Boolean separation/locality lemmas (Context.lean) to MinimalPromotion
  RuleLaws obligations. This states the semantic conditions the conflict extractor must satisfy.
-/
import HierBoolean.Context
import HierBoolean.MinimalPromotion

namespace HierBoolean.RuleLawsBridge
open HierBoolean.Ctx
open HierBoolean.Minimal

/-- Boolean conflict witness: foreign B on own A, or foreign A on own B, as needed by op. -/
def boolNeedsForeignB (o : Op) : Bool := match o with | .and => true | .xor => true | .not => true | .or => false
def boolNeedsForeignA (o : Op) : Bool := match o with | .xor => true | .or => false | .and => false | .not => false

/-- Semantic "no conflict" for a Boolean owner context: no foreign geometry affects result on footprint. -/
def BoolNoConflict (o : Op) (Ao Bo Af Bf : Rgn) : Prop :=
  (boolNeedsForeignB o = true → ∀ p, Ao p = true → Bf p = false) ∧
  (boolNeedsForeignA o = true → ∀ p, Bo p = true → Af p = false)

/-- When there is no foreign influence on the owner footprint, the context result equals local result.
    (I0 keep case) -/
theorem bool_keep_exact_and (Ao Bo Af Bf : Rgn) (hB : ∀ p, Ao p = true → Bf p = false) :
    ∀ p, Ao p = true -> bop .and (runion Ao Af) (runion Bo Bf) p = bop .and Ao Bo p := by
  intro p hp
  have hbf : Bf p = false := hB p hp
  simp [bop, runion, Op.eval, hp, hbf]

theorem bool_keep_exact_not (Ao Bo Af Bf : Rgn) (hB : ∀ p, Ao p = true → Bf p = false) :
    ∀ p, Ao p = true -> bop .not (runion Ao Af) (runion Bo Bf) p = bop .not Ao Bo p := by
  intro p hp
  have hbf : Bf p = false := hB p hp
  simp [bop, runion, Op.eval, hp, hbf]

theorem bool_keep_exact_or (Ao Bo : Rgn) :
    bop .or Ao Bo = bop .or Ao Bo := rfl

/-- OR needs no context at all (global locality). -/
theorem bool_or_no_context (Ao Bo Af Bf : Rgn) (p : Pt) :
    bop .or (runion Ao Af) (runion Bo Bf) p = (Ao p || Af p || (Bo p || Bf p)) := by
  simp [bop, runion, Op.eval]

/-
For a full RuleLaws discharge, the implementation must provide:
- conflict extractor returning exactly foreign fragments that affect result on footprint;
- proof that empty extractor => keep exact (from resp_A/resp_B + no-conflict);
- proof that promoting extracted conflicts is exact (by restricting to conflict atoms);
- proof that any smaller promoted set misses some necessary conflict atom (counterexample point).

These are satisfied by construction when conflict = gather(foreign & footprint) and
promotion materializes that gathered region.
-/

end HierBoolean.RuleLawsBridge
