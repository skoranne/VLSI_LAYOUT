/-
  HierBoolean/Context.lean
  Machine-checked core of the context-variant hierarchical Boolean engine
  (src/db/hier_engine.{hpp,cpp}, HPLAN sections 2-4).  Plain Lean 4 core, no Mathlib.

  Regions are indicator functions on the integer plane (the engine's canonical box sets are one
  representation of them; `region_op` is checked against KLayout separately).  The lemmas are
  exactly the facts the engine relies on:

    1. `out_in_footprint`  : op(0,0) = 0, so R = op(A,B) lies in A u B   (responsibility cover)
    2. `cover_decomp`      : if owner footprints cover A u B, R is the union of the owners' R n F
    3. `resp_A` / `resp_B` : on its own A (resp. B) an owner needs foreign B (resp. A) only, and only
                             where it meets its own A (resp. B)   -> the exact context clipping
    4. `and_in_A`, `not_in_A`, `and_in_B` : AND and NOT need only A-owners (or AND only B-owners);
                             XOR needs both; OR needs no context at all (`or_local`)
    5. `pullback`          : Booleans commute with any placement map (group action), so a context
                             expressed in child coordinates determines the child's result
    6. `and_patch`         : AND is monotone: R(child, ctx) = R(child, 0) u (ctx n own A)
    7. `orbit_ctx`         : lattice elements with the same neighbour-presence mask have the same
                             intra-array context (array orbit classes)
-/
namespace HierBoolean.Ctx

abbrev Pt := Int × Int
abbrev Rgn := Pt → Bool

inductive Op where
  | and | or | not | xor
  deriving DecidableEq, Repr

def Op.eval : Op → Bool → Bool → Bool
  | .and, a, b => a && b
  | .or,  a, b => a || b
  | .not, a, b => a && !b
  | .xor, a, b => a != b

def bop (o : Op) (A B : Rgn) : Rgn := fun p => o.eval (A p) (B p)
def runion (A B : Rgn) : Rgn := fun p => A p || B p
def rinter (A B : Rgn) : Rgn := fun p => A p && B p

theorem eval_ff (o : Op) : o.eval false false = false := by cases o <;> rfl

/-- 1. Every output point of an op with op(0,0) = 0 lies in A u B. -/
theorem out_in_footprint (o : Op) (A B : Rgn) (p : Pt) (h : bop o A B p = true) :
    A p = true ∨ B p = true := by
  unfold bop at h
  cases ha : A p <;> cases hb : B p <;> simp_all [eval_ff]

/-- 2. Owner decomposition: if the owners' footprints `F s` cover A u B, then R equals the union
    over owners of R n F s (each owner emits only R restricted to its own footprint). -/
theorem cover_decomp (o : Op) (A B : Rgn) (S : List Nat) (F : Nat → Rgn)
    (cover : ∀ p, (A p || B p) = true → ∃ s, s ∈ S ∧ F s p = true) (p : Pt) :
    bop o A B p = S.any (fun s => bop o A B p && F s p) := by
  cases h : bop o A B p
  · simp
  · have hf := out_in_footprint o A B p h
    have hab : (A p || B p) = true := by
      cases hf with
      | inl ha => simp [ha]
      | inr hb => simp [hb]
    obtain ⟨s, hs, hF⟩ := cover p hab
    symm
    rw [List.any_eq_true]
    exact ⟨s, hs, by simp [hF]⟩

/-- 3a. On own A, the result needs only own B plus foreign B clipped to own A
    (foreign A is irrelevant there).  Totals are own u foreign. -/
theorem resp_A (o : Op) (Ao Bo Af Bf : Rgn) (p : Pt) (h : Ao p = true) :
    bop o (runion Ao Af) (runion Bo Bf) p = bop o Ao (runion Bo (rinter Bf Ao)) p := by
  simp [bop, runion, rinter, h]

/-- 3b. Symmetric: on own B, only foreign A clipped to own B matters. -/
theorem resp_B (o : Op) (Ao Bo Af Bf : Rgn) (p : Pt) (h : Bo p = true) :
    bop o (runion Ao Af) (runion Bo Bf) p = bop o (runion Ao (rinter Af Bo)) Bo p := by
  simp [bop, runion, rinter, h]

/-- 4. Which owners are needed: AND and NOT results lie in A (A-owners suffice, they need only
    foreign B); AND also lies in B (B-owners suffice); OR needs no context. -/
theorem and_in_A (A B : Rgn) (p : Pt) (h : bop .and A B p = true) : A p = true := by
  simp [bop, Op.eval] at h; exact h.1
theorem and_in_B (A B : Rgn) (p : Pt) (h : bop .and A B p = true) : B p = true := by
  simp [bop, Op.eval] at h; exact h.2
theorem not_in_A (A B : Rgn) (p : Pt) (h : bop .not A B p = true) : A p = true := by
  simp [bop, Op.eval] at h; exact h.1
theorem or_local (Ao Bo Af Bf : Rgn) (p : Pt) (h : (Ao p || Bo p) = true) :
    bop .or (runion Ao Af) (runion Bo Bf) p = true := by
  simp [bop, Op.eval, runion] at *
  cases h with
  | inl h => simp [h]
  | inr h => simp [h]

/-- 5. Booleans commute with any placement map t (a group element acting on the plane): the
    result of a pulled-back context is the pull-back of the result. -/
theorem pullback (o : Op) (A B : Rgn) (t : Pt → Pt) :
    bop o (A ∘ t) (B ∘ t) = (bop o A B) ∘ t := rfl

/-- 5'. Hence equal contexts (in child coordinates) give equal results: one variant per class. -/
theorem variant_det (o : Op) (A B C D : Rgn) (hA : A = C) (hB : B = D) : bop o A B = bop o C D := by
  subst hA; subst hB; rfl

/-- 6. AND patch: R(child, ctx) = R(child, 0) u (ctx n own A).  The specialised result is the
    shared empty-context result plus a patch, so a once-used context need not create a cell. -/
theorem and_patch (A Bo Bf : Rgn) :
    bop .and A (runion Bo (rinter Bf A)) = runion (bop .and A Bo) (rinter Bf A) := by
  funext p
  simp only [bop, Op.eval, runion, rinter]
  cases A p <;> cases Bo p <;> cases Bf p <;> rfl

/-- 7. Array orbit classes: the intra-array context of element e is the union over neighbour
    offsets d in D of the (translated) neighbour geometry, present iff e + d lies in the array.
    Two elements with the same presence mask have the same context. -/
def arrayCtx (D : List (Int × Int)) (present : Int × Int → Bool) (G : (Int × Int) → Rgn)
    (e : Int × Int) : Rgn :=
  fun p => D.any (fun d => present (e.1 + d.1, e.2 + d.2) && G d p)

theorem orbit_ctx (D : List (Int × Int)) (present : Int × Int → Bool) (G : (Int × Int) → Rgn)
    (e₁ e₂ : Int × Int)
    (hmask : ∀ d, d ∈ D → present (e₁.1 + d.1, e₁.2 + d.2) = present (e₂.1 + d.1, e₂.2 + d.2)) :
    arrayCtx D present G e₁ = arrayCtx D present G e₂ := by
  funext p
  unfold arrayCtx
  induction D with
  | nil => rfl
  | cons d ds ih =>
    simp only [List.any_cons]
    rw [hmask d (List.mem_cons_self ..), ih (fun d' hd' => hmask d' (List.mem_cons_of_mem _ hd'))]

/-- End-to-end (single level), A-ownership for AND / NOT: owner s holds its own A_s, B_s and
    receives foreign B only clipped to its own A (`rinter (Bfor s) (Aown s)`), where the total B is
    own u foreign for every owner.  If the A_s cover A and lie in A, the union of the owners'
    outputs on their own A is exactly R.  (Engine: respA, needB; `local_window`, `element_ctx`.) -/
theorem owners_A_correct (o : Op) (ho : o = .and ∨ o = .not) (A B : Rgn) (S : List Nat)
    (Aown Bown Bfor : Nat → Rgn)
    (coverA : ∀ p, A p = true → ∃ s, s ∈ S ∧ Aown s p = true)
    (subA : ∀ s p, Aown s p = true → A p = true)
    (splitB : ∀ s p, B p = (Bown s p || Bfor s p)) (p : Pt) :
    bop o A B p =
      S.any (fun s => Aown s p && bop o (Aown s) (runion (Bown s) (rinter (Bfor s) (Aown s))) p) := by
  have local_eq : ∀ s, Aown s p = true →
      bop o (Aown s) (runion (Bown s) (rinter (Bfor s) (Aown s))) p = bop o A B p := by
    intro s hs
    simp [bop, runion, rinter, hs, subA s p hs, splitB s p]
  cases h : bop o A B p
  · symm; rw [List.any_eq_false]
    intro s _
    cases hs : Aown s p
    · simp
    · rw [local_eq s hs, h]; simp
  · have hA : A p = true := by
      cases ho with
      | inl e => subst e; exact and_in_A A B p h
      | inr e => subst e; exact not_in_A A B p h
    obtain ⟨s, hs, hF⟩ := coverA p hA
    symm; rw [List.any_eq_true]
    exact ⟨s, hs, by rw [local_eq s hF, h, hF]; rfl⟩

end HierBoolean.Ctx
