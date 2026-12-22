/-
  HierBoolean/MinimalHier.lean
  Machine-checked core of hierarchical evaluation by MINIMAL PROMOTION
  (src/db/hier_min.cpp: hier_topo, hier_dim).  Plain Lean 4 core, no Mathlib, no `sorry`.

  The engine's atoms are the polygons of layer A (4-connected components).  A polygon of a cell
  occurrence is either HELD by the cell (evaluated there once, context free) or PROMOTED into
  the parent.  This file proves what that needs.

  1. Views.  `lvl f` is the contact level a selector reads (0 area, 1 edge, 2 corner).
     `facts_view`: the facts of a polygon P against B depend only on B next to P, at that
     level.  `sel_view`, `esel_view`: so a part without edge contact to the rest of A is
     selected in the root exactly as it is against any view V that agrees with B next to it.
     This is strictly stronger than `PolyTopo.sel_part`: B is read through a view, it is not
     partitioned, so the old condition c3 (the occurrence's B must not touch foreign A) is gone.

  2. Cover.  `sel_cover`, `esel_cover`: if A is a union of parts without edge contact between
     them, each with its own view, the selection of the root is the union of the selections of
     the parts in their views.

  3. Plan.  `min_correct`, `min_correct_edges`: induction over the DAG of variants.  A variant
     keeps `fa` (deep), holds `held` at its own level and reads its cell's own `fb`.  If
     (cover) fa = held + the placed fa of its element variants, (nocontact) those parts have no
     edge contact, and (view) each part's view agrees with the cell's B next to it, then the
     hierarchical result is the flat selection, for every variant; for a root, of the design.

  4. Minimality.  `root_poly_iff`: the polygon of x in the cell is a polygon of the root iff it
     has no effective A conflict.  `view_iff`: the cell's own B is a view of it in the root iff
     it has no effective B conflict at the level.  `held_iff` joins the two, `held_exact` is the
     soundness of holding, and `least_promotion`: a promotion set keeps only polygons that can
     be held iff it contains the conflict set, so the conflict set is the LEAST sound promotion.
     `keep_unsound`: an A conflict is not just a proof obligation; EQUAL against the cell
     polygon itself tells the cell and the root apart.  `contact_trichotomy`: when two parts
     touch, one of the two polygons is not a root polygon, or they are the same point set (a
     duplicate, which may be held only once), so the engine's contact test promotes nothing in
     vain.

  5. Variants.  `contact_union`, `confB_union`: conflicts are additive in the foreign geometry,
     so the conflicts of a variant with a larger context are those with the smaller one plus
     those with the difference (the engine's `hit` / `apply_desc` delta).  `contact_comp`:
     conflict is a property of the whole polygon.  Together: a variant is a function of the set
     of promoted polygons, which is the key the engine shares variants by.

  6. Booleans.  `bool_cover`: AND and NOT are pointwise, so the atoms may be any cover of the
     owner layer (the engine uses its boxes), with no condition between atoms; each needs only
     a view that agrees with B on the atom.  `xor_two_pass`.  `bool_conflict_necessary`: at a
     conflict point the cell alone emits the wrong value, so for Booleans the conflict set is
     necessary point by point; `bool_held_exact` is the converse.
-/
import HierBoolean.PolyTopo

namespace HierBoolean.MinimalHier
open HierBoolean.PolyTopo

variable {α : Type} {G : Grid α}

/-! ## 1. Views -/

/-- The contact level a formula reads: 0 area, 1 edge (4-neighbourhood), 2 corner. -/
def lvl : Fm → Nat
  | .ov => 0
  | .inside => 0
  | .edge => 1
  | .contains => 1
  | .equal => 1
  | .overlaps => 1
  | .touch => 2
  | .neg f => lvl f
  | .and f g => max (lvl f) (lvl g)
  | .or f g => max (lvl f) (lvl g)

/-- The levels of the C++ operator table (hier_min.cpp, `lvlB`). -/
theorem lvl_table : lvl opINTERACT = 0 ∧ lvl opINSIDE = 0 ∧ lvl opCUT = 0 ∧ lvl opTOUCH = 1 ∧
    lvl opEQUAL = 1 ∧ lvl opCONTAINS = 1 ∧ lvl opOVERLAPS = 1 ∧ lvl opOUTSIDE = 2 ∧ lvl opMEET = 2 := by
  refine ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

/-- B and V agree next to P, up to contact level n. -/
def AgreeAt (G : Grid α) (n : Nat) (P B V : Rgn α) : Prop :=
  (∀ p, P p → (B p ↔ V p)) ∧
  (1 ≤ n → ∀ p q, P p → G.eadj p q → (B q ↔ V q)) ∧
  (2 ≤ n → ∀ p q, P p → G.con p q → (B q ↔ V q))

theorem AgreeAt.mono {m n : Nat} (h : m ≤ n) {P B V : Rgn α} (a : AgreeAt G n P B V) :
    AgreeAt G m P B V :=
  ⟨a.1, fun h1 => a.2.1 (Nat.le_trans h1 h), fun h2 => a.2.2 (Nat.le_trans h2 h)⟩

theorem AgreeAt.symm {n : Nat} {P B V : Rgn α} (a : AgreeAt G n P B V) : AgreeAt G n P V B :=
  ⟨fun p hp => (a.1 p hp).symm, fun h p q hp he => (a.2.1 h p q hp he).symm,
   fun h p q hp he => (a.2.2 h p q hp he).symm⟩

theorem AgreeAt.refl (n : Nat) (P B : Rgn α) : AgreeAt G n P B B :=
  ⟨fun _ _ => Iff.rfl, fun _ _ _ _ _ => Iff.rfl, fun _ _ _ _ _ => Iff.rfl⟩

/-- A B-component that lies inside P is a V-component, when B and V agree on the
    4-neighbourhood of P. -/
theorem comp_inside {P B V : Rgn α} (a1 : ∀ p q, P p → G.eadj p q → (B q ↔ V q))
    {y : α} (hb : B y) (hin : ∀ z, Conn G B y z → P z) : ∀ z, Conn G V y z → Conn G B y z := by
  intro z h
  induction h with
  | refl _ => exact Conn.refl hb
  | step _ hz ha ih => exact Conn.step ih ((a1 _ _ (hin _ ih) (G.adj_eadj _ _ ha)).2 hz) ha

/-- P inside the B-component of y iff inside the V-component of y (P connected, agreement on P). -/
theorem sub_view {P X Y : Rgn α} (hPc : ∀ y z, P y → P z → Conn G P y z)
    (a0 : ∀ p, P p → (X p ↔ Y p)) {y : α} (hy : P y) (h : ∀ z, P z → Conn G X y z) :
    ∀ z, P z → Conn G Y y z :=
  fun z hz => Conn.mono (fun w hw => (a0 w hw).1 (Conn.right (h w hw))) (hPc y z hy hz)

/-- `facts_view`: every fact of a connected polygon P against B equals the fact against a view V
    that agrees with B next to P, at the level the fact reads. -/
theorem facts_view {P B V : Rgn α} (hPc : ∀ y z, P y → P z → Conn G P y z) :
    ∀ f : Fm, AgreeAt G (lvl f) P B V → (f.eval G P B ↔ f.eval G P V) := by
  intro f
  induction f with
  | ov =>
    intro a
    exact ⟨fun ⟨p, hp, hb⟩ => ⟨p, hp, (a.1 p hp).1 hb⟩, fun ⟨p, hp, hb⟩ => ⟨p, hp, (a.1 p hp).2 hb⟩⟩
  | inside =>
    intro a
    exact ⟨fun h p hp => (a.1 p hp).1 (h p hp), fun h p hp => (a.1 p hp).2 (h p hp)⟩
  | edge =>
    intro a
    have a1 := a.2.1 (Nat.le_refl 1)
    exact ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, (a1 p q hp he).1 hq, he⟩,
           fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, (a1 p q hp he).2 hq, he⟩⟩
  | touch =>
    intro a
    have a2 := a.2.2 (Nat.le_refl 2)
    exact ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, (a2 p q hp he).1 hq, he⟩,
           fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, (a2 p q hp he).2 hq, he⟩⟩
  | contains =>
    intro a
    have a1 := a.2.1 (Nat.le_refl 1)
    have a1' := a.symm.2.1 (Nat.le_refl 1)
    constructor
    · rintro ⟨y, hy, hb, hin⟩
      exact ⟨y, hy, (a.1 y hy).1 hb, fun z hz => hin z (comp_inside a1 hb hin z hz)⟩
    · rintro ⟨y, hy, hb, hin⟩
      exact ⟨y, hy, (a.1 y hy).2 hb, fun z hz => hin z (comp_inside a1' hb hin z hz)⟩
  | equal =>
    intro a
    have a1 := a.2.1 (Nat.le_refl 1)
    have a1' := a.symm.2.1 (Nat.le_refl 1)
    constructor
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨y, hy, (a.1 y hy).1 hb, fun z => ⟨fun hz => (hiff z).1
        (comp_inside a1 hb (fun w hw => (hiff w).1 hw) z hz), fun hz => ?_⟩⟩
      exact conn_restrict ((hiff z).2 hz) (fun w hw => (a.1 w ((hiff w).1 hw)).1 hw.right)
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨y, hy, (a.1 y hy).2 hb, fun z => ⟨fun hz => (hiff z).1
        (comp_inside a1' hb (fun w hw => (hiff w).1 hw) z hz), fun hz => ?_⟩⟩
      exact conn_restrict ((hiff z).2 hz) (fun w hw => (a.1 w ((hiff w).1 hw)).2 hw.right)
  | overlaps =>
    intro a
    have a1 := a.2.1 (Nat.le_refl 1)
    have a1' := a.symm.2.1 (Nat.le_refl 1)
    constructor
    · rintro ⟨y, hy, hb, n1, n2⟩
      have hv := (a.1 y hy).1 hb
      exact ⟨y, hy, hv, fun h => n1 (sub_view hPc (fun p hp => (a.1 p hp).symm) hy h),
             fun h => n2 (fun z hz => h z (comp_inside a1' hv h z hz))⟩
    · rintro ⟨y, hy, hb, n1, n2⟩
      have hv := (a.1 y hy).2 hb
      exact ⟨y, hy, hv, fun h => n1 (sub_view hPc a.1 hy h),
             fun h => n2 (fun z hz => h z (comp_inside a1 hv h z hz))⟩
  | neg f ih => intro a; exact not_congr (ih a)
  | and f g ihf ihg =>
    intro a
    exact and_congr (ihf (a.mono (Nat.le_max_left _ _))) (ihg (a.mono (Nat.le_max_right _ _)))
  | or f g ihf ihg =>
    intro a
    exact or_congr (ihf (a.mono (Nat.le_max_left _ _))) (ihg (a.mono (Nat.le_max_right _ _)))

/-- `sel_view`: a part A1 without edge contact to the rest A2 is selected in the root, against
    B, exactly as it is selected alone against any view V that agrees with B next to its
    polygon.  B is not partitioned. -/
theorem sel_view {A1 A2 B V : Rgn α} (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) (f : Fm) {x : α}
    (hx : A1 x) (a : AgreeAt G (lvl f) (Conn G A1 x) B V) :
    Sel G f (U A1 A2) B x ↔ Sel G f A1 V x := by
  have ec : Conn G (U A1 A2) x = Conn G A1 x := funext fun y => propext (comp_part h1 hx y)
  unfold Sel; rw [ec]
  have := facts_view (G := G) (P := Conn G A1 x) (fun y z hy hz => comp_connected hy hz) f a
  exact ⟨fun ⟨_, h⟩ => ⟨hx, this.1 h⟩, fun ⟨_, h⟩ => ⟨Or.inl hx, this.2 h⟩⟩

/-- The view may be any window of B that covers the neighbourhood of the polygons (the engine
    gathers B clipped to each held box grown by one unit). -/
theorem sel_window {A B V : Rgn α} (f : Fm) {x : α} (hx : A x)
    (a : AgreeAt G (lvl f) (Conn G A x) B V) : Sel G f A B x ↔ Sel G f A V x := by
  have := facts_view (G := G) (P := Conn G A x) (fun y z hy hz => comp_connected hy hz) f a
  exact ⟨fun ⟨_, h⟩ => ⟨hx, this.1 h⟩, fun ⟨_, h⟩ => ⟨hx, this.2 h⟩⟩

/-- `esel_view`: the boundary edges at a point p of a part without edge contact to the rest are
    classified in the root as against any view that agrees with B on p and its 4 neighbours. -/
theorem esel_view {A1 A2 B V : Rgn α} (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y)
    (cls : Prop → Prop → Prop) {p q : α} (hp : A1 p) (a : ∀ r, G.eadj p r → (B r ↔ V r)) :
    ESel G cls (U A1 A2) B p q ↔ ESel G cls A1 V p q := by
  unfold ESel
  have bp : B p = V p := propext (a p (G.eadj_refl p))
  constructor
  · rintro ⟨_, hq, ha, hc⟩
    have bq : B q = V q := propext (a q (G.adj_eadj _ _ ha))
    rw [bp, bq] at hc
    exact ⟨hp, fun h => hq (Or.inl h), ha, hc⟩
  · rintro ⟨_, hq, ha, hc⟩
    have bq : B q = V q := propext (a q (G.adj_eadj _ _ ha))
    refine ⟨Or.inl hp, fun h => h.elim hq (fun h' => h1 p q hp h' (G.adj_eadj _ _ ha)), ha, ?_⟩
    rw [bp, bq]; exact hc

/-! ## 2. Cover: held parts with their own views -/

/-- No edge contact from the A of part a to the A of part b. -/
def NoContact (G : Grid α) (a b : Rgn α × Rgn α) : Prop := ∀ x y, a.1 x → b.1 y → ¬ G.eadj x y

/-- `sel_cover`: A is a union of parts (A_i, V_i) without edge contact between the A_i, and each
    view V_i agrees with B next to the polygons of A_i.  Then the selection of the union against
    B is the union of the selections of the parts against their views. -/
theorem sel_cover (f : Fm) (B : Rgn α) : ∀ (ps : List (Rgn α × Rgn α)), ps.Pairwise (NoContact G) →
    (∀ p, p ∈ ps → ∀ x, p.1 x → AgreeAt G (lvl f) (Conn G p.1 x) B p.2) →
    ∀ x, (Sel G f (UL ps).1 B x ↔ ∃ p, p ∈ ps ∧ Sel G f p.1 p.2 x)
  | [], _, _, x => by
    simp only [Sel, UL]
    exact ⟨fun ⟨⟨_, h, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, hv, x => by
    rw [List.pairwise_cons] at hp
    have h12 : ∀ x y, a.1 x → (UL ps).1 y → ¬ G.eadj x y :=
      fun x y hx ⟨b, hb, hy⟩ => hp.1 b hb x y hx hy
    have h21 : ∀ x y, (UL ps).1 x → a.1 y → ¬ G.eadj x y :=
      fun x y hx hy he => h12 y x hy hx (G.eadj_symm _ _ he)
    have ih := sel_cover f B ps hp.2 (fun p hm => hv p (List.mem_cons.2 (Or.inr hm))) x
    rw [(UL_cons a ps).1]
    constructor
    · intro h
      rcases h.1 with hx | hx
      · exact ⟨a, List.mem_cons.2 (Or.inl rfl),
               (sel_view h12 f hx (hv a (List.mem_cons.2 (Or.inl rfl)) x hx)).1 h⟩
      · rw [U_comm] at h
        have h' := (sel_view (V := B) h21 f hx (AgreeAt.refl _ _ _)).1 h
        obtain ⟨p, hm, hs⟩ := ih.1 h'
        exact ⟨p, List.mem_cons.2 (Or.inr hm), hs⟩
    · rintro ⟨p, hm, hs⟩
      rcases List.mem_cons.1 hm with e | hm'
      · subst e
        exact (sel_view h12 f hs.1 (hv p (List.mem_cons.2 (Or.inl rfl)) x hs.1)).2 hs
      · have h' := ih.2 ⟨p, hm', hs⟩
        rw [U_comm]
        exact (sel_view (V := B) h21 f h'.1 (AgreeAt.refl _ _ _)).2 h'

/-- `esel_cover`: the edge-selector version (views agree on each point of the part and its
    4 neighbours). -/
theorem esel_cover (cls : Prop → Prop → Prop) (B : Rgn α) : ∀ (ps : List (Rgn α × Rgn α)),
    ps.Pairwise (NoContact G) →
    (∀ s, s ∈ ps → ∀ p r, s.1 p → G.eadj p r → (B r ↔ s.2 r)) →
    ∀ p q, (ESel G cls (UL ps).1 B p q ↔ ∃ s, s ∈ ps ∧ ESel G cls s.1 s.2 p q)
  | [], _, _, p, q => by
    simp only [ESel, UL]
    exact ⟨fun ⟨⟨_, h, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, hv, p, q => by
    rw [List.pairwise_cons] at hp
    have h12 : ∀ x y, a.1 x → (UL ps).1 y → ¬ G.eadj x y :=
      fun x y hx ⟨b, hb, hy⟩ => hp.1 b hb x y hx hy
    have h21 : ∀ x y, (UL ps).1 x → a.1 y → ¬ G.eadj x y :=
      fun x y hx hy he => h12 y x hy hx (G.eadj_symm _ _ he)
    have ih := esel_cover cls B ps hp.2 (fun s hm => hv s (List.mem_cons.2 (Or.inr hm))) p q
    rw [(UL_cons a ps).1]
    constructor
    · intro h
      rcases h.1 with hx | hx
      · exact ⟨a, List.mem_cons.2 (Or.inl rfl),
               (esel_view h12 cls hx (fun r he => hv a (List.mem_cons.2 (Or.inl rfl)) p r hx he)).1 h⟩
      · rw [U_comm] at h
        have h' := (esel_view (V := B) h21 cls hx (fun _ _ => Iff.rfl)).1 h
        obtain ⟨s, hm, hs⟩ := ih.1 h'
        exact ⟨s, List.mem_cons.2 (Or.inr hm), hs⟩
    · rintro ⟨s, hm, hs⟩
      rcases List.mem_cons.1 hm with e | hm'
      · subst e
        exact (esel_view h12 cls hs.1 (fun r he => hv s (List.mem_cons.2 (Or.inl rfl)) p r hs.1 he)).2 hs
      · have h' := ih.2 ⟨s, hm', hs⟩
        rw [U_comm]
        exact (esel_view (V := B) h21 cls h'.1 (fun _ _ => Iff.rfl)).2 h'

/-! ## 3. The minimal-promotion plan: induction over the DAG of variants -/

/-- The plan, per variant d (a cell minus the polygons promoted out of it):
    - `fa d`: the A the variant keeps, flattened (for a root: all of A);
    - `fb d`: the flattened B of the variant's cell, the source of its views;
    - `held d`: the polygons held at the variant's own level (local boxes and the polygons
      promoted into it from its elements, minus those promoted out of it);
    - `occ d`: its elements, each a placement transform and the variant the element keeps. -/
structure MPlan (G : Grid α) (D : Type) where
  fa   : D → Rgn α
  fb   : D → Rgn α
  held : D → Rgn α
  occ  : D → List (GIso G × D)
  meas : D → Nat
  meas_lt : ∀ d o, o ∈ occ d → meas o.2 < meas d

def MPlan.parts {D : Type} (M : MPlan G D) (d : D) : List (Rgn α × Rgn α) :=
  (M.held d, M.fb d) :: (M.occ d).map (fun o => (img o.1 (M.fa o.2), img o.1 (M.fb o.2)))

/-- `min_correct`: the hierarchical result of a variant is the flat selection of what it keeps,
    against its cell's own B.  The three hypotheses are what the engine establishes:
    cover (promotion moves polygons, it loses none), nocontact (a polygon with edge contact to
    foreign A is promoted) and view (a polygon that foreign B touches at the level is promoted,
    so a kept polygon sees the parent's B as its own cell's). -/
theorem min_correct {D : Type} (M : MPlan G D) (f : Fm)
    (cover : ∀ d x, M.fa d x ↔ (UL (M.parts d)).1 x)
    (nocontact : ∀ d, (M.parts d).Pairwise (NoContact G))
    (view : ∀ d p, p ∈ M.parts d → ∀ x, p.1 x → AgreeAt G (lvl f) (Conn G p.1 x) (M.fb d) p.2)
    (HS : D → Rgn α)
    (hrec : ∀ d x, HS d x ↔ (Sel G f (M.held d) (M.fb d) x ∨ ∃ o, o ∈ M.occ d ∧ img o.1 (HS o.2) x)) :
    ∀ d x, HS d x ↔ Sel G f (M.fa d) (M.fb d) x := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x, HS d x ↔ Sel G f (M.fa d) (M.fb d) x := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x
      rw [hrec d x, sel_repr (B' := M.fb d) f (fun y => cover d y) (fun _ => Iff.rfl) x,
          sel_cover f (M.fb d) _ (nocontact d) (view d) x]
      simp only [MPlan.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) (o.1.g x)).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (sel_image o.1 f _ _ x).2 ihx⟩
      · rintro ⟨p, hp | ⟨o, ho, rfl⟩, h⟩
        · subst hp; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          have := (sel_image o.1 f _ _ x).1 h
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) (o.1.g x)).2 this
  exact fun d x => main (M.meas d + 1) d (Nat.lt_succ_self _) x

/-- The edge-selector version of `min_correct`. -/
theorem min_correct_edges {D : Type} (M : MPlan G D) (cls : Prop → Prop → Prop)
    (cover : ∀ d x, M.fa d x ↔ (UL (M.parts d)).1 x)
    (nocontact : ∀ d, (M.parts d).Pairwise (NoContact G))
    (view : ∀ d s, s ∈ M.parts d → ∀ p r, s.1 p → G.eadj p r → (M.fb d r ↔ s.2 r))
    (HE : D → α → α → Prop)
    (hrec : ∀ d p q, HE d p q ↔ (ESel G cls (M.held d) (M.fb d) p q ∨
                                 ∃ o, o ∈ M.occ d ∧ HE o.2 (o.1.g p) (o.1.g q))) :
    ∀ d p q, HE d p q ↔ ESel G cls (M.fa d) (M.fb d) p q := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ p q, HE d p q ↔ ESel G cls (M.fa d) (M.fb d) p q := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd p q
      rw [hrec d p q, esel_repr (B' := M.fb d) cls (fun y => cover d y) (fun _ => Iff.rfl) p q,
          esel_cover cls (M.fb d) _ (nocontact d) (view d) p q]
      simp only [MPlan.parts, List.mem_cons, List.mem_map]
      constructor
      · rintro (h | ⟨o, ho, hx⟩)
        · exact ⟨_, Or.inl rfl, h⟩
        · have ihx := (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).1 hx
          exact ⟨_, Or.inr ⟨o, ho, rfl⟩, (esel_image o.1 cls _ _ p q).2 ihx⟩
      · rintro ⟨s, hs | ⟨o, ho, rfl⟩, h⟩
        · subst hs; exact Or.inl h
        · refine Or.inr ⟨o, ho, ?_⟩
          exact (ih o.2 (Nat.lt_of_lt_of_le (M.meas_lt d o ho) (Nat.le_of_lt_succ hd)) _ _).2
            ((esel_image o.1 cls _ _ p q).1 h)
  exact fun d p q => main (M.meas d + 1) d (Nat.lt_succ_self _) p q

/-! ## 4. Minimality: the conflict set is the least sound promotion -/

/-- Effective A conflict of the polygon of x in the cell (A1) with the foreign A2: a foreign
    point outside A1 next to the polygon. -/
def ConfA (G : Grid α) (A1 A2 : Rgn α) (x : α) : Prop :=
  ∃ y z, Conn G A1 x y ∧ A2 z ∧ ¬ A1 z ∧ G.adj y z

/-- `root_poly_iff`: the polygon of x in the cell is a polygon of the root exactly when it has
    no effective A conflict. -/
theorem root_poly_iff {A1 A2 : Rgn α} {x : α} (hx : A1 x) :
    (∀ y, Conn G (U A1 A2) x y ↔ Conn G A1 x y) ↔ ¬ ConfA G A1 A2 x := by
  constructor
  · rintro h ⟨y, z, hy, hz, hnz, ha⟩
    have : Conn G (U A1 A2) x z := Conn.step (Conn.mono (fun _ h => Or.inl h) hy) (Or.inr hz) ha
    exact hnz ((h z).1 this).right
  · intro h y
    refine ⟨fun hc => ?_, Conn.mono (fun _ h => Or.inl h)⟩
    induction hc with
    | refl _ => exact Conn.refl hx
    | @step y z _ hz ha ih =>
      rcases Classical.em (A1 z) with h1 | h1
      · exact Conn.step ih h1 ha
      · rcases hz with hz1 | hz2
        · exact absurd hz1 h1
        · exact absurd ⟨y, z, ih, hz2, h1, ha⟩ h

/-- Effective B conflict at level n: a foreign B2 point outside the cell's own B1 next to P. -/
def ConfB (G : Grid α) (n : Nat) (P B1 B2 : Rgn α) : Prop :=
  (∃ p, P p ∧ B2 p ∧ ¬ B1 p) ∨
  (1 ≤ n ∧ ∃ p q, P p ∧ G.eadj p q ∧ B2 q ∧ ¬ B1 q) ∨
  (2 ≤ n ∧ ∃ p q, P p ∧ G.con p q ∧ B2 q ∧ ¬ B1 q)

/-- `view_iff`: the cell's own B1 is a view of P in the root (B1 ∪ B2) exactly when P has no
    effective B conflict at the level. -/
theorem view_iff (n : Nat) (P B1 B2 : Rgn α) : AgreeAt G n P (U B1 B2) B1 ↔ ¬ ConfB G n P B1 B2 := by
  constructor
  · rintro a (⟨p, hp, h2, hn⟩ | ⟨h1, p, q, hp, he, h2, hn⟩ | ⟨h1, p, q, hp, he, h2, hn⟩)
    · exact hn ((a.1 p hp).1 (Or.inr h2))
    · exact hn ((a.2.1 h1 p q hp he).1 (Or.inr h2))
    · exact hn ((a.2.2 h1 p q hp he).1 (Or.inr h2))
  · intro h
    refine ⟨fun p hp => ⟨fun hb => hb.elim id (fun h2 => Classical.byContradiction fun hn =>
              h (Or.inl ⟨p, hp, h2, hn⟩)), Or.inl⟩,
            fun h1 p q hp he => ⟨fun hb => hb.elim id (fun h2 => Classical.byContradiction fun hn =>
              h (Or.inr (Or.inl ⟨h1, p, q, hp, he, h2, hn⟩))), Or.inl⟩,
            fun h1 p q hp he => ⟨fun hb => hb.elim id (fun h2 => Classical.byContradiction fun hn =>
              h (Or.inr (Or.inr ⟨h1, p, q, hp, he, h2, hn⟩))), Or.inl⟩⟩

/-- The polygon of x can be HELD by its cell, context free: it is a polygon of the root, and the
    cell's own B is its view. -/
def HeldOK (G : Grid α) (n : Nat) (A1 A2 B1 B2 : Rgn α) (x : α) : Prop :=
  (∀ y, Conn G (U A1 A2) x y ↔ Conn G A1 x y) ∧ AgreeAt G n (Conn G A1 x) (U B1 B2) B1

/-- `held_iff`: holdable iff no effective conflict. -/
theorem held_iff (n : Nat) {A1 A2 B1 B2 : Rgn α} {x : α} (hx : A1 x) :
    HeldOK G n A1 A2 B1 B2 x ↔ ¬ ConfA G A1 A2 x ∧ ¬ ConfB G n (Conn G A1 x) B1 B2 :=
  and_congr (root_poly_iff hx) (view_iff n _ B1 B2)

/-- `held_exact`: a held polygon is selected in the root exactly as in its cell. -/
theorem held_exact (f : Fm) {A1 A2 B1 B2 : Rgn α} {x : α} (hx : A1 x)
    (h : HeldOK G (lvl f) A1 A2 B1 B2 x) : Sel G f (U A1 A2) (U B1 B2) x ↔ Sel G f A1 B1 x := by
  have ec : Conn G (U A1 A2) x = Conn G A1 x := funext fun y => propext (h.1 y)
  unfold Sel; rw [ec]
  have := facts_view (G := G) (P := Conn G A1 x) (fun y z hy hz => comp_connected hy hz) f h.2
  exact ⟨fun ⟨_, h⟩ => ⟨hx, this.1 h⟩, fun ⟨_, h⟩ => ⟨Or.inl hx, this.2 h⟩⟩

/-- The conflict set of an occurrence at level n. -/
def Conflicts (G : Grid α) (n : Nat) (A1 A2 B1 B2 : Rgn α) : Rgn α :=
  fun x => A1 x ∧ (ConfA G A1 A2 x ∨ ConfB G n (Conn G A1 x) B1 B2)

/-- A promotion set S is sound when every polygon it keeps can be held. -/
def Sound (G : Grid α) (n : Nat) (A1 A2 B1 B2 : Rgn α) (S : Rgn α) : Prop :=
  ∀ x, A1 x → ¬ S x → HeldOK G n A1 A2 B1 B2 x

/-- `least_promotion`: S is sound iff it contains the conflict set.  So promoting exactly the
    conflicts is sound, and every sound promotion promotes at least them: minimal promotion. -/
theorem least_promotion (n : Nat) (A1 A2 B1 B2 S : Rgn α) :
    Sound G n A1 A2 B1 B2 S ↔ ∀ x, Conflicts G n A1 A2 B1 B2 x → S x := by
  constructor
  · intro hs x hc
    refine Classical.byContradiction fun hn => ?_
    have := (held_iff n hc.1).1 (hs x hc.1 hn)
    exact hc.2.elim this.1 this.2
  · intro h x hx hn
    refine (held_iff n hx).2 ⟨fun ha => hn (h x ⟨hx, Or.inl ha⟩), fun hb => hn (h x ⟨hx, Or.inr hb⟩)⟩

theorem conflicts_sound (n : Nat) (A1 A2 B1 B2 : Rgn α) :
    Sound G n A1 A2 B1 B2 (Conflicts G n A1 A2 B1 B2) :=
  (least_promotion n A1 A2 B1 B2 _).2 (fun _ h => h)

/-- `keep_unsound`: an effective A conflict is observable.  EQUAL against the cell polygon itself
    selects the polygon in the cell and not in the root, so no engine may hold it. -/
theorem keep_unsound {A1 A2 : Rgn α} {x : α} (hx : A1 x) (hc : ConfA G A1 A2 x) :
    Sel G .equal A1 (Conn G A1 x) x ∧ ¬ Sel G .equal (U A1 A2) (Conn G A1 x) x := by
  constructor
  · refine ⟨hx, x, Conn.refl hx, Conn.refl hx, fun z => ⟨fun h => h.right, fun h => ?_⟩⟩
    exact comp_connected (Conn.refl hx) h
  · rintro ⟨_, y, _, _, hiff⟩
    obtain ⟨y0, z0, hy0, hz0, hn0, ha0⟩ := hc
    have hz : Conn G (U A1 A2) x z0 := Conn.step (Conn.mono (fun _ h => Or.inl h) hy0) (Or.inr hz0) ha0
    exact hn0 (((hiff z0).2 hz).right).right

/-- The engine's A test: edge contact of the polygon with any foreign A point. -/
def Contact (G : Grid α) (A1 A2 : Rgn α) (x : α) : Prop := ∃ y z, Conn G A1 x y ∧ A2 z ∧ G.eadj y z

theorem conf_contact {A1 A2 : Rgn α} {x : α} (h : ConfA G A1 A2 x) : Contact G A1 A2 x :=
  let ⟨y, z, hy, hz, _, ha⟩ := h; ⟨y, z, hy, hz, G.adj_eadj _ _ ha⟩

/-- A polygon without contact is a polygon of the root (soundness of the engine's test). -/
theorem kept_root_poly {A1 A2 : Rgn α} {x : α} (hx : A1 x) (h : ¬ Contact G A1 A2 x) :
    ∀ y, Conn G (U A1 A2) x y ↔ Conn G A1 x y :=
  (root_poly_iff hx).2 (fun hc => h (conf_contact hc))

/-- `contact_trichotomy`: the engine's test never promotes in vain.  If the polygon of x (in A1)
    and a point z of A2 are in edge contact, then the polygon of x is not a root polygon, or
    the polygon of z is not, or the two are one point set (a duplicate: a root polygon given
    twice, which must be held once). -/
theorem contact_trichotomy (heq : ∀ x y, G.eadj x y → x = y ∨ G.adj x y) {A1 A2 : Rgn α} {x y z : α}
    (hy : Conn G A1 x y) (hz : A2 z) (he : G.eadj y z) :
    (¬ ∀ w, Conn G (U A1 A2) x w ↔ Conn G A1 x w) ∨ (¬ ∀ w, Conn G (U A1 A2) z w ↔ Conn G A2 z w) ∨
    (∀ w, Conn G A1 x w ↔ Conn G A2 z w) := by
  have hxz : Conn G (U A1 A2) x z := by
    have hxy : Conn G (U A1 A2) x y := Conn.mono (fun _ h => Or.inl h) hy
    rcases heq y z he with e | ha
    · subst e; exact hxy
    · exact Conn.step hxy (Or.inr hz) ha
  rcases Classical.em (∀ w, Conn G (U A1 A2) x w ↔ Conn G A1 x w) with ha | ha
  · rcases Classical.em (∀ w, Conn G (U A1 A2) z w ↔ Conn G A2 z w) with hb | hb
    · refine Or.inr (Or.inr fun w => ?_)
      rw [← ha w, ← hb w]
      exact ⟨fun h => Conn.trans (Conn.symm hxz) h, fun h => Conn.trans hxz h⟩
    · exact Or.inr (Or.inl hb)
  · exact Or.inl ha

/-! ## 5. Variants: conflicts are additive, and a property of the whole polygon -/

/-- `contact_union`: contact with A2 ∪ A3 is contact with A2 or with A3.  The conflicts of a
    variant with a larger context are those with the smaller plus those with the difference. -/
theorem contact_union {A1 A2 A3 : Rgn α} {x : α} :
    Contact G A1 (U A2 A3) x ↔ Contact G A1 A2 x ∨ Contact G A1 A3 x := by
  constructor
  · rintro ⟨y, z, hy, hz | hz, he⟩
    · exact Or.inl ⟨y, z, hy, hz, he⟩
    · exact Or.inr ⟨y, z, hy, hz, he⟩
  · rintro (⟨y, z, hy, hz, he⟩ | ⟨y, z, hy, hz, he⟩)
    · exact ⟨y, z, hy, Or.inl hz, he⟩
    · exact ⟨y, z, hy, Or.inr hz, he⟩

/-- The engine's B test at level n: a foreign B point next to P. -/
def TouchB (G : Grid α) (n : Nat) (P B2 : Rgn α) : Prop :=
  (∃ p, P p ∧ B2 p) ∨ (1 ≤ n ∧ ∃ p q, P p ∧ G.eadj p q ∧ B2 q) ∨ (2 ≤ n ∧ ∃ p q, P p ∧ G.con p q ∧ B2 q)

theorem confB_touch {n : Nat} {P B1 B2 : Rgn α} (h : ConfB G n P B1 B2) : TouchB G n P B2 := by
  rcases h with ⟨p, hp, h2, _⟩ | ⟨h1, p, q, hp, he, h2, _⟩ | ⟨h1, p, q, hp, he, h2, _⟩
  · exact Or.inl ⟨p, hp, h2⟩
  · exact Or.inr (Or.inl ⟨h1, p, q, hp, he, h2⟩)
  · exact Or.inr (Or.inr ⟨h1, p, q, hp, he, h2⟩)

theorem touchB_union {n : Nat} {P B2 B3 : Rgn α} :
    TouchB G n P (U B2 B3) ↔ TouchB G n P B2 ∨ TouchB G n P B3 := by
  constructor
  · rintro (⟨p, hp, h | h⟩ | ⟨h1, p, q, hp, he, h | h⟩ | ⟨h1, p, q, hp, he, h | h⟩)
    · exact Or.inl (Or.inl ⟨p, hp, h⟩)
    · exact Or.inr (Or.inl ⟨p, hp, h⟩)
    · exact Or.inl (Or.inr (Or.inl ⟨h1, p, q, hp, he, h⟩))
    · exact Or.inr (Or.inr (Or.inl ⟨h1, p, q, hp, he, h⟩))
    · exact Or.inl (Or.inr (Or.inr ⟨h1, p, q, hp, he, h⟩))
    · exact Or.inr (Or.inr (Or.inr ⟨h1, p, q, hp, he, h⟩))
  · rintro ((⟨p, hp, h⟩ | ⟨h1, p, q, hp, he, h⟩ | ⟨h1, p, q, hp, he, h⟩) |
            (⟨p, hp, h⟩ | ⟨h1, p, q, hp, he, h⟩ | ⟨h1, p, q, hp, he, h⟩))
    · exact Or.inl ⟨p, hp, Or.inl h⟩
    · exact Or.inr (Or.inl ⟨h1, p, q, hp, he, Or.inl h⟩)
    · exact Or.inr (Or.inr ⟨h1, p, q, hp, he, Or.inl h⟩)
    · exact Or.inl ⟨p, hp, Or.inr h⟩
    · exact Or.inr (Or.inl ⟨h1, p, q, hp, he, Or.inr h⟩)
    · exact Or.inr (Or.inr ⟨h1, p, q, hp, he, Or.inr h⟩)

/-- The engine's tests are sound for holding: no contact and no B touch give a holdable polygon. -/
theorem tests_sound (n : Nat) {A1 A2 B1 B2 : Rgn α} {x : α} (hx : A1 x)
    (hA : ¬ Contact G A1 A2 x) (hB : ¬ TouchB G n (Conn G A1 x) B2) : HeldOK G n A1 A2 B1 B2 x :=
  (held_iff n hx).2 ⟨fun h => hA (conf_contact h), fun h => hB (confB_touch h)⟩

/-- `contact_comp`: conflict is a property of the whole polygon, so the kept part of a cell is a
    union of whole polygons, and a promoted polygon never touches a kept one. -/
theorem contact_comp {A1 A2 : Rgn α} {x y : α} (h : Conn G A1 x y) :
    Contact G A1 A2 x ↔ Contact G A1 A2 y :=
  ⟨fun ⟨u, z, hu, hz, he⟩ => ⟨u, z, Conn.trans (Conn.symm h) hu, hz, he⟩,
   fun ⟨u, z, hu, hz, he⟩ => ⟨u, z, Conn.trans h hu, hz, he⟩⟩

/-! ## 6. Booleans: pointwise, so the atom is any part of the owner layer -/

/-- Pointwise Booleans of an owner layer A against B. -/
def BAnd (A B : Rgn α) : Rgn α := fun x => A x ∧ B x
def BNot (A B : Rgn α) : Rgn α := fun x => A x ∧ ¬ B x

/-- `bool_cover`: A is covered by atoms (A_i, V_i), in any way (the atoms may overlap, and need
    not be polygons: the engine uses the boxes), and each view V_i agrees with B on A_i.  Then
    A AND B and A NOT B are the unions of what the atoms emit against their own views.  There is
    no condition between the atoms: A against A never conflicts. -/
theorem bool_cover (A B : Rgn α) (ps : List (Rgn α × Rgn α))
    (cover : ∀ x, A x ↔ ∃ p, p ∈ ps ∧ p.1 x)
    (view : ∀ p, p ∈ ps → ∀ x, p.1 x → (B x ↔ p.2 x)) (x : α) :
    (BAnd A B x ↔ ∃ p, p ∈ ps ∧ BAnd p.1 p.2 x) ∧ (BNot A B x ↔ ∃ p, p ∈ ps ∧ BNot p.1 p.2 x) := by
  constructor
  · constructor
    · rintro ⟨ha, hb⟩
      obtain ⟨p, hp, hx⟩ := (cover x).1 ha
      exact ⟨p, hp, hx, (view p hp x hx).1 hb⟩
    · rintro ⟨p, hp, hx, hv⟩
      exact ⟨(cover x).2 ⟨p, hp, hx⟩, (view p hp x hx).2 hv⟩
  · constructor
    · rintro ⟨ha, hb⟩
      obtain ⟨p, hp, hx⟩ := (cover x).1 ha
      exact ⟨p, hp, hx, fun hv => hb ((view p hp x hx).2 hv)⟩
    · rintro ⟨p, hp, hx, hv⟩
      exact ⟨(cover x).2 ⟨p, hp, hx⟩, fun hb => hv ((view p hp x hx).1 hb)⟩

/-- XOR is two NOT passes with the roles exchanged; OR is two passes without any view. -/
theorem xor_two_pass (A B : Rgn α) (x : α) : ((A x ∧ ¬ B x) ∨ (B x ∧ ¬ A x)) ↔ (BNot A B x ∨ BNot B A x) := Iff.rfl

/-- `bool_conflict_necessary`: for a Boolean the conflict is necessary point by point.  At a
    point p of an own atom where foreign B2 lies and the cell's own B1 does not, the cell alone
    emits the wrong value for AND (it misses p) and for NOT (it emits p).  So the conflict set
    is not only the least promotion that can be proved sound: nothing smaller is correct. -/
theorem bool_conflict_necessary {A1 B1 B2 : Rgn α} {p : α} (hp : A1 p) (h2 : B2 p) (hn : ¬ B1 p) :
    (BAnd A1 (U B1 B2) p ∧ ¬ BAnd A1 B1 p) ∧ (¬ BNot A1 (U B1 B2) p ∧ BNot A1 B1 p) :=
  ⟨⟨⟨hp, Or.inr h2⟩, fun h => hn h.2⟩, ⟨fun h => h.2 (Or.inr h2), ⟨hp, hn⟩⟩⟩

/-- And an atom without such a point is exact: the engine's Boolean test (`effB` at level 0). -/
theorem bool_held_exact {P A1 B1 B2 : Rgn α}
    (h : ¬ ∃ p, P p ∧ B2 p ∧ ¬ B1 p) (p : α) (hp : P p) :
    (BAnd A1 (U B1 B2) p ↔ BAnd A1 B1 p) ∧ (BNot A1 (U B1 B2) p ↔ BNot A1 B1 p) := by
  have e : U B1 B2 p ↔ B1 p :=
    ⟨fun hb => hb.elim id (fun h2 => Classical.byContradiction fun hn => h ⟨p, hp, h2, hn⟩), Or.inl⟩
  exact ⟨⟨fun ⟨a, b⟩ => ⟨a, e.1 b⟩, fun ⟨a, b⟩ => ⟨a, e.2 b⟩⟩,
         ⟨fun ⟨a, b⟩ => ⟨a, fun hb => b (e.2 hb)⟩, fun ⟨a, b⟩ => ⟨a, fun hb => b (e.1 hb)⟩⟩⟩

end HierBoolean.MinimalHier
