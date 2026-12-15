/-
  HierBoolean/PolyEngine.lean
  The hierarchical topological engine (src/db/hier_topo.cpp, `HT::expand` / `HT::compute`)
  modelled step by step and proven equal to the flat selection.  Plain Lean 4 core, no `sorry`.

  PolyTopo.lean proves `hier_correct` from two facts about the engine's partition of each cell:
    cover : residual ∪ placed clean occurrences = the flattened cell
    sep   : the parts are pairwise separated
  This file proves both facts from what the C++ code actually does:
    * `Run` is the C++ `expand` recursion, as a work list of placed cells in root coordinates.
      A dirty item (I1/I2, or any magnified placement) contributes its local boxes to the
      residual and pushes its placements.  A clean item becomes a reference; it needs a D4 x Z^2
      transform (`GIso`, i.e. C++ `Te.m == 1`).  `run_cover` proves `cover` for every run.
    * `I0Test` is the C++ clean test.  It uses the closed footprint `fp` = hull of the
      occurrence's A and B bboxes; foreign boxes are clipped to `fp` (`clipc`).  It requires:
        c1, c2: no clipped foreign A or B box meets the A bbox (closed, `covl`);
        c3:     no clipped foreign A box meets the B bbox.
      Two extra lemmas cover what the C++ code does around the test:
        `gather_complete`: foreign boxes that miss `fp` (not gathered) pass the test anyway;
        `bbox_image`:      `Te.apply(fbA)` contains the placed geometry for every D4 x Z^2
                           placement.
      `test_sep` derives `Sep` in both directions from `I0Test`; `pairwise_of_tests` derives
      pairwise separation for the residual and all clean occurrences.
    * `engine_correct` / `engine_correct_edges`: for every cell, the engine's result (selection
      of the residual plus the placed results of the clean references) equals the flat selection.
  NxM view: D is any type of DAG nodes, e.g. the N cells of the design (each selector runs on
  one A/B layer pair of the M layers; the lifted cells x layers DAG is an instance of `HDesign`).
  The placement group is D4 x Z^2 (`d4_laws`); an array is the orbit of a Z^2 lattice
  (`array_elem`).  PNUM of an occurrence is the placed PNUM of the cell (`pnum_image`).

  What remains trusted in C++ (each item is checked by tests, not by this proof):
    - topo_flat implements `Sel` / `ESel` (checked against a pixel oracle in test_hier_topo);
    - gather() finds every foreign box that meets fp;
    - the bbox() hulls contain each cell's flattened geometry.
-/
import HierBoolean.PolyTopo

namespace HierBoolean.PolyTopo

/-! ## Placement group: D4 x Z^2, arrays, boxes -/

theorem d4_laws (p : Px) :
    (rotI.comp (rotI.comp (rotI.comp rotI))).f p = p ∧ (mirI.comp mirI).f p = p ∧
    (mirI.comp (rotI.comp mirI)).f p = (rotI.comp (rotI.comp rotI)).f p := by
  refine ⟨?_, ?_, ?_⟩ <;> simp only [GIso.comp, rotI, mirI] <;> ext <;> simp <;> omega

/-- Array element (k, r) of a placement T with lattice vectors u, v is T followed by a translation
    (k·u + r·v): a `GIso`, so every lemma for placements applies to every array element. -/
def arrayElem (T : GIso pixel) (ux uy vx vy : Int) (k r : Nat) : GIso pixel :=
  T.comp (trI (k * ux + r * vx) (k * uy + r * vy))

theorem array_elem (T : GIso pixel) (ux uy vx vy : Int) (k r : Nat) (A : Rgn Px) (y : Px) :
    img (arrayElem T ux uy vx vy k r) A y ↔ A ((trI (k * ux + r * vx) (k * uy + r * vy)).g (T.g y)) :=
  Iff.rfl

/-- A placement that maps boxes to boxes (C++ `Xf::apply` on a box). -/
structure BoxIso where
  t : GIso pixel
  bx : IBox → IBox
  mem_iff : ∀ b p, (bx b).mem p ↔ b.mem (t.g p)

def rotB : BoxIso where
  t := rotI
  bx := fun b => ⟨-b.y2, b.x1, -b.y1, b.x2⟩
  mem_iff := fun b p => by simp only [IBox.mem, rotI]; omega
def mirB : BoxIso where
  t := mirI
  bx := fun b => ⟨b.x1, -b.y2, b.x2, -b.y1⟩
  mem_iff := fun b p => by simp only [IBox.mem, mirI]; omega
def trB (a c : Int) : BoxIso where
  t := trI a c
  bx := fun b => ⟨b.x1 + a, b.y1 + c, b.x2 + a, b.y2 + c⟩
  mem_iff := fun b p => by simp only [IBox.mem, trI]; omega
def BoxIso.comp (s u : BoxIso) : BoxIso where
  t := s.t.comp u.t
  bx := fun b => s.bx (u.bx b)
  mem_iff := fun b p => by rw [s.mem_iff, u.mem_iff]; rfl

/-- `bbox_image`: if a cell's flat geometry lies in its bbox, the placed geometry lies in the
    transformed bbox (C++ `Te.apply(fbA[d])`). -/
theorem bbox_image (T : BoxIso) (A : Rgn Px) (b : IBox) (h : ∀ y, A y → b.mem y) :
    ∀ y, img T.t A y → (T.bx b).mem y :=
  fun y hy => (T.mem_iff b y).2 (h _ hy)

/-! ## The I0 test -/

def inBox (a w : IBox) : Prop := w.x1 ≤ a.x1 ∧ a.x2 ≤ w.x2 ∧ w.y1 ≤ a.y1 ∧ a.y2 ≤ w.y2

/-- `gather_complete`: a foreign box that misses the closed footprint is never gathered by the
    C++ code, but it passes the clipped test anyway. -/
theorem gather_complete (x fp a : IBox) (ha : inBox a fp) (hmiss : ¬ covl x fp) : ¬ covl (isect x fp) a := by
  simp only [covl, isect, inBox] at *; omega

/-- The C++ clean test of occurrence `o` against all geometry `q` of another part (root coords).
    `hA`/`hB` of hier_topo.cpp = the occurrence has A / B geometry. -/
def I0Test (o q : Rgn Px × Rgn Px) : Prop :=
  ∃ ba bb fp : IBox,
    (∀ y, o.1 y → ba.mem y) ∧ (∀ y, o.2 y → bb.mem y) ∧ inBox ba fp ∧ inBox bb fp ∧
    (∀ y, q.1 y → ∃ x : IBox, x.mem y ∧
        ((∃ z, o.1 z) → ¬ covl (isect x fp) ba) ∧ ((∃ z, o.2 z) → ¬ covl (isect x fp) bb)) ∧
    (∀ y, q.2 y → ∃ x : IBox, x.mem y ∧ ((∃ z, o.1 z) → ¬ covl (isect x fp) ba))

theorem SepBoth.symm {a b : Rgn Px × Rgn Px} (h : SepBoth pixel a b) : SepBoth pixel b a := ⟨h.2, h.1⟩

/-- `test_sep`: the C++ I0 test gives separation in both directions. -/
theorem test_sep {o q : Rgn Px × Rgn Px} (h : I0Test o q) : SepBoth pixel o q := by
  obtain ⟨ba, bb, fp, hoa, hob, hba, hbb, hq1, hq2⟩ := h
  have c1 : ∀ x y, o.1 x → q.1 y → ¬ pixel.eadj x y := by
    intro x y hx hy
    obtain ⟨b, hb, t1, _⟩ := hq1 y hy
    exact clean_test_sound_eadj ba b fp hba (t1 ⟨x, hx⟩) x y (hoa x hx) hb
  have c2 : ∀ x y, o.1 x → q.2 y → ¬ pixel.con x y := by
    intro x y hx hy
    obtain ⟨b, hb, t1⟩ := hq2 y hy
    exact clean_test_sound ba b fp hba (t1 ⟨x, hx⟩) x y (hoa x hx) hb
  have c3 : ∀ x y, o.2 x → q.1 y → ¬ pixel.con x y := by
    intro x y hx hy
    obtain ⟨b, hb, _, t2⟩ := hq1 y hy
    exact clean_test_sound bb b fp hbb (t2 ⟨x, hx⟩) x y (hob x hx) hb
  refine ⟨⟨c1, c2, c3⟩, ⟨?_, ?_, ?_⟩⟩
  · exact fun x y hx hy he => c1 y x hy hx (pixel.eadj_symm _ _ he)
  · exact fun x y hx hy he => c3 y x hy hx (pixel.con_symm _ _ he)
  · exact fun x y hx hy he => c2 y x hy hx (pixel.con_symm _ _ he)

theorem pairwise_aux {P : Type} (R : P → P → Prop) :
    ∀ (l pre : List P), (∀ pre' o post, pre ++ l = pre' ++ o :: post → ∀ q, q ∈ pre' ++ post → R o q) →
    l.Pairwise R
  | [], _, _ => List.Pairwise.nil
  | a :: t, pre, h => by
    refine List.pairwise_cons.2 ⟨fun b hb => h pre a t rfl b (List.mem_append_right _ hb), ?_⟩
    exact pairwise_aux R t (pre ++ [a]) (fun pre' o post e q hq => h pre' o post (by simpa using e) q hq)

/-- `pairwise_of_tests`: if every clean occurrence passes the I0 test against every other part
    (the residual and the other occurrences, by position), the parts are pairwise separated. -/
theorem pairwise_of_tests (res : Rgn Px × Rgn Px) (os : List (Rgn Px × Rgn Px))
    (h : ∀ pre o post, os = pre ++ o :: post → ∀ q, q ∈ res :: (pre ++ post) → I0Test o q) :
    (res :: os).Pairwise (SepBoth pixel) := by
  refine List.pairwise_cons.2 ⟨fun o ho => ?_, ?_⟩
  · obtain ⟨s, t, e⟩ := List.append_of_mem ho
    exact (test_sep (h s o t e res (List.mem_cons_self))).symm
  · exact pairwise_aux _ os [] (fun pre o post e q hq =>
      test_sep (h pre o post (by simpa using e) q (List.mem_cons_of_mem _ hq)))

/-! ## The engine run (C++ `expand`) -/

/-- One placement of a child: `pg` maps parent points to child points (any map: magnified
    placements included); `iso` is set when the placement is in D4 x Z^2. -/
structure Placement (D : Type) where
  pg : Px → Px
  child : D

/-- A hierarchical design over DAG nodes D with its flattening (the semantics of hierarchy). -/
structure HDesign (D : Type) where
  la : D → List IBox
  lb : D → List IBox
  pl : D → List (Placement D)
  meas : D → Nat
  meas_lt : ∀ d p, p ∈ pl d → meas p.child < meas d
  flat : D → Rgn Px × Rgn Px
  flat_a : ∀ d x, (flat d).1 x ↔ boxesRgn (la d) x ∨ ∃ p, p ∈ pl d ∧ (flat p.child).1 (p.pg x)
  flat_b : ∀ d x, (flat d).2 x ↔ boxesRgn (lb d) x ∨ ∃ p, p ∈ pl d ∧ (flat p.child).2 (p.pg x)

variable {D : Type}

/-- A work item: a cell placed in root coordinates by the point map g (root -> cell). -/
abbrev Item (D : Type) := (Px → Px) × D

def emptyR : Rgn Px × Rgn Px := (fun _ => False, fun _ => False)

/-- The C++ `expand` recursion.  Items are processed in order; a dirty item adds its placed
    local boxes to the residual and pushes its placements; a clean item (which needs a D4 x Z^2
    transform t with t.g = g) becomes a reference. -/
inductive Run (H : HDesign D) : List (Item D) → Rgn Px × Rgn Px → List (GIso pixel × D) → Prop
  | nil : Run H [] emptyR []
  | clean {g : Px → Px} {d : D} {rest r os} (t : GIso pixel) (ht : ∀ y, t.g y = g y) :
      Run H rest r os → Run H ((g, d) :: rest) r ((t, d) :: os)
  | dirty {g : Px → Px} {d : D} {rest r os} :
      Run H (rest ++ (H.pl d).map (fun p => ((fun y => p.pg (g y)), p.child))) r os →
      Run H ((g, d) :: rest)
        (U (fun y => boxesRgn (H.la d) (g y)) r.1, U (fun y => boxesRgn (H.lb d) (g y)) r.2) os

theorem mem_map_items (H : HDesign D) (g : Px → Px) (d : D) (P : Item D → Prop) :
    (∃ w, w ∈ (H.pl d).map (fun p => ((fun y => p.pg (g y)), p.child)) ∧ P w) ↔
    ∃ p, p ∈ H.pl d ∧ P ((fun y => p.pg (g y)), p.child) := by
  constructor
  · rintro ⟨w, hw, hp⟩
    obtain ⟨p, hp', rfl⟩ := List.mem_map.1 hw
    exact ⟨p, hp', hp⟩
  · rintro ⟨p, hp, hP⟩
    exact ⟨_, List.mem_map.2 ⟨p, hp, rfl⟩, hP⟩

/-- `run_cover` (one layer, generic): the work list's flattened geometry is the residual plus the
    placed clean references. -/
theorem run_cover_gen (H : HDesign D) (π : Rgn Px × Rgn Px → Rgn Px) (L : D → List IBox)
    (hf : ∀ d x, π (H.flat d) x ↔ boxesRgn (L d) x ∨ ∃ p, p ∈ H.pl d ∧ π (H.flat p.child) (p.pg x))
    (hnil : ∀ x, ¬ π emptyR x)
    (hdirty : ∀ (d : D) (g : Px → Px) (r : Rgn Px × Rgn Px) x,
      π (U (fun y => boxesRgn (H.la d) (g y)) r.1, U (fun y => boxesRgn (H.lb d) (g y)) r.2) x ↔
      boxesRgn (L d) (g x) ∨ π r x) :
    ∀ {W r os}, Run H W r os → ∀ x,
      ((∃ w, w ∈ W ∧ π (H.flat w.2) (w.1 x)) ↔ π r x ∨ ∃ o, o ∈ os ∧ π (H.flat o.2) (o.1.g x)) := by
  intro W r os hr
  induction hr with
  | nil =>
    intro x
    exact ⟨fun ⟨_, h, _⟩ => absurd h List.not_mem_nil,
           fun h => h.elim (fun h => absurd h (hnil x)) (fun ⟨_, h, _⟩ => absurd h List.not_mem_nil)⟩
  | @clean g d rest r os t ht _ ih =>
    intro x
    constructor
    · rintro ⟨w, hw, hx⟩
      rcases List.mem_cons.1 hw with e | hw
      · subst e; exact Or.inr ⟨_, List.mem_cons_self, by show π (H.flat d) (t.g x); rw [ht x]; exact hx⟩
      · rcases (ih x).1 ⟨w, hw, hx⟩ with h | ⟨o, ho, h⟩
        · exact Or.inl h
        · exact Or.inr ⟨o, List.mem_cons_of_mem _ ho, h⟩
    · rintro (h | ⟨o, ho, h⟩)
      · obtain ⟨w, hw, hx⟩ := (ih x).2 (Or.inl h); exact ⟨w, List.mem_cons_of_mem _ hw, hx⟩
      · rcases List.mem_cons.1 ho with e | ho
        · subst e; exact ⟨_, List.mem_cons_self, by show π (H.flat d) (g x); rw [← ht x]; exact h⟩
        · obtain ⟨w, hw, hx⟩ := (ih x).2 (Or.inr ⟨o, ho, h⟩); exact ⟨w, List.mem_cons_of_mem _ hw, hx⟩
  | @dirty g d rest r os _ ih =>
    intro x
    rw [hdirty]
    have hl : (∃ w, w ∈ rest ++ (H.pl d).map (fun p => ((fun y => p.pg (g y)), p.child)) ∧ π (H.flat w.2) (w.1 x)) ↔
        (∃ w, w ∈ rest ∧ π (H.flat w.2) (w.1 x)) ∨ ∃ p, p ∈ H.pl d ∧ π (H.flat p.child) (p.pg (g x)) := by
      rw [← mem_map_items H g d (fun w => π (H.flat w.2) (w.1 x))]
      constructor
      · rintro ⟨w, hw, hx⟩
        rcases List.mem_append.1 hw with hw | hw
        · exact Or.inl ⟨w, hw, hx⟩
        · exact Or.inr ⟨w, hw, hx⟩
      · rintro (⟨w, hw, hx⟩ | ⟨w, hw, hx⟩)
        · exact ⟨w, List.mem_append_left _ hw, hx⟩
        · exact ⟨w, List.mem_append_right _ hw, hx⟩
    have key := (hl.symm.trans (ih x))
    constructor
    · rintro ⟨w, hw, hx⟩
      rcases List.mem_cons.1 hw with e | hw
      · subst e
        rcases (hf d (g x)).1 hx with h | h
        · exact Or.inl (Or.inl h)
        · rcases key.1 (Or.inr h) with h | h
          · exact Or.inl (Or.inr h)
          · exact Or.inr h
      · rcases key.1 (Or.inl ⟨w, hw, hx⟩) with h | h
        · exact Or.inl (Or.inr h)
        · exact Or.inr h
    · rintro ((h | h) | h)
      · exact ⟨(g, d), List.mem_cons_self, (hf d (g x)).2 (Or.inl h)⟩
      · rcases key.2 (Or.inl h) with ⟨w, hw, hx⟩ | h
        · exact ⟨w, List.mem_cons_of_mem _ hw, hx⟩
        · exact ⟨(g, d), List.mem_cons_self, (hf d (g x)).2 (Or.inr h)⟩
      · rcases key.2 (Or.inr h) with ⟨w, hw, hx⟩ | h
        · exact ⟨w, List.mem_cons_of_mem _ hw, hx⟩
        · exact ⟨(g, d), List.mem_cons_self, (hf d (g x)).2 (Or.inr h)⟩

theorem run_cover_a (H : HDesign D) {W r os} (hr : Run H W r os) (x : Px) :
    (∃ w, w ∈ W ∧ (H.flat w.2).1 (w.1 x)) ↔ r.1 x ∨ ∃ o, o ∈ os ∧ (H.flat o.2).1 (o.1.g x) :=
  run_cover_gen H Prod.fst H.la H.flat_a (fun _ h => h) (fun _ _ _ _ => Iff.rfl) hr x
theorem run_cover_b (H : HDesign D) {W r os} (hr : Run H W r os) (x : Px) :
    (∃ w, w ∈ W ∧ (H.flat w.2).2 (w.1 x)) ↔ r.2 x ∨ ∃ o, o ∈ os ∧ (H.flat o.2).2 (o.1.g x) :=
  run_cover_gen H Prod.snd H.lb H.flat_b (fun _ h => h) (fun _ _ _ _ => Iff.rfl) hr x

/-- Every reference produced from a work list of cells below `m` is a cell below `m`. -/
theorem run_meas (H : HDesign D) (m : Nat) {W r os} (hr : Run H W r os) :
    (∀ w, w ∈ W → H.meas w.2 < m) → ∀ o, o ∈ os → H.meas o.2 < m := by
  induction hr with
  | nil => intro _ o ho; exact absurd ho List.not_mem_nil
  | @clean g d rest r os t _ _ ih =>
    intro hW o ho
    rcases List.mem_cons.1 ho with e | ho
    · subst e; exact hW _ List.mem_cons_self
    · exact ih (fun w hw => hW w (List.mem_cons_of_mem _ hw)) o ho
  | @dirty g d rest r os _ ih =>
    intro hW o ho
    apply ih _ o ho
    intro w hw
    rcases List.mem_append.1 hw with hw | hw
    · exact hW w (List.mem_cons_of_mem _ hw)
    · obtain ⟨p, hp, rfl⟩ := List.mem_map.1 hw
      exact Nat.lt_trans (H.meas_lt d p hp) (hW _ List.mem_cons_self)

/-! ## Engine correctness -/

/-- The engine's per-cell output: `compute(d)` runs `expand(d, identity)`; the residual is the
    cell's local boxes plus the residual of the run over its placements. -/
structure EngineOut (H : HDesign D) where
  r : D → Rgn Px × Rgn Px
  os : D → List (GIso pixel × D)
  run : ∀ d, Run H ((H.pl d).map (fun p => (p.pg, p.child))) (r d) (os d)

def EngineOut.res {H : HDesign D} (E : EngineOut H) (d : D) : Rgn Px × Rgn Px :=
  (U (boxesRgn (H.la d)) (E.r d).1, U (boxesRgn (H.lb d)) (E.r d).2)

def EngineOut.placed {H : HDesign D} (E : EngineOut H) (d : D) : List (Rgn Px × Rgn Px) :=
  (E.os d).map (fun o => (img o.1 (H.flat o.2).1, img o.1 (H.flat o.2).2))

def EngineOut.plan {H : HDesign D} (E : EngineOut H) : Plan pixel D where
  flat := H.flat
  res := E.res
  occ := E.os
  meas := H.meas
  meas_lt := fun d o ho => run_meas H (H.meas d) (E.run d) (by
    intro w hw
    obtain ⟨p, hp, rfl⟩ := List.mem_map.1 hw
    exact H.meas_lt d p hp) o ho

theorem engine_cover {H : HDesign D} (E : EngineOut H) (d : D) (x : Px) :
    ((H.flat d).1 x ↔ (UL (E.plan.parts d)).1 x) ∧ ((H.flat d).2 x ↔ (UL (E.plan.parts d)).2 x) := by
  have ul : ∀ (π : Rgn Px × Rgn Px → Rgn Px) (ps : List (Rgn Px × Rgn Px)),
      (∀ x, (UL ps).1 x ↔ ∃ p, p ∈ ps ∧ p.1 x) := fun _ _ _ => Iff.rfl
  have hw : ∀ (P : Item D → Prop),
      (∃ w, w ∈ (H.pl d).map (fun p => (p.pg, p.child)) ∧ P w) ↔ ∃ p, p ∈ H.pl d ∧ P (p.pg, p.child) := by
    intro P
    exact ⟨fun ⟨w, hw, h⟩ => by obtain ⟨p, hp, rfl⟩ := List.mem_map.1 hw; exact ⟨p, hp, h⟩,
           fun ⟨p, hp, h⟩ => ⟨_, List.mem_map.2 ⟨p, hp, rfl⟩, h⟩⟩
  have po : ∀ (P : Rgn Px × Rgn Px → Prop),
      (∃ q, q ∈ E.plan.parts d ∧ P q) ↔ P (E.res d) ∨ ∃ o, o ∈ E.os d ∧ P (img o.1 (H.flat o.2).1, img o.1 (H.flat o.2).2) := by
    intro P
    simp only [Plan.parts, EngineOut.plan, List.mem_cons, List.mem_map]
    constructor
    · rintro ⟨q, hq | ⟨o, ho, rfl⟩, h⟩
      · subst hq; exact Or.inl h
      · exact Or.inr ⟨o, ho, h⟩
    · rintro (h | ⟨o, ho, h⟩)
      · exact ⟨_, Or.inl rfl, h⟩
      · exact ⟨_, Or.inr ⟨o, ho, rfl⟩, h⟩
  constructor
  · rw [H.flat_a]
    have c := run_cover_a H (E.run d) x
    rw [hw (fun w => (H.flat w.2).1 (w.1 x))] at c
    show _ ↔ ∃ q, q ∈ E.plan.parts d ∧ q.1 x
    rw [po (fun q => q.1 x)]
    simp only [EngineOut.res, U, img]
    rw [c]; exact ⟨fun h => by rcases h with h | h | h <;> simp_all, fun h => by rcases h with (h | h) | h <;> simp_all⟩
  · rw [H.flat_b]
    have c := run_cover_b H (E.run d) x
    rw [hw (fun w => (H.flat w.2).2 (w.1 x))] at c
    show _ ↔ ∃ q, q ∈ E.plan.parts d ∧ q.2 x
    rw [po (fun q => q.2 x)]
    simp only [EngineOut.res, U, img]
    rw [c]; exact ⟨fun h => by rcases h with h | h | h <;> simp_all, fun h => by rcases h with (h | h) | h <;> simp_all⟩

/-- The C++ clean tests for cell d: each clean reference passed the I0 test against every other
    part of the cell (the residual and the other references, by position). -/
def EngineTests {H : HDesign D} (E : EngineOut H) (d : D) : Prop :=
  ∀ pre o post, E.placed d = pre ++ o :: post → ∀ q, q ∈ E.res d :: (pre ++ post) → I0Test o q

/-- `engine_correct`: the hierarchical engine computes the flat polygon selection, for every
    cell, given that each cell's result is the selection of its residual plus its placed
    references (C++ `compute`) and that the clean tests passed. -/
theorem engine_correct {H : HDesign D} (E : EngineOut H) (tests : ∀ d, EngineTests E d) (f : Fm)
    (HS : D → Rgn Px)
    (hrec : ∀ d x, HS d x ↔ (Sel pixel f (E.res d).1 (E.res d).2 x ∨ ∃ o, o ∈ E.os d ∧ img o.1 (HS o.2) x)) :
    ∀ d x, HS d x ↔ Sel pixel f (H.flat d).1 (H.flat d).2 x :=
  hier_correct E.plan f (engine_cover E) (fun d => pairwise_of_tests _ _ (tests d)) HS hrec

theorem engine_correct_edges {H : HDesign D} (E : EngineOut H) (tests : ∀ d, EngineTests E d)
    (cls : Prop → Prop → Prop) (HE : D → Px → Px → Prop)
    (hrec : ∀ d p q, HE d p q ↔ (ESel pixel cls (E.res d).1 (E.res d).2 p q ∨
                                 ∃ o, o ∈ E.os d ∧ HE o.2 (o.1.g p) (o.1.g q))) :
    ∀ d p q, HE d p q ↔ ESel pixel cls (H.flat d).1 (H.flat d).2 p q :=
  hier_correct_edges E.plan cls (engine_cover E) (fun d => pairwise_of_tests _ _ (tests d)) HE hrec

/-- A clean reference to a cell without A geometry selects nothing, so the C++ engine may omit it
    (the `continue` for B-only clean occurrences in `expand`). -/
theorem sel_emptyA (f : Fm) (A B : Rgn Px) (h : ∀ x, ¬ A x) (x : Px) : ¬ Sel pixel f A B x :=
  fun hs => h x hs.1
theorem esel_emptyA (cls : Prop → Prop → Prop) (A B : Rgn Px) (h : ∀ x, ¬ A x) (p q : Px) :
    ¬ ESel pixel cls A B p q := fun hs => h p hs.1

/-- Booleans (AND/OR/NOT/XOR) are pointwise: their result at a point reads the operands only at
    that point.  So no PNUM labeling or box decomposition can change them, and a placed Boolean
    is the Boolean of the placed operands (the cover/patch proofs are in HierBoolean/Context.lean). -/
theorem bool_repr (op : Prop → Prop → Prop) {A A' B B' : Rgn Px} (hA : ∀ x, A x ↔ A' x)
    (hB : ∀ x, B x ↔ B' x) (x : Px) : op (A x) (B x) ↔ op (A' x) (B' x) := by
  rw [propext (hA x), propext (hB x)]
theorem bool_image (op : Prop → Prop → Prop) (t : GIso pixel) (A B : Rgn Px) (y : Px) :
    op (img t A y) (img t B y) ↔ img t (fun x => op (A x) (B x)) y := Iff.rfl

end HierBoolean.PolyTopo
