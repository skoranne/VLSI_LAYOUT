/-
  HierBoolean/PolyTopo.lean
  Machine-checked core of the hierarchical POLYGON and EDGE topological selectors
  (src/db/hier_topo.{hpp,cpp}).  Plain Lean 4 core, no Mathlib, no `sorry`.

  Model.  Points are pixels of the integer grid; the C++ boxes are unions of unit pixels, so
  this model is exact.  `Grid` has three relations on pixels:
    adj  : 4-adjacent                     (polygon connectivity; unit boundary edges)
    eadj : equal or 4-adjacent            (closed boxes meet in a segment or more)
    con  : equal or 8-adjacent            (closed boxes meet at all)
  A POLYGON (PNUM class) of A is a 4-connected component, `Conn A x`.  It is defined from the
  point set only, so no box decomposition can change it (`sel_repr`).
  A polygon selector is any Boolean formula (`Fm`) over the per-polygon DE-9IM facts
    ov, edge, touch, inside, contains, equal, overlaps.
  `Sel f A B` keeps the points of the selected polygons.  `ESel cls A B` keeps the unit boundary
  edges (p in A, q not in A, adj p q) whose class `cls (B p) (B q)` holds.

  Results.
    1. Locality: `pnum_part`, `facts_part`, `sel_decomp`, `esel_decomp`, and their list forms
       `sel_list`, `esel_list`.  Suppose the parts are pairwise SEPARATED (`Sep`): no eadj
       between their A's, and no con between one part's A and another part's B.  Then the
       polygons of the union are exactly the polygons of the parts, and every selector of the
       union is the union of the selectors of the parts.
    2. Equivariance: `pnum_image`, `facts_image`, `sel_image`, `esel_image`.  Selectors commute
       with every bijection that preserves the three relations (`GIso`).  For the pixel grid
       this includes the D4 x Z^2 generators `rotI`, `mirI`, `trI`; `GIso.comp` composes them.
    3. Induction over the cell DAG: `hier_correct`.  Suppose that for every cell:
         - its result is the selection of its residual plus the placed results of its clean
           (I0) occurrences;
         - the residual and the placed occurrences are pairwise separated.
       Then the result equals the flat selection.  I1/I2 occurrences touch the parent's local
       geometry or a sibling.  They are exactly the occurrences that are not separated, and
       the engine descends into them until their geometry is residual.
    4. Box-level PNUM: `box_conn`, `box_eadj_iff`, `boxes_pnum`; I0 test: `clean_test_sound`.  For a union of integer boxes,
       the union-find over boxes that share a segment (the C++ `pnum_components`) gives exactly
       the 4-connected components.  Supporting fact: `inside_one_comp` (COVEREDBY = INSIDE,
       COVERS = CONTAINS for polygons).
-/
namespace HierBoolean.PolyTopo

abbrev Rgn (α : Type) := α → Prop

/-- The grid relations, abstractly. -/
structure Grid (α : Type) where
  adj  : α → α → Prop
  eadj : α → α → Prop
  con  : α → α → Prop
  adj_symm  : ∀ x y, adj x y → adj y x
  eadj_symm : ∀ x y, eadj x y → eadj y x
  con_symm  : ∀ x y, con x y → con y x
  adj_eadj  : ∀ x y, adj x y → eadj x y
  eadj_con  : ∀ x y, eadj x y → con x y
  eadj_refl : ∀ x, eadj x x

variable {α : Type}

theorem Grid.con_refl (G : Grid α) (x : α) : G.con x x := G.eadj_con _ _ (G.eadj_refl x)
theorem Grid.adj_con (G : Grid α) (x y : α) (h : G.adj x y) : G.con x y := G.eadj_con _ _ (G.adj_eadj _ _ h)

/-- 4-connectivity inside A from x (the PNUM class of x). -/
inductive Conn (G : Grid α) (A : Rgn α) (x : α) : α → Prop
  | refl : A x → Conn G A x x
  | step {y z} : Conn G A x y → A z → G.adj y z → Conn G A x z

variable {G : Grid α}

theorem Conn.left {A : Rgn α} {x y} (h : Conn G A x y) : A x := by
  induction h with
  | refl hx => exact hx
  | step _ _ _ ih => exact ih
theorem Conn.right {A : Rgn α} {x y} (h : Conn G A x y) : A y := by
  cases h with
  | refl hx => exact hx
  | step _ hz _ => exact hz
theorem Conn.trans {A : Rgn α} {x y z} (h1 : Conn G A x y) (h2 : Conn G A y z) : Conn G A x z := by
  induction h2 with
  | refl _ => exact h1
  | step _ hz ha ih => exact Conn.step ih hz ha
theorem Conn.one {A : Rgn α} {x y} (hx : A x) (hy : A y) (ha : G.adj x y) : Conn G A x y :=
  Conn.step (Conn.refl hx) hy ha
theorem Conn.symm {A : Rgn α} {x y} (h : Conn G A x y) : Conn G A y x := by
  induction h with
  | refl hx => exact Conn.refl hx
  | step h1 hz ha ih => exact Conn.trans (Conn.one hz h1.right (G.adj_symm _ _ ha)) ih
theorem Conn.mono {A A' : Rgn α} (hs : ∀ x, A x → A' x) {x y} (h : Conn G A x y) : Conn G A' x y := by
  induction h with
  | refl hx => exact Conn.refl (hs _ hx)
  | step _ hz ha ih => exact Conn.step ih (hs _ hz) ha

/-- A path from x all of whose reachable points lie in B is a path in B. -/
theorem conn_restrict {A B : Rgn α} {x y} (h : Conn G A x y) (hin : ∀ z, Conn G A x z → B z) :
    Conn G B x y := by
  induction h with
  | refl hx => exact Conn.refl (hin _ (Conn.refl hx))
  | step h1 hz ha ih => exact Conn.step ih (hin _ (Conn.step h1 hz ha)) ha

/-- A polygon is connected inside itself. -/
theorem comp_connected {A : Rgn α} {x y z} (hy : Conn G A x y) (hz : Conn G A x z) :
    Conn G (Conn G A x) y z :=
  conn_restrict (Conn.trans (Conn.symm hy) hz) (fun _ hw => Conn.trans hy hw)

/-- `inside_one_comp`: a polygon of A that lies inside B lies inside one component of B
    (so COVEREDBY = INSIDE and COVERS = CONTAINS for polygons). -/
theorem inside_one_comp {A B : Rgn α} {x y z} (hy : Conn G A x y) (hz : Conn G A x z)
    (hin : ∀ w, Conn G A x w → B w) : Conn G B y z :=
  Conn.mono (fun w hw => hin w hw) (comp_connected hy hz)

/-! ## Per-polygon DE-9IM facts and selector formulas -/

inductive Fm where
  | ov | edge | touch | inside | contains | equal | overlaps
  | neg (f : Fm) | and (f g : Fm) | or (f g : Fm)

/-- Facts about polygon P against region B.  Component witnesses are points of P ∩ B. -/
def Fm.eval (G : Grid α) : Fm → Rgn α → Rgn α → Prop
  | .ov,       P, B => ∃ p, P p ∧ B p
  | .edge,     P, B => ∃ p q, P p ∧ B q ∧ G.eadj p q
  | .touch,    P, B => ∃ p q, P p ∧ B q ∧ G.con p q
  | .inside,   P, B => ∀ p, P p → B p
  | .contains, P, B => ∃ y, P y ∧ B y ∧ ∀ z, Conn G B y z → P z
  | .equal,    P, B => ∃ y, P y ∧ B y ∧ ∀ z, (Conn G B y z ↔ P z)
  | .overlaps, P, B => ∃ y, P y ∧ B y ∧ ¬ (∀ z, P z → Conn G B y z) ∧ ¬ (∀ z, Conn G B y z → P z)
  | .neg f,    P, B => ¬ f.eval G P B
  | .and f g,  P, B => f.eval G P B ∧ g.eval G P B
  | .or f g,   P, B => f.eval G P B ∨ g.eval G P B

/-- Polygon selection: the points of A whose polygon satisfies f. -/
def Sel (G : Grid α) (f : Fm) (A B : Rgn α) : Rgn α := fun x => A x ∧ f.eval G (Conn G A x) B

/-- Edge selection: unit boundary edges (p inside A, q outside, 4-adjacent) classified by B. -/
def ESel (G : Grid α) (cls : Prop → Prop → Prop) (A B : Rgn α) : α → α → Prop :=
  fun p q => A p ∧ ¬ A q ∧ G.adj p q ∧ cls (B p) (B q)

/-- The C++ operator table (hier_topo.cpp `topo_poly_select` / `topo_edge_select`). -/
def opINTERACT : Fm := .ov
def opINSIDE : Fm := .inside
def opOUTSIDE : Fm := .neg .touch
def opTOUCH : Fm := .and .edge (.neg .ov)
def opCUT : Fm := .and .ov (.neg .inside)
def opMEET : Fm := .and .touch (.neg .ov)
def opEQUAL : Fm := .equal
def opCONTAINS : Fm := .contains
def opOVERLAPS : Fm := .overlaps
def clsINSIDE (pB qB : Prop) : Prop := pB ∧ qB
def clsOUTSIDE (pB qB : Prop) : Prop := ¬ pB ∧ ¬ qB
def clsCOINC_IN (pB qB : Prop) : Prop := pB ∧ ¬ qB
def clsCOINC_OUT (pB qB : Prop) : Prop := ¬ pB ∧ qB

/-- Representation independence: selections depend on the point sets only, so any two box
    decompositions (or PNUM labelings) of the same regions give the same result. -/
theorem sel_repr (f : Fm) {A A' B B' : Rgn α} (hA : ∀ x, A x ↔ A' x) (hB : ∀ x, B x ↔ B' x) (x : α) :
    Sel G f A B x ↔ Sel G f A' B' x := by
  have eA : A = A' := funext fun x => propext (hA x)
  have eB : B = B' := funext fun x => propext (hB x)
  subst eA; subst eB; exact Iff.rfl
theorem esel_repr (cls : Prop → Prop → Prop) {A A' B B' : Rgn α} (hA : ∀ x, A x ↔ A' x)
    (hB : ∀ x, B x ↔ B' x) (p q : α) : ESel G cls A B p q ↔ ESel G cls A' B' p q := by
  have eA : A = A' := funext fun x => propext (hA x)
  have eB : B = B' := funext fun x => propext (hB x)
  subst eA; subst eB; exact Iff.rfl

/-! ## 1. Locality -/

/-- Separation of part p from part q (one direction; the engine requires both). -/
def Sep (G : Grid α) (p q : Rgn α × Rgn α) : Prop :=
  (∀ x y, p.1 x → q.1 y → ¬ G.eadj x y) ∧
  (∀ x y, p.1 x → q.2 y → ¬ G.con x y) ∧
  (∀ x y, p.2 x → q.1 y → ¬ G.con x y)

def U (A1 A2 : Rgn α) : Rgn α := fun x => A1 x ∨ A2 x

/-- PNUM of a separated part: the component of the union started in A1 is the component of A1. -/
theorem pnum_part {A1 A2 : Rgn α} (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) {x y}
    (h : Conn G (U A1 A2) x y) (hx : A1 x) : Conn G A1 x y := by
  induction h with
  | refl _ => exact Conn.refl hx
  | step _ hz ha ih =>
    rcases hz with hz1 | hz2
    · exact Conn.step ih hz1 ha
    · exact absurd (G.adj_eadj _ _ ha) (h1 _ _ ih.right hz2)

theorem comp_part {A1 A2 : Rgn α} (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) {x} (hx : A1 x) (y : α) :
    Conn G (U A1 A2) x y ↔ Conn G A1 x y :=
  ⟨fun h => pnum_part h1 h hx, Conn.mono (fun _ h => Or.inl h)⟩

/-- Every fact of a connected polygon P ⊆ A1 against B1 ∪ B2 equals the fact against B1, when
    A1 has no contact with B2. -/
theorem facts_part {A1 B1 B2 : Rgn α} (h2 : ∀ x y, A1 x → B2 y → ¬ G.con x y) {P : Rgn α}
    (hP : ∀ z, P z → A1 z) (hPc : ∀ y z, P y → P z → Conn G P y z) :
    ∀ f : Fm, f.eval G P (U B1 B2) ↔ f.eval G P B1 := by
  have nB2 : ∀ z, P z → ¬ B2 z := fun z hz hb => h2 z z (hP z hz) hb (G.con_refl z)
  have nN : ∀ p q, P p → B2 q → ¬ G.con p q := fun p q hp hq => h2 p q (hP p hp) hq
  have toB1 : ∀ {z}, P z → U B1 B2 z → B1 z := fun hz hb => hb.elim id (fun h => absurd h (nB2 _ hz))
  -- a B-path from y that stays in P is a B1-path
  have toB1c : ∀ y w, (∀ z, Conn G (U B1 B2) y z → P z) → Conn G (U B1 B2) y w → Conn G B1 y w :=
    fun y w hin h => conn_restrict h (fun z hz => toB1 (hin z hz) hz.right)
  -- a B1-component inside P is closed in B1 ∪ B2: no B2 point is adjacent to P
  have closed : ∀ y w, B1 y → (∀ z, Conn G B1 y z → P z) → Conn G (U B1 B2) y w → Conn G B1 y w := by
    intro y w hy hin h
    induction h with
    | refl _ => exact Conn.refl hy
    | step _ hz ha ih =>
      rcases hz with hb | hb
      · exact Conn.step ih hb ha
      · exact absurd (G.adj_con _ _ ha) (nN _ _ (hin _ ih) hb)
  -- P ⊆ comp_{B1 ∪ B2}(y) iff P ⊆ comp_{B1}(y)  (P connected and P ∩ B2 = ∅)
  have sub_iff : ∀ y, P y → ((∀ z, P z → Conn G (U B1 B2) y z) ↔ (∀ z, P z → Conn G B1 y z)) := by
    intro y hy
    constructor
    · intro h z hz
      exact Conn.mono (fun w hw => toB1 hw (Conn.right (h w hw))) (hPc y z hy hz)
    · intro h z hz; exact Conn.mono (fun _ h => Or.inl h) (h z hz)
  intro f
  induction f with
  | ov =>
    exact ⟨fun ⟨p, hp, hb⟩ => ⟨p, hp, toB1 hp hb⟩, fun ⟨p, hp, hb⟩ => ⟨p, hp, Or.inl hb⟩⟩
  | edge =>
    refine ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, ?_, he⟩, fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, Or.inl hq, he⟩⟩
    exact hq.elim id (fun h => absurd (G.eadj_con _ _ he) (nN p q hp h))
  | touch =>
    refine ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, ?_, he⟩, fun ⟨p, q, hp, hq, he⟩ => ⟨p, q, hp, Or.inl hq, he⟩⟩
    exact hq.elim id (fun h => absurd he (nN p q hp h))
  | inside =>
    exact ⟨fun h p hp => toB1 hp (h p hp), fun h p hp => Or.inl (h p hp)⟩
  | contains =>
    constructor
    · rintro ⟨y, hy, hb, hin⟩
      exact ⟨y, hy, toB1 hy hb, fun z hz => hin z (Conn.mono (fun _ h => Or.inl h) hz)⟩
    · rintro ⟨y, hy, hb, hin⟩
      exact ⟨y, hy, Or.inl hb, fun z hz => hin z (closed y z hb hin hz)⟩
  | equal =>
    constructor
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨y, hy, toB1 hy hb, fun z => ⟨fun hz => (hiff z).1 (Conn.mono (fun _ h => Or.inl h) hz), fun hz => ?_⟩⟩
      exact toB1c y z (fun w hw => (hiff w).1 hw) ((hiff z).2 hz)
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨y, hy, Or.inl hb, fun z => ⟨fun hz => (hiff z).1 (closed y z hb (fun w hw => (hiff w).1 hw) hz), fun hz => ?_⟩⟩
      exact Conn.mono (fun _ h => Or.inl h) ((hiff z).2 hz)
  | overlaps =>
    constructor
    · rintro ⟨y, hy, hb, hn1, hn2⟩
      refine ⟨y, hy, toB1 hy hb, fun h => hn1 ((sub_iff y hy).2 h), fun h => hn2 ?_⟩
      intro z hz; exact h z (closed y z (toB1 hy hb) h hz)
    · rintro ⟨y, hy, hb, hn1, hn2⟩
      refine ⟨y, hy, Or.inl hb, fun h => hn1 ((sub_iff y hy).1 h), fun h => hn2 ?_⟩
      intro z hz; exact h z (Conn.mono (fun _ h => Or.inl h) hz)
  | neg f ih => exact not_congr ih
  | and f g ihf ihg => exact and_congr ihf ihg
  | or f g ihf ihg => exact or_congr ihf ihg

theorem sep_flip_eadj {A1 A2 : Rgn α} (h : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) :
    ∀ x y, A2 x → A1 y → ¬ G.eadj x y :=
  fun x y hx hy he => h y x hy hx (G.eadj_symm _ _ he)

/-- One part of a separated pair: selections at points of A1 see only (A1, B1). -/
theorem sel_part {A1 A2 B1 B2 : Rgn α}
    (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) (h2 : ∀ x y, A1 x → B2 y → ¬ G.con x y)
    (f : Fm) {x} (hx : A1 x) : Sel G f (U A1 A2) (U B1 B2) x ↔ Sel G f A1 B1 x := by
  have ec : Conn G (U A1 A2) x = Conn G A1 x := funext fun y => propext (comp_part h1 hx y)
  unfold Sel; rw [ec]
  have := facts_part (B1 := B1) h2 (P := Conn G A1 x) (fun z hz => hz.right)
    (fun y z hy hz => comp_connected hy hz) f
  exact ⟨fun ⟨_, h⟩ => ⟨hx, this.1 h⟩, fun ⟨_, h⟩ => ⟨Or.inl hx, this.2 h⟩⟩

theorem U_comm (A1 A2 : Rgn α) : U A1 A2 = U A2 A1 := funext fun _ => propext Or.comm

/-- `sel_decomp`: locality for polygon selectors. -/
theorem sel_decomp {A1 A2 B1 B2 : Rgn α} (s12 : Sep G (A1, B1) (A2, B2)) (s21 : Sep G (A2, B2) (A1, B1))
    (f : Fm) (x : α) : Sel G f (U A1 A2) (U B1 B2) x ↔ Sel G f A1 B1 x ∨ Sel G f A2 B2 x := by
  constructor
  · intro h
    rcases h.1 with hx | hx
    · exact Or.inl ((sel_part s12.1 s12.2.1 f hx).1 h)
    · rw [U_comm A1 A2, U_comm B1 B2] at h
      exact Or.inr ((sel_part s21.1 s21.2.1 f hx).1 h)
  · rintro (h | h)
    · exact (sel_part s12.1 s12.2.1 f h.1).2 h
    · rw [U_comm A1 A2, U_comm B1 B2]; exact (sel_part s21.1 s21.2.1 f h.1).2 h

theorem esel_part {A1 A2 B1 B2 : Rgn α}
    (h1 : ∀ x y, A1 x → A2 y → ¬ G.eadj x y) (h2 : ∀ x y, A1 x → B2 y → ¬ G.con x y)
    (cls : Prop → Prop → Prop) {p q} (hp : A1 p) :
    ESel G cls (U A1 A2) (U B1 B2) p q ↔ ESel G cls A1 B1 p q := by
  unfold ESel
  constructor
  · rintro ⟨_, hq, ha, hc⟩
    have bp : U B1 B2 p = B1 p := propext ⟨fun h => h.elim id (fun h' => absurd (G.con_refl p) (h2 p p hp h')), Or.inl⟩
    have bq : U B1 B2 q = B1 q := propext ⟨fun h => h.elim id (fun h' => absurd (G.adj_con _ _ ha) (h2 p q hp h')), Or.inl⟩
    rw [bp, bq] at hc
    exact ⟨hp, fun h => hq (Or.inl h), ha, hc⟩
  · rintro ⟨_, hq, ha, hc⟩
    have bp : U B1 B2 p = B1 p := propext ⟨fun h => h.elim id (fun h' => absurd (G.con_refl p) (h2 p p hp h')), Or.inl⟩
    have bq : U B1 B2 q = B1 q := propext ⟨fun h => h.elim id (fun h' => absurd (G.adj_con _ _ ha) (h2 p q hp h')), Or.inl⟩
    refine ⟨Or.inl hp, fun h => h.elim hq (fun h' => h1 p q hp h' (G.adj_eadj _ _ ha)), ha, ?_⟩
    rw [bp, bq]; exact hc

/-- `esel_decomp`: locality for edge selectors. -/
theorem esel_decomp {A1 A2 B1 B2 : Rgn α} (s12 : Sep G (A1, B1) (A2, B2)) (s21 : Sep G (A2, B2) (A1, B1))
    (cls : Prop → Prop → Prop) (p q : α) :
    ESel G cls (U A1 A2) (U B1 B2) p q ↔ ESel G cls A1 B1 p q ∨ ESel G cls A2 B2 p q := by
  constructor
  · intro h
    rcases h.1 with hp | hp
    · exact Or.inl ((esel_part s12.1 s12.2.1 cls hp).1 h)
    · rw [U_comm A1 A2, U_comm B1 B2] at h
      exact Or.inr ((esel_part s21.1 s21.2.1 cls hp).1 h)
  · rintro (h | h)
    · exact (esel_part s12.1 s12.2.1 cls h.1).2 h
    · rw [U_comm A1 A2, U_comm B1 B2]; exact (esel_part s21.1 s21.2.1 cls h.1).2 h

/-! ### Lists of parts (residual + clean occurrences) -/

def UL (ps : List (Rgn α × Rgn α)) : Rgn α × Rgn α :=
  (fun x => ∃ p, p ∈ ps ∧ p.1 x, fun x => ∃ p, p ∈ ps ∧ p.2 x)

def SepBoth (G : Grid α) (a b : Rgn α × Rgn α) : Prop := Sep G a b ∧ Sep G b a

theorem sep_union {a : Rgn α × Rgn α} {ps : List (Rgn α × Rgn α)} (h : ∀ b, b ∈ ps → SepBoth G a b) :
    Sep G a (UL ps) ∧ Sep G (UL ps) a := by
  refine ⟨⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩⟩
  · intro x y hx ⟨b, hb, hy⟩; exact (h b hb).1.1 x y hx hy
  · intro x y hx ⟨b, hb, hy⟩; exact (h b hb).1.2.1 x y hx hy
  · intro x y hx ⟨b, hb, hy⟩; exact (h b hb).1.2.2 x y hx hy
  · intro x y ⟨b, hb, hx⟩ hy; exact (h b hb).2.1 x y hx hy
  · intro x y ⟨b, hb, hx⟩ hy; exact (h b hb).2.2.1 x y hx hy
  · intro x y ⟨b, hb, hx⟩ hy; exact (h b hb).2.2.2 x y hx hy

theorem UL_cons (a : Rgn α × Rgn α) (ps : List (Rgn α × Rgn α)) :
    (UL (a :: ps)).1 = U a.1 (UL ps).1 ∧ (UL (a :: ps)).2 = U a.2 (UL ps).2 := by
  constructor <;> (apply funext; intro x; apply propext; simp only [UL, U, List.mem_cons]) <;>
  exact ⟨fun ⟨b, hb, hx⟩ => hb.elim (fun e => Or.inl (e ▸ hx)) (fun hm => Or.inr ⟨b, hm, hx⟩),
         fun h => h.elim (fun hx => ⟨a, Or.inl rfl, hx⟩) (fun ⟨b, hm, hx⟩ => ⟨b, Or.inr hm, hx⟩)⟩

/-- `sel_list`: the selection of pairwise-separated parts is the union of their selections. -/
theorem sel_list (f : Fm) : ∀ (ps : List (Rgn α × Rgn α)), ps.Pairwise (SepBoth G) → ∀ x,
    (Sel G f (UL ps).1 (UL ps).2 x ↔ ∃ p, p ∈ ps ∧ Sel G f p.1 p.2 x)
  | [], _, x => by
    simp only [Sel, UL]
    exact ⟨fun ⟨⟨_, h, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, x => by
    rw [List.pairwise_cons] at hp
    have hs := sep_union (G := G) hp.1
    rw [(UL_cons a ps).1, (UL_cons a ps).2,
        sel_decomp (A1 := a.1) (B1 := a.2) (A2 := (UL ps).1) (B2 := (UL ps).2) hs.1 hs.2 f x, sel_list f ps hp.2 x]
    simp only [List.mem_cons]
    exact ⟨fun h => h.elim (fun h => ⟨a, Or.inl rfl, h⟩) (fun ⟨b, hb, h⟩ => ⟨b, Or.inr hb, h⟩),
           fun ⟨b, hb, h⟩ => hb.elim (fun e => Or.inl (e ▸ h)) (fun hm => Or.inr ⟨b, hm, h⟩)⟩

theorem esel_list (cls : Prop → Prop → Prop) : ∀ (ps : List (Rgn α × Rgn α)), ps.Pairwise (SepBoth G) →
    ∀ p q, (ESel G cls (UL ps).1 (UL ps).2 p q ↔ ∃ s, s ∈ ps ∧ ESel G cls s.1 s.2 p q)
  | [], _, p, q => by
    simp only [ESel, UL]
    exact ⟨fun ⟨⟨_, h, _⟩, _⟩ => absurd h (List.not_mem_nil), fun ⟨_, h, _⟩ => absurd h (List.not_mem_nil)⟩
  | a :: ps, hp, p, q => by
    rw [List.pairwise_cons] at hp
    have hs := sep_union (G := G) hp.1
    rw [(UL_cons a ps).1, (UL_cons a ps).2,
        esel_decomp (A1 := a.1) (B1 := a.2) (A2 := (UL ps).1) (B2 := (UL ps).2) hs.1 hs.2 cls p q, esel_list cls ps hp.2 p q]
    simp only [List.mem_cons]
    exact ⟨fun h => h.elim (fun h => ⟨a, Or.inl rfl, h⟩) (fun ⟨b, hb, h⟩ => ⟨b, Or.inr hb, h⟩),
           fun ⟨b, hb, h⟩ => hb.elim (fun e => Or.inl (e ▸ h)) (fun hm => Or.inr ⟨b, hm, h⟩)⟩

/-! ## 2. Equivariance (placement transforms) -/

/-- A relation-preserving bijection of the grid (a placement transform). -/
structure GIso (G : Grid α) where
  f : α → α
  g : α → α
  fg : ∀ x, f (g x) = x
  gf : ∀ x, g (f x) = x
  adj_iff  : ∀ x y, G.adj (f x) (f y) ↔ G.adj x y
  eadj_iff : ∀ x y, G.eadj (f x) (f y) ↔ G.eadj x y
  con_iff  : ∀ x y, G.con (f x) (f y) ↔ G.con x y

/-- The placed region t·A. -/
def img (t : GIso G) (A : Rgn α) : Rgn α := fun y => A (t.g y)

theorem GIso.adj_g (t : GIso G) (x y : α) : G.adj (t.g x) (t.g y) ↔ G.adj x y := by
  have := t.adj_iff (t.g x) (t.g y); rw [t.fg, t.fg] at this; exact this.symm
theorem GIso.eadj_g (t : GIso G) (x y : α) : G.eadj (t.g x) (t.g y) ↔ G.eadj x y := by
  have := t.eadj_iff (t.g x) (t.g y); rw [t.fg, t.fg] at this; exact this.symm
theorem GIso.con_g (t : GIso G) (x y : α) : G.con (t.g x) (t.g y) ↔ G.con x y := by
  have := t.con_iff (t.g x) (t.g y); rw [t.fg, t.fg] at this; exact this.symm

/-- `pnum_image`: the PNUM classes of a placed region are the images of the child's classes. -/
theorem pnum_image (t : GIso G) (A : Rgn α) (y z : α) :
    Conn G (img t A) y z ↔ Conn G A (t.g y) (t.g z) := by
  constructor
  · intro h
    induction h with
    | refl hy => exact Conn.refl hy
    | step _ hz ha ih => exact Conn.step ih hz ((t.adj_g _ _).2 ha)
  · intro h
    have key : ∀ u, Conn G A (t.g y) u → Conn G (img t A) y (t.f u) := by
      intro u hu
      induction hu with
      | refl hy => rw [t.fg]; exact Conn.refl hy
      | step _ hz ha ih =>
        refine Conn.step ih ?_ ((t.adj_iff _ _).2 ha)
        show A (t.g (t.f _)); rw [t.gf]; exact hz
    have := key _ h; rwa [t.fg] at this

theorem img_comp (t : GIso G) (A : Rgn α) (y : α) : Conn G (img t A) y = img t (Conn G A (t.g y)) :=
  funext fun z => propext (pnum_image t A y z)

/-- Every fact is invariant under a placement transform applied to both P and B. -/
theorem facts_image (t : GIso G) (P B : Rgn α) : ∀ f : Fm, f.eval G (img t P) (img t B) ↔ f.eval G P B := by
  intro f
  induction f with
  | ov => exact ⟨fun ⟨p, hp, hb⟩ => ⟨_, hp, hb⟩, fun ⟨p, hp, hb⟩ => ⟨t.f p, by simp only [img, t.gf]; exact hp, by simp only [img, t.gf]; exact hb⟩⟩
  | edge =>
    exact ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨_, _, hp, hq, (t.eadj_g p q).2 he⟩,
           fun ⟨p, q, hp, hq, he⟩ => ⟨t.f p, t.f q, by simp only [img, t.gf]; exact hp,
             by simp only [img, t.gf]; exact hq, (t.eadj_iff p q).2 he⟩⟩
  | touch =>
    exact ⟨fun ⟨p, q, hp, hq, he⟩ => ⟨_, _, hp, hq, (t.con_g p q).2 he⟩,
           fun ⟨p, q, hp, hq, he⟩ => ⟨t.f p, t.f q, by simp only [img, t.gf]; exact hp,
             by simp only [img, t.gf]; exact hq, (t.con_iff p q).2 he⟩⟩
  | inside =>
    constructor
    · intro h p hp; have := h (t.f p) (by simp only [img, t.gf]; exact hp); simp only [img, t.gf] at this; exact this
    · intro h p hp; exact h _ hp
  | contains =>
    constructor
    · rintro ⟨y, hy, hb, hin⟩
      refine ⟨t.g y, hy, hb, fun z hz => ?_⟩
      have := hin (t.f z) ((pnum_image t B y (t.f z)).2 (by rw [t.gf]; exact hz))
      simp only [img, t.gf] at this; exact this
    · rintro ⟨y, hy, hb, hin⟩
      refine ⟨t.f y, by simp only [img, t.gf]; exact hy, by simp only [img, t.gf]; exact hb, fun z hz => ?_⟩
      have := (pnum_image t B (t.f y) z).1 hz; rw [t.gf] at this; exact hin _ this
  | equal =>
    constructor
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨t.g y, hy, hb, fun z => ?_⟩
      have := hiff (t.f z); rw [pnum_image] at this; simp only [img, t.gf] at this; exact this
    · rintro ⟨y, hy, hb, hiff⟩
      refine ⟨t.f y, by simp only [img, t.gf]; exact hy, by simp only [img, t.gf]; exact hb, fun z => ?_⟩
      rw [pnum_image, t.gf]; exact hiff (t.g z)
  | overlaps =>
    have e1 : ∀ y, (∀ z, img t P z → Conn G (img t B) y z) ↔ (∀ z, P z → Conn G B (t.g y) z) := by
      intro y; constructor
      · intro h z hz
        have := (pnum_image t B y (t.f z)).1 (h (t.f z) (by simp only [img, t.gf]; exact hz))
        rwa [t.gf] at this
      · intro h z hz; exact (pnum_image t B y z).2 (h _ hz)
    have e2 : ∀ y, (∀ z, Conn G (img t B) y z → img t P z) ↔ (∀ z, Conn G B (t.g y) z → P z) := by
      intro y; constructor
      · intro h z hz
        have := h (t.f z) ((pnum_image t B y (t.f z)).2 (by rw [t.gf]; exact hz))
        simp only [img, t.gf] at this; exact this
      · intro h z hz; exact h _ ((pnum_image t B y z).1 hz)
    constructor
    · rintro ⟨y, hy, hb, h1, h2⟩
      exact ⟨t.g y, hy, hb, fun h => h1 ((e1 y).2 h), fun h => h2 ((e2 y).2 h)⟩
    · rintro ⟨y, hy, hb, h1, h2⟩
      have hy' : t.g (t.f y) = y := t.gf y
      refine ⟨t.f y, by simp only [img, t.gf]; exact hy, by simp only [img, t.gf]; exact hb, ?_, ?_⟩
      · intro h; apply h1; have := (e1 (t.f y)).1 h; rwa [hy'] at this
      · intro h; apply h2; have := (e2 (t.f y)).1 h; rwa [hy'] at this
  | neg f ih => exact not_congr ih
  | and f g ihf ihg => exact and_congr ihf ihg
  | or f g ihf ihg => exact or_congr ihf ihg

/-- `sel_image`: polygon selection commutes with placement. -/
theorem sel_image (t : GIso G) (f : Fm) (A B : Rgn α) (y : α) :
    Sel G f (img t A) (img t B) y ↔ img t (Sel G f A B) y := by
  show (img t A y ∧ Fm.eval G f (Conn G (img t A) y) (img t B)) ↔ (A (t.g y) ∧ Fm.eval G f (Conn G A (t.g y)) B)
  rw [img_comp]
  exact and_congr Iff.rfl (facts_image t _ B f)

/-- `esel_image`: edge selection commutes with placement. -/
theorem esel_image (t : GIso G) (cls : Prop → Prop → Prop) (A B : Rgn α) (p q : α) :
    ESel G cls (img t A) (img t B) p q ↔ ESel G cls A B (t.g p) (t.g q) := by
  unfold ESel img
  exact and_congr Iff.rfl (and_congr Iff.rfl (and_congr (t.adj_g p q).symm Iff.rfl))

def GIso.comp (s t : GIso G) : GIso G where
  f := fun x => s.f (t.f x)
  g := fun x => t.g (s.g x)
  fg := fun x => by simp only [t.fg, s.fg]
  gf := fun x => by simp only [s.gf, t.gf]
  adj_iff := fun x y => (s.adj_iff _ _).trans (t.adj_iff _ _)
  eadj_iff := fun x y => (s.eadj_iff _ _).trans (t.eadj_iff _ _)
  con_iff := fun x y => (s.con_iff _ _).trans (t.con_iff _ _)

theorem img_comp_iso (s t : GIso G) (A : Rgn α) (y : α) : img (s.comp t) A y ↔ img s (img t A) y := Iff.rfl

/-! ## 3. Induction over the cell DAG -/

/-- A hierarchical design with its evaluation plan.  For each cell d:
    - `flat d`: its flattened operand regions (A, B);
    - `res d`: the residual regions, i.e. local geometry plus the geometry of dirty (I1/I2)
      occurrences that were descended into;
    - `occ d`: the clean (I0) occurrences, each a placement transform and a cell.
    `parts d` is the residual followed by the placed occurrences.  `cover` and `sep` are the
    facts the C++ engine establishes: the parts make up the flat design, and they are pairwise
    separated (conditions c1-c3 in hier_topo.hpp). -/
structure Plan (G : Grid α) (D : Type) where
  flat : D → Rgn α × Rgn α
  res  : D → Rgn α × Rgn α
  occ  : D → List (GIso G × D)
  meas : D → Nat
  meas_lt : ∀ d o, o ∈ occ d → meas o.2 < meas d

def Plan.parts {D : Type} (M : Plan G D) (d : D) : List (Rgn α × Rgn α) :=
  M.res d :: (M.occ d).map (fun o => (img o.1 (M.flat o.2).1, img o.1 (M.flat o.2).2))

/-- `hier_correct`: the hierarchical result equals the flat selection, for every cell. -/
theorem hier_correct {D : Type} (M : Plan G D) (f : Fm)
    (cover : ∀ d x, ((M.flat d).1 x ↔ (UL (M.parts d)).1 x) ∧ ((M.flat d).2 x ↔ (UL (M.parts d)).2 x))
    (sep : ∀ d, (M.parts d).Pairwise (SepBoth G))
    (HS : D → Rgn α)
    (hrec : ∀ d x, HS d x ↔ (Sel G f (M.res d).1 (M.res d).2 x ∨ ∃ o, o ∈ M.occ d ∧ img o.1 (HS o.2) x)) :
    ∀ d x, HS d x ↔ Sel G f (M.flat d).1 (M.flat d).2 x := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ x, HS d x ↔ Sel G f (M.flat d).1 (M.flat d).2 x := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd x
      rw [hrec d x, sel_repr f (fun y => (cover d y).1) (fun y => (cover d y).2) x, sel_list f _ (sep d) x]
      simp only [Plan.parts, List.mem_cons, List.mem_map]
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

/-- The edge-selector version of `hier_correct`. -/
theorem hier_correct_edges {D : Type} (M : Plan G D) (cls : Prop → Prop → Prop)
    (cover : ∀ d x, ((M.flat d).1 x ↔ (UL (M.parts d)).1 x) ∧ ((M.flat d).2 x ↔ (UL (M.parts d)).2 x))
    (sep : ∀ d, (M.parts d).Pairwise (SepBoth G))
    (HE : D → α → α → Prop)
    (hrec : ∀ d p q, HE d p q ↔ (ESel G cls (M.res d).1 (M.res d).2 p q ∨
                                 ∃ o, o ∈ M.occ d ∧ HE o.2 (o.1.g p) (o.1.g q))) :
    ∀ d p q, HE d p q ↔ ESel G cls (M.flat d).1 (M.flat d).2 p q := by
  have main : ∀ n, ∀ d, M.meas d < n → ∀ p q, HE d p q ↔ ESel G cls (M.flat d).1 (M.flat d).2 p q := by
    intro n
    induction n with
    | zero => intro d h; exact absurd h (Nat.not_lt_zero _)
    | succ n ih =>
      intro d hd p q
      rw [hrec d p q, esel_repr cls (fun y => (cover d y).1) (fun y => (cover d y).2) p q,
          esel_list cls _ (sep d) p q]
      simp only [Plan.parts, List.mem_cons, List.mem_map]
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

/-! ## 4. The pixel grid, D4 x Z^2, and box-level PNUM -/

abbrev Px := Int × Int

def pixel : Grid Px where
  adj  := fun p q => (p.1 - q.1).natAbs + (p.2 - q.2).natAbs = 1
  eadj := fun p q => (p.1 - q.1).natAbs + (p.2 - q.2).natAbs ≤ 1
  con  := fun p q => (p.1 - q.1).natAbs ≤ 1 ∧ (p.2 - q.2).natAbs ≤ 1
  adj_symm  := fun _ _ h => by omega
  eadj_symm := fun _ _ h => by omega
  con_symm  := fun _ _ h => by omega
  adj_eadj  := fun _ _ h => by omega
  eadj_con  := fun _ _ h => by omega
  eadj_refl := fun _ => by omega

/-- Rotation by 90 degrees of unit squares: pixel [x,x+1]x[y,y+1] -> [-y-1,-y]x[x,x+1]. -/
def rotI : GIso pixel where
  f := fun p => (-p.2 - 1, p.1)
  g := fun p => (p.2, -p.1 - 1)
  fg := fun p => by ext <;> simp <;> omega
  gf := fun p => by ext <;> simp <;> omega
  adj_iff := fun p q => by simp only [pixel]; omega
  eadj_iff := fun p q => by simp only [pixel]; omega
  con_iff := fun p q => by simp only [pixel]; omega

/-- Mirror in the x axis: pixel (x, y) -> (x, -y-1). -/
def mirI : GIso pixel where
  f := fun p => (p.1, -p.2 - 1)
  g := fun p => (p.1, -p.2 - 1)
  fg := fun p => by ext <;> simp <;> omega
  gf := fun p => by ext <;> simp <;> omega
  adj_iff := fun p q => by simp only [pixel]; omega
  eadj_iff := fun p q => by simp only [pixel]; omega
  con_iff := fun p q => by simp only [pixel]; omega

/-- Translation by (a, b). -/
def trI (a b : Int) : GIso pixel where
  f := fun p => (p.1 + a, p.2 + b)
  g := fun p => (p.1 - a, p.2 - b)
  fg := fun p => by ext <;> simp
  gf := fun p => by ext <;> simp
  adj_iff := fun p q => by simp only [pixel]; omega
  eadj_iff := fun p q => by simp only [pixel]; omega
  con_iff := fun p q => by simp only [pixel]; omega

/-- Every D4 x Z^2 placement (rotation^r, optional mirror, translation) is a `GIso`, so all the
    lemmas above apply to every placement the engine keeps as a reference. -/
def d4z2 (r : Nat) (m : Bool) (a b : Int) : GIso pixel :=
  let rr : GIso pixel := match r % 4 with
    | 0 => trI 0 0 | 1 => rotI | 2 => rotI.comp rotI | _ => rotI.comp (rotI.comp rotI)
  (trI a b).comp (if m then rr.comp mirI else rr)

/-- An integer box [x1,x2) x [y1,y2) of pixels. -/
structure IBox where
  x1 : Int
  y1 : Int
  x2 : Int
  y2 : Int

def IBox.mem (b : IBox) (p : Px) : Prop := b.x1 ≤ p.1 ∧ p.1 < b.x2 ∧ b.y1 ≤ p.2 ∧ p.2 < b.y2

/-- A box is 4-connected (inside any region containing it). -/
theorem box_conn (b : IBox) (A : Rgn Px) (hA : ∀ p, b.mem p → A p) :
    ∀ p q, b.mem p → b.mem q → Conn pixel A p q := by
  -- walk in x, then in y
  have walk_x : ∀ n : Nat, ∀ p q : Px, b.mem p → b.mem q → p.2 = q.2 → (p.1 - q.1).natAbs = n →
      Conn pixel A p q := by
    intro n
    induction n with
    | zero => intro p q hp _ hy hd
              have : p = q := by ext <;> omega
              subst this; exact Conn.refl (hA _ hp)
    | succ n ih =>
      intro p q hp hq hy hd
      by_cases hlt : p.1 < q.1
      · have hp' : b.mem (p.1 + 1, p.2) := by simp only [IBox.mem] at *; omega
        exact Conn.trans (Conn.one (hA _ hp) (hA _ hp') (by simp only [pixel]; omega))
          (ih _ q hp' hq (by simp; omega) (by simp; omega))
      · have hp' : b.mem (p.1 - 1, p.2) := by simp only [IBox.mem] at *; omega
        exact Conn.trans (Conn.one (hA _ hp) (hA _ hp') (by simp only [pixel]; omega))
          (ih _ q hp' hq (by simp; omega) (by simp; omega))
  have walk_y : ∀ n : Nat, ∀ p q : Px, b.mem p → b.mem q → p.1 = q.1 → (p.2 - q.2).natAbs = n →
      Conn pixel A p q := by
    intro n
    induction n with
    | zero => intro p q hp _ hx hd
              have : p = q := by ext <;> omega
              subst this; exact Conn.refl (hA _ hp)
    | succ n ih =>
      intro p q hp hq hx hd
      by_cases hlt : p.2 < q.2
      · have hp' : b.mem (p.1, p.2 + 1) := by simp only [IBox.mem] at *; omega
        exact Conn.trans (Conn.one (hA _ hp) (hA _ hp') (by simp only [pixel]; omega))
          (ih _ q hp' hq (by simp; omega) (by simp; omega))
      · have hp' : b.mem (p.1, p.2 - 1) := by simp only [IBox.mem] at *; omega
        exact Conn.trans (Conn.one (hA _ hp) (hA _ hp') (by simp only [pixel]; omega))
          (ih _ q hp' hq (by simp; omega) (by simp; omega))
  intro p q hp hq
  have hm : b.mem (q.1, p.2) := by simp only [IBox.mem] at *; omega
  exact Conn.trans (walk_x _ p (q.1, p.2) hp hm rfl rfl) (walk_y _ (q.1, p.2) q hm hq rfl rfl)

/-- The closed-box contact test of `pnum_components` (C++): boxes a, b (nonempty) share a
    segment or more iff some pixel of a is equal or 4-adjacent to some pixel of b. -/
theorem box_eadj_iff (a b : IBox) (ha : a.x1 < a.x2 ∧ a.y1 < a.y2) (hb : b.x1 < b.x2 ∧ b.y1 < b.y2) :
    (∃ p q, a.mem p ∧ b.mem q ∧ pixel.eadj p q) ↔
    (let dx := min a.x2 b.x2 - max a.x1 b.x1; let dy := min a.y2 b.y2 - max a.y1 b.y1;
     0 ≤ dx ∧ 0 ≤ dy ∧ (0 < dx ∨ 0 < dy)) := by
  simp only [IBox.mem, pixel]
  constructor
  · rintro ⟨p, q, hp, hq, he⟩; omega
  · intro h
    -- witnesses: x at the start of the x-overlap, y at the start of the y-overlap, then step
    -- back by one pixel on the side where the overlap is degenerate
    by_cases hx : 0 < min a.x2 b.x2 - max a.x1 b.x1
    · by_cases hy : 0 < min a.y2 b.y2 - max a.y1 b.y1
      · exact ⟨(max a.x1 b.x1, max a.y1 b.y1), (max a.x1 b.x1, max a.y1 b.y1), by omega, by omega, by simp⟩
      · by_cases hab : a.y2 ≤ b.y2
        · exact ⟨(max a.x1 b.x1, a.y2 - 1), (max a.x1 b.x1, b.y1), by omega, by omega, by simp; omega⟩
        · exact ⟨(max a.x1 b.x1, a.y1), (max a.x1 b.x1, b.y2 - 1), by omega, by omega, by simp; omega⟩
    · by_cases hab : a.x2 ≤ b.x2
      · exact ⟨(a.x2 - 1, max a.y1 b.y1), (b.x1, max a.y1 b.y1), by omega, by omega, by simp; omega⟩
      · exact ⟨(a.x1, max a.y1 b.y1), (b.x2 - 1, max a.y1 b.y1), by omega, by omega, by simp; omega⟩

/-- Reachability in the box graph (union-find closure of "share a segment or more"). -/
inductive BoxReach (bs : List IBox) : IBox → IBox → Prop
  | refl {a} : a ∈ bs → BoxReach bs a a
  | step {a b c} : BoxReach bs a b → c ∈ bs → (∃ p q, b.mem p ∧ c.mem q ∧ pixel.eadj p q) → BoxReach bs a c

def boxesRgn (bs : List IBox) : Rgn Px := fun p => ∃ b, b ∈ bs ∧ b.mem p

/-- `boxes_pnum`: for a union of boxes, two pixels are in the same 4-component iff their boxes
    are connected in the box graph.  So the C++ union-find over boxes (`pnum_components`) gives
    the true polygons, whatever the decomposition. -/
theorem boxes_pnum (bs : List IBox) (p q : Px) :
    Conn pixel (boxesRgn bs) p q ↔ ∃ a b, BoxReach bs a b ∧ a.mem p ∧ b.mem q := by
  constructor
  · intro h
    induction h with
    | refl hp => obtain ⟨a, ha, hm⟩ := hp; exact ⟨a, a, BoxReach.refl ha, hm, hm⟩
    | step _ hz ha ih =>
      obtain ⟨a, b, hr, hap, hby⟩ := ih
      obtain ⟨c, hc, hcz⟩ := hz
      exact ⟨a, c, BoxReach.step hr hc ⟨_, _, hby, hcz, pixel.adj_eadj _ _ ha⟩, hap, hcz⟩
  · rintro ⟨a, b, hr, hap, hbq⟩
    -- every box of the list lies in the region
    have inR : ∀ c, c ∈ bs → ∀ r, c.mem r → boxesRgn bs r := fun c hc r hr => ⟨c, hc, hr⟩
    induction hr generalizing q with
    | refl ha => exact box_conn _ _ (inR _ ha) p q hap hbq
    | @step b c hab hc hcon ih =>
      obtain ⟨u, v, hu, hv, he⟩ := hcon
      have hb_in : b ∈ bs := by
        -- the middle box is in the list (BoxReach only visits list boxes)
        cases hab with
        | refl hb => exact hb
        | step _ hb _ => exact hb
      have h1 : Conn pixel (boxesRgn bs) p u := ih u hu
      have h2 : Conn pixel (boxesRgn bs) v q := box_conn _ _ (inR _ hc) v q hv hbq
      -- u and v are equal or 4-adjacent
      by_cases huv : u = v
      · subst huv; exact Conn.trans h1 h2
      · have hadj : pixel.adj u v := by
          simp only [pixel] at he ⊢
          have : u.1 ≠ v.1 ∨ u.2 ≠ v.2 := by
            by_cases e1 : u.1 = v.1
            · exact Or.inr (fun e2 => huv (Prod.ext e1 e2))
            · exact Or.inl e1
          omega
        exact Conn.trans h1 (Conn.trans (Conn.one (inR _ hb_in u hu) (inR _ hc v hv) hadj) h2)

/-- Closed-box overlap test `covl` of hier_topo.cpp (boxes may be degenerate after clipping). -/
def covl (a b : IBox) : Prop := a.x1 ≤ b.x2 ∧ b.x1 ≤ a.x2 ∧ a.y1 ≤ b.y2 ∧ b.y1 ≤ a.y2
def isect (a b : IBox) : IBox := ⟨max a.x1 b.x1, max a.y1 b.y1, min a.x2 b.x2, min a.y2 b.y2⟩

/-- `clean_test_sound`: the engine's I0 test is sound.  The occurrence footprint `a` lies inside
    the window `w`, and the foreign box `f` is clipped to `w`.  If the clipped box misses the
    closed footprint, then no pixel of `f` is in contact (con, hence also eadj) with any pixel
    inside `a`.  So the test establishes the `Sep` conditions c1-c3 that `hier_correct` needs. -/
theorem clean_test_sound (a f w : IBox) (haw : w.x1 ≤ a.x1 ∧ a.x2 ≤ w.x2 ∧ w.y1 ≤ a.y1 ∧ a.y2 ≤ w.y2)
    (hmiss : ¬ covl (isect f w) a) : ∀ p q, a.mem p → f.mem q → ¬ pixel.con p q := by
  intro p q hp hq hc
  apply hmiss
  simp only [covl, isect, IBox.mem, pixel] at *
  omega

theorem clean_test_sound_eadj (a f w : IBox) (haw : w.x1 ≤ a.x1 ∧ a.x2 ≤ w.x2 ∧ w.y1 ≤ a.y1 ∧ a.y2 ≤ w.y2)
    (hmiss : ¬ covl (isect f w) a) : ∀ p q, a.mem p → f.mem q → ¬ pixel.eadj p q :=
  fun p q hp hq he => clean_test_sound a f w haw hmiss p q hp hq (pixel.eadj_con _ _ he)

end HierBoolean.PolyTopo
