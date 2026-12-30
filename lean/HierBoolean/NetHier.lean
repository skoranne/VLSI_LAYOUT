/-
  HierBoolean/NetHier.lean
  Machine-checked core of hierarchical connectivity (src/db/hier_connect.cpp): polygons and nets
  of a layer stack computed per cell, once, and read through placements.
  Plain Lean 4 core, no Mathlib, no `sorry`.

  A polygon is a class of same-layer contact; a net is a class of same-layer contact together
  with cut-over-routing overlap.  Both are classes of the equivalence closure `Conn` of a contact
  relation, so one method serves both; they differ only in the relation.

  1. `lift_iff` (references).  A cell does not look into its children: it sees one node per class
     of a child (map `c`) and the contacts `e` it finds itself.  The closure over those nodes is
     the closure over the flat nodes: two shapes are connected in the flat design exactly when
     their classes are connected among the references.  This is the step from one level to the
     next; by induction over the levels the root's classes are the flat nets.
  2. `conn_transport` (one evaluation per cell).  Under a bijection that carries the contact
     relation to itself (a placement of the cell), the classes are carried along: a cell's
     classes are computed once and are those of every one of its placements.
  3. `pair_key` (sibling pairs).  For a contact relation invariant under a group of transforms,
     the contacts between two placed things depend only on the relative transform g1⁻¹ g2: the
     engine caches them under (cell 1, cell 2, g1⁻¹ g2).  `touch_shift`, `overlap_shift` and
     `touch_swap`, `overlap_swap`: the two contact relations of the engine are invariant under
     translations and under the swap of the axes (with the mirror, the generators of the eight
     orientations).

  Not proved here: the counting formula classes = nodes - successful unions (a spanning forest),
  and the termination / bounds of the C++ data structures.
-/
namespace NetHier

/-- equivalence closure -/
inductive Conn {α : Type} (r : α → α → Prop) : α → α → Prop
  | base {a b : α} : r a b → Conn r a b
  | refl (a : α) : Conn r a a
  | symm {a b : α} : Conn r a b → Conn r b a
  | trans {a b c : α} : Conn r a b → Conn r b c → Conn r a c

theorem Conn.mono {α : Type} {r s : α → α → Prop} (h : ∀ a b, r a b → s a b) {a b : α}
    (p : Conn r a b) : Conn s a b := by
  induction p with
  | base hr => exact .base (h _ _ hr)
  | refl a => exact .refl a
  | symm _ ih => exact .symm ih
  | trans _ _ ih1 ih2 => exact .trans ih1 ih2

/-- flat nodes: connected below (same class of the child level) or a contact found at this level -/
def flatRel {α β : Type} (c : α → β) (e : α → α → Prop) : α → α → Prop :=
  fun a b => c a = c b ∨ e a b

/-- the same contacts seen through the classes of the level below (the references) -/
def liftRel {α β : Type} (c : α → β) (e : α → α → Prop) : β → β → Prop :=
  fun x y => ∃ a b, c a = x ∧ c b = y ∧ e a b

theorem lift_sound {α β : Type} (c : α → β) (e : α → α → Prop) {a b : α}
    (p : Conn (flatRel c e) a b) : Conn (liftRel c e) (c a) (c b) := by
  induction p with
  | base hr =>
    cases hr with
    | inl h => rw [h]; exact .refl _
    | inr h => exact .base ⟨_, _, rfl, rfl, h⟩
  | refl a => exact .refl _
  | symm _ ih => exact .symm ih
  | trans _ _ ih1 ih2 => exact .trans ih1 ih2

theorem lift_complete_aux {α β : Type} (c : α → β) (e : α → α → Prop) {x y : β}
    (p : Conn (liftRel c e) x y) :
    ((∃ a, c a = x) ↔ (∃ b, c b = y)) ∧
    ∀ a b, c a = x → c b = y → Conn (flatRel c e) a b := by
  induction p with
  | base hr =>
    obtain ⟨a', b', ha', hb', he⟩ := hr
    refine ⟨⟨fun _ => ⟨b', hb'⟩, fun _ => ⟨a', ha'⟩⟩, ?_⟩
    intro a b ha hb
    have h1 : Conn (flatRel c e) a a' := .base (Or.inl (ha.trans ha'.symm))
    have h2 : Conn (flatRel c e) a' b' := .base (Or.inr he)
    have h3 : Conn (flatRel c e) b' b := .base (Or.inl (hb'.trans hb.symm))
    exact .trans h1 (.trans h2 h3)
  | refl x =>
    exact ⟨Iff.rfl, fun a b ha hb => .base (Or.inl (ha.trans hb.symm))⟩
  | symm _ ih =>
    exact ⟨ih.1.symm, fun a b ha hb => .symm (ih.2 b a hb ha)⟩
  | trans _ _ ih1 ih2 =>
    refine ⟨ih1.1.trans ih2.1, ?_⟩
    intro a b ha hb
    obtain ⟨m, hm⟩ := ih1.1.mp ⟨a, ha⟩
    exact .trans (ih1.2 a m ha hm) (ih2.2 m b hm hb)

/-- References: connected in the flat design iff the classes are connected among the references. -/
theorem lift_iff {α β : Type} (c : α → β) (e : α → α → Prop) (a b : α) :
    Conn (flatRel c e) a b ↔ Conn (liftRel c e) (c a) (c b) :=
  ⟨lift_sound c e, fun p => (lift_complete_aux c e p).2 a b rfl rfl⟩

/-- One evaluation per cell: a bijection that carries the contacts carries the classes. -/
theorem conn_transport {α β : Type} (r : α → α → Prop) (s : β → β → Prop) (t : α → β) (u : β → α)
    (hu : ∀ a, u (t a) = a) (ht : ∀ b, t (u b) = b) (h : ∀ a b, r a b ↔ s (t a) (t b)) (a b : α) :
    Conn r a b ↔ Conn s (t a) (t b) := by
  constructor
  · intro p
    induction p with
    | base hr => exact .base ((h _ _).mp hr)
    | refl a => exact .refl _
    | symm _ ih => exact .symm ih
    | trans _ _ ih1 ih2 => exact .trans ih1 ih2
  · intro p
    have back : ∀ x y, Conn s x y → Conn r (u x) (u y) := by
      intro x y q
      induction q with
      | base hs =>
        refine .base ((h _ _).mpr ?_)
        rw [ht, ht]; exact hs
      | refl x => exact .refl _
      | symm _ ih => exact .symm ih
      | trans _ _ ih1 ih2 => exact .trans ih1 ih2
    have q := back _ _ p
    rw [hu, hu] at q
    exact q

/-- Sibling pairs: for an invariant relation only the relative transform matters. -/
theorem pair_key {G α : Type} (act : G → α → α) (mul : G → G → G) (inv : G → G)
    (act_mul : ∀ g h a, act (mul g h) a = act g (act h a))
    (act_inv : ∀ g a, act (inv g) (act g a) = a)
    (rel : α → α → Prop) (hinv : ∀ g a b, rel (act g a) (act g b) ↔ rel a b)
    (g1 g2 : G) (a b : α) :
    rel (act g1 a) (act g2 b) ↔ rel a (act (mul (inv g1) g2) b) := by
  have h := hinv (inv g1) (act g1 a) (act g2 b)
  rw [act_inv] at h
  rw [act_mul]
  exact h.symm

/-- half-open box [x1, x2) x [y1, y2) -/
structure Box where
  x1 : Int
  y1 : Int
  x2 : Int
  y2 : Int

def Box.shift (dx dy : Int) (b : Box) : Box := ⟨b.x1 + dx, b.y1 + dy, b.x2 + dx, b.y2 + dy⟩
/-- the swap of the axes -/
def Box.swap (b : Box) : Box := ⟨b.y1, b.x1, b.y2, b.x2⟩
/-- same-layer contact with corners: the closed boxes meet -/
def touch (a b : Box) : Prop := a.x1 ≤ b.x2 ∧ b.x1 ≤ a.x2 ∧ a.y1 ≤ b.y2 ∧ b.y1 ≤ a.y2
/-- cut over routing: positive area in common -/
def overlap (a b : Box) : Prop := a.x1 < b.x2 ∧ b.x1 < a.x2 ∧ a.y1 < b.y2 ∧ b.y1 < a.y2

theorem touch_shift (dx dy : Int) (a b : Box) : touch (a.shift dx dy) (b.shift dx dy) ↔ touch a b := by
  simp only [touch, Box.shift]; omega
theorem overlap_shift (dx dy : Int) (a b : Box) : overlap (a.shift dx dy) (b.shift dx dy) ↔ overlap a b := by
  simp only [overlap, Box.shift]; omega
theorem touch_swap (a b : Box) : touch a.swap b.swap ↔ touch a b := by
  simp only [touch, Box.swap]; omega
theorem overlap_swap (a b : Box) : overlap a.swap b.swap ↔ overlap a b := by
  simp only [overlap, Box.swap]; omega

end NetHier
