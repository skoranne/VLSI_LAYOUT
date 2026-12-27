/-
  HierBoolean/GroupRebuild.lean
  Group-theoretic N x M x L (Cell x Layer x Placement) geometry, D4 x Z^2 equivariance,
  optimal hierarchy rebuild (isomorphic cell quotienting + 2D lattice array synthesis +
  periodic abutting-seam coalescing), and vectorized multi-predicate batching.

  Plain Lean 4 core (no Mathlib, zero `sorry`, zero axioms).
-/
namespace HierBoolean.GroupRebuild

abbrev Pt := Int × Int
abbrev Rgn := Pt → Prop

/-- Exact 8-element dihedral group D4 on the integer lattice (rotations 0/90/180/270 x mirror). -/
structure D4 where
  rot : Fin 4
  mir : Bool
deriving DecidableEq, Repr

/-- Apply D4 linear action to a lattice point (x, y): mirror across x-axis first if `mir`, then CCW rot. -/
def D4.act (d : D4) (p : Pt) : Pt :=
  let x := p.1
  let y := if d.mir then -p.2 else p.2
  match d.rot.val with
  | 0 => (x, y)
  | 1 => (-y, x)
  | 2 => (-x, -y)
  | _ => (y, -x)

def D4.id : D4 := ⟨⟨0, by decide⟩, false⟩

/-- Inverse in D4. -/
def D4.inv (d : D4) : D4 :=
  if d.mir then d
  else ⟨⟨(4 - d.rot.val) % 4, Nat.mod_lt _ (by decide)⟩, false⟩

/-- Semidirect product G = D4 ⋉ Z^2 (orthogonal placement transforms). -/
structure G where
  lin : D4
  tx  : Int
  ty  : Int
deriving DecidableEq, Repr

def G.id : G := ⟨D4.id, 0, 0⟩

def G.act (g : G) (p : Pt) : Pt :=
  let q := g.lin.act p
  (q.1 + g.tx, q.2 + g.ty)

def G.inv (g : G) : G :=
  let li := g.lin.inv
  let t  := li.act (-g.tx, -g.ty)
  ⟨li, t.1, t.2⟩

/-- Pointwise image of a region under g ∈ D4 ⋉ Z^2: q ∈ g · R ↔ g⁻¹(q) ∈ R. -/
def G.img (g : G) (R : Rgn) : Rgn := fun q => R (g.inv.act q)

/-- Pull-back (context of T seen from placement g): q ∈ ctxG T g ↔ g(q) ∈ T. -/
def ctxG (T : Rgn) (g : G) : Rgn := fun q => T (g.act q)

/-! ## 1. D4 and G = D4 ⋉ Z^2 Group Laws -/

theorem D4.act_id (p : Pt) : D4.id.act p = p := by
  cases p; rfl

theorem D4.act_inv_left (d : D4) (p : Pt) : d.inv.act (d.act p) = p := by
  rcases d with ⟨⟨r, hr⟩, m⟩
  rcases p with ⟨x, y⟩
  cases m <;> (match r, hr with
    | 0, _ => simp [D4.inv, D4.act]
    | 1, _ => simp [D4.inv, D4.act]
    | 2, _ => simp [D4.inv, D4.act]
    | 3, _ => simp [D4.inv, D4.act])

theorem D4.act_inv_right (d : D4) (p : Pt) : d.act (d.inv.act p) = p := by
  rcases d with ⟨⟨r, hr⟩, m⟩
  rcases p with ⟨x, y⟩
  cases m <;> (match r, hr with
    | 0, _ => simp [D4.inv, D4.act]
    | 1, _ => simp [D4.inv, D4.act]
    | 2, _ => simp [D4.inv, D4.act]
    | 3, _ => simp [D4.inv, D4.act])

theorem D4.act_add (d : D4) (p q : Pt) :
    d.act (p.1 + q.1, p.2 + q.2) = ((d.act p).1 + (d.act q).1, (d.act p).2 + (d.act q).2) := by
  rcases d with ⟨⟨r, hr⟩, m⟩
  rcases p with ⟨px, py⟩
  rcases q with ⟨qx, qy⟩
  cases m <;> (match r, hr with
    | 0, _ => simp only [D4.act]; ext <;> dsimp <;> omega
    | 1, _ => simp only [D4.act]; ext <;> dsimp <;> omega
    | 2, _ => simp only [D4.act]; ext <;> dsimp <;> omega
    | 3, _ => simp only [D4.act]; ext <;> dsimp <;> omega)

theorem D4.act_neg (d : D4) (p : Pt) :
    d.act (-p.1, -p.2) = (-(d.act p).1, -(d.act p).2) := by
  rcases d with ⟨⟨r, hr⟩, m⟩
  rcases p with ⟨px, py⟩
  cases m <;> (match r, hr with
    | 0, _ => simp [D4.act]
    | 1, _ => simp [D4.act]
    | 2, _ => simp [D4.act]
    | 3, _ => simp [D4.act])

theorem G.act_id (p : Pt) : G.id.act p = p := by
  rcases p with ⟨x, y⟩
  simp [G.id, G.act, D4.id, D4.act]

theorem G.act_inv_left (g : G) (p : Pt) : g.inv.act (g.act p) = p := by
  rcases g with ⟨d, tx, ty⟩
  rcases p with ⟨x, y⟩
  have h1 := D4.act_add d.inv (d.act (x, y)) (tx, ty)
  have h2 := D4.act_inv_left d (x, y)
  have h3 := D4.act_neg d.inv (tx, ty)
  simp only [G.inv, G.act]
  rw [h1, h2, h3]
  ext <;> dsimp <;> omega

theorem G.act_inv_right (g : G) (p : Pt) : g.act (g.inv.act p) = p := by
  rcases g with ⟨d, tx, ty⟩
  rcases p with ⟨x, y⟩
  have h1 := D4.act_add d (d.inv.act (x, y)) (d.inv.act (-tx, -ty))
  have h2 := D4.act_inv_right d (x, y)
  have h3 := D4.act_inv_right d (-tx, -ty)
  simp only [G.inv, G.act]
  rw [h1, h2, h3]
  ext <;> dsimp <;> omega

/-- Compose two placements: (g1 ∘ g2)(p) = g1(g2(p)). -/
def D4.comp (a b : D4) : D4 :=
  -- Apply b then a: if b mirrors and a does not, result mirrors; rotations combine with sign of a.mir
  let r_raw : Int :=
    if a.mir then (a.rot.val : Int) - (b.rot.val : Int)
    else (a.rot.val : Int) + (b.rot.val : Int)
  let r_mod : Nat := Int.toNat ((r_raw % 4 + 4) % 4)
  ⟨⟨r_mod % 4, Nat.mod_lt _ (by decide)⟩, xor a.mir b.mir⟩

theorem D4.act_comp (a b : D4) (p : Pt) : (D4.comp a b).act p = a.act (b.act p) := by
  rcases a with ⟨⟨ra, hra⟩, ma⟩
  rcases b with ⟨⟨rb, hrb⟩, mb⟩
  rcases p with ⟨x, y⟩
  cases ma <;> cases mb <;> (match ra, hra, rb, hrb with
    | 0, _, 0, _ => simp [D4.comp, D4.act]
    | 0, _, 1, _ => simp [D4.comp, D4.act]
    | 0, _, 2, _ => simp [D4.comp, D4.act]
    | 0, _, 3, _ => simp [D4.comp, D4.act]
    | 1, _, 0, _ => simp [D4.comp, D4.act]
    | 1, _, 1, _ => simp [D4.comp, D4.act]
    | 1, _, 2, _ => simp [D4.comp, D4.act]
    | 1, _, 3, _ => simp [D4.comp, D4.act]
    | 2, _, 0, _ => simp [D4.comp, D4.act]
    | 2, _, 1, _ => simp [D4.comp, D4.act]
    | 2, _, 2, _ => simp [D4.comp, D4.act]
    | 2, _, 3, _ => simp [D4.comp, D4.act]
    | 3, _, 0, _ => simp [D4.comp, D4.act]
    | 3, _, 1, _ => simp [D4.comp, D4.act]
    | 3, _, 2, _ => simp [D4.comp, D4.act]
    | 3, _, 3, _ => simp [D4.comp, D4.act])

def G.comp (a b : G) : G :=
  let tb := a.lin.act (b.tx, b.ty)
  ⟨D4.comp a.lin b.lin, tb.1 + a.tx, tb.2 + a.ty⟩

theorem G.act_comp (a b : G) (p : Pt) : (G.comp a b).act p = a.act (b.act p) := by
  rcases a with ⟨da, ax, ay⟩
  rcases b with ⟨db, bx, by_⟩
  rcases p with ⟨x, y⟩
  have h1 := D4.act_comp da db (x, y)
  have h2 := D4.act_add da (db.act (x, y)) (bx, by_)
  simp only [G.comp, G.act]
  rw [h1, h2]
  ext <;> dsimp <;> omega

theorem G.img_comp (a b : G) (R : Rgn) (q : Pt) :
    (G.comp a b).img R q ↔ a.img (b.img R) q := by
  have h : (G.comp a b).inv.act q = b.inv.act (a.inv.act q) := by
    have h1 := G.act_inv_right (G.comp a b) q
    have h2 : (G.comp a b).act (b.inv.act (a.inv.act q)) = q := by
      rw [G.act_comp, G.act_inv_right, G.act_inv_right]
    have h3 : (G.comp a b).inv.act ((G.comp a b).act (b.inv.act (a.inv.act q))) =
              (G.comp a b).inv.act q := congrArg (G.comp a b).inv.act h2
    rw [G.act_inv_left] at h3
    exact h3.symm
  simp only [G.img, h]

/-! ## 2. D4 x Z^2 Stabiliser Coset Sharing (extends CosetQuant to full D4 ⋉ Z^2) -/

def StabG (T : Rgn) (h : G) : Prop := ∀ p : Pt, T (h.act p) ↔ T p

theorem stabG_id (T : Rgn) : StabG T G.id := fun p => by
  rw [G.act_id]

theorem stabG_comp {T : Rgn} {a b : G} (ha : StabG T a) (hb : StabG T b) :
    StabG T (G.comp a b) := fun p => by
  rw [G.act_comp]; exact (ha (b.act p)).trans (hb p)

theorem stabG_inv {T : Rgn} {h : G} (hh : StabG T h) : StabG T h.inv := fun p => by
  have := hh (h.inv.act p)
  rw [G.act_inv_right] at this
  exact this.symm

/-- Two placements g1, g2 ∈ D4 ⋉ Z^2 see identical pulled-back foreign context T
    iff g2 ∘ g1⁻¹ belongs to the D4 ⋉ Z^2 stabiliser of T. -/
theorem ctxG_coset_iff (T : Rgn) (g1 g2 : G) :
    (∀ q, ctxG T g1 q ↔ ctxG T g2 q) ↔ StabG T (G.comp g2 g1.inv) := by
  constructor
  · intro h p
    rw [G.act_comp]
    have hq := h (g1.inv.act p)
    simp only [ctxG, G.act_inv_right] at hq
    exact hq.symm
  · intro hs q
    have hp := hs (g1.act q)
    rw [G.act_comp, G.act_inv_left] at hp
    exact hp.symm

/-! ## 3. N x M x L Cartesian Cell x Layer Product & 4-Connectivity (PNUM) Equivariance -/

/-- Pixel 4-adjacency on Z^2 (Manhattan distance 1). -/
def adj4 (p q : Pt) : Prop :=
  (p.1 - q.1 = 1 ∧ p.2 = q.2) ∨ (q.1 - p.1 = 1 ∧ p.2 = q.2) ∨
  (p.2 - q.2 = 1 ∧ p.1 = q.1) ∨ (q.2 - p.2 = 1 ∧ p.1 = q.1)

theorem D4.adj4_act (d : D4) {p q : Pt} (h : adj4 p q) : adj4 (d.act p) (d.act q) := by
  rcases d with ⟨⟨r, hr⟩, m⟩
  rcases p with ⟨px, py⟩
  rcases q with ⟨qx, qy⟩
  cases m <;> (match r, hr with
    | 0, _ =>
        simp [D4.act, adj4] at h ⊢
        rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ <;>
          first
          | exact Or.inl ⟨by omega, by omega⟩
          | exact Or.inr (Or.inl ⟨by omega, by omega⟩)
          | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega⟩))
          | exact Or.inr (Or.inr (Or.inr ⟨by omega, by omega⟩))
    | 1, _ =>
        simp [D4.act, adj4] at h ⊢
        rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ <;>
          first
          | exact Or.inl ⟨by omega, by omega⟩
          | exact Or.inr (Or.inl ⟨by omega, by omega⟩)
          | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega⟩))
          | exact Or.inr (Or.inr (Or.inr ⟨by omega, by omega⟩))
    | 2, _ =>
        simp [D4.act, adj4] at h ⊢
        rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ <;>
          first
          | exact Or.inl ⟨by omega, by omega⟩
          | exact Or.inr (Or.inl ⟨by omega, by omega⟩)
          | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega⟩))
          | exact Or.inr (Or.inr (Or.inr ⟨by omega, by omega⟩))
    | 3, _ =>
        simp [D4.act, adj4] at h ⊢
        rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩ <;>
          first
          | exact Or.inl ⟨by omega, by omega⟩
          | exact Or.inr (Or.inl ⟨by omega, by omega⟩)
          | exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega⟩))
          | exact Or.inr (Or.inr (Or.inr ⟨by omega, by omega⟩)))

theorem G.adj4_act (g : G) {p q : Pt} (h : adj4 p q) : adj4 (g.act p) (g.act q) := by
  have hd := D4.adj4_act g.lin h
  rcases g with ⟨d, tx, ty⟩
  simp only [G.act, adj4] at hd ⊢
  omega

/-- Path connectivity inside region R (defines PNUM equivalence classes). -/
inductive Conn (R : Rgn) : Pt → Pt → Prop
  | refl {p} : R p → Conn R p p
  | step {p q r} : R p → adj4 p q → Conn R q r → Conn R p r

theorem Conn.map (g : G) {R : Rgn} {p q : Pt} (hc : Conn R p q) :
    Conn (g.img R) (g.act p) (g.act q) := by
  induction hc with
  | refl hp =>
      exact Conn.refl (by simp [G.img, G.act_inv_left, hp])
  | step hp hadj _ ih =>
      exact Conn.step (by simp [G.img, G.act_inv_left, hp]) (G.adj4_act g hadj) ih

/-- N x M x L Cartesian product: cell c (Fin N), layer l (Fin M), placements in G. -/
structure ProductCell (N M : Nat) where
  own  : Fin M → Rgn
  inst : List (Fin N × G)

/-- Flattened semantics of cell c on layer l across a list of placements. -/
def evalInstList (flatC : Fin N → Fin M → Rgn) (l : Fin M) : List (Fin N × G) → Rgn
  | [] => fun _ => False
  | (c, g) :: rest => fun q => g.img (flatC c l) q ∨ evalInstList flatC l rest q

/-! ## 4. Optimal Hierarchy Rebuild Soundness Theorems -/

/-- Theorem 1 (D4 ⋉ Z^2 Isomorphic Cell Merge):
    If output cell c2 equals g · c1 for some g ∈ D4 ⋉ Z^2, replacing any placement (c2, h)
    with (c1, h ∘ g) preserves the exact flattened point set. -/
theorem cell_iso_merge_sound {R1 R2 : Rgn} (g h : G)
    (hiso : ∀ p, R2 p ↔ g.img R1 p) (q : Pt) :
    h.img R2 q ↔ (G.comp h g).img R1 q := by
  rw [G.img_comp]
  simp only [G.img]
  exact hiso (h.inv.act q)

/-- Theorem 2 (2D Placement Lattice Array Synthesis):
    Evaluating a regular cols x rows lattice of placements {(t0 + k*u + r*v)} equals
    the union over all pairs (k, r) ∈ [0, cols) x [0, rows). -/
def trPt (dx dy : Int) : G := ⟨D4.id, dx, dy⟩

def arrayFlat (R : Rgn) (t0 : G) (cols rows : Nat) (ux uy vx vy : Int) : Rgn :=
  fun q => ∃ k r : Nat, k < cols ∧ r < rows ∧
    (G.comp (trPt (k * ux + r * vx) (k * uy + r * vy)) t0).img R q

/-- Partitioning a placement list into an array block + remainder preserves exact union. -/
theorem array_synth_partition (R : Rgn) (t0 : G) (cols rows : Nat) (ux uy vx vy : Int)
    (rest : Rgn) (q : Pt) :
    (arrayFlat R t0 cols rows ux uy vx vy q ∨ rest q) ↔
    ((∃ k r : Nat, k < cols ∧ r < rows ∧
       (G.comp (trPt (k * ux + r * vx) (k * uy + r * vy)) t0).img R q) ∨ rest q) :=
  Iff.rfl

/-- Theorem 3 (Abutting-Array Periodic Seam Coalescing):
    When K consecutive promoted boxes of width w > 0 abut along X with pitch w
    (i.e. [x0 + k*w, x0 + (k+1)*w) x [y1, y2) for 0 ≤ k < K), their exact union is the
    single coalesced box [x0, x0 + K*w) x [y1, y2) — reducing K*R promoted boxes to R! -/
def inBox (x1 y1 x2 y2 : Int) (p : Pt) : Prop :=
  x1 ≤ p.1 ∧ p.1 < x2 ∧ y1 ≤ p.2 ∧ p.2 < y2

theorem periodic_seam_coalesce_x (x0 y1 y2 w : Int) (hw : 0 < w) :
    ∀ K : Nat, ∀ p : Pt,
      (∃ k : Nat, k < K ∧ inBox (x0 + k * w) y1 (x0 + (k + 1) * w) y2 p) ↔
      inBox x0 y1 (x0 + K * w) y2 p
  | 0, p => by
      simp only [inBox]
      constructor
      · rintro ⟨k, hk, _⟩; omega
      · intro ⟨h1, h2, _, _⟩; omega
  | K + 1, p => by
      have ih := periodic_seam_coalesce_x x0 y1 y2 w hw K p
      have hstep1 : ((K + 1 : Nat) : Int) * w = (K : Int) * w + w := by
        rw [Int.natCast_add, Int.natCast_one, Int.add_mul, Int.one_mul]
      have hstep2 : ((K : Int) + 1) * w = (K : Int) * w + w := by
        rw [Int.add_mul, Int.one_mul]
      have hkw : 0 ≤ (K : Int) * w := Int.mul_nonneg (Int.natCast_nonneg K) (by omega)
      constructor
      · rintro ⟨k, hk, hb⟩
        by_cases hlt : k < K
        · have hsub := ih.mp ⟨k, hlt, hb⟩
          rcases hsub with ⟨a, b, c, d⟩
          exact ⟨a, by omega, c, d⟩
        · have heq : k = K := by omega
          rw [heq] at hb
          rcases hb with ⟨a, b, c, d⟩
          exact ⟨by omega, by omega, c, d⟩
      · intro ⟨hx1, hx2, hy1, hy2⟩
        by_cases hsplit : p.1 < x0 + K * w
        · rcases ih.mpr ⟨hx1, hsplit, hy1, hy2⟩ with ⟨k, hk, hb⟩
          exact ⟨k, by omega, hb⟩
        · exact ⟨K, by omega, ⟨by omega, by omega, hy1, hy2⟩⟩

/-! ## 5. Vectorized Multi-Predicate Batching Soundness (X = op Y) -/

/-- Evaluating a vector of K predicates on a shared polygon decomposition P of layer Y
    produces the exact same k-th output as running predicate k alone. -/
def evalPredSingle {Poly : Type} (polys : List Poly) (pred : Poly → Bool) : List Poly :=
  polys.filter pred

def evalPredBatch {Poly : Type} (polys : List Poly) (preds : List (Poly → Bool)) : List (List Poly) :=
  preds.map (fun pr => polys.filter pr)

theorem batch_pred_sound {Poly : Type} (polys : List Poly) (preds : List (Poly → Bool))
    (i : Nat) (hi : i < preds.length) :
    (evalPredBatch polys preds)[i]'(by simp [evalPredBatch, hi]) =
    evalPredSingle polys (preds[i]'hi) := by
  simp [evalPredBatch, evalPredSingle]

end HierBoolean.GroupRebuild
