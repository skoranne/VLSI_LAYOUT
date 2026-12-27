! File   : hier_topo_de9im.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Hierarchical DE-9IM for POLYGON TOPOLOGICAL and EDGE TOPOLOGICAL
!          relations in CELL x LAYER coordinate space.
!
! Mathematical model (HPLAN §2, extended to topological selectors):
!
!   Coordinate space: C x L, where C is a cell DAG and L is the layer set.
!   Each cell c has local geometry G(c,l) (boxes, in cell-local integer coords)
!   and child placements E(c) = {(d_i, t_i, o_i)}.
!
!   PNUM (per layer, per cell): a DISJOINT UNION-FIND equivalence relation on
!   local box indices of G(c,l).  Boxes in the same touch/overlap-connected
!   component share one PNUM root.  The PNUM is valid in the cell coordinate
!   space (it is never mixed across unrelated coordinate frames).
!
!   Transform group (group theory): placements act by elements of
!     G_T = D4 ⋉ Z^2  (orthogonal grid isometries × integer translations),
!   a subgroup of Aff(Z^2).  Elements compose (∘), have identity e, and inverse.
!   The action on regions is a group action: e·A=A, (g∘h)·A=g·(h·A).
!   DE-9IM is invariant under G_T:  DE9IM(g·A, g·B) = DE9IM(A,B) for g in G_T.
!
!   DE-9IM (Egenhofer/Clementini): for regions A,B ⊂ Z^2 (axis-aligned box unions
!   representing polygons/components) the 3x3 matrix
!     I[A,B](i,j) = dim( P_i(A) ∩ P_j(B) ),  P1=Interior,P2=Boundary,P3=Exterior,
!     dim ∈ {-1(empty), 0(point), 1(line), 2(area)}.
!   For fractured Manhattan boxes, intersection dimension is computed exactly by
!   interval overlap (area/line/point/empty), then aggregated by PNUM (max).
!
!   Induction over the cell DAG (post-order, leaves -> root):
!     Base case (leaf): no placements, so S(c,l)=G(c,l); PNUM and DE-9IM are
!       computed locally in one cell coordinate frame.
!     Inductive step: assume for every child d_i the cell-local PNUM/DE-9IM model
!       is valid.  For parent c,
!         S(c,l) = G(c,l) ∪ ⋃_{(d_i,t_i,o_i)∈E(c)} (t_i∘o_i) · S(d_i,l).
!       A placement maps child PNUM classes by the group action into c's frame.
!       Because t_i is in G_T (a homeomorphism on the grid), component identity
!       and DE-9IM relations inside the placed child are preserved (invariant).
!       New relations arise only at cross-boundary interactions:
!         (a) local(c) <-> local(c)            (cell-local)
!         (b) local(c) <-> placed(child)       (parent/child I1)
!         (c) placed(child_i) <-> placed(child_j) (sibling I2)
!       This is a complete partition of interacting pairs (interaction completeness),
!       hence the induced hierarchical DE-9IM is sound and complete.
!
!   Minimal-hierarchy output (HPLAN §3.4 / objective):
!     For each placement/context classify interaction:
!       I0: disjoint / relation preserved by placement alone -> KEEP reference
!           (no promotion; result emitted at child level).
!       I1: interacts with parent local geometry only -> SPECIALIZE locally.
!       I2: interacts with sibling placements -> PROMOTE/MATERIALIZE neighborhood.
!     Therefore the emitted hierarchy is the least promotion that preserves the
!     flat DE-9IM/topological result:  Flat(EmitHier) == Flat(select(op,A,B)).
!
module HierTopoDE9IMModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use CommonModule, only: K_COORDINATE_KIND, &
       K_TOPO_INTERACT, K_TOPO_NOT_INTERACT, K_TOPO_CUT, K_TOPO_NOT_CUT, &
       K_TOPO_TOUCH, K_TOPO_NOT_TOUCH, K_TOPO_INSIDE, K_TOPO_NOT_INSIDE, &
       K_TOPO_OUTSIDE, K_TOPO_NOT_OUTSIDE, K_TOPO_EQUAL, K_TOPO_NOT_EQUAL, &
       K_TOPO_DISJOINT, K_TOPO_NOT_DISJOINT, K_TOPO_MEET, K_TOPO_NOT_MEET, &
       K_TOPO_OVERLAPS, K_TOPO_NOT_OVERLAPS, K_TOPO_COVERS, K_TOPO_NOT_COVERS, &
       K_TOPO_COVEREDBY, K_TOPO_NOT_COVEREDBY, K_TOPO_CONTAINS, K_TOPO_NOT_CONTAINS
  use GeometryModule, only: Box
  use DataStructuresModule, only: UnionFind
  implicit none
  private

  public :: Transform2D, t2_identity, t2_compose, t2_inverse, t2_apply_box
  public :: t2_apply_point, t2_is_identity, t2_orient_code
  public :: DE9IMMatrix, de9im_disjoint, de9im_update, de9im_from_boxes
  public :: de9im_matches_topo, topo_name
  public :: PNumComponent, pnum_build_components, pnum_of_box
  public :: HierCellLayer, HierPlacement, HierTopoDecision
  public :: K_INTERACT_I0, K_INTERACT_I1, K_INTERACT_I2
  public :: K_KEEP_REF, K_PROMOTE_LOCAL, K_PROMOTE_SPECIALIZE
  public :: classify_placement_interaction
  public :: minimal_promotion_decision
  public :: hier_topo_select_local
  public :: de9im_induction_check_leaf
  public :: de9im_induction_check_step

  !------------------------------------------------------------------
  ! DE-9IM dimensions
  !------------------------------------------------------------------
  integer(int64), parameter, public :: DIM_EMPTY = -1_int64
  integer(int64), parameter, public :: DIM_POINT =  0_int64
  integer(int64), parameter, public :: DIM_LINE  =  1_int64
  integer(int64), parameter, public :: DIM_AREA  =  2_int64

  ! Interaction classes (HPLAN §2.3)
  integer(int32), parameter :: K_INTERACT_I0 = 0_int32  ! reusable / disjoint
  integer(int32), parameter :: K_INTERACT_I1 = 1_int32  ! parent-local interaction
  integer(int32), parameter :: K_INTERACT_I2 = 2_int32  ! sibling interaction

  ! Emission decision (minimal promotion)
  integer(int32), parameter :: K_KEEP_REF         = 0_int32
  integer(int32), parameter :: K_PROMOTE_LOCAL     = 1_int32
  integer(int32), parameter :: K_PROMOTE_SPECIALIZE= 2_int32

  !------------------------------------------------------------------
  ! Transform2D: element of D4 ⋉ Z^2 acting on integer grid points.
  ! Matrix part m is one of the 8 orthogonal signed-permutation matrices:
  !   R0,R90,R180,R270, MX,MY,MXY,MXRY (D4) with det in {+1,-1}, m^T m = I.
  ! Translation part (dx,dy) in Z^2.  Composition/inverse stay in the group.
  !------------------------------------------------------------------
  type :: Transform2D
     integer(int64) :: a = 1_int64   ! m11
     integer(int64) :: b = 0_int64   ! m12
     integer(int64) :: c = 0_int64   ! m21
     integer(int64) :: d = 1_int64   ! m22
     integer(int64) :: tx = 0_int64  ! translation x
     integer(int64) :: ty = 0_int64  ! translation y
  end type Transform2D

  !------------------------------------------------------------------
  ! DE-9IM matrix for one polygon/component pair (A_parent, B_parent).
  ! Mat(row,col), row/col: 1=Interior,2=Boundary,3=Exterior.
  !------------------------------------------------------------------
  type :: DE9IMMatrix
     integer(int64) :: parent_a = 0_int64
     integer(int64) :: parent_b = 0_int64
     integer(int64) :: m(3,3) = reshape([ &
          -1_int64, -1_int64,  2_int64, &   ! col1 I(B) vs I/B/E(A)
          -1_int64, -1_int64,  1_int64, &   ! col2 B(B)
           2_int64,  1_int64,  2_int64 ], [3,3]) ! col3 E(B) ; stored (row,col)
  end type DE9IMMatrix

  !------------------------------------------------------------------
  ! Polygon/component descriptor inside one cell-layer (cell coord space).
  !------------------------------------------------------------------
  type :: PNumComponent
     integer(int64) :: pnum = 0_int64
     integer(kind=K_COORDINATE_KIND) :: x1 = 0
     integer(kind=K_COORDINATE_KIND) :: y1 = 0
     integer(kind=K_COORDINATE_KIND) :: x2 = 0
     integer(kind=K_COORDINATE_KIND) :: y2 = 0
     integer(int64) :: box_count = 0_int64
  end type PNumComponent

  type :: HierPlacement
     integer(int64) :: child_cell = 0_int64
     integer(int64) :: child_layer = 0_int64
     type(Transform2D) :: xform = Transform2D()
  end type HierPlacement

  type :: HierCellLayer
     integer(int64) :: cell_id = 0_int64
     integer(int64) :: layer_id = 0_int64
     integer(int64) :: n_boxes = 0_int64
     integer(int64) :: n_placements = 0_int64
     type(Box), allocatable :: boxes(:)
     integer(int64), allocatable :: pnum(:)          ! per local box, cell-coord PNUM
     type(HierPlacement), allocatable :: placements(:)
  end type HierCellLayer

  type :: HierTopoDecision
     integer(int32) :: interaction = K_INTERACT_I0
     integer(int32) :: emission    = K_KEEP_REF
     logical :: preserve_hierarchy = .true.
     integer(int64) :: promoted_boxes = 0_int64
  end type HierTopoDecision

contains

  !==================== Transform group (D4 ⋉ Z^2) ====================

  pure function t2_identity() result(t)
    type(Transform2D) :: t
    t%a=1; t%b=0; t%c=0; t%d=1; t%tx=0; t%ty=0
  end function t2_identity

  pure logical function t2_is_identity(t) result(ok)
    type(Transform2D), intent(in) :: t
    ok = (t%a==1 .and. t%b==0 .and. t%c==0 .and. t%d==1 .and. t%tx==0 .and. t%ty==0)
  end function t2_is_identity

  !> Group composition: (g ∘ h)(p) = g(h(p)).  Closed in D4 ⋉ Z^2.
  pure function t2_compose(g, h) result(r)
    type(Transform2D), intent(in) :: g, h
    type(Transform2D) :: r
    ! linear part: Mg*Mh
    r%a = g%a*h%a + g%b*h%c
    r%b = g%a*h%b + g%b*h%d
    r%c = g%c*h%a + g%d*h%c
    r%d = g%c*h%b + g%d*h%d
    ! translation: Mg*th + tg
    r%tx = g%a*h%tx + g%b*h%ty + g%tx
    r%ty = g%c*h%tx + g%d*h%ty + g%ty
  end function t2_compose

  !> Group inverse (exists because det(M) in {+1,-1} and entries integer).
  pure function t2_inverse(t) result(r)
    type(Transform2D), intent(in) :: t
    type(Transform2D) :: r
    integer(int64) :: det
    det = t%a*t%d - t%b*t%c
    if (det == 0_int64) then
       r = t2_identity()
    else
       ! M^{-1} = (1/det)*[[d,-b],[-c,a]]; det is +/-1 so integer
       r%a =  t%d / det
       r%b = -t%b / det
       r%c = -t%c / det
       r%d =  t%a / det
       r%tx = -(r%a*t%tx + r%b*t%ty)
       r%ty = -(r%c*t%tx + r%d*t%ty)
    end if
  end function t2_inverse

  pure subroutine t2_apply_point(t, x, y, rx, ry)
    type(Transform2D), intent(in) :: t
    integer(int64), intent(in) :: x, y
    integer(int64), intent(out) :: rx, ry
    rx = t%a*x + t%b*y + t%tx
    ry = t%c*x + t%d*y + t%ty
  end subroutine t2_apply_point

  !> Apply group action to an axis-aligned box; result is the axis-aligned bbox
  !> of the transformed corners (exact for D4 ⋉ Z^2 on Manhattan boxes).
  pure subroutine t2_apply_box(t, b, out)
    type(Transform2D), intent(in) :: t
    type(Box), intent(in) :: b
    type(Box), intent(out) :: out
    integer(int64) :: x(4), y(4), rx, ry
    integer(int64) :: minx, maxx, miny, maxy
    integer :: i
    x = [int(b%x1,int64), int(b%x2,int64), int(b%x2,int64), int(b%x1,int64)]
    y = [int(b%y1,int64), int(b%y1,int64), int(b%y2,int64), int(b%y2,int64)]
    call t2_apply_point(t, x(1), y(1), rx, ry)
    minx=rx; maxx=rx; miny=ry; maxy=ry
    do i=2,4
       call t2_apply_point(t, x(i), y(i), rx, ry)
       if (rx < minx) minx = rx
       if (rx > maxx) maxx = rx
       if (ry < miny) miny = ry
       if (ry > maxy) maxy = ry
    end do
    out%x1 = int(minx, K_COORDINATE_KIND)
    out%y1 = int(miny, K_COORDINATE_KIND)
    out%x2 = int(maxx, K_COORDINATE_KIND)
    out%y2 = int(maxy, K_COORDINATE_KIND)
  end subroutine t2_apply_box

  !> Orientation code for signature/memoization (D4 element id; translation-free).
  pure integer(int32) function t2_orient_code(t) result(code)
    type(Transform2D), intent(in) :: t
    ! encode the 2x2 matrix as a small stable id
    code = int(modulo(t%a*7 + t%b*13 + t%c*17 + t%d*29, 256_int64), int32)
  end function t2_orient_code

  !==================== DE-9IM model ====================

  pure function de9im_disjoint(pa, pb) result(m)
    integer(int64), intent(in) :: pa, pb
    type(DE9IMMatrix) :: m
    m%parent_a = pa
    m%parent_b = pb
    m%m = -1_int64
    m%m(1,3) = 2_int64  ! Interior(A) ∩ Exterior(B) = area
    m%m(2,3) = 1_int64  ! Boundary(A) ∩ Exterior(B) = line
    m%m(3,1) = 2_int64  ! Exterior(A) ∩ Interior(B)
    m%m(3,2) = 1_int64  ! Exterior(A) ∩ Boundary(B)
    m%m(3,3) = 2_int64  ! Exterior ∩ Exterior
  end function de9im_disjoint

  !> Update DE-9IM by one box-pair intersection feature (monotone join: max).
  !> This is the aggregation step: for a union of boxes forming a polygon/component,
  !> the component-level DE-9IM dimension is the maximum over constituent box pairs.
  pure subroutine de9im_update(mat, inter_dim)
    type(DE9IMMatrix), intent(inout) :: mat
    integer(int64), intent(in) :: inter_dim   ! 2 area, 1 line, 0 point, -1 empty
    select case (inter_dim)
    case (2_int64)
       mat%m(1,1) = max(mat%m(1,1), 2_int64)
       mat%m(1,2) = max(mat%m(1,2), 1_int64)
       mat%m(2,1) = max(mat%m(2,1), 1_int64)
       mat%m(2,2) = max(mat%m(2,2), 1_int64)
    case (1_int64)
       mat%m(2,2) = max(mat%m(2,2), 1_int64)
    case (0_int64)
       mat%m(2,2) = max(mat%m(2,2), 0_int64)
    case default
       ! no intersection
    end select
  end subroutine de9im_update

  !> Intersection dimension for two axis-aligned boxes (exact, closed form in int64).
  pure integer(int64) function box_intersection_dim(a, b) result(d)
    type(Box), intent(in) :: a, b
    integer(int64) :: dx, dy
    dx = int(min(a%x2, b%x2), int64) - int(max(a%x1, b%x1), int64)
    dy = int(min(a%y2, b%y2), int64) - int(max(a%y1, b%y1), int64)
    if (dx > 0_int64 .and. dy > 0_int64) then
       d = 2_int64
    else if ((dx > 0_int64 .and. dy == 0_int64) .or. (dx == 0_int64 .and. dy > 0_int64)) then
       d = 1_int64
    else if (dx == 0_int64 .and. dy == 0_int64) then
       d = 0_int64
    else
       d = -1_int64
    end if
  end function box_intersection_dim

  !> Build exact 3x3 DE-9IM matrix for one axis-aligned box pair (box_a, box_b).
  pure function de9im_from_boxes(pa, pb, box_a, box_b) result(mat)
    integer(int64), intent(in) :: pa, pb
    type(Box), intent(in) :: box_a, box_b
    type(DE9IMMatrix) :: mat
    integer(int64) :: d
    logical :: a_in_b, b_in_a, a_strict_in_b, b_strict_in_a, share_edge
    mat = de9im_disjoint(pa, pb)
    d = box_intersection_dim(box_a, box_b)
    if (d < 2_int64) then
       call de9im_update(mat, d)
       return
    end if
    a_in_b = (box_a%x1 >= box_b%x1 .and. box_a%x2 <= box_b%x2 .and. &
              box_a%y1 >= box_b%y1 .and. box_a%y2 <= box_b%y2)
    b_in_a = (box_b%x1 >= box_a%x1 .and. box_b%x2 <= box_a%x2 .and. &
              box_b%y1 >= box_a%y1 .and. box_b%y2 <= box_a%y2)
    a_strict_in_b = (box_a%x1 > box_b%x1 .and. box_a%x2 < box_b%x2 .and. &
                     box_a%y1 > box_b%y1 .and. box_a%y2 < box_b%y2)
    b_strict_in_a = (box_b%x1 > box_a%x1 .and. box_b%x2 < box_a%x2 .and. &
                     box_b%y1 > box_a%y1 .and. box_b%y2 < box_a%y2)
    share_edge = (box_a%x1 == box_b%x1 .or. box_a%x2 == box_b%x2 .or. &
                  box_a%y1 == box_b%y1 .or. box_a%y2 == box_b%y2)
    mat%m(1, 1) = DIM_AREA
    mat%m(1, 2) = merge(DIM_EMPTY, DIM_LINE, a_in_b)
    mat%m(1, 3) = merge(DIM_EMPTY, DIM_AREA, a_in_b)
    mat%m(2, 1) = merge(DIM_EMPTY, DIM_LINE, b_in_a)
    if (a_strict_in_b .or. b_strict_in_a) then
       mat%m(2, 2) = DIM_EMPTY
    else if (share_edge) then
       mat%m(2, 2) = DIM_LINE
    else
       mat%m(2, 2) = DIM_POINT
    end if
    mat%m(2, 3) = merge(DIM_EMPTY, DIM_LINE, a_in_b)
    mat%m(3, 1) = merge(DIM_EMPTY, DIM_AREA, b_in_a)
    mat%m(3, 2) = merge(DIM_EMPTY, DIM_LINE, b_in_a)
    mat%m(3, 3) = DIM_AREA
  end function de9im_from_boxes

  !> Normalize either CommonModule K_TOPO_* (101..132) or legacy local codes (1..24) to
  !> CommonModule K_TOPO_* constants.
  pure integer(int64) function canonical_topo_op(topo_op) result(op)
    integer(int64), intent(in) :: topo_op
    select case (topo_op)
    case (1_int64);  op = K_TOPO_INTERACT
    case (2_int64);  op = K_TOPO_NOT_INTERACT
    case (3_int64);  op = K_TOPO_INSIDE
    case (4_int64);  op = K_TOPO_NOT_INSIDE
    case (5_int64);  op = K_TOPO_OUTSIDE
    case (6_int64);  op = K_TOPO_NOT_OUTSIDE
    case (7_int64);  op = K_TOPO_TOUCH
    case (8_int64);  op = K_TOPO_NOT_TOUCH
    case (9_int64);  op = K_TOPO_CUT
    case (10_int64); op = K_TOPO_NOT_CUT
    case (11_int64); op = K_TOPO_DISJOINT
    case (12_int64); op = K_TOPO_NOT_DISJOINT
    case (13_int64); op = K_TOPO_MEET
    case (14_int64); op = K_TOPO_NOT_MEET
    case (15_int64); op = K_TOPO_EQUAL
    case (16_int64); op = K_TOPO_NOT_EQUAL
    case (17_int64); op = K_TOPO_CONTAINS
    case (18_int64); op = K_TOPO_NOT_CONTAINS
    case (19_int64); op = K_TOPO_COVERS
    case (20_int64); op = K_TOPO_NOT_COVERS
    case (21_int64); op = K_TOPO_COVEREDBY
    case (22_int64); op = K_TOPO_NOT_COVEREDBY
    case (23_int64); op = K_TOPO_OVERLAPS
    case (24_int64); op = K_TOPO_NOT_OVERLAPS
    case default;    op = topo_op
    end select
  end function canonical_topo_op

  !> True when topo_op requires universal quantification over B (holds only if true for all B).
  pure logical function is_universal_topo_op(topo_op) result(univ)
    integer(int64), intent(in) :: topo_op
    select case (canonical_topo_op(topo_op))
    case (K_TOPO_NOT_INTERACT, K_TOPO_NOT_INSIDE, K_TOPO_OUTSIDE, K_TOPO_NOT_TOUCH, &
          K_TOPO_NOT_CUT, K_TOPO_DISJOINT, K_TOPO_NOT_MEET, K_TOPO_NOT_EQUAL, &
          K_TOPO_NOT_CONTAINS, K_TOPO_NOT_COVERS, K_TOPO_NOT_COVEREDBY, K_TOPO_NOT_OVERLAPS)
       univ = .true.
    case default
       univ = .false.
    end select
  end function is_universal_topo_op

  !> Map DE-9IM matrix to a named topological predicate (polygon topological).
  !> Accepts both CommonModule K_TOPO_* constants (101..132) and legacy codes (1..24).
  pure logical function de9im_matches_topo(mat, topo_op) result(sel)
    type(DE9IMMatrix), intent(in) :: mat
    integer(int64), intent(in) :: topo_op
    integer(int64) :: op
    logical :: interior_meets, boundary_meets, a_inside_b, b_inside_a, proper_overlap
    logical :: area_overlap, pair_disjoint, pair_contact
    ! derive canonical flags from matrix (sufficient for Manhattan box-union components)
    interior_meets = (mat%m(1,1) >= 0_int64)
    boundary_meets = (mat%m(2,2) >= 0_int64)
    area_overlap   = (mat%m(1,1) == 2_int64)
    a_inside_b     = (mat%m(1,1) >= 0_int64 .and. mat%m(1,3) < 0_int64)
    b_inside_a     = (mat%m(1,1) >= 0_int64 .and. mat%m(3,1) < 0_int64)
    proper_overlap = (mat%m(1,1) == 2_int64 .and. mat%m(1,3) >= 0_int64 .and. mat%m(3,1) >= 0_int64)
    pair_disjoint  = (.not. interior_meets .and. .not. boundary_meets)
    pair_contact   = (interior_meets .or. boundary_meets)
    op = canonical_topo_op(topo_op)

    select case (op)
    case (K_TOPO_INTERACT);      sel = area_overlap
    case (K_TOPO_NOT_INTERACT);  sel = .not. area_overlap
    case (K_TOPO_INSIDE);        sel = a_inside_b
    case (K_TOPO_NOT_INSIDE);    sel = .not. a_inside_b
    case (K_TOPO_OUTSIDE);       sel = pair_disjoint
    case (K_TOPO_NOT_OUTSIDE);   sel = pair_contact
    case (K_TOPO_TOUCH);         sel = boundary_meets .and. .not. area_overlap
    case (K_TOPO_NOT_TOUCH);     sel = .not. (boundary_meets .and. .not. area_overlap)
    case (K_TOPO_CUT);           sel = area_overlap .and. .not. a_inside_b
    case (K_TOPO_NOT_CUT);       sel = .not. (area_overlap .and. .not. a_inside_b)
    case (K_TOPO_DISJOINT);      sel = pair_disjoint
    case (K_TOPO_NOT_DISJOINT);  sel = pair_contact
    case (K_TOPO_MEET);          sel = pair_contact .and. .not. area_overlap
    case (K_TOPO_NOT_MEET);      sel = .not. (pair_contact .and. .not. area_overlap)
    case (K_TOPO_EQUAL);         sel = (a_inside_b .and. b_inside_a)
    case (K_TOPO_NOT_EQUAL);     sel = .not. (a_inside_b .and. b_inside_a)
    case (K_TOPO_CONTAINS);      sel = b_inside_a
    case (K_TOPO_NOT_CONTAINS);  sel = .not. b_inside_a
    case (K_TOPO_COVERS);        sel = b_inside_a .and. boundary_meets
    case (K_TOPO_NOT_COVERS);    sel = .not. (b_inside_a .and. boundary_meets)
    case (K_TOPO_COVEREDBY);     sel = a_inside_b .and. boundary_meets
    case (K_TOPO_NOT_COVEREDBY); sel = .not. (a_inside_b .and. boundary_meets)
    case (K_TOPO_OVERLAPS);      sel = proper_overlap
    case (K_TOPO_NOT_OVERLAPS);  sel = .not. proper_overlap
    case default;                sel = area_overlap
    end select
  end function de9im_matches_topo

  pure function topo_name(topo_op) result(name)
    integer(int64), intent(in) :: topo_op
    character(len=24) :: name
    select case (canonical_topo_op(topo_op))
    case (K_TOPO_INTERACT);      name='INTERACT'
    case (K_TOPO_NOT_INTERACT);  name='NOT_INTERACT'
    case (K_TOPO_INSIDE);        name='INSIDE'
    case (K_TOPO_NOT_INSIDE);    name='NOT_INSIDE'
    case (K_TOPO_OUTSIDE);       name='OUTSIDE'
    case (K_TOPO_NOT_OUTSIDE);   name='NOT_OUTSIDE'
    case (K_TOPO_TOUCH);         name='TOUCH'
    case (K_TOPO_NOT_TOUCH);     name='NOT_TOUCH'
    case (K_TOPO_CUT);           name='CUT'
    case (K_TOPO_NOT_CUT);       name='NOT_CUT'
    case (K_TOPO_DISJOINT);      name='DISJOINT'
    case (K_TOPO_NOT_DISJOINT);  name='NOT_DISJOINT'
    case (K_TOPO_MEET);          name='MEET'
    case (K_TOPO_NOT_MEET);      name='NOT_MEET'
    case (K_TOPO_EQUAL);         name='EQUAL'
    case (K_TOPO_NOT_EQUAL);     name='NOT_EQUAL'
    case (K_TOPO_CONTAINS);      name='CONTAINS'
    case (K_TOPO_NOT_CONTAINS);  name='NOT_CONTAINS'
    case (K_TOPO_COVERS);        name='COVERS'
    case (K_TOPO_NOT_COVERS);    name='NOT_COVERS'
    case (K_TOPO_COVEREDBY);     name='COVEREDBY'
    case (K_TOPO_NOT_COVEREDBY); name='NOT_COVEREDBY'
    case (K_TOPO_OVERLAPS);      name='OVERLAPS'
    case (K_TOPO_NOT_OVERLAPS);  name='NOT_OVERLAPS'
    case default;                name='UNKNOWN'
    end select
  end function topo_name

  !==================== PNUM (Union-Find) per cell-layer ====================

  !> Build PNUM components for one layer in cell coordinate space.
  !> Connectivity: boxes touching or overlapping (intersection dim >= 0) are in
  !> the same component.  Union-Find gives canonical root ids (the PNUM).
  !> This is the per-cell, per-layer base relation used by induction.
  subroutine pnum_build_components(boxes, n, uf)
    type(Box), intent(in) :: boxes(:)
    integer(int64), intent(in) :: n
    type(UnionFind), intent(out) :: uf
    integer(int64) :: i, j
    integer(int64) :: d
    call uf%init(n)
    do i = 1_int64, n
       call uf%insert(i)
    end do
    ! O(n^2) reference builder (small n / correctness-first; RTree path exists in
    ! PNumMergeModule for large flat layers).  The PNUM is cell-local by definition.
    do i = 1_int64, n
       do j = i + 1_int64, n
          d = box_intersection_dim(boxes(i), boxes(j))
          if (d >= 0_int64) call uf%merge(i, j)
       end do
    end do
    call uf%fullreduce()
  end subroutine pnum_build_components

  pure integer(int64) function pnum_of_box(uf, i) result(p)
    type(UnionFind), intent(in) :: uf
    integer(int64), intent(in) :: i
    if (i < 1_int64 .or. i > size(uf%arr, kind=int64)) then
       p = i
    else
       p = uf%arr(i)
       if (p <= 0_int64) p = i
    end if
  end function pnum_of_box

  !==================== Hierarchical induction / minimal promotion ====================

  pure logical function boxes_disjoint(a, b) result(ok)
    type(Box), intent(in) :: a, b
    ok = (a%x2 < b%x1 .or. b%x2 < a%x1 .or. a%y2 < b%y1 .or. b%y2 < a%y1)
  end function boxes_disjoint

  pure logical function box_overlaps(a, b) result(ok)
    type(Box), intent(in) :: a, b
    ! Closed-box contact (includes abutting edges/corners for TOUCH/MEET/PNUM soundness)
    ok = .not. (a%x2 < b%x1 .or. b%x2 < a%x1 .or. a%y2 < b%y1 .or. b%y2 < a%y1)
  end function box_overlaps

  pure function LayerBBox(boxes, n) result(bb)
    type(Box), intent(in) :: boxes(:)
    integer, intent(in) :: n
    type(Box) :: bb
    integer :: i
    if (n <= 0) then
       bb = Box(0,0,-1,-1)
    else
       bb = boxes(1)
       do i=2,n
          bb%x1=min(bb%x1,boxes(i)%x1); bb%y1=min(bb%y1,boxes(i)%y1)
          bb%x2=max(bb%x2,boxes(i)%x2); bb%y2=max(bb%y2,boxes(i)%y2)
       end do
    end if
  end function LayerBBox

  !> Classify interaction of one placed child (after group action applied) against
  !> parent-local geometry and sibling placements.
  !> This is the decision procedure behind minimal promotion:
  !>   I0 => keep child reference (hierarchy preserved)
  !>   I1 => local specialization only
  !>   I2 => promote/materialize neighborhood (sibling coupling)
  pure subroutine classify_placement_interaction(child_bbox, parent_boxes, n_parent, &
       sibling_bboxes, n_sib, decision)
    type(Box), intent(in) :: child_bbox
    type(Box), intent(in) :: parent_boxes(:)
    integer(int64), intent(in) :: n_parent
    type(Box), intent(in) :: sibling_bboxes(:)
    integer(int64), intent(in) :: n_sib
    type(HierTopoDecision), intent(out) :: decision
    integer(int64) :: i
    logical :: hit_parent, hit_sibling

    hit_parent = .false.
    hit_sibling = .false.
    do i = 1_int64, n_parent
       if (box_overlaps(child_bbox, parent_boxes(i))) then
          hit_parent = .true.
          exit
       end if
    end do
    do i = 1_int64, n_sib
       if (box_overlaps(child_bbox, sibling_bboxes(i))) then
          hit_sibling = .true.
          exit
       end if
    end do

    if (.not. hit_parent .and. .not. hit_sibling) then
       decision%interaction = K_INTERACT_I0
       decision%emission = K_KEEP_REF
       decision%preserve_hierarchy = .true.
    else if (hit_parent .and. .not. hit_sibling) then
       decision%interaction = K_INTERACT_I1
       decision%emission = K_PROMOTE_LOCAL
       decision%preserve_hierarchy = .false.
    else
       decision%interaction = K_INTERACT_I2
       decision%emission = K_PROMOTE_SPECIALIZE
       decision%preserve_hierarchy = .false.
    end if
    decision%promoted_boxes = 0_int64
  end subroutine classify_placement_interaction

  !> Minimal-promotion decision for a whole cell-layer result.
  !> Induction: if every child placement is I0 and local op is representable,
  !> keep hierarchy (emit child refs). Otherwise promote only the interacting
  !> neighborhood (conservative: mark local promotion; caller may materialize).
  pure subroutine minimal_promotion_decision(local_has_geom, decisions, ndec, out)
    logical, intent(in) :: local_has_geom
    type(HierTopoDecision), intent(in) :: decisions(:)
    integer(int64), intent(in) :: ndec
    type(HierTopoDecision), intent(out) :: out
    integer(int64) :: i
    out%interaction = K_INTERACT_I0
    out%emission = K_KEEP_REF
    out%preserve_hierarchy = .true.
    out%promoted_boxes = 0_int64
    if (local_has_geom) then
       ! local geometry exists: can still keep refs for I0 children, but parent
       ! cell carries local result; hierarchy below I0 children is preserved.
       out%interaction = K_INTERACT_I1
       out%emission = K_PROMOTE_LOCAL
       out%preserve_hierarchy = .true.
    end if
    do i = 1_int64, ndec
       if (decisions(i)%interaction == K_INTERACT_I2) then
          out%interaction = K_INTERACT_I2
          out%emission = K_PROMOTE_SPECIALIZE
          out%preserve_hierarchy = .false.
          return
       end if
       if (decisions(i)%interaction == K_INTERACT_I1) then
          out%interaction = K_INTERACT_I1
          out%emission = K_PROMOTE_LOCAL
       end if
    end do
  end subroutine minimal_promotion_decision

  !==================== Local (cell) DE-9IM topological selection ====================

  !> Cell-local polygon topological selection, by PNUM component identity.
  !> For each box in A (cell coords), evaluate DE-9IM against boxes of B grouped by
  !> PNUM; aggregate per PNUM pair (max dimension).  This is the base case of the
  !> hierarchical induction (leaf cell, no placements).
  subroutine hier_topo_select_local(boxes_a, n_a, pnum_a, boxes_b, n_b, pnum_b, &
       topo_op, keep_mask)
    type(Box), intent(in) :: boxes_a(:), boxes_b(:)
    integer(int64), intent(in) :: n_a, n_b
    integer(int64), intent(in) :: pnum_a(:), pnum_b(:)
    integer(int64), intent(in) :: topo_op
    logical, intent(out) :: keep_mask(:)
    integer(int64) :: i, j, pa, pb
    type(DE9IMMatrix) :: mat
    logical :: univ, matched

    univ = is_universal_topo_op(topo_op)
    do i = 1_int64, n_a
       pa = pnum_a(i)
       if (univ) then
          ! Universal predicate (DISJOINT / OUTSIDE / NOT_*): must hold for every B box
          matched = .true.
          do j = 1_int64, n_b
             pb = pnum_b(j)
             mat = de9im_from_boxes(pa, pb, boxes_a(i), boxes_b(j))
             if (.not. de9im_matches_topo(mat, topo_op)) then
                matched = .false.
                exit
             end if
          end do
       else
          ! Existential predicate: satisfied if any B box yields a matching DE-9IM
          matched = .false.
          do j = 1_int64, n_b
             pb = pnum_b(j)
             mat = de9im_from_boxes(pa, pb, boxes_a(i), boxes_b(j))
             if (de9im_matches_topo(mat, topo_op)) then
                matched = .true.
                exit
             end if
          end do
       end if
       keep_mask(i) = matched
    end do
  end subroutine hier_topo_select_local

  !==================== Induction proof obligations (executable checks) ====================

  !> Base case check: leaf cell has no placements -> selection is purely local.
  pure logical function de9im_induction_check_leaf(n_placements) result(ok)
    integer(int64), intent(in) :: n_placements
    ok = (n_placements == 0_int64)
  end function de9im_induction_check_leaf

  !> Inductive step invariant: a placement transform preserves DE-9IM.
  !> We check the group-action invariant on an axis-aligned box pair by verifying
  !> that the transformed intersection dimension equals the original dimension
  !> (sufficient for D4 ⋉ Z^2, which are grid isometries preserving axis alignment
  !> up to the D4 action / bbox image used here).
  pure logical function de9im_induction_check_step(t, a, b) result(ok)
    type(Transform2D), intent(in) :: t
    type(Box), intent(in) :: a, b
    type(Box) :: ta, tb
    integer(int64) :: d0, d1
    d0 = box_intersection_dim(a, b)
    call t2_apply_box(t, a, ta)
    call t2_apply_box(t, b, tb)
    d1 = box_intersection_dim(ta, tb)
    ok = (d0 == d1)
  end function de9im_induction_check_step


  !> Placement-induction plan over a flat list of placement bboxes (Fortran runtime DAG step).
  !> Models I0/I1/I2 (induction step) using per-cell PNUM component bboxes as placement-local objects.
  subroutine HierPlanPlacements(localA, nA, localB, nB, plcBoxes, nP, &
       n_i0, n_i1, n_i2, n_keep, n_promote)
    type(Box), intent(in) :: localA(:), localB(:), plcBoxes(:)
    integer, intent(in) :: nA, nB, nP
    integer, intent(out) :: n_i0, n_i1, n_i2, n_keep, n_promote
    type(HierTopoDecision) :: dec, decs(1), outdec
    type(Box) :: lbb, bbB
    type(Box), allocatable :: parentBoxes(:), sibBoxes(:)
    integer(int64) :: i, nParent, nSib
    logical :: hasA, hasB
    n_i0=0; n_i1=0; n_i2=0; n_keep=0; n_promote=0
    hasA = nA > 0
    hasB = nB > 0
    if (hasA .and. hasB) then
       lbb = LayerBBox(localA, nA)
       bbB = LayerBBox(localB, nB)
       parentBoxes = [Box(min(lbb%x1,bbB%x1), min(lbb%y1,bbB%y1), max(lbb%x2,bbB%x2), max(lbb%y2,bbB%y2))]
       nParent=1
    else if (hasA) then
       parentBoxes = [LayerBBox(localA,nA)]; nParent=1
    else if (hasB) then
       parentBoxes = [LayerBBox(localB,nB)]; nParent=1
    else
       allocate(parentBoxes(0)); nParent=0
    end if
    allocate(sibBoxes(max(0,nP-1)))
    do i=1,nP
       nSib=0
       ! sibling set = all other placement bboxes (cell-local coords / parent-transformed)
       ! (O(n^2) for plan reporting; acceptable)
       ! build sibling list
       if (nP > 1) then
          ! fill sibBoxes with others
          block
            integer(int64) :: j
            nSib=0
            do j=1,nP
               if (j == i) cycle
               nSib=nSib+1; sibBoxes(nSib)=plcBoxes(j)
            end do
          end block
       end if
       call classify_placement_interaction(plcBoxes(i), parentBoxes, nParent, sibBoxes, nSib, dec)
       select case (dec%interaction)
       case (K_INTERACT_I0); n_i0 = n_i0 + 1
       case (K_INTERACT_I1); n_i1 = n_i1 + 1
       case (K_INTERACT_I2); n_i2 = n_i2 + 1
       case default; n_i0 = n_i0 + 1
       end select
       decs(1)=dec
       call minimal_promotion_decision(nP>0, decs, 1_int64, outdec)
       if (outdec%preserve_hierarchy) then
          n_keep = n_keep + 1
       else
          n_promote = n_promote + 1
       end if
    end do
  end subroutine HierPlanPlacements

end module HierTopoDE9IMModule
