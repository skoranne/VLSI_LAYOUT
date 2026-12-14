! File: test_hier_topo_de9im.f90
! Purpose: executable checks for hierarchical DE-9IM / PNUM / placement formalism.
program test_hier_topo_de9im
  use iso_fortran_env, only: int32, int64
  use GeometryModule, only: Box
  use DataStructuresModule, only: UnionFind
  use HierTopoDE9IMModule
  implicit none

  integer :: fails
  fails = 0

  call test_group_laws(fails)
  call test_de9im_invariance(fails)
  call test_pnum_cell_local(fails)
  call test_minimal_promotion(fails)

  if (fails == 0) then
     write(*,'(A)') 'PASS test_hier_topo_de9im'
     stop 0
  else
     write(*,'(A,I0)') 'FAIL test_hier_topo_de9im fails=', fails
     stop 1
  end if

contains

  subroutine expect(cond, name, fails)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: name
    integer, intent(inout) :: fails
    if (.not. cond) then
       write(*,'(A,A)') 'FAIL: ', name
       fails = fails + 1
    else
       write(*,'(A,A)') 'OK: ', name
    end if
  end subroutine expect

  subroutine test_group_laws(fails)
    integer, intent(inout) :: fails
    type(Transform2D) :: e, g, h, gh, gi, ginv, gid
    type(Box) :: b, b1, b2, b3
    integer(int64) :: x, y, rx, ry, rx2, ry2

    e = t2_identity()
    ! g = rotate 90 around origin + translate (10,5)
    g%a=0; g%b=-1; g%c=1; g%d=0; g%tx=10; g%ty=5
    ! h = mirror x + translate (2,3)
    h%a=-1; h%b=0; h%c=0; h%d=1; h%tx=2; h%ty=3

    ! identity law
    gh = t2_compose(e, g)
    call expect(gh%a==g%a .and. gh%b==g%b .and. gh%c==g%c .and. gh%d==g%d .and. &
         gh%tx==g%tx .and. gh%ty==g%ty, 'group identity left', fails)

    ! inverse law
    ginv = t2_inverse(g)
    gid = t2_compose(ginv, g)
    call expect(t2_is_identity(gid), 'group inverse ginv*g=e', fails)
    gid = t2_compose(g, ginv)
    call expect(t2_is_identity(gid), 'group inverse g*ginv=e', fails)

    ! associativity on a point sample
    x = 7; y = -4
    call t2_apply_point(t2_compose(t2_compose(g,h), e), x, y, rx, ry)
    call t2_apply_point(t2_compose(g, t2_compose(h,e)), x, y, rx2, ry2)
    call expect(rx==rx2 .and. ry==ry2, 'group associativity point', fails)

    ! action on box is consistent with corner transform
    b%x1=1; b%y1=2; b%x2=4; b%y2=6
    call t2_apply_box(g, b, b1)
    call t2_apply_box(ginv, b1, b2)
    call t2_apply_box(e, b, b3)
    call expect(b2%x1==b3%x1 .and. b2%y1==b3%y1 .and. b2%x2==b3%x2 .and. b2%y2==b3%y2, &
         'group action inverse restores box bbox (D4)', fails)
  end subroutine test_group_laws

  subroutine test_de9im_invariance(fails)
    integer, intent(inout) :: fails
    type(Transform2D) :: g
    type(Box) :: a, b
    logical :: ok
    ! overlap case
    a%x1=0; a%y1=0; a%x2=10; a%y2=10
    b%x1=5; b%y1=5; b%x2=15; b%y2=15
    g%a=0; g%b=-1; g%c=1; g%d=0; g%tx=100; g%ty=-50  ! R90 + translation
    ok = de9im_induction_check_step(g, a, b)
    call expect(ok, 'DE-9IM intersection dimension invariant under D4⋉Z2 (overlap)', fails)

    ! touch case
    b%x1=10; b%y1=0; b%x2=20; b%y2=10
    ok = de9im_induction_check_step(g, a, b)
    call expect(ok, 'DE-9IM intersection dimension invariant under D4⋉Z2 (touch)', fails)

    ! disjoint case
    b%x1=20; b%y1=20; b%x2=30; b%y2=30
    ok = de9im_induction_check_step(g, a, b)
    call expect(ok, 'DE-9IM intersection dimension invariant under D4⋉Z2 (disjoint)', fails)
  end subroutine test_de9im_invariance

  subroutine test_pnum_cell_local(fails)
    integer, intent(inout) :: fails
    type(Box) :: boxes(3)
    type(UnionFind) :: uf
    integer(int64) :: p1, p2, p3
    ! two touching boxes => same PNUM component; third disjoint => different
    boxes(1)%x1=0; boxes(1)%y1=0; boxes(1)%x2=10; boxes(1)%y2=10
    boxes(2)%x1=10; boxes(2)%y1=0; boxes(2)%x2=20; boxes(2)%y2=10  ! touches at edge
    boxes(3)%x1=100; boxes(3)%y1=100; boxes(3)%x2=110; boxes(3)%y2=110
    call pnum_build_components(boxes, 3_int64, uf)
    p1 = pnum_of_box(uf, 1_int64)
    p2 = pnum_of_box(uf, 2_int64)
    p3 = pnum_of_box(uf, 3_int64)
    call expect(p1 == p2, 'cell-local PNUM merges touching boxes', fails)
    call expect(p1 /= p3, 'cell-local PNUM separates disjoint box', fails)
  end subroutine test_pnum_cell_local

  subroutine test_minimal_promotion(fails)
    integer, intent(inout) :: fails
    type(Box) :: parent(1), child, sib(1)
    type(HierTopoDecision) :: d, out
    type(HierTopoDecision) :: decs(1)
    ! I0: disjoint from parent and sibling => keep ref
    parent(1)%x1=0; parent(1)%y1=0; parent(1)%x2=10; parent(1)%y2=10
    child%x1=100; child%y1=100; child%x2=110; child%y2=110
    sib(1)%x1=200; sib(1)%y1=200; sib(1)%x2=210; sib(1)%y2=210
    call classify_placement_interaction(child, parent, 1_int64, sib, 1_int64, d)
    call expect(d%interaction == 0_int32, 'I0 disjoint => K_INTERACT_I0', fails)
    call expect(d%emission == 0_int32 .and. d%preserve_hierarchy, 'I0 => KEEP_REF minimal hierarchy', fails)

    ! I1: overlaps parent only
    child%x1=5; child%y1=5; child%x2=15; child%y2=15
    sib(1)%x1=200; sib(1)%y1=200; sib(1)%x2=210; sib(1)%y2=210
    call classify_placement_interaction(child, parent, 1_int64, sib, 1_int64, d)
    call expect(d%interaction == 1_int32, 'I1 parent overlap => K_INTERACT_I1', fails)

    ! I2: overlaps sibling
    child%x1=205; child%y1=205; child%x2=215; child%y2=215
    call classify_placement_interaction(child, parent, 1_int64, sib, 1_int64, d)
    call expect(d%interaction == 2_int32, 'I2 sibling overlap => K_INTERACT_I2', fails)

    decs(1) = d
    call minimal_promotion_decision(.false., decs, 1_int64, out)
    call expect(out%emission == 2_int32 .and. .not. out%preserve_hierarchy, 'I2 forces promote/specialize', fails)
  end subroutine test_minimal_promotion

end program test_hier_topo_de9im
