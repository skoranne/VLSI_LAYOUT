! File   : test_w3_units.f90
! Purpose: unit regressions of the w3 review fixes. Exit 0 = all pass; one PASS/FAIL line each.
!   1. int32 overflow: box_area / box_area_vectorized / box_perimeter / box_scale / measure
!   2. R-tree query iterator: equals brute force; a too-wide tree overflows loudly (flag)
!   3. Morton key: Fortran MortonKeyBox order == the C++ sort order (negative, > 2^30 coords)
!   4. single-layer AND on an unhealed layer (exact area, disjoint output, HEAL truthful),
!      on a healed disjoint layer (empty, status 0) and a merged one (status 1, empty)
program test_w3_units
  use iso_fortran_env, only: int32, int64, real64
  use iso_c_binding, only: c_int32_t, c_int64_t, c_loc
  use GeometryModule
  use RTreeBuilder
  use MortonSortOMT
  use MortonSortModule, only: MortonKeyBox
  use LayerMeasureModule
  use DesignModule
  implicit none
  interface
     function cpp_sort_morton(h_boxes, n) result(rc) bind(c, name="magparser_cpu_sort_boxes_morton")
       import :: c_int32_t, c_int64_t, Box
       type(Box), intent(inout) :: h_boxes(*)
       integer(c_int64_t), value :: n
       integer(c_int32_t) :: rc
     end function cpp_sort_morton
  end interface
  integer :: nfail
  nfail = 0
  call test_overflow()
  call test_rtree_iterator()
  call test_morton()
  call test_single_and()
  if( nfail == 0 ) then
     write(*,'(A)') 'test_w3_units: PASS'
  else
     write(*,'(A,I0,A)') 'test_w3_units: FAIL (', nfail, ' checks)'
     error stop 1
  end if

contains

  type(Box) function mk(x1, y1, x2, y2)
    integer(int64), intent(in) :: x1, y1, x2, y2
    mk%x1 = int(x1, int32); mk%y1 = int(y1, int32); mk%x2 = int(x2, int32); mk%y2 = int(y2, int32)
  end function mk

  subroutine check(ok, msg)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: msg
    if( ok ) then
       write(*,'(A,A)') 'PASS ', msg
    else
       write(*,'(A,A)') 'FAIL ', msg
       nfail = nfail + 1
    end if
  end subroutine check

  ! ---------------------------------------------------------------------------------------
  subroutine test_overflow()
    type(Box) :: b, bs(1)
    type(LayerMeasures) :: m
    real(real64) :: a
    ! 4e9 x 1000: x2 - x1 = 4e9 does not fit int32
    b = mk(-2000000000_int64, 0_int64, 2000000000_int64, 1000_int64)
    a = box_area(b)
    call check( abs(a - 4.0d12) < 1.0d0, 'overflow: box_area of a 4e9-wide box' )
    bs(1) = b
    a = sum(box_area_vectorized(bs))
    call check( abs(a - 4.0d12) < 1.0d0, 'overflow: box_area_vectorized' )
    a = box_perimeter(b)
    call check( abs(a - (8.0d9 + 2000.0d0)) < 1.0d0, 'overflow: box_perimeter' )
    call MeasureDisjointBoxes( bs, 1_int64, m )
    call check( m%area == 4000000000000_int64 .and. m%perimeter == 8000002000_int64, &
         'overflow: MeasureDisjointBoxes area/perimeter' )
    ! scale x4: 1e9*4 overflowed int32 (wrapped to a negative / garbage coordinate)
    b = mk(0_int64, 0_int64, 1000000000_int64, 10_int64)
    call box_scale(b, 4, 1)
    call check( b%x2 == huge(0_int32) .and. b%y2 == 40, 'overflow: box_scale saturates' )
    b = mk(-6_int64, -6_int64, 6_int64, 6_int64)
    call box_scale(b, 3, 2)
    call check( b%x1 == -9 .and. b%x2 == 9, 'overflow: box_scale exact in range' )
  end subroutine test_overflow

  ! ---------------------------------------------------------------------------------------
  subroutine test_rtree_iterator()
    integer(int64), parameter :: N = 20000
    type(Box), allocatable :: boxes(:)
    type(RTreeNode), allocatable :: nodes(:)
    integer(int64) :: root, i, k, lo, hi, sp, t, nfound, nbrute
    integer(int64) :: stack(K_RTREE_DFS_STACK)
    logical :: got, ovf, closed, ok
    logical, allocatable :: seen(:)
    type(Box) :: q
    real(real64) :: r(4)
    integer :: seed_size
    integer, allocatable :: seed(:)
    call random_seed(size=seed_size)
    allocate(seed(seed_size)); seed = 12345
    call random_seed(put=seed)
    allocate(boxes(N), seen(N))
    do i = 1, N
       call random_number(r)
       boxes(i) = mk(int(r(1)*10000,int64), int(r(2)*10000,int64), 0_int64, 0_int64)
       boxes(i)%x2 = boxes(i)%x1 + 1 + int(r(3)*50)
       boxes(i)%y2 = boxes(i)%y1 + 1 + int(r(4)*50)
    end do
    call omt_pack(boxes, 16_int64)
    allocate(nodes(CalculateTotalNodes(N, 16_int64)))
    call BuildRTree(boxes, 16_int64, nodes, root)
    ok = .true.
    do t = 1, 400
       call random_number(r)
       q = mk(int(r(1)*10000,int64), int(r(2)*10000,int64), 0_int64, 0_int64)
       q%x2 = q%x1 + int(r(3)*800); q%y2 = q%y1 + int(r(4)*800)
       closed = mod(t, 2_int64) == 0
       seen = .false.
       ovf = .false.
       call RTreeQueryStart(nodes, root, q, closed, stack, sp)
       do
          call RTreeQueryNextLeaf(nodes, q, closed, stack, sp, lo, hi, got, ovf)
          if( .not. got ) exit
          do k = lo, hi
             if( RTreeMbrMeets(boxes(k), q, closed) ) seen(k) = .true.
          end do
       end do
       nfound = count(seen)
       nbrute = 0
       do k = 1, N
          if( RTreeMbrMeets(boxes(k), q, closed) ) then
             nbrute = nbrute + 1
             if( .not. seen(k) ) ok = .false.
          end if
       end do
       if( ovf .or. nfound /= nbrute ) ok = .false.
    end do
    call check( ok, 'rtree: iterator query == brute force (400 queries, open and closed)' )
    deallocate(boxes, nodes, seen)

    ! a tree whose root has 1100 children (capacity 1100): a query covering everything must
    ! push more than K_RTREE_DFS_STACK = 1024 nodes -> overflow flag, never a silent skip
    block
      integer(int64), parameter :: C = 1100, NB = C*C
      allocate(boxes(NB))
      do i = 1, NB
         boxes(i) = mk(mod(i, 2000_int64), i / 2000_int64, mod(i, 2000_int64) + 1, i / 2000_int64 + 1)
      end do
      allocate(nodes(CalculateTotalNodes(NB, C)))
      call BuildRTree(boxes, C, nodes, root)
      q = mk(-10_int64, -10_int64, 100000_int64, 100000_int64)
      ovf = .false.
      call RTreeQueryStart(nodes, root, q, .true., stack, sp)
      call RTreeQueryNextLeaf(nodes, q, .true., stack, sp, lo, hi, got, ovf)
      call check( ovf .and. .not. got, 'rtree: DFS stack overflow is reported (capacity 1100 tree)' )
      deallocate(boxes, nodes)
    end block
  end subroutine test_rtree_iterator

  ! ---------------------------------------------------------------------------------------
  subroutine test_morton()
    integer(int64), parameter :: N = 5000
    type(Box), allocatable, target :: boxes(:)
    integer(int64) :: i, bad
    integer(c_int32_t) :: rc
    real(real64) :: r(4)
    allocate(boxes(N))
    do i = 1, N
       call random_number(r)
       ! centres spread over the whole int32 range: negative coordinates and x1 + x2 > 2^31
       boxes(i)%x1 = int((r(1) - 0.5d0) * 4.0d9, int32)
       boxes(i)%y1 = int((r(2) - 0.5d0) * 4.0d9, int32)
       boxes(i)%x2 = int(min(int(boxes(i)%x1, int64) + 1 + int(r(3)*1.0d8, int64), 2147483647_int64), int32)
       boxes(i)%y2 = int(min(int(boxes(i)%y1, int64) + 1 + int(r(4)*1.0d8, int64), 2147483647_int64), int32)
    end do
    rc = cpp_sort_morton(boxes, int(N, c_int64_t))
    call check( rc == 0, 'morton: C++ sort rc' )
    bad = 0
    do i = 2, N
       if( MortonKeyBox(boxes(i-1)) > MortonKeyBox(boxes(i)) ) bad = bad + 1
    end do
    call check( bad == 0, 'morton: Fortran MortonKeyBox order == C++ order (full int32 range)' )
  end subroutine test_morton

  ! ---------------------------------------------------------------------------------------
  subroutine test_single_and()
    type(Layer) :: A, outL, D
    integer :: st
    integer(int64) :: i, j
    real(real64) :: area
    logical :: disjoint
    ! A(0,0;100,100) B(50,50;150,150) C(60,60;120,80) + isolated + corner-touching pair
    allocate(A%layer_boxes(6))
    A%layer_boxes(1) = mk(0_int64, 0_int64, 100_int64, 100_int64)
    A%layer_boxes(2) = mk(50_int64, 50_int64, 150_int64, 150_int64)
    A%layer_boxes(3) = mk(60_int64, 60_int64, 120_int64, 80_int64)
    A%layer_boxes(4) = mk(300_int64, 300_int64, 400_int64, 400_int64)
    A%layer_boxes(5) = mk(500_int64, 500_int64, 600_int64, 600_int64)
    A%layer_boxes(6) = mk(600_int64, 600_int64, 700_int64, 700_int64)
    A%n_used = 6; A%n_alloc = 6
    A%layerState = LAYER_STATE_NONE
    call CalculateSingleLayerAND(A, outL, st)
    area = 0
    do i = 1, outL%n_used
       area = area + box_area(outL%layer_boxes(i))
    end do
    disjoint = .true.
    do i = 1, outL%n_used
       do j = i+1, outL%n_used
          if( box_overlap(outL%layer_boxes(i), outL%layer_boxes(j)) ) disjoint = .false.
       end do
    end do
    ! union of pairwise overlaps: (50,50;100,100) u (60,60;120,80) = 2500 + 400
    call check( st == 0 .and. abs(area - 2900.0d0) < 0.5d0, 'single AND: self-overlap area 2900' )
    call check( disjoint .and. LayerHas(outL, LAYER_STATE_HEAL) .and. outL%n_alloc >= outL%n_used, &
         'single AND: output healed, disjoint, n_alloc set' )

    ! in place (output == input)
    call CalculateSingleLayerAND(outL, outL, st)
    call check( st == 0 .and. outL%n_used == 0, 'single AND: in place on a disjoint layer -> empty' )

    ! A was healed in place by the call above; its overlaps are gone -> status 1, output empty
    call ClearLayer(outL)
    allocate(outL%layer_boxes(1)); outL%n_used = 1; outL%n_alloc = 1
    outL%layer_boxes(1) = mk(1_int64, 1_int64, 2_int64, 2_int64)
    call EnsureLayerHealed(A)
    call CalculateSingleLayerAND(A, outL, st)
    call check( st == 1 .and. outL%n_used == 0, 'single AND: merged layer -> status 1, output cleared' )

    ! a healed layer that never overlapped: empty, status 0
    allocate(D%layer_boxes(2))
    D%layer_boxes(1) = mk(0_int64, 0_int64, 10_int64, 10_int64)
    D%layer_boxes(2) = mk(10_int64, 0_int64, 20_int64, 10_int64)
    D%n_used = 2; D%n_alloc = 2
    D%layerState = LAYER_STATE_NONE
    call EnsureLayerHealed(D)
    call CalculateSingleLayerAND(D, outL, st)
    call check( st == 0 .and. outL%n_used == 0, 'single AND: disjoint healed layer -> empty, status 0' )
  end subroutine test_single_and
end program test_w3_units
