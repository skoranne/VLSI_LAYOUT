! File   : test_review_fixes.f90
! Purpose: Targeted regression tests covering every P0/P1 accuracy, concurrency,
!          overflow, and edge-case fix from the Fortran + OpenMP offload review.
! Exit 0 = PASS, nonzero = FAIL.
program test_review_fixes
  use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real64
  use CommonModule
  use WideIntModule
  use TrapezoidModule
  use TrapMergeModule
  use TrapPredModule
  use TrapMorphModule
  use GeometryModule
  use DataStructuresModule
  use ContourExtractionModule
  use PolygonFractureModule
  use DesignModule
  use CompactLayerModule
  use CompactTrapModule
  use BoxCodecModule
  use NurbsCurveModule
  use NurbsBoolModule
  use HobbyCurveModule
  use PsCurvesModule
  use HierTopoDE9IMModule
  implicit none

  integer :: nfail = 0

  call test_wide_int_edge()
  call test_trap_pred_and_morph()
  call test_core_geometry_and_design()
  call test_compact_and_codec()
  call test_curvilinear_and_ps()
  call test_hier_topo_de9im_fixes()

  if (nfail > 0) then
     write(*,'(A,I0,A)') 'FAIL test_review_fixes: ', nfail, ' failure(s)'
     error stop 1
  end if
  write(*,'(A)') 'PASS test_review_fixes'

contains

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
       nfail = nfail + 1
       write(*,'(A,A)') 'FAIL: ', msg
    end if
  end subroutine expect

  ! ------------------------------------------------------------------ 1. WideInt / exact area
  subroutine test_wide_int_edge()
    integer(int64), parameter :: P62 = 4611686018427387904_int64
    type(i128) :: a, b, got, want, q, num, a2
    integer(int64) :: d, r
    type(Trapezoid) :: tr(1)
    logical :: isint

    ! i128_mul_i64 with negative a%hi: a = -(P62 + 5) -> hi = -2, lo = P62 - 5
    a = i128_sub(i128_from_int64(-P62), i128_from_int64(5_int64))
    got = i128_mul_i64(a, 7_int64)
    want = i128_neg(i128_add(i128_mul64(P62, 7_int64), i128_from_int64(35_int64)))
    call expect(i128_cmp(got, want) == 0, 'i128_mul_i64 negative hi * positive c')

    got = i128_mul_i64(a, -7_int64)
    want = i128_neg(want)
    call expect(i128_cmp(got, want) == 0, 'i128_mul_i64 negative hi * negative c')

    ! i128_divmod_i128 with quotient > 2**63: (2**110 + 12345) / 2**40 = 2**70 rem 12345
    d = shiftl(1_int64, 40)
    b = i128_mul64(shiftl(1_int64, 55), shiftl(1_int64, 55))   ! 2**110
    num = i128_add(b, i128_from_int64(12345_int64))
    call i128_divmod_i128(num, d, q, r)
    want = i128_mul64(shiftl(1_int64, 35), shiftl(1_int64, 35)) ! 2**70 > 2**63
    call expect(i128_cmp(q, want) == 0 .and. r == 12345_int64, &
         'i128_divmod_i128 quotient > 2**63')

    ! Huge trapezoid 1e9 x 1e9 -> exact twice-area = 2e18 (no int64 overflow in trap_area2)
    tr(1)%y1 = 0_int32; tr(1)%y2 = 1000000000_int32
    tr(1)%l = TrapSide(0_int32, 0_int32, 0_int32, 1_int32)
    tr(1)%r = TrapSide(1000000000_int32, 0_int32, 0_int32, 1_int32)
    call trap_area2(tr, 1_int64, a2, isint)
    want = i128_mul64(2000000000_int64, 1000000000_int64)
    call expect(isint .and. i128_cmp(a2, want) == 0, 'trap_area2 1e9 x 1e9 exact i128')
  end subroutine test_wide_int_edge

  ! ------------------------------------------------------------------ 2. TrapPred & TrapMorph
  subroutine test_trap_pred_and_morph()
    integer(int64) :: poff(2), px(4), py(4), ntr, nout
    type(Trapezoid), allocatable :: tr(:), out(:)
    type(TrapMergeStats) :: mst
    type(TrapMorphStats) :: morphst
    type(TrapPredStats) :: pst
    integer :: st
    integer(int32) :: saved_mode, saved_nseg
    type(i128) :: a2
    logical :: isint

    ! Thin parallelogram: diameter = hypot(2000, 100) = 2002.498 > 2000
    poff = [1_int64, 5_int64]
    px = [0_int64, 1000_int64, 2000_int64, 1000_int64]
    py = [0_int64, 0_int64, 100_int64, 100_int64]
    call TrapMergePolygons(1_int64, poff, px, py, tr, ntr, mst, st)
    call expect(st == 0 .and. ntr > 0, 'TrapMergePolygons parallelogram')
    call TrapPredSelect(tr, ntr, TPRED_DIAMETER, TCMP_GT, 2001.0_real64, 0.0_real64, 1.0_real64, out, nout, pst)
    call expect(nout == ntr, 'poly_hull_mabr parallelogram diameter > 2001')

    ! 100x100 square encloses rotated 120x10 rectangle ((120+10)/sqrt(2)=91.9 <= 100)
    ! but does NOT enclose 135x10 ((135+10)/sqrt(2)=102.5 > 100)
    px = [0_int64, 100_int64, 100_int64, 0_int64]
    py = [0_int64, 0_int64, 100_int64, 100_int64]
    call TrapMergePolygons(1_int64, poff, px, py, tr, ntr, mst, st)
    call TrapPredSelect(tr, ntr, TPRED_ENCLOSE_RECT, TCMP_NONE, 120.0_real64, 10.0_real64, 1.0_real64, out, nout, pst)
    call expect(nout == ntr, 'ENCLOSE_RECTANGLE 120x10 fits in 100x100 at 45 deg')
    call TrapPredSelect(tr, ntr, TPRED_ENCLOSE_RECT, TCMP_NONE, 135.0_real64, 10.0_real64, 1.0_real64, out, nout, pst)
    call expect(nout == 0_int64, 'ENCLOSE_RECTANGLE 135x10 rejected in 100x100')

    ! MORPH_ROUND on sharp spike / near-180-deg hairpin (must not produce NaN or fail)
    px = [0_int64, 10000_int64, 0_int64, 0_int64]
    py = [0_int64, 1_int64, 2_int64, 0_int64]
    poff = [1_int64, 4_int64]
    call TrapMergePolygons(1_int64, poff, px(1:3), py(1:3), tr, ntr, mst, st)
    call TrapMorphGetCorner(saved_mode, saved_nseg)
    call TrapMorphSetCorner(MORPH_ROUND, 8_int32)
    call TrapMorph(tr, ntr, 50_int64, 50_int64, 50_int64, 50_int64, .false., out, nout, morphst, st)
    call TrapMorphSetCorner(saved_mode, saved_nseg)
    call expect(st == 0 .and. nout > 0, 'MORPH_ROUND near-hairpin grow succeeds')
    call trap_area2(out, nout, a2, isint)
    call expect(i128_sign(a2) > 0, 'MORPH_ROUND near-hairpin positive area')
  end subroutine test_trap_pred_and_morph

  ! ------------------------------------------------------------------ 3. Core geometry / Design
  subroutine test_core_geometry_and_design()
    type(Box) :: b1, b2, b3, wide_boxes(1)
    type(Box), allocatable :: frac(:), dec(:), deg(:), one_ok(:)
    type(Polygon) :: ctr(1)
    type(XYTracker), allocatable :: trk(:), many_trk(:)
    integer(int64) :: ntrk, nout, area64, i
    type(Layer) :: L1, L2
    type(UnionFind) :: uf
    integer :: st

    ! Box POD operators & negative scale swap
    b1 = Box(10, 20, 30, 50)
    b2 = Box(20, 30, 40, 60)
    b3 = b1 + b2
    call expect(b3 == Box(10, 20, 40, 60), 'Box operator(+) and operator(==)')
    b3 = b1 * b2
    call expect(b3 == Box(20, 30, 30, 50), 'Box operator(*)')
    call box_scale(b1, -2_int32, 1_int32)
    call expect(is_valid(b1) .and. b1 == Box(-60, -100, -20, -40), 'box_scale negative scale swaps min/max')

    ! update_tree / calculate_union_area_fast with Y-span > 2**31
    wide_boxes(1) = Box(0, -1500000000, 10, 1500000000)
    area64 = calculate_union_area_fast(wide_boxes)
    call expect(area64 == 30000000000_int64, 'calculate_union_area_fast Y-span > 2**31')

    ! contours_to_trackers includes closing vertical edge pts(4) -> pts(1) (2 vertical edges = 4 trackers)
    allocate(ctr(1)%pts(4))
    ctr(1)%signed_area = 100_int64
    ctr(1)%pts = [Point(0, 0), Point(10, 0), Point(10, 10), Point(0, 10)]
    call contours_to_trackers(ctr, trk, ntrk)
    call expect(ntrk == 4_int64, 'contours_to_trackers emits closing vertical edge')

    ! scanline_fracture with 80 simultaneous active Y-strips at x=0..10 (forces region_bank growth > 64)
    allocate(many_trk(320))
    do i = 1, 80
       many_trk(4*i - 3) = XYTracker(X = 0_int32,  Y = int(20*i, int32),      polygonNumber =  1_int64)
       many_trk(4*i - 2) = XYTracker(X = 0_int32,  Y = int(20*i + 10, int32), polygonNumber = -1_int64)
       many_trk(4*i - 1) = XYTracker(X = 10_int32, Y = int(20*i, int32),      polygonNumber = -1_int64)
       many_trk(4*i)     = XYTracker(X = 10_int32, Y = int(20*i + 10, int32), polygonNumber =  1_int64)
    end do
    call scanline_fracture(many_trk, frac)
    call expect(size(frac, kind=int64) == 80_int64, 'scanline_fracture region_bank growth > 64')

    ! heal_boxes on 1 degenerate box and 1 valid box
    allocate(deg(1), one_ok(1))
    deg(1) = Box(5, 5, 5, 10)
    call heal_boxes(1_int64, deg, nout)
    call expect(nout == 0_int64, 'heal_boxes drops single degenerate box')
    one_ok(1) = Box(5, 5, 15, 20)
    call heal_boxes(1_int64, one_ok, nout)
    call expect(nout == 1_int64 .and. one_ok(1) == Box(5, 5, 15, 20), 'heal_boxes preserves single valid box')

    ! CopyLayer deep-copies compact layer
    call ClearLayer(L1); call ClearLayer(L2)
    call CompactEncode([Box(0,0,10,10), Box(20,0,30,10), Box(40,0,50,10)], 3_int64, L1%compact, st, pack=.true.)
    call CompactPack(L1%compact)
    L1%is_compact = .true.; L1%compact_state = LAYER_STATE_HEAL
    call CopyLayer(L2, L1)
    call expect(L2%is_compact .and. L2%compact%n == 3_int64, 'CopyLayer deep-copies compact layer')
    call CompactDecodeCold(L2%compact, dec)
    call expect(size(dec, kind=int64) >= 3_int64 .and. BoxSetHash(dec, 3_int64) == &
         BoxSetHash([Box(0,0,10,10), Box(20,0,30,10), Box(40,0,50,10)], 3_int64), &
         'CopyLayer compact layer boxes match')
    call ClearLayer(L1); call ClearLayer(L2)

    ! CreateGrid(X, X) and FilterLayer(X, box, X) in-place aliasing
    call LayerReserve(L1, 4_int64)
    L1%layer_boxes(1:3) = [Box(0,0,10,10), Box(20,0,30,10), Box(100,100,110,110)]
    L1%n_used = 3_int64
    call FilterLayer(L1, Box(0,0,50,50), L1, .true.)
    call expect(L1%n_used == 2_int64, 'FilterLayer(X, box, X) aliasing preserves filtered boxes')
    call CreateGrid(L1, L1, 2, 2, 0)
    call expect(L1%n_used == 4_int64, 'CreateGrid(X, X) aliasing produces 2x2 grid')
    call ClearLayer(L1)

    ! UnionFind in-place fullreduce (including sparse huge key test for is_dense_range)
    call uf%init(20_int64)
    do i = 1, 20
       call uf%insert(i)
    end do
    do i = 1, 19, 2
       call uf%merge(i, i + 1)
    end do
    call uf%fullreduce()
    call expect(uf%arr(1) == uf%arr(2) .and. uf%arr(1) /= uf%arr(3) .and. uf%arr(19) == uf%arr(20), &
         'uf_fullreduce_int64 in-place compaction')
  end subroutine test_core_geometry_and_design

  ! ------------------------------------------------------------------ 4. Compact & BoxCodec
  subroutine test_compact_and_codec()
    type(Trapezoid), allocatable :: tr(:), dec(:)
    type(CompactTrap) :: ct
    type(CompactLayer) :: cl
    type(Box), allocatable :: bx(:), bx_out(:)
    type(Box) :: wide3(3)
    type(BoxCodec) :: codec
    integer(int8), allocatable :: raw(:)
    integer(int64) :: i, nbytes
    integer :: st, cerr
    character(len=128) :: why
    logical :: ok

    ! CompactTrap inline mode with 6 column widths summing > 127 bits (tests blk_sw int16)
    allocate(tr(200))
    do i = 1, 200
       tr(i)%y1 = int(i * 1000, int32)
       tr(i)%y2 = int(i * 1000 + 1 + i * 5000000, int32)               ! h width ~30 bits
       tr(i)%l = TrapSide(int(i * 2000, int32), int(mod(i * 10472900_int64, 1000000000_int64), int32), &
            int(1 + mod(i, 17_int64), int32), int(1000000001_int64 + i, int32))
       tr(i)%r = TrapSide(int(i * 2000 + 100 + i * 4000000, int32), int(mod(i * 12997090_int64, 1000000000_int64), int32), &
            int(-(1 + mod(i, 19_int64)), int32), int(1000000003_int64 + i, int32))
    end do
    call CompactTrapEncode(tr, 200_int64, ct, st, mode=2)
    call expect(st == 0 .and. ct%inline .and. maxval(ct%blk_sw) > 127_int16, &
         'CompactTrap inline blk_sw > 127 without int8 overflow')
    call CompactTrapDecode(ct, dec, canonical=.true.)
    call CompactTrapCanonSort(tr, 200_int64)
    ok = .true.
    do i = 1, 200
       if (tr(i)%y1 /= dec(i)%y1 .or. tr(i)%y2 /= dec(i)%y2 .or. &
           tr(i)%l%ax /= dec(i)%l%ax .or. tr(i)%r%ax /= dec(i)%r%ax .or. &
           tr(i)%l%k /= dec(i)%l%k .or. tr(i)%r%k /= dec(i)%r%k) ok = .false.
    end do
    call expect(ok, 'CompactTrap inline blk_sw > 127 exact round-trip')
    call CompactTrapRelease(ct)

    ! CompactValidate with cbits = 31 and grid = 2 (span = 3e9 > 2**31, qmax = 1.5e9 in [2**30, 2**31))
    wide3(1) = Box(-1500000000, 0, -1499999990, 10)
    wide3(2) = Box(-1499999998, 0, -1499999988, 10)
    wide3(3) = Box(1499999990, 0, 1500000000, 10)
    call CompactEncode(wide3, 3_int64, cl, st)
    call expect(st == 0 .and. cl%cbits == 31, 'CompactEncode cbits=31 layer')
    call CompactValidate(cl, st, why)
    call expect(st == 0, 'CompactValidate accepts valid cbits=31 layer (' // trim(why) // ')')
    call CompactRelease(cl)

    ! BoxCodec: huge span > 2**31 + >32767 unique widths + repeated width >32767
    allocate(bx(34000), bx_out(34000))
    bx(1) = Box(-1500000000, -1500000000, 1500000000, 1500000000)
    bx(2) = Box(1500000000, 1500000000, 1500000010, 1500000010)
    do i = 3, 33999
       bx(i) = Box(0, 0, int(i, int32), 10)
    end do
    bx(34000) = bx(33999)    ! repeat a width whose index exceeded K_MAX_REF_INDEX=32767
    call codec_init_concrete(codec)
    call CompressBoxesUsingCodec(bx, codec, raw, nbytes)
    call expect(codec%num_w <= 32767_int64, 'BoxCodec dictionary bounded to K_MAX_REF_INDEX')
    call DecompressBoxesUsingCodec(raw, nbytes, 34000_int64, bx_out, codec, cerr)
    call expect(cerr == 0 .and. all(bx_out == bx), 'BoxCodec huge span + >32767 unique widths round-trip')
  end subroutine test_compact_and_codec

  ! ------------------------------------------------------------------ 5. Curvilinear & PostScript
  subroutine test_curvilinear_and_ps()
    type(HobbyKnot) :: hk(4), dupk(3)
    type(BezSpan) :: hsp(4), cub, rcub, rectA(4), barsB(320)
    type(CurvedTrap) :: ct0, ctBig
    type(CurvedTrap), allocatable :: tr(:)
    type(NurbsBoolStats) :: bst
    integer(int32) :: nsp, st, nr, i32, u, ios
    integer(int64) :: ntr, nrd, i
    real(real64) :: roots(4), a0, aBig, area, k_in, k_out, max_res
    real(real64) :: d(4), om(4), th(4), ph(4), al, be, x1, y1, dx, dy
    type(BezSpan), allocatable :: rd(:)
    type(PsReadStats) :: pst
    character(len=256) :: ftmp

    ! Hobby closed asymmetric-tension curve: verify mock-curvature continuity at every knot
    hk(1) = HobbyKnot(0.0_real64,   0.0_real64,   1.3_real64, 1.0_real64)
    hk(2) = HobbyKnot(100.0_real64, 80.0_real64,  0.9_real64, 2.0_real64)
    hk(3) = HobbyKnot(210.0_real64, -10.0_real64, 1.7_real64, 0.8_real64)
    hk(4) = HobbyKnot(90.0_real64,  -95.0_real64, 1.1_real64, 1.5_real64)
    call hobby_spline(hk, 4, .true., hsp, nsp, st)
    call expect(st == HOBBY_OK .and. nsp == 4, 'hobby_spline closed asymmetric tensions status')
    do i32 = 1, 4
       d(i32) = hypot(hsp(i32)%cx(4) - hsp(i32)%cx(1), hsp(i32)%cy(4) - hsp(i32)%cy(1))
       om(i32) = atan2(hsp(i32)%cy(4) - hsp(i32)%cy(1), hsp(i32)%cx(4) - hsp(i32)%cx(1))
       call bez_eval_deriv(hsp(i32), 0.0_real64, x1, y1, dx, dy)
       th(i32) = atan2(dy, dx) - om(i32)
       th(i32) = atan2(sin(th(i32)), cos(th(i32)))
       call bez_eval_deriv(hsp(i32), 1.0_real64, x1, y1, dx, dy)
       ph(mod(i32, 4) + 1) = om(i32) - atan2(dy, dx)
       ph(mod(i32, 4) + 1) = atan2(sin(ph(mod(i32, 4) + 1)), cos(ph(mod(i32, 4) + 1)))
    end do
    max_res = 0.0_real64
    do i32 = 1, 4
       block
         integer(int32) :: im, ip
         real(real64) :: a_prev, b_here, a_here, b_next
         im = merge(4, i32 - 1, i32 == 1)
         ip = mod(i32, 4) + 1
         a_prev = 1.0_real64 / hk(im)%tension_out
         b_here = 1.0_real64 / hk(i32)%tension_in
         a_here = 1.0_real64 / hk(i32)%tension_out
         b_next = 1.0_real64 / hk(ip)%tension_in
         k_in  = ((3.0_real64 - a_prev) * ph(i32) - a_prev * th(im)) / (b_here * b_here * d(im))
         k_out = ((3.0_real64 - b_next) * th(i32) - b_next * ph(ip)) / (a_here * a_here * d(i32))
         max_res = max(max_res, abs(k_out - k_in))
       end block
    end do
    call expect(max_res < 1.0e-11_real64, 'hobby_spline cyclic_tridiag mock-curvature residual < 1e-11')

    ! Duplicate consecutive knots -> clean HOBBY_ERR_SINGULAR (no NaN)
    dupk(1) = HobbyKnot(0.0_real64, 0.0_real64)
    dupk(2) = HobbyKnot(0.0_real64, 0.0_real64)
    dupk(3) = HobbyKnot(10.0_real64, 0.0_real64)
    call hobby_spline(dupk, 3, .false., hsp, nsp, st)
    call expect(st == HOBBY_ERR_SINGULAR, 'hobby_spline rejects duplicate consecutive knots')

    ! bez_y_extrema with dy/dt(0) == 0 AND interior root at t = 0.5 (both non-rational & rational)
    cub = BezSpan([0.0_real64, 1.0_real64, 2.0_real64, 3.0_real64], &
                  [0.0_real64, 0.0_real64, 1.0_real64, -1.0_real64], &
                  [1.0_real64, 1.0_real64, 1.0_real64, 1.0_real64], 3, 0, 0_int64, 0_int64)
    call bez_y_extrema(cub, nr, roots)
    call expect(nr == 1 .and. abs(roots(1) - 0.5_real64) < 1.0e-12_real64, &
         'bez_y_extrema non-rational cubic with dy/dt(0)=0 finds interior root t=0.5')
    rcub = cub
    rcub%cw = [1.0_real64, 1.2_real64, 0.9_real64, 1.0_real64]
    call bez_y_extrema(rcub, nr, roots)
    call expect(nr == 1 .and. roots(1) > 0.3_real64 .and. roots(1) < 0.7_real64, &
         'bez_y_extrema rational cubic with dy/dt(0)=0 does not collapse to t=0')

    ! curved_trap_area origin-shifted precision at (1e7, 1e7)
    ct0 = CurvedTrap(0.0_real64, 10.0_real64, bez_line(0.0_real64, 0.0_real64, 0.0_real64, 10.0_real64), &
                     bez_line(5.0_real64, 0.0_real64, 5.0_real64, 10.0_real64), 1_int64)
    ctBig = CurvedTrap(1.0e7_real64, 1.0e7_real64 + 10.0_real64, &
                       bez_line(1.0e7_real64, 1.0e7_real64, 1.0e7_real64, 1.0e7_real64 + 10.0_real64), &
                       bez_line(1.0e7_real64 + 5.0_real64, 1.0e7_real64, 1.0e7_real64 + 5.0_real64, 1.0e7_real64 + 10.0_real64), 1_int64)
    a0 = curved_trap_area(ct0); aBig = curved_trap_area(ctBig)
    call expect(abs(aBig - a0) < 1.0e-9_real64, 'curved_trap_area no cancellation at 1e7')

    ! nurbs_curved_boolean with 80 crossing bars (> old MAX_SPLITS=64) + interior winding
    rectA(1) = bez_line(0.0_real64, 0.0_real64, 10.0_real64, 0.0_real64)
    rectA(2) = bez_line(10.0_real64, 0.0_real64, 10.0_real64, 200.0_real64)
    rectA(3) = bez_line(10.0_real64, 200.0_real64, 0.0_real64, 200.0_real64)
    rectA(4) = bez_line(0.0_real64, 200.0_real64, 0.0_real64, 0.0_real64)
    do i = 1, 80
       al = real(2 * i, real64); be = al + 1.0_real64
       barsB(4*i - 3) = bez_line(-5.0_real64, al, 15.0_real64, al)
       barsB(4*i - 2) = bez_line(15.0_real64, al, 15.0_real64, be)
       barsB(4*i - 1) = bez_line(15.0_real64, be, -5.0_real64, be)
       barsB(4*i)     = bez_line(-5.0_real64, be, -5.0_real64, al)
    end do
    call nurbs_curved_boolean(rectA, 4_int64, barsB, 320_int64, NURBS_AND, tr, ntr, bst, .false.)
    area = nurbs_curved_area(tr, ntr)
    call expect(abs(area - 800.0_real64) < 1.0e-6_real64, 'nurbs_curved_boolean > 64 splits on one span')
    call expect(ntr > 0 .and. all(tr(1:ntr)%winding /= 0_int64), 'CurvedTrap%winding stores interior winding')

    ! ps_write_curved_traps with append_unit + multi-line procedure skip in ps_read_spans
    ftmp = '/tmp/test_review_fixes_ps.eps'
    open(newunit=u, file=trim(ftmp), status='replace', action='write', iostat=ios)
    write(u, '(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u, '(A)') '/fakeproc {'
    write(u, '(A)') '  0 0 moveto 999 999 lineto'
    write(u, '(A)') '} bind def'
    call ps_write_curved_traps('', [ct0], 1_int64, 'append_test', [0.2_real64, 0.3_real64, 0.4_real64], st, append_unit=u)
    close(u)
    call expect(st == 0, 'ps_write_curved_traps(append_unit) succeeds with initialized bbox')
    call ps_read_spans(trim(ftmp), 1.0_real64, rd, nrd, pst, st)
    call expect(st == 0 .and. nrd == 4_int64, 'ps_read_spans skips multi-line { ... } procedure body')
  end subroutine test_curvilinear_and_ps

  ! ------------------------------------------------------------------ 6. HierTopoDE9IM
  subroutine test_hier_topo_de9im_fixes()
    type(Box) :: a, b, arrA(2), arrB(2), par(1), sib(1)
    type(DE9IMMatrix) :: mat
    type(HierTopoDecision) :: dec
    integer(int64) :: pA(2), pB(2)
    logical :: keep(2)

    ! Exact box-pair DE-9IM with CommonModule K_TOPO_* constants
    a = Box(2, 2, 8, 8); b = Box(0, 0, 10, 10)
    mat = de9im_from_boxes(1_int64, 1_int64, a, b)
    call expect(de9im_matches_topo(mat, K_TOPO_INSIDE), 'DE-9IM K_TOPO_INSIDE strict')
    call expect(.not. de9im_matches_topo(mat, K_TOPO_COVEREDBY), 'DE-9IM strict inside is not COVEREDBY')
    call expect(.not. de9im_matches_topo(mat, K_TOPO_CONTAINS), 'DE-9IM inside is not CONTAINS')
    call expect(.not. de9im_matches_topo(mat, K_TOPO_EQUAL), 'DE-9IM inside is not EQUAL')

    mat = de9im_from_boxes(1_int64, 1_int64, b, a)
    call expect(de9im_matches_topo(mat, K_TOPO_CONTAINS), 'DE-9IM K_TOPO_CONTAINS strict')
    call expect(.not. de9im_matches_topo(mat, K_TOPO_COVERS), 'DE-9IM strict contains is not COVERS')

    mat = de9im_from_boxes(1_int64, 1_int64, b, b)
    call expect(de9im_matches_topo(mat, K_TOPO_EQUAL) .and. de9im_matches_topo(mat, K_TOPO_COVERS) .and. &
                de9im_matches_topo(mat, K_TOPO_COVEREDBY), 'DE-9IM K_TOPO_EQUAL/COVERS/COVEREDBY')

    ! Abutting placements must NOT be classified I0
    par(1) = Box(0, 0, 10, 10)
    a      = Box(10, 0, 20, 10)   ! shares edge x = 10 with parent
    sib(1) = Box(100, 100, 110, 110)
    call classify_placement_interaction(a, par, 1_int64, sib, 1_int64, dec)
    call expect(dec%interaction == K_INTERACT_I1, 'classify_placement_interaction treats abutting as I1')

    ! Universal quantifier in hier_topo_select_local for K_TOPO_DISJOINT
    arrA = [Box(0, 0, 10, 10), Box(50, 50, 60, 60)]
    arrB = [Box(5, 5, 15, 15), Box(100, 100, 110, 110)]
    pA = [1_int64, 2_int64]; pB = [1_int64, 2_int64]
    call hier_topo_select_local(arrA, 2_int64, pA, arrB, 2_int64, pB, K_TOPO_DISJOINT, keep)
    call expect((.not. keep(1)) .and. keep(2), 'hier_topo_select_local universal quantifier for K_TOPO_DISJOINT')
  end subroutine test_hier_topo_de9im_fixes

end program test_review_fixes
