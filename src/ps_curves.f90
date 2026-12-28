! File   : ps_curves.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Basic PostScript path I/O for the curvilinear engine: read `moveto/lineto/curveto`
!          paths straight into C2 rational Bezier spans (NurbsCurveModule%BezSpan) and write
!          spans, curved trapezoids and flattened outlines back as EPS. PostScript is the
!          natural interchange for C2 curves (its `curveto` is a cubic Bezier), so curve data
!          reaches MAGVIEWER and the offset regressions without a trapezoidation step, unlike
!          the DXF path (anyangle_ops%LoadDxfDesign), which flattens every curve to chords.
!          Modern idiomatic Fortran: iso_fortran_env, pure where possible, no class(...),
!          no allocatable components in POD structs (Intel ifx OpenMP-safe).
module PsCurvesModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64, error_unit
  use NurbsCurveModule, only: BezSpan, CurvedTrap, bez_eval, bez_eval_deriv, bez_reverse, bez_aabb
  implicit none
  private

  public :: PsReadStats
  public :: ps_read_spans, ps_write_spans, ps_write_curved_traps
  public :: ps_flatten_span, ps_flatten_tol_for_scale
  public :: PS_POINTS_PER_INCH, PS_UM_PER_POINT

  !> PostScript user space: 72 units to the inch.
  real(real64), parameter :: PS_POINTS_PER_INCH = 72.0_real64
  !> Microns in one PostScript point, for drawings laid out in physical units.
  real(real64), parameter :: PS_UM_PER_POINT = 25400.0_real64 / 72.0_real64

  integer(int32), parameter :: PS_STACK = 64        ! operand stack depth (paths need 6)
  integer(int32), parameter :: PS_GSAVE = 32        ! graphics state stack depth
  integer(int32), parameter :: PS_FILL_RUN = 4096   ! subpaths per fill when writing curved traps

  !> What a read found. `nsubpaths` counts `moveto`s, `nclosed` the `closepath`s.
  type :: PsReadStats
     integer(int64) :: nspans    = 0_int64
     integer(int64) :: nlines    = 0_int64
     integer(int64) :: ncurves   = 0_int64
     integer(int64) :: nsubpaths = 0_int64
     integer(int64) :: nclosed   = 0_int64
     integer(int64) :: ntokens   = 0_int64
     integer(int64) :: nunknown  = 0_int64         ! operators ignored
     logical        :: have_bbox = .false.
     real(real64)   :: bbox(4)   = 0.0_real64      ! llx lly urx ury, as declared
  end type PsReadStats

  !> Graphics state: the 2 x 3 current transformation matrix, applied as
  !> x' = a x + c y + e, y' = b x + d y + f.
  type :: PsCtm
     real(real64) :: a = 1.0_real64, b = 0.0_real64, c = 0.0_real64
     real(real64) :: d = 1.0_real64, e = 0.0_real64, f = 0.0_real64
  end type PsCtm

contains

  !> Map a device point through the CTM.
  pure subroutine ctm_apply(m, x, y, ox, oy)
    type(PsCtm),  intent(in)  :: m
    real(real64), intent(in)  :: x, y
    real(real64), intent(out) :: ox, oy
    ox = m%a * x + m%c * y + m%e
    oy = m%b * x + m%d * y + m%f
  end subroutine ctm_apply

  !> Is `s` a PostScript number? (integer, real or exponent form)
  pure logical function ps_is_number(s) result(yes)
    character(len=*), intent(in) :: s
    integer(int32) :: i, n, ndig
    yes = .false.
    n = len_trim(s)
    if (n == 0) return
    ndig = 0
    do i = 1, n
       select case (s(i:i))
       case ('0':'9')
          ndig = ndig + 1
       case ('+', '-', '.', 'e', 'E')
          continue
       case default
          return
       end select
    end do
    yes = (ndig > 0)
  end function ps_is_number

  !> Append one span, growing the array geometrically.
  subroutine push_span(sp, n, s)
    type(BezSpan), allocatable, intent(inout) :: sp(:)
    integer(int64),             intent(inout) :: n
    type(BezSpan),              intent(in)    :: s
    type(BezSpan), allocatable :: tmp(:)
    integer(int64) :: cap
    if (.not. allocated(sp)) allocate(sp(256))
    cap = int(size(sp), int64)
    if (n >= cap) then
       allocate(tmp(2 * cap))
       tmp(1:n) = sp(1:n)
       call move_alloc(tmp, sp)
    end if
    n = n + 1
    sp(n) = s
  end subroutine push_span

  !> A degree-1 span from (x0,y0) to (x1,y1), tagged with its subpath.
  pure type(BezSpan) function ps_line(x0, y0, x1, y1, owner) result(s)
    real(real64),   intent(in) :: x0, y0, x1, y1
    integer(int64), intent(in) :: owner
    s%cx = [x0, x1, 0.0_real64, 0.0_real64]
    s%cy = [y0, y1, 0.0_real64, 0.0_real64]
    s%cw = 1.0_real64
    s%degree = 1
    s%flags = 0
    s%owner = owner
    s%band = 0_int64
  end function ps_line

  !> A cubic span through the four control points, tagged with its subpath.
  pure type(BezSpan) function ps_cubic(x0, y0, x1, y1, x2, y2, x3, y3, owner) result(s)
    real(real64),   intent(in) :: x0, y0, x1, y1, x2, y2, x3, y3
    integer(int64), intent(in) :: owner
    s%cx = [x0, x1, x2, x3]
    s%cy = [y0, y1, y2, y3]
    s%cw = 1.0_real64
    s%degree = 3
    s%flags = 0
    s%owner = owner
    s%band = 0_int64
  end function ps_cubic

  !> Read the path operators of a PostScript / EPS file into Bezier spans.
  !>
  !> Understood: newpath moveto rmoveto lineto rlineto curveto rcurveto closepath and the one-letter
  !> abbreviations m / l / c / h / f / s that EPS prologues (this writer's included) bind to them, the painting
  !> operators (fill eofill stroke clip, which only end the current path), gsave grestore, and
  !> translate scale rotate concat-free CTM changes. `%%BoundingBox` is recorded. Every other
  !> operator, procedure body `{ ... }`, string and name is skipped, and counted in `nunknown`;
  !> that is enough for the output of plotting tools and for hand-written test cases, and is the
  !> same scope as the DXF reader's (entities it knows, the rest ignored).
  !>
  !> `scale_out` multiplies the coordinates after the CTM (pass PS_UM_PER_POINT for a drawing in
  !> points that should come out in microns; 1 keeps PostScript user units). Each span's `owner`
  !> is its subpath index, counted from 1, so a caller can tell outer loops from holes.
  subroutine ps_read_spans(path, scale_out, spans, nspans, st, status)
    character(len=*),           intent(in)  :: path
    real(real64),               intent(in)  :: scale_out
    type(BezSpan), allocatable, intent(out) :: spans(:)
    integer(int64),             intent(out) :: nspans
    type(PsReadStats),          intent(out) :: st
    integer(int32),             intent(out) :: status

    character(len=4096) :: line
    character(len=256)  :: tok
    real(real64) :: stk(PS_STACK)
    type(PsCtm)  :: ctm, gs(PS_GSAVE)
    integer(int32) :: u, ios, ns, ngs, i, j, n, p, depth
    real(real64) :: cx, cy, sx, sy, px(3), py(3), ux, uy, ang, ca, sa, t
    logical :: have_cur, have_start, in_string, sub_reflected
    integer(int64) :: owner, sub_start
    type(PsCtm) :: m

    nspans = 0_int64
    st = PsReadStats()
    status = 0
    ns = 0; ngs = 0
    ctm = PsCtm()
    cx = 0.0_real64; cy = 0.0_real64; sx = 0.0_real64; sy = 0.0_real64
    have_cur = .false.; have_start = .false.
    in_string = .false.; depth = 0
    owner = 0_int64
    sub_start = 1_int64
    sub_reflected = .false.
    allocate(spans(256))

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
       write(error_unit,'(A,A)') 'ERROR: cannot open PostScript file ', trim(path)
       status = 1
       return
    end if

    do
       read(u, '(A)', iostat=ios) line
       if (ios /= 0) exit
       n = len_trim(line)
       if (n == 0) cycle

       ! Comments: only %%BoundingBox carries information we want.
       if (n >= 2 .and. .not. in_string) then
          if (line(1:2) == '%%') then
             if (index(line, '%%BoundingBox:') == 1) then
                if (index(line, '(atend)') == 0) then
                   read(line(15:), *, iostat=ios) st%bbox(1), st%bbox(2), st%bbox(3), st%bbox(4)
                   st%have_bbox = (ios == 0)
                end if
             end if
             cycle
          end if
       end if
       if (.not. in_string) then
          p = index(line, '%')
          if (p > 0) n = p - 1                   ! strip a trailing comment
       end if
       if (n <= 0) cycle

       i = 1
       do while (i <= n)
          ! Continue multi-line strings or procedure bodies across lines
          if (in_string) then
             if (line(i:i) == achar(92)) then
                i = i + 2
             else if (line(i:i) == ')') then
                in_string = .false.; i = i + 1
             else
                i = i + 1
             end if
             cycle
          end if
          if (depth > 0) then
             if (line(i:i) == '{') then
                depth = depth + 1
             else if (line(i:i) == '}') then
                depth = depth - 1
             else if (line(i:i) == '(') then
                in_string = .true.
             end if
             i = i + 1
             cycle
          end if
          ! skip separators
          do while (i <= n)
             if (line(i:i) == ' ' .or. line(i:i) == char(9)) then
                i = i + 1
             else
                exit
             end if
          end do
          if (i > n) exit

          ! strings and procedure bodies are not path data: skip them whole
          select case (line(i:i))
          case ('(')
             in_string = .true.
             i = i + 1
             cycle
          case ('{')
             depth = 1
             i = i + 1
             cycle
          case ('[', ']', '}')
             i = i + 1
             cycle
          case ('/')                              ! a literal name: /Helvetica
             do while (i <= n)
                if (line(i:i) == ' ' .or. line(i:i) == char(9)) exit
                i = i + 1
             end do
             cycle
          end select

          j = i
          do while (j <= n)
             if (line(j:j) == ' ' .or. line(j:j) == char(9)) exit
             j = j + 1
          end do
          tok = line(i:j - 1)
          i = j
          st%ntokens = st%ntokens + 1_int64

          if (ps_is_number(tok)) then
             read(tok, *, iostat=ios) t
             if (ios /= 0) cycle
             if (ns < PS_STACK) then
                ns = ns + 1
                stk(ns) = t
             else                                 ! deeper than any path operator needs
                stk(1:PS_STACK - 1) = stk(2:PS_STACK)
                stk(PS_STACK) = t
             end if
             cycle
          end if

          select case (trim(tok))
          case ('newpath')
             call finish_subpath(spans, sub_start, nspans, sub_reflected, .false.)
             have_cur = .false.; have_start = .false.; ns = 0
          case ('moveto', 'rmoveto', 'm')
             call finish_subpath(spans, sub_start, nspans, sub_reflected, .false.)
             if (ns >= 2) then
                ux = stk(ns - 1); uy = stk(ns)
                if (trim(tok) == 'rmoveto' .and. have_cur) then
                   call ctm_apply(ctm, ux, uy, px(1), py(1))
                   call ctm_apply(ctm, 0.0_real64, 0.0_real64, sx, sy)   ! the CTM's own origin
                   cx = cx + (px(1) - sx) * scale_out
                   cy = cy + (py(1) - sy) * scale_out
                else
                   call ctm_apply(ctm, ux, uy, px(1), py(1))
                   cx = px(1) * scale_out; cy = py(1) * scale_out
                end if
                sx = cx; sy = cy
                have_cur = .true.; have_start = .true.
                owner = owner + 1_int64
                sub_start = nspans + 1_int64
                sub_reflected = (ctm%a * ctm%d - ctm%b * ctm%c < 0.0_real64)
                st%nsubpaths = st%nsubpaths + 1_int64
             end if
             ns = 0
          case ('lineto', 'rlineto', 'l')
             if (ns >= 2 .and. have_cur) then
                call rel_or_abs(ctm, scale_out, trim(tok) == 'rlineto', cx, cy, stk(ns - 1), stk(ns), ux, uy)
                if (ux /= cx .or. uy /= cy) then
                   call push_span(spans, nspans, ps_line(cx, cy, ux, uy, owner))
                   st%nlines = st%nlines + 1_int64
                end if
                cx = ux; cy = uy
             end if
             ns = 0
          case ('curveto', 'rcurveto', 'c')
             if (ns >= 6 .and. have_cur) then
                do p = 1, 3
                   call rel_or_abs(ctm, scale_out, trim(tok) == 'rcurveto', cx, cy, &
                                   stk(ns - 7 + 2 * p), stk(ns - 6 + 2 * p), px(p), py(p))
                end do
                call push_span(spans, nspans, &
                     ps_cubic(cx, cy, px(1), py(1), px(2), py(2), px(3), py(3), owner))
                st%ncurves = st%ncurves + 1_int64
                cx = px(3); cy = py(3)
             end if
             ns = 0
          case ('closepath', 'h')
             if (have_start .and. have_cur) then
                if (cx /= sx .or. cy /= sy) then
                   call push_span(spans, nspans, ps_line(cx, cy, sx, sy, owner))
                   st%nlines = st%nlines + 1_int64
                end if
                cx = sx; cy = sy
                st%nclosed = st%nclosed + 1_int64
                call finish_subpath(spans, sub_start, nspans, sub_reflected, .true.)
             end if
             ns = 0
          case ('fill', 'eofill', 'stroke', 'clip', 'eoclip', 'f', 's')
             call finish_subpath(spans, sub_start, nspans, sub_reflected, .false.)
             have_cur = .false.; have_start = .false.; ns = 0
          case ('gsave')
             if (ngs < PS_GSAVE) then
                ngs = ngs + 1
                gs(ngs) = ctm
             end if
             ns = 0
          case ('grestore')
             if (ngs > 0) then
                ctm = gs(ngs)
                ngs = ngs - 1
             end if
             ns = 0
          case ('translate')
             if (ns >= 2) then
                call ctm_apply(ctm, stk(ns - 1), stk(ns), ux, uy)
                ctm%e = ux; ctm%f = uy
             end if
             ns = 0
          case ('scale')
             if (ns >= 2) then
                ctm%a = ctm%a * stk(ns - 1); ctm%b = ctm%b * stk(ns - 1)
                ctm%c = ctm%c * stk(ns);     ctm%d = ctm%d * stk(ns)
                if (have_cur .and. nspans < sub_start) &
                     sub_reflected = (ctm%a * ctm%d - ctm%b * ctm%c < 0.0_real64)
             end if
             ns = 0
          case ('rotate')
             if (ns >= 1) then
                ang = stk(ns) * acos(-1.0_real64) / 180.0_real64
                ca = cos(ang); sa = sin(ang)
                m = ctm
                ctm%a = m%a * ca + m%c * sa
                ctm%b = m%b * ca + m%d * sa
                ctm%c = -m%a * sa + m%c * ca
                ctm%d = -m%b * sa + m%d * ca
             end if
             ns = 0
          case default
             st%nunknown = st%nunknown + 1_int64
             ns = 0
          end select
       end do
    end do
    call finish_subpath(spans, sub_start, nspans, sub_reflected, .false.)
    close(u)
    st%nspans = nspans
  end subroutine ps_read_spans

  !> Reverse spans(lo:hi) in place and reverse each span's parameterization, restoring
  !> CCW/CW loop orientation after a reflecting CTM (det(CTM) < 0, e.g. `-1 1 scale`).
  pure subroutine reverse_subpath(sp, lo, hi)
    type(BezSpan),  intent(inout) :: sp(:)
    integer(int64), intent(in)    :: lo, hi
    integer(int64) :: a, b
    type(BezSpan)  :: tmp
    if (lo > hi) return
    a = lo; b = hi
    do while (a < b)
       tmp   = bez_reverse(sp(a))
       sp(a) = bez_reverse(sp(b))
       sp(b) = tmp
       a = a + 1_int64; b = b - 1_int64
    end do
    if (a == b) sp(a) = bez_reverse(sp(a))
  end subroutine reverse_subpath

  !> Finalize the current subpath: if constructed under a reflecting CTM and closed
  !> (explicitly via closepath or geometrically), reverse its span order so outward
  !> normals remain consistent for subsequent nurbs_offset / Boolean operations.
  pure subroutine finish_subpath(sp, sub_start, nspans, reflected, closed_flag)
    type(BezSpan),  intent(inout) :: sp(:)
    integer(int64), intent(inout) :: sub_start
    integer(int64), intent(in)    :: nspans
    logical,        intent(inout) :: reflected
    logical,        intent(in)    :: closed_flag
    type(BezSpan) :: s0, s1
    logical :: is_closed
    if (reflected .and. nspans >= sub_start) then
       s0 = sp(sub_start); s1 = sp(nspans)
       is_closed = closed_flag .or. &
            (hypot(s1%cx(s1%degree + 1) - s0%cx(1), s1%cy(s1%degree + 1) - s0%cy(1)) <= 1.0e-9_real64)
       if (is_closed) call reverse_subpath(sp, sub_start, nspans)
    end if
    reflected = .false.
    sub_start = nspans + 1_int64
  end subroutine finish_subpath

  !> One path coordinate pair, absolute or relative to the current point.
  pure subroutine rel_or_abs(ctm, scale_out, relative, cx, cy, ux, uy, ox, oy)
    type(PsCtm),  intent(in)  :: ctm
    real(real64), intent(in)  :: scale_out, cx, cy, ux, uy
    logical,      intent(in)  :: relative
    real(real64), intent(out) :: ox, oy
    real(real64) :: x, y, x0, y0
    call ctm_apply(ctm, ux, uy, x, y)
    if (relative) then
       call ctm_apply(ctm, 0.0_real64, 0.0_real64, x0, y0)       ! direction only: drop the origin
       ox = cx + (x - x0) * scale_out
       oy = cy + (y - y0) * scale_out
    else
       ox = x * scale_out
       oy = y * scale_out
    end if
  end subroutine rel_or_abs

  !> A chord tolerance in user units for a view of `um_per_px` microns to the pixel: half a pixel
  !> of sagitta, which is what MAGVIEWER needs to draw a curve that reads as smooth.
  pure real(real64) function ps_flatten_tol_for_scale(um_per_px) result(tol)
    real(real64), intent(in) :: um_per_px
    tol = max(1.0e-9_real64, 0.5_real64 * um_per_px)
  end function ps_flatten_tol_for_scale

  !> Flatten one span to a polyline whose sagitta is at most `tol`, writing `npts` points into
  !> `xy(1:2, :)` (the start point included, the end point last). Uniform in the parameter, with
  !> the count from the control polygon's deviation from the chord: for a cubic that deviation
  !> bounds the error, and the count then falls as 1 / sqrt(tol), which is the usual rule.
  pure subroutine ps_flatten_span(s, tol, xy, npts, maxpts)
    type(BezSpan), intent(in)  :: s
    real(real64),  intent(in)  :: tol
    real(real64),  intent(out) :: xy(:, :)
    integer(int32), intent(out) :: npts
    integer(int32), intent(in) :: maxpts
    real(real64) :: dev, d1, d2, x, y, t, ax, ay, bx, by
    integer(int32) :: nseg, i
    if (s%degree <= 1) then
       npts = min(2, maxpts)
       if (npts >= 1) then
          xy(1, 1) = s%cx(1); xy(2, 1) = s%cy(1)
       end if
       if (npts >= 2) then
          xy(1, 2) = s%cx(2); xy(2, 2) = s%cy(2)
       end if
       return
    end if
    ax = s%cx(1); ay = s%cy(1)
    bx = s%cx(s%degree + 1); by = s%cy(s%degree + 1)
    ! Control-point distance to chord segment + sampled curve deviations (handles collinear
    ! fold-backs, S-curves, and rational weights safely).
    d1 = point_seg_dist(s%cx(2), s%cy(2), ax, ay, bx, by)
    d2 = 0.0_real64
    if (s%degree >= 3) d2 = point_seg_dist(s%cx(3), s%cy(3), ax, ay, bx, by)
    dev = max(d1, d2)
    do i = 1, 3
       call bez_eval(s, 0.25_real64 * real(i, real64), x, y)
       dev = max(dev, 2.0_real64 * point_seg_dist(x, y, ax, ay, bx, by))
    end do
    if (dev <= tol) then
       nseg = 1
    else
       nseg = max(1, min(maxpts - 1, int(ceiling(sqrt(0.75_real64 * dev / max(tol, 1.0e-12_real64))), int32)))
    end if
    npts = min(nseg + 1, maxpts)
    do i = 1, npts
       t = real(i - 1, real64) / real(max(npts - 1, 1), real64)
       call bez_eval(s, t, x, y)
       xy(1, i) = x; xy(2, i) = y
    end do
  end subroutine ps_flatten_span

  !> Distance of (px,py) from the closed chord segment [(ax,ay), (bx,by)].
  pure real(real64) function point_seg_dist(px, py, ax, ay, bx, by) result(d)
    real(real64), intent(in) :: px, py, ax, ay, bx, by
    real(real64) :: ux, uy, l2, proj
    ux = bx - ax; uy = by - ay
    l2 = ux * ux + uy * uy
    if (l2 <= 1.0e-30_real64) then
       d = hypot(px - ax, py - ay)
    else
       proj = max(0.0_real64, min(1.0_real64, ((px - ax) * ux + (py - ay) * uy) / l2))
       d = hypot(px - (ax + proj * ux), py - (ay + proj * uy))
    end if
  end function point_seg_dist

  !> EPS prologue with the usual one-letter path operators.
  subroutine ps_prologue(u, bbox, title)
    integer(int32),   intent(in) :: u
    real(real64),     intent(in) :: bbox(4)
    character(len=*), intent(in) :: title
    write(u,'(A)') '%!PS-Adobe-3.0 EPSF-3.0'
    write(u,'(A,A)') '%%Creator: MAGPARSER ps_curves.f90 - ', trim(title)
    write(u,'(A,4(1X,I0))') '%%BoundingBox:', int(floor(bbox(1))), int(floor(bbox(2))), &
         int(ceiling(bbox(3))), int(ceiling(bbox(4)))
    write(u,'(A,4(1X,F0.3))') '%%HiResBoundingBox:', bbox(1), bbox(2), bbox(3), bbox(4)
    write(u,'(A)') '%%EndComments'
    write(u,'(A)') '/m { moveto } bind def'
    write(u,'(A)') '/l { lineto } bind def'
    write(u,'(A)') '/c { curveto } bind def'
    write(u,'(A)') '/h { closepath } bind def'
    write(u,'(A)') '/f { fill } bind def'
    write(u,'(A)') '/s { stroke } bind def'
  end subroutine ps_prologue

  !> Bounding box of spans, grown by `pad`.
  pure subroutine spans_bbox(spans, n, pad, bbox)
    type(BezSpan),  intent(in)  :: spans(:)
    integer(int64), intent(in)  :: n
    real(real64),   intent(in)  :: pad
    real(real64),   intent(out) :: bbox(4)
    integer(int64) :: i
    real(real64) :: x0, y0, x1, y1
    bbox = [huge(0.0_real64), huge(0.0_real64), -huge(0.0_real64), -huge(0.0_real64)]
    do i = 1, n
       call bez_aabb(spans(i), x0, y0, x1, y1)
       bbox(1) = min(bbox(1), x0); bbox(2) = min(bbox(2), y0)
       bbox(3) = max(bbox(3), x1); bbox(4) = max(bbox(4), y1)
    end do
    if (n <= 0) bbox = [0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64]
    bbox(1) = bbox(1) - pad; bbox(2) = bbox(2) - pad
    bbox(3) = bbox(3) + pad; bbox(4) = bbox(4) + pad
  end subroutine spans_bbox

  !> Write one subpath's spans as a PostScript path (they must already be in order).
  subroutine write_path(u, spans, i0, i1)
    integer(int32), intent(in) :: u
    type(BezSpan),  intent(in) :: spans(:)
    integer(int64), intent(in) :: i0, i1
    integer(int64) :: i
    real(real64) :: x, y
    call bez_eval(spans(i0), 0.0_real64, x, y)
    write(u,'(2(F0.4,1X),A)') x, y, 'm'
    do i = i0, i1
       if (spans(i)%degree <= 1) then
          write(u,'(2(F0.4,1X),A)') spans(i)%cx(2), spans(i)%cy(2), 'l'
       else if (spans(i)%degree == 2) then        ! raise to cubic for PostScript
          write(u,'(6(F0.4,1X),A)') &
               spans(i)%cx(1) + 2.0_real64 / 3.0_real64 * (spans(i)%cx(2) - spans(i)%cx(1)), &
               spans(i)%cy(1) + 2.0_real64 / 3.0_real64 * (spans(i)%cy(2) - spans(i)%cy(1)), &
               spans(i)%cx(3) + 2.0_real64 / 3.0_real64 * (spans(i)%cx(2) - spans(i)%cx(3)), &
               spans(i)%cy(3) + 2.0_real64 / 3.0_real64 * (spans(i)%cy(2) - spans(i)%cy(3)), &
               spans(i)%cx(3), spans(i)%cy(3), 'c'
       else
          write(u,'(6(F0.4,1X),A)') spans(i)%cx(2), spans(i)%cy(2), spans(i)%cx(3), spans(i)%cy(3), &
               spans(i)%cx(4), spans(i)%cy(4), 'c'
       end if
    end do
  end subroutine write_path

  !> Write spans as EPS, one path per `owner` run, stroked (and optionally filled).
  !> A rational span (weights not all 1) is written through its flattened polyline, since
  !> PostScript has no rational `curveto`; everything else keeps its control points exactly.
  subroutine ps_write_spans(path, spans, nspans, title, rgb, fill, width, status, append_unit)
    character(len=*),  intent(in)  :: path
    type(BezSpan),     intent(in)  :: spans(:)
    integer(int64),    intent(in)  :: nspans
    character(len=*),  intent(in)  :: title
    real(real64),      intent(in)  :: rgb(3)
    logical,           intent(in)  :: fill
    real(real64),      intent(in)  :: width
    integer(int32),    intent(out) :: status
    integer(int32), intent(in), optional :: append_unit

    integer(int32) :: u, ios
    integer(int64) :: i, i0
    real(real64) :: bbox(4)
    logical :: own_unit

    status = 0
    own_unit = .not. present(append_unit)
    if (own_unit) then
       open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
       if (ios /= 0) then
          write(error_unit,'(A,A)') 'ERROR: cannot write PostScript file ', trim(path)
          status = 1
          return
       end if
       call spans_bbox(spans, nspans, 0.0_real64, bbox)
       call spans_bbox(spans, nspans, 0.02_real64 * max(1.0_real64, bbox(3) - bbox(1), bbox(4) - bbox(2)), bbox)
       call ps_prologue(u, bbox, title)
    else
       u = append_unit
    end if

    write(u,'(A,A)') '% ', trim(title)
    write(u,'(3(F0.4,1X),A)') rgb(1), rgb(2), rgb(3), 'setrgbcolor'
    write(u,'(F0.4,1X,A)') width, 'setlinewidth'
    write(u,'(A)') '1 setlinejoin 1 setlinecap'

    i0 = 1
    do i = 1, nspans
       if (i == nspans) then
          call emit_run(u, spans, i0, i, fill)
       else if (spans(i + 1)%owner /= spans(i)%owner) then
          call emit_run(u, spans, i0, i, fill)
          i0 = i + 1
       end if
    end do

    if (own_unit) then
       write(u,'(A)') 'showpage'
       close(u)
    end if

  contains

    subroutine emit_run(uu, sp, a, b, do_fill)
      integer(int32), intent(in) :: uu
      type(BezSpan),  intent(in) :: sp(:)
      integer(int64), intent(in) :: a, b
      logical,        intent(in) :: do_fill
      integer(int64) :: q
      real(real64) :: sx0, sy0, sx1, sy1, span_sz
      write(uu,'(A)') 'newpath'
      ! Emit each span natively (line/quadratic->cubic/cubic) and flatten only rational spans
      call bez_eval(sp(a), 0.0_real64, sx0, sy0)
      write(uu,'(2(F0.4,1X),A)') sx0, sy0, 'm'
      do q = a, b
         call bez_aabb(sp(q), sx0, sy0, sx1, sy1)
         span_sz = max(1.0_real64, sx1 - sx0, sy1 - sy0)
         call write_seg(uu, sp(q), 1.0e-3_real64 * span_sz)
      end do
      if (do_fill) then
         write(uu,'(A)') 'gsave f grestore s'
      else
         write(uu,'(A)') 's'
      end if
    end subroutine emit_run

  end subroutine ps_write_spans

  !> Write curved trapezoids as filled EPS paths: the left curve upward, a cap to the right
  !> curve's top, the right curve downward, and a closing cap. This is for checking a result
  !> by eye; MAGVIEWER draws the same traps from memory, with no file in between.
  subroutine ps_write_curved_traps(path, traps, ntraps, title, rgb, status, append_unit)
    character(len=*), intent(in)  :: path
    type(CurvedTrap), intent(in)  :: traps(:)
    integer(int64),   intent(in)  :: ntraps
    character(len=*), intent(in)  :: title
    real(real64),     intent(in)  :: rgb(3)
    integer(int32),   intent(out) :: status
    integer(int32), intent(in), optional :: append_unit

    type(BezSpan) :: run(2)
    integer(int32) :: u, ios, nsub
    integer(int64) :: i
    real(real64) :: bbox(4), x0, y0, x1, y1, rx1, ry1, flat_tol
    logical :: own_unit

    status = 0
    bbox = [huge(0.0_real64), huge(0.0_real64), -huge(0.0_real64), -huge(0.0_real64)]
    do i = 1, ntraps
       call bez_aabb(traps(i)%left, x0, y0, x1, y1)
       bbox(1) = min(bbox(1), x0); bbox(2) = min(bbox(2), y0)
       bbox(3) = max(bbox(3), x1); bbox(4) = max(bbox(4), y1)
       call bez_aabb(traps(i)%right, x0, y0, x1, y1)
       bbox(1) = min(bbox(1), x0); bbox(2) = min(bbox(2), y0)
       bbox(3) = max(bbox(3), x1); bbox(4) = max(bbox(4), y1)
    end do
    if (ntraps <= 0) bbox = [0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64]
    own_unit = .not. present(append_unit)
    if (own_unit) then
       open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
       if (ios /= 0) then
          write(error_unit,'(A,A)') 'ERROR: cannot write PostScript file ', trim(path)
          status = 1
          return
       end if
       call ps_prologue(u, bbox, title)
    else
       u = append_unit
    end if

    flat_tol = 1.0e-4_real64 * max(1.0_real64, max(bbox(3) - bbox(1), bbox(4) - bbox(2)))
    write(u,'(A,A)') '% ', trim(title)
    write(u,'(3(F0.4,1X),A)') rgb(1), rgb(2), rgb(3), 'setrgbcolor'
    ! One path for a run of traps, then one fill: abutting slabs filled separately leave hairline
    ! seams where they touch, because each is antialiased against the background on its own.
    nsub = 0
    if (ntraps > 0) write(u,'(A)') 'newpath'
    do i = 1, ntraps
       ! Both sides upward, whatever orientation the engine left them in: otherwise the subpath
       ! crosses itself and the nonzero fill rule drops the slab.
       run(1) = up_span(traps(i)%left)
       run(2) = up_span(traps(i)%right)
       call bez_eval(run(1), 0.0_real64, x0, y0)
       call bez_eval(run(2), 1.0_real64, rx1, ry1)
       write(u,'(2(F0.4,1X),A)') x0, y0, 'm'
       call write_seg(u, run(1), flat_tol)
       write(u,'(2(F0.4,1X),A)') rx1, ry1, 'l'
       call write_seg(u, bez_reverse(run(2)), flat_tol)
       write(u,'(A)') 'h'
       nsub = nsub + 1
       if (nsub >= PS_FILL_RUN .and. i < ntraps) then       ! keep any one path within reach of old RIPs
          write(u,'(A)') 'f'
          write(u,'(A)') 'newpath'
          nsub = 0
       end if
    end do
    if (ntraps > 0) write(u,'(A)') 'f' 

    if (own_unit) then
       write(u,'(A)') 'showpage'
       close(u)
    end if
  end subroutine ps_write_curved_traps

  !> One span as a path segment after its start point: exact for lines, degree-2 integral
  !> quadratics (degree-elevated to cubic), and degree-3 integral cubics; flattened only for rational spans.
  subroutine write_seg(u, s, tol)
    integer(int32), intent(in) :: u
    type(BezSpan),  intent(in) :: s
    real(real64),   intent(in) :: tol
    real(real64) :: xy(2, 256), q1x, q1y, q2x, q2y
    integer(int32) :: npts, k
    if (s%degree <= 1) then
       write(u,'(2(F0.4,1X),A)') s%cx(2), s%cy(2), 'l'
    else if (s%degree == 2 .and. all(s%cw(1:3) == 1.0_real64)) then
       ! Exact degree elevation of quadratic Bezier (P0, P1, P2) to PostScript cubic (P0, Q1, Q2, P2)
       q1x = s%cx(1) + (2.0_real64 / 3.0_real64) * (s%cx(2) - s%cx(1))
       q1y = s%cy(1) + (2.0_real64 / 3.0_real64) * (s%cy(2) - s%cy(1))
       q2x = s%cx(3) + (2.0_real64 / 3.0_real64) * (s%cx(2) - s%cx(3))
       q2y = s%cy(3) + (2.0_real64 / 3.0_real64) * (s%cy(2) - s%cy(3))
       write(u,'(6(F0.4,1X),A)') q1x, q1y, q2x, q2y, s%cx(3), s%cy(3), 'c'
    else if (s%degree == 3 .and. all(s%cw(1:4) == 1.0_real64)) then
       write(u,'(6(F0.4,1X),A)') s%cx(2), s%cy(2), s%cx(3), s%cy(3), s%cx(4), s%cy(4), 'c'
    else
       call ps_flatten_span(s, tol, xy, npts, 256)
       do k = 2, npts
          write(u,'(2(F0.4,1X),A)') xy(1, k), xy(2, k), 'l'
       end do
    end if
  end subroutine write_seg

  !> The span oriented so that it runs upward in y.
  pure type(BezSpan) function up_span(s) result(o)
    type(BezSpan), intent(in) :: s
    if (s%cy(1) <= s%cy(s%degree + 1)) then
       o = s
    else
       o = bez_reverse(s)
    end if
  end function up_span

end module PsCurvesModule
