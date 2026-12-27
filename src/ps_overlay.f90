! File   : ps_overlay.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: PostScript curves in MAGVIEWER, drawn as curves.
!
! MAGVIEWER is ours, so a curve does not have to be reduced to a file of slabs before it can be
! looked at. This module keeps the rational Bezier spans of a PostScript path exactly as
! `ps_read_spans` produced them and flattens them anew for every frame, at the tolerance the
! current zoom deserves (ps_flatten_tol_for_scale): zoom in and the same curve is redrawn finer,
! with no loss of what it is. The offset is computed the same way, in memory, by nurbs_offset on
! the spans themselves -- there is no DXF or trapezoid file anywhere in the path from the curve to
! the screen, which is the point of having the curvilinear engine inside the viewer.
!
! Used by magviewer.f90: `--ps FILE.ps` loads an overlay, `c` draws it, `v` draws its offset, and
! `[` / `]` change the offset distance. ps_overlay_report prints the same information headlessly,
! which is how the offset is checked without a window.
module PsOverlayModule
  use, intrinsic :: iso_fortran_env, only: real64, int32, int64
  use, intrinsic :: iso_c_binding,   only: c_double, c_int, c_float
  use NurbsCurveModule, only: BezSpan, CurvedTrap, bez_eval, bez_aabb, curved_trap_area
  use NurbsBoolModule,  only: nurbs_offset, NurbsBoolStats
  use PsCurvesModule,   only: ps_read_spans, PsReadStats, ps_flatten_span, ps_flatten_tol_for_scale
  implicit none
  private

  public :: ps_overlay_load, ps_overlay_loaded, ps_overlay_bbox, ps_overlay_draw
  public :: ps_overlay_set_offset, ps_overlay_offset_distance, ps_overlay_bump_offset
  public :: ps_overlay_report, ps_overlay_nspans, ps_overlay_ntraps

  interface
     subroutine viewer_gfx_set_color(r, g, b, a) bind(C, name="viewer_gfx_set_color")
       import :: c_float
       real(c_float), value :: r, g, b, a
     end subroutine viewer_gfx_set_color
     subroutine viewer_gfx_draw_triangles(xy, ntri) bind(C, name="viewer_gfx_draw_triangles")
       import :: c_double, c_int
       real(c_double), intent(in) :: xy(*)
       integer(c_int), value :: ntri
     end subroutine viewer_gfx_draw_triangles
     subroutine viewer_gfx_draw_line_loop(xy, n, width) bind(C, name="viewer_gfx_draw_line_loop")
       import :: c_double, c_int, c_float
       real(c_double), intent(in) :: xy(*)
       integer(c_int), value :: n
       real(c_float), value :: width
     end subroutine viewer_gfx_draw_line_loop
  end interface

  integer(int32), parameter :: PS_FLAT_MAX = 256      ! points one span is flattened to, at most

  type(BezSpan),    allocatable :: g_spans(:)
  type(CurvedTrap), allocatable :: g_traps(:)
  integer(int64) :: g_ns = 0_int64, g_nt = 0_int64
  real(real64)   :: g_off = 0.0_real64                ! offset distance in user units, 0: none computed
  real(real64)   :: g_bb(4) = [0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64]
  real(real64)   :: g_scale = 1.0_real64              ! user units a PostScript point, as the caller asked
  character(len=512) :: g_path = ''

contains

  !> Read a PostScript or EPS file into spans. `status` is ps_read_spans's, 0 on success.
  subroutine ps_overlay_load(path, scale, status, nspans)
    character(len=*), intent(in)  :: path
    real(real64),     intent(in)  :: scale     ! user units a PostScript point (1.0: points as units)
    integer(int32),   intent(out) :: status
    integer(int64),   intent(out) :: nspans
    type(PsReadStats) :: st
    type(BezSpan), allocatable :: sp(:)
    real(real64) :: b(4)
    integer(int64) :: i
    nspans = 0_int64
    g_scale = scale
    call ps_read_spans(path, g_scale, sp, g_ns, st, status)
    if (status /= 0 .or. g_ns <= 0_int64) then
       g_ns = 0_int64
       if (status == 0) status = -1
       return
    end if
    if (allocated(g_spans)) deallocate(g_spans)
    allocate(g_spans(g_ns))
    g_spans(1:g_ns) = sp(1:g_ns)
    g_bb = [huge(1.0_real64), huge(1.0_real64), -huge(1.0_real64), -huge(1.0_real64)]
    do i = 1, g_ns
       call bez_aabb(g_spans(i), b(1), b(2), b(3), b(4))
       g_bb(1) = min(g_bb(1), b(1)); g_bb(2) = min(g_bb(2), b(2))
       g_bb(3) = max(g_bb(3), b(3)); g_bb(4) = max(g_bb(4), b(4))
    end do
    g_path = path
    g_off = 0.0_real64
    g_nt = 0_int64
    nspans = g_ns
  end subroutine ps_overlay_load

  pure logical function ps_overlay_loaded()
    ps_overlay_loaded = (g_ns > 0_int64)
  end function ps_overlay_loaded

  pure integer(int64) function ps_overlay_nspans()
    ps_overlay_nspans = g_ns
  end function ps_overlay_nspans

  pure integer(int64) function ps_overlay_ntraps()
    ps_overlay_ntraps = g_nt
  end function ps_overlay_ntraps

  pure real(real64) function ps_overlay_offset_distance()
    ps_overlay_offset_distance = g_off
  end function ps_overlay_offset_distance

  subroutine ps_overlay_bbox(x1, y1, x2, y2)
    real(real64), intent(out) :: x1, y1, x2, y2
    x1 = g_bb(1); y1 = g_bb(2); x2 = g_bb(3); y2 = g_bb(4)
  end subroutine ps_overlay_bbox

  !> Offset the loaded curve by `d` user units (positive grows). The result is kept as curved
  !> trapezoids, not written anywhere.
  subroutine ps_overlay_set_offset(d, status)
    real(real64),   intent(in)  :: d
    integer(int32), intent(out) :: status
    type(CurvedTrap), allocatable :: tr(:)
    type(NurbsBoolStats) :: bst
    status = 0
    g_nt = 0_int64
    g_off = d
    if (g_ns <= 0_int64 .or. abs(d) < 1.0e-12_real64) return
    call nurbs_offset(g_spans, g_ns, d, tr, g_nt, bst)
    if (g_nt <= 0_int64) then
       status = -1; return
    end if
    if (allocated(g_traps)) deallocate(g_traps)
    allocate(g_traps(g_nt))
    g_traps(1:g_nt) = tr(1:g_nt)
  end subroutine ps_overlay_set_offset

  !> One step of the offset distance, in units of 1 % of the curve's larger side.
  subroutine ps_overlay_bump_offset(steps, status)
    integer(int32), intent(in)  :: steps
    integer(int32), intent(out) :: status
    real(real64) :: step
    step = 0.01_real64 * max(g_bb(3) - g_bb(1), g_bb(4) - g_bb(2))
    if (step <= 0.0_real64) step = 1.0_real64
    call ps_overlay_set_offset(g_off + real(steps, real64) * step, status)
  end subroutine ps_overlay_bump_offset

  !> Draw the overlay. `um_per_pixel` sets the flattening tolerance, so the curve is as smooth as
  !> the screen can show and no smoother. `show_curve` draws the path, `show_offset` its offset.
  subroutine ps_overlay_draw(um_per_pixel, show_curve, show_offset)
    real(real64), intent(in) :: um_per_pixel
    logical,      intent(in) :: show_curve, show_offset
    real(real64) :: tol
    if (g_ns <= 0_int64) return
    tol = ps_flatten_tol_for_scale(max(um_per_pixel, 1.0e-9_real64))
    if (show_offset .and. g_nt > 0_int64) call draw_traps(tol)
    if (show_curve) call draw_path(tol)
  end subroutine ps_overlay_draw

  !> The offset region: every curved trapezoid triangulated across ALL vertices of both sides
  !> via a monotone merge walk in y (no truncation when nl /= nr).
  subroutine draw_traps(tol)
    real(real64), intent(in) :: tol
    real(real64) :: lxy(2, PS_FLAT_MAX), rxy(2, PS_FLAT_MAX)
    real(real64) :: tri(6 * 2 * PS_FLAT_MAX)
    integer(int32) :: nl, nr, il, ir, nt
    integer(int64) :: i
    call viewer_gfx_set_color(0.95_c_float, 0.45_c_float, 0.10_c_float, 0.35_c_float)
    do i = 1, g_nt
       call ps_flatten_span(up_side(g_traps(i)%left),  tol, lxy, nl, PS_FLAT_MAX)
       call ps_flatten_span(up_side(g_traps(i)%right), tol, rxy, nr, PS_FLAT_MAX)
       if (nl < 2 .or. nr < 2) cycle
       nt = 0; il = 1; ir = 1
       do while (il < nl .or. ir < nr)
          if (il < nl .and. (ir >= nr .or. lxy(2, il + 1) <= rxy(2, ir + 1))) then
             call put_tri(tri, nt, lxy(:, il), rxy(:, ir), lxy(:, il + 1))
             il = il + 1
          else
             call put_tri(tri, nt, lxy(:, il), rxy(:, ir), rxy(:, ir + 1))
             ir = ir + 1
          end if
       end do
       if (nt > 0) call viewer_gfx_draw_triangles(tri, int(nt, c_int))
    end do
  end subroutine draw_traps

  pure subroutine put_tri(tri, nt, a, b, c)
    real(real64),   intent(inout) :: tri(:)
    integer(int32), intent(inout) :: nt
    real(real64),   intent(in)    :: a(2), b(2), c(2)
    integer(int32) :: o
    o = 6 * nt
    tri(o + 1) = a(1); tri(o + 2) = a(2)
    tri(o + 3) = b(1); tri(o + 4) = b(2)
    tri(o + 5) = c(1); tri(o + 6) = c(2)
    nt = nt + 1
  end subroutine put_tri

  !> The span oriented upward in y, which is how a trapezoid's two sides pair up.
  pure type(BezSpan) function up_side(s) result(o)
    type(BezSpan), intent(in) :: s
    integer(int32) :: i, d
    o = s
    if (s%cy(1) <= s%cy(s%degree + 1)) return
    d = s%degree
    do i = 1, d + 1
       o%cx(i) = s%cx(d + 2 - i); o%cy(i) = s%cy(d + 2 - i); o%cw(i) = s%cw(d + 2 - i)
    end do
  end function up_side

  !> The path itself: one line loop a subpath, the spans of a subpath flattened end to end.
  subroutine draw_path(tol)
    real(real64), intent(in) :: tol
    real(real64), allocatable :: pts(:)
    real(real64) :: xy(2, PS_FLAT_MAX)
    integer(int32) :: n, k, np
    integer(int64) :: i, owner
    allocate(pts(2 * PS_FLAT_MAX * 64))
    call viewer_gfx_set_color(0.20_c_float, 0.85_c_float, 0.95_c_float, 1.0_c_float)
    np = 0
    owner = g_spans(1)%owner
    do i = 1, g_ns
       if (g_spans(i)%owner /= owner) then
          if (np >= 2) call viewer_gfx_draw_line_loop(pts, int(np, c_int), 1.5_c_float)
          np = 0; owner = g_spans(i)%owner
       end if
       call ps_flatten_span(g_spans(i), tol, xy, n, PS_FLAT_MAX)
       do k = 1, n - 1                                   ! the next span repeats this one's last point
          if (2 * (np + 1) > size(pts)) exit
          pts(2 * np + 1) = xy(1, k); pts(2 * np + 2) = xy(2, k)
          np = np + 1
       end do
    end do
    if (np >= 2) call viewer_gfx_draw_line_loop(pts, int(np, c_int), 1.5_c_float)
  end subroutine draw_path

  !> What the overlay holds, for a terminal or a headless run.
  subroutine ps_overlay_report(unit)
    integer(int32), intent(in) :: unit
    real(real64) :: a
    integer(int64) :: i
    if (g_ns <= 0_int64) then
       write(unit,'(A)') 'PS overlay: nothing loaded'
       return
    end if
    write(unit,'(A,A)') 'PS overlay: ', trim(g_path)
    write(unit,'(A,I0,A,F0.4,A)') '  spans=', g_ns, '  scale=', g_scale, ' units per PostScript point'
    write(unit,'(A,4(F0.3,1X))') '  bbox= ', g_bb(1), g_bb(2), g_bb(3), g_bb(4)
    if (g_nt > 0_int64) then
       a = 0.0_real64
       do i = 1, g_nt
          a = a + curved_trap_area(g_traps(i))
       end do
       write(unit,'(A,F0.4,A,I0,A,F0.4)') '  offset d=', g_off, '  traps=', g_nt, '  area=', a
    else
       write(unit,'(A)') '  no offset computed'
    end if
  end subroutine ps_overlay_report

end module PsOverlayModule
