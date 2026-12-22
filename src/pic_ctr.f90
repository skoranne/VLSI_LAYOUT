! File   : pic_ctr.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: Photonics (PIC) layer features of the CTR language, on the exact all-angle engine:
!   * REGION statements (PicLowerFile): a compile-time lowering pass, run after m4/TRS and
!     before the DAG liveness scan, that rewrites
!         REGION r = <term>            and          db:layer = REGION r
!     into plain `decl` / `var` / `exec run` / `exec shapes` lines on the memory db `region`
!     (regions are layers region:<name>; every op writes a new layer, sources stay untouched).
!   * exec shapes  L  BOX x0 y0 x1 y1 | POLYGON x y ... | RING cx cy r0 r1 n | CIRCLE cx cy r n
!     literal geometry (um) as an exact any-angle layer.
!   * exec widthcheck / spacecheck / sepcheck: Euclidean edge-pair checks (db/pic_geom.cpp,
!     KLayout conventions) on curved geometry; violations as marker polygons in a layer.
!   * exec xsect: the intervals of a cut line inside a layer (waveguide cross-section for a
!     mode solver), printed and optionally written as CSV.
! Non-polymorphic: plain type(...) dummies only (AGENTS.md, ifx RTTI hazard).
module PicCtrModule
  use, intrinsic :: iso_fortran_env, only: int32, int64, real64
  use, intrinsic :: iso_c_binding
  use DesignModule
  use TrapezoidModule
  use TrapMergeModule
  use RegionCAPIModule, only: MPRegion, RegionLoops
  use AnyAngleOpsModule, only: AnyAngleLayerTraps, AnyAngleStoreTraps
  implicit none
  private
  public :: PicLowerFile, PicShapesToLayer, PicCheckLayers, PicXsectLayer

  integer, parameter :: TOKLEN = 512

  interface
     function pic_check(kind, nra, offa, xa, ya, nrb, offb, xb, yb, limit, cap, pairs, dist, dmin) &
          result(n) bind(c, name='pic_check')
       import :: c_int32_t, c_int64_t, c_double
       integer(c_int32_t), value :: kind
       integer(c_int64_t), value :: nra, nrb, cap
       integer(c_int64_t), intent(in) :: offa(*), xa(*), ya(*), offb(*), xb(*), yb(*)
       real(c_double), value :: limit
       real(c_double), intent(inout) :: pairs(*), dist(*), dmin
       integer(c_int64_t) :: n
     end function pic_check
     function pic_xsect(nr, off, x, y, x0, y0, x1, y1, cap, s0, s1) result(n) bind(c, name='pic_xsect')
       import :: c_int64_t, c_double
       integer(c_int64_t), value :: nr, cap
       integer(c_int64_t), intent(in) :: off(*), x(*), y(*)
       real(c_double), value :: x0, y0, x1, y1
       real(c_double), intent(inout) :: s0(*), s1(*)
       integer(c_int64_t) :: n
     end function pic_xsect
  end interface

contains

  ! ================================================================== tokens

  subroutine split_tokens(line, tok, n)
    character(len=*), intent(in) :: line
    character(len=TOKLEN), allocatable, intent(out) :: tok(:)
    integer, intent(out) :: n
    integer :: i, j, L
    L = len_trim(line)
    allocate(tok(max(1, L / 2 + 1)))
    n = 0
    i = 1
    do while (i <= L)
       do while (i <= L)
          if (line(i:i) /= ' ' .and. line(i:i) /= char(9)) exit
          i = i + 1
       end do
       if (i > L) exit
       j = i
       do while (j <= L)
          if (line(j:j) == ' ' .or. line(j:j) == char(9)) exit
          j = j + 1
       end do
       n = n + 1
       tok(n) = line(i:j - 1)
       i = j
    end do
  end subroutine split_tokens

  pure function upper(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: u
    integer :: i
    u = s
    do i = 1, len(s)
       if (u(i:i) >= 'a' .and. u(i:i) <= 'z') u(i:i) = achar(iachar(u(i:i)) - 32)
    end do
  end function upper

  ! ================================================================== REGION lowering

  !> Lower REGION statements of inpath into outpath. nlow = number of REGION statements
  !> (0: outpath is not written and the caller keeps inpath). status /= 0: syntax error.
  subroutine PicLowerFile(inpath, outpath, nlow, status)
    character(len=*), intent(in) :: inpath, outpath
    integer, intent(out) :: nlow, status
    integer :: iu, ou, ios, n, k, ntmp, cur_mode, cur_nseg, ndb, i, ncell
    integer, parameter :: LINELEN = 65536      !> never truncated silently: a longer line is an error
    character(len=LINELEN) :: line
    character(len=TOKLEN), allocatable :: tok(:)
    character(len=TOKLEN) :: dbname(256), dbfile(256), cellkey(256)
    logical :: have_mem, any_region, have_tmp
    status = 0; nlow = 0
    open(newunit=iu, file=inpath, status='old', action='read', iostat=ios)
    if (ios /= 0) then
       status = 1; return
    end if
    any_region = .false.
    do
       read(iu, '(A)', iostat=ios) line
       if (ios /= 0) exit
       if (line(LINELEN:LINELEN) /= ' ') then
          write(*, '(A,I0,A)') 'ERROR: CTR line longer than ', LINELEN - 1, ' characters'
          close(iu); status = 1; return
       end if
       call split_tokens(line, tok, n)
       if (is_region_stmt(tok, n)) then
          any_region = .true.; exit
       end if
    end do
    if (.not. any_region) then
       close(iu); return
    end if
    rewind(iu)
    open(newunit=ou, file=outpath, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
       close(iu); status = 1; return
    end if
    have_mem = .false.; have_tmp = .false.; ntmp = 0; cur_mode = 2; cur_nseg = 64; ndb = 0; ncell = 0
    do
       read(iu, '(A)', iostat=ios) line
       if (ios /= 0) exit
       if (line(LINELEN:LINELEN) /= ' ') then
          write(*, '(A,I0,A)') 'ERROR: CTR line longer than ', LINELEN - 1, ' characters'
          close(iu); status = 1; return
       end if
       call split_tokens(line, tok, n)
       if (n >= 4) then
          ! remember design files (for CELL) and the memory db `region`
          if (tok(1) == 'decl' .and. (tok(2) == 'design' .or. tok(2) == 'hierdesign') .and. tok(4) == '=' &
               .and. n >= 5 .and. ndb < size(dbname)) then
             ndb = ndb + 1
             dbname(ndb) = tok(3); dbfile(ndb) = tok(n)
          end if
          if (tok(1) == 'decl' .and. tok(2) == 'memory' .and. tok(3) == 'region') have_mem = .true.
       end if
       if (n >= 3) then
          if (tok(1) == 'var' .and. tok(2) == 'temporary_layers') have_tmp = .true.
          if (tok(1) == 'var' .and. tok(2) == 'grow_mode') then
             read(tok(3), *, iostat=ios) cur_mode
             if (n >= 4) read(tok(4), *, iostat=ios) cur_nseg
          end if
       end if
       if (.not. is_region_stmt(tok, n)) then
          write(ou, '(A)') trim(line)
          cycle
       end if
       nlow = nlow + 1
       write(ou, '(A,A)') '# REGION: ', trim(adjustl(line))
       if (.not. have_mem) then
          write(ou, '(A)') 'decl memory region = nothing'
          ! an empty region result (e.g. an XOR check) is an empty layer, not a missing file
          if (.not. have_tmp) write(ou, '(A)') 'var temporary_layers 2'
          have_mem = .true.
       end if
       if (tok(1) == 'REGION') then
          call lower_region(tok, n, status)
       else
          ! db:layer = REGION r   (output of a region to a (separate) layer)
          write(ou, '(A)') 'exec run '//trim(tok(1))//' = '//trim(opnd(tok(4)))//' COPY nothing'
       end if
       if (status /= 0) then
          write(*, '(A,A)') 'ERROR: REGION syntax: ', trim(line)
          exit
       end if
    end do
    close(iu); close(ou)
  contains
    logical function is_region_stmt(t, m)
      character(len=TOKLEN), intent(in) :: t(:)
      integer, intent(in) :: m
      is_region_stmt = .false.
      if (m >= 4) then
         if (t(1) == 'REGION' .and. t(3) == '=') is_region_stmt = .true.
         if (index(t(1), ':') > 0 .and. t(2) == '=' .and. t(3) == 'REGION' .and. m == 4) is_region_stmt = .true.
      end if
    end function is_region_stmt

    !> operand: a region name -> region:<name>; db:layer stays
    function opnd(s) result(o)
      character(len=*), intent(in) :: s
      character(len=TOKLEN) :: o
      if (index(s, ':') > 0) then
         o = s
      else
         o = 'region:'//trim(s)
      end if
    end function opnd

    function newtmp() result(o)
      character(len=TOKLEN) :: o
      ntmp = ntmp + 1
      write(o, '(A,I0)') 'region:__t', ntmp
    end function newtmp

    logical function is_binop(s)
      character(len=*), intent(in) :: s
      select case (upper(trim(s)))
      case ('+', '*', '-', '^', 'OR', 'AND', 'NOT', 'XOR')
         is_binop = .true.
      case default
         is_binop = .false.
      end select
    end function is_binop

    function opchar(s) result(c)
      character(len=*), intent(in) :: s
      character(len=1) :: c
      select case (upper(trim(s)))
      case ('+', 'OR');  c = '+'
      case ('*', 'AND'); c = '*'
      case ('-', 'NOT'); c = '@'
      case default;      c = '^'
      end select
    end function opchar

    logical function is_shape_kw(s)
      character(len=*), intent(in) :: s
      select case (trim(s))
      case ('BOX', 'POLYGON', 'RING', 'CIRCLE')
         is_shape_kw = .true.
      case default
         is_shape_kw = .false.
      end select
    end function is_shape_kw

    subroutine lower_region(t, m, st)
      character(len=TOKLEN), intent(in) :: t(:)
      integer, intent(in) :: m
      integer, intent(out) :: st
      character(len=TOKLEN) :: target, cur, nxt, dst, cdb, lay, key
      character(len=LINELEN) :: buf
      integer :: j, q, p, last_op, mode_set, nseg_set, ios2
      st = 0
      target = 'region:'//trim(t(2))
      j = 4
      ! ---- first operand
      if (is_shape_kw(t(j))) then
         ! literal geometry up to the first operator keyword
         buf = ''
         do while (j <= m)
            if (is_binop(t(j)) .or. is_morph(t(j)) .or. t(j) == 'BBOX' .or. t(j) == 'MERGE') exit
            buf = trim(buf)//' '//trim(t(j))
            j = j + 1
         end do
         if (j > m) then
            cur = target
         else
            cur = newtmp()
         end if
         write(ou, '(A)') 'exec shapes '//trim(cur)//trim(buf)
      else
         cur = opnd(t(j))
         j = j + 1
         if (j <= m) then
            if (t(j) == 'CELL') then
               if (j + 1 > m) then
                  st = 1; return
               end if
               p = index(cur, ':')
               cdb = cur(1:p - 1); lay = cur(p + 1:)
               q = 0
               do i = 1, ndb
                  if (dbname(i) == cdb) q = i
               end do
               if (q == 0) then
                  write(*, '(A,A)') 'ERROR: REGION ... CELL: no decl design/hierdesign for db ', trim(cdb)
                  st = 1; return
               end if
               key = '__cell_'//trim(cdb)//'_'//trim(t(j + 1))
               if (.not. any(cellkey(1:ncell) == key)) then
                  ncell = ncell + 1; cellkey(ncell) = key
                  write(ou, '(A)') 'decl celldesign '//trim(key)//' = '//trim(t(j + 1))//' '//trim(dbfile(q))
               end if
               cur = trim(key)//':'//trim(lay)
               j = j + 2
            end if
         end if
      end if
      ! ---- operator chain, left to right
      do while (j <= m)
         last_op = 0
         if (is_binop(t(j))) then
            if (j + 1 > m) then
               st = 1; return
            end if
            nxt = opnd(t(j + 1))
            if (is_shape_kw(t(j + 1))) then
               st = 1; return     ! literal geometry only as first operand (use a separate REGION)
            end if
            j = j + 2
            dst = merge(target, newtmp(), j > m)
            write(ou, '(A)') 'exec run '//trim(dst)//' = '//trim(cur)//' '//opchar(t(j - 2))//' '//trim(nxt)
            cur = dst
         else if (is_morph(t(j))) then
            if (j + 1 > m) then
               st = 1; return
            end if
            mode_set = -1; nseg_set = -1
            q = j + 2
            do while (q <= m)
               if (t(q) == 'MODE' .and. q + 1 <= m) then
                  read(t(q + 1), *, iostat=ios2) mode_set
                  if (ios2 /= 0) then
                     st = 1; return
                  end if
                  q = q + 2
               else if (t(q) == 'ROUND' .and. q + 1 <= m) then
                  mode_set = 6
                  read(t(q + 1), *, iostat=ios2) nseg_set
                  if (ios2 /= 0) then
                     st = 1; return
                  end if
                  q = q + 2
               else
                  exit
               end if
            end do
            if (mode_set >= 0) then
               if (nseg_set > 0) then
                  write(buf, '(A,I0,1X,I0)') 'var grow_mode ', mode_set, nseg_set
               else
                  write(buf, '(A,I0,1X,I0)') 'var grow_mode ', mode_set, cur_nseg
               end if
               write(ou, '(A)') trim(buf)
            end if
            dst = merge(target, newtmp(), q > m)
            write(ou, '(A)') 'exec run '//trim(dst)//' = '//trim(cur)//' '//trim(upper(t(j)))//' nothing '//trim(t(j + 1))
            if (mode_set >= 0) then
               write(buf, '(A,I0,1X,I0)') 'var grow_mode ', cur_mode, cur_nseg
               write(ou, '(A)') trim(buf)
            end if
            cur = dst
            j = q
         else if (t(j) == 'BBOX') then
            if (j + 4 > m) then
               st = 1; return
            end if
            nxt = newtmp()
            write(ou, '(A)') 'exec shapes '//trim(nxt)//' BOX '//trim(t(j + 1))//' '//trim(t(j + 2))//' '// &
                 trim(t(j + 3))//' '//trim(t(j + 4))
            j = j + 5
            dst = merge(target, newtmp(), j > m)
            write(ou, '(A)') 'exec run '//trim(dst)//' = '//trim(cur)//' * '//trim(nxt)
            cur = dst
         else if (t(j) == 'MERGE') then
            j = j + 1
            dst = merge(target, newtmp(), j > m)
            write(ou, '(A)') 'exec run '//trim(dst)//' = '//trim(cur)//' MERGE nothing'
            cur = dst
         else
            write(*, '(A,A)') 'ERROR: REGION: unexpected token ', trim(t(j))
            st = 1; return
         end if
      end do
      if (cur /= target) write(ou, '(A)') 'exec run '//trim(target)//' = '//trim(cur)//' COPY nothing'
    end subroutine lower_region

    logical function is_morph(s)
      character(len=*), intent(in) :: s
      select case (upper(trim(s)))
      case ('SIZE', 'GROW', 'SHRINK')
         is_morph = .true.
      case default
         is_morph = .false.
      end select
    end function is_morph
  end subroutine PicLowerFile

  ! ================================================================== literal shapes

  !> exec shapes L <spec>: BOX x0 y0 x1 y1 | POLYGON x1 y1 x2 y2 ... | RING cx cy r0 r1 n |
  !> CIRCLE cx cy r n (um; RING/CIRCLE vertices on the radius, n per full circle)
  subroutine PicShapesToLayer(L, spec, prec, status)
    type(Layer), intent(inout), target :: L
    character(len=*), intent(in) :: spec
    real(real64), intent(in) :: prec
    integer, intent(out) :: status
    character(len=TOKLEN), allocatable :: tok(:)
    integer :: n, j, k, nseg, ios
    integer(int64) :: np, nv, ntrap
    integer(int64), allocatable :: poff(:), px(:), py(:)
    real(real64) :: v(6)
    real(real64), allocatable :: xs(:)
    type(Trapezoid), allocatable :: traps(:)
    type(TrapMergeStats) :: st
    real(real64), parameter :: pi = 3.14159265358979323846_real64
    status = 0
    call split_tokens(spec, tok, n)
    allocate(poff(n + 2), px(16), py(16))
    np = 0; nv = 0
    poff(1) = 1
    j = 1
    do while (j <= n)
       select case (trim(tok(j)))
       case ('BOX')
          if (j + 4 > n) then
             status = 1; return
          end if
          do k = 1, 4
             read(tok(j + k), *, iostat=ios) v(k)
             if (ios /= 0) then
                status = 1; return
             end if
          end do
          call addv(min(v(1), v(3)), min(v(2), v(4))); call addv(max(v(1), v(3)), min(v(2), v(4)))
          call addv(max(v(1), v(3)), max(v(2), v(4))); call addv(min(v(1), v(3)), max(v(2), v(4)))
          call endpoly(.true.)
          j = j + 5
       case ('POLYGON')
          k = j + 1
          allocate(xs(0))
          do while (k <= n)
             read(tok(k), *, iostat=ios) v(1)
             if (ios /= 0) exit
             xs = [xs, v(1)]
             k = k + 1
          end do
          if (mod(size(xs), 2) /= 0 .or. size(xs) < 6) then
             status = 1; return
          end if
          do k = 1, size(xs), 2
             call addv(xs(k), xs(k + 1))
          end do
          call endpoly(.true.)
          j = j + 1 + size(xs)
          deallocate(xs)
       case ('RING', 'CIRCLE')
          if (trim(tok(j)) == 'RING') then
             k = 5
          else
             k = 4
          end if
          if (j + k > n) then
             status = 1; return
          end if
          do nseg = 1, k
             read(tok(j + nseg), *, iostat=ios) v(nseg)
             if (ios /= 0) then
                status = 1; return
             end if
          end do
          nseg = max(3, nint(v(k)))
          if (trim(tok(j)) == 'CIRCLE') then
             v(4) = v(3); v(3) = -1.0_real64
          end if
          do k = 0, nseg - 1
             call addv(v(1) + v(4) * cos(2 * pi * k / nseg), v(2) + v(4) * sin(2 * pi * k / nseg))
          end do
          call endpoly(.true.)
          if (v(3) > 0.0_real64) then
             do k = nseg - 1, 0, -1
                call addv(v(1) + v(3) * cos(2 * pi * k / nseg), v(2) + v(3) * sin(2 * pi * k / nseg))
             end do
             call endpoly(.false.)
          end if
          if (trim(tok(j)) == 'RING') then
             j = j + 6
          else
             j = j + 5
          end if
       case default
          write(*, '(A,A)') 'ERROR: exec shapes: unknown keyword ', trim(tok(j))
          status = 1; return
       end select
    end do
    st = TrapMergeStats()
    call TrapMergePolygons(np, poff, px, py, traps, ntrap, st, status, oriented=.true.)
    if (status /= 0) return
    call AnyAngleStoreTraps(L, traps, ntrap)
    write(*, '(A,I0,A,I0,A)') 'INFO: exec shapes: ', np, ' rings -> ', ntrap, ' trapezoids'
  contains
    subroutine addv(x, y)
      real(real64), intent(in) :: x, y
      integer(int64), allocatable :: tx(:), ty(:)
      if (nv + 1 > size(px)) then
         allocate(tx(2 * size(px)), ty(2 * size(px)))
         tx(1:nv) = px(1:nv); ty(1:nv) = py(1:nv)
         call move_alloc(tx, px); call move_alloc(ty, py)
      end if
      nv = nv + 1
      px(nv) = nint(x * prec, int64); py(nv) = nint(y * prec, int64)
    end subroutine addv
    !> close the ring started at poff(np+1); ccw = .true. -> orient CCW (filled), else CW (hole)
    subroutine endpoly(ccw)
      logical, intent(in) :: ccw
      integer(int64) :: a, b, i2, t
      real(real64) :: s
      integer(int64), allocatable :: tmp(:)
      a = poff(np + 1); b = nv
      s = 0
      do i2 = a, b
         t = merge(a, i2 + 1, i2 == b)
         s = s + real(px(i2), real64) * real(py(t), real64) - real(px(t), real64) * real(py(i2), real64)
      end do
      if ((s < 0) .eqv. ccw) then
         px(a:b) = px(b:a:-1); py(a:b) = py(b:a:-1)
      end if
      np = np + 1
      if (np + 1 > size(poff)) then
         allocate(tmp(2 * size(poff))); tmp(1:np) = poff(1:np); call move_alloc(tmp, poff)
      end if
      poff(np + 1) = nv + 1
    end subroutine endpoly
  end subroutine PicShapesToLayer

  ! ================================================================== checks / cross-section

  !> oriented loops (0-based ring offsets) of a layer
  subroutine layer_rings(L, nr, off, x, y, status)
    type(Layer), intent(inout), target :: L
    integer(int64), intent(out) :: nr
    integer(int64), allocatable, intent(out) :: off(:), x(:), y(:)
    integer, intent(out) :: status
    type(MPRegion) :: r
    call AnyAngleLayerTraps(L, r%t, r%n, status)
    if (status /= 0) return
    call RegionLoops(r)
    nr = r%nloop
    allocate(off(nr + 1), x(max(r%nvert, 1_int64)), y(max(r%nvert, 1_int64)))
    off(1:nr + 1) = r%loff(1:nr + 1) - 1
    if (r%nvert > 0) then
       x(1:r%nvert) = r%lx(1:r%nvert); y(1:r%nvert) = r%ly(1:r%nvert)
    end if
  end subroutine layer_rings

  !> kind 0 width (A), 1 space (A), 2 separation (A, B); limit in dbu. M (optional): marker
  !> polygons (quad of the two edges of every violating pair) as an exact layer.
  subroutine PicCheckLayers(kind, A, B, limit, M, label, nviol, dmin, status)
    integer, intent(in) :: kind
    type(Layer), intent(inout), target :: A
    type(Layer), intent(inout), target, optional :: B
    real(real64), intent(in) :: limit
    type(Layer), intent(inout), target, optional :: M
    character(len=*), intent(in) :: label
    integer(int64), intent(out) :: nviol
    real(real64), intent(out) :: dmin
    integer, intent(out) :: status
    integer(int64) :: nra, nrb, cap, k, i, nv, ntrap
    integer(int64), allocatable :: offa(:), xa(:), ya(:), offb(:), xb(:), yb(:), poff(:), px(:), py(:)
    real(c_double), allocatable :: pairs(:), dist(:)
    real(c_double) :: dm
    type(Trapezoid), allocatable :: traps(:)
    type(TrapMergeStats) :: st
    real(real64) :: cx, cy, ar
    call layer_rings(A, nra, offa, xa, ya, status)
    if (status /= 0) return
    if (kind == 2 .and. present(B)) then
       call layer_rings(B, nrb, offb, xb, yb, status)
       if (status /= 0) return
    else
       nrb = 0
       allocate(offb(1), xb(1), yb(1)); offb = 0; xb = 0; yb = 0
    end if
    cap = 65536
    do
       allocate(pairs(8 * cap), dist(cap))
       dm = limit
       nviol = pic_check(int(kind, c_int32_t), nra, offa, xa, ya, nrb, offb, xb, yb, real(limit, c_double), &
            cap, pairs, dist, dm)
       if (nviol <= cap .or. .not. present(M)) exit
       cap = nviol
       deallocate(pairs, dist)
    end do
    dmin = dm
    write(*, '(A,A,A,A,F0.1,A,I0,A,F0.3,A)') 'INFO: PICCHECK ', trim(label), ' ', 'limit_dbu=', limit, &
         ' violations=', nviol, ' dmin_dbu=', dmin, ''
    if (.not. present(M)) return
    nv = 4 * min(nviol, cap)
    allocate(poff(min(nviol, cap) + 1), px(max(nv, 1_int64)), py(max(nv, 1_int64)))
    poff(1) = 1
    do k = 1, min(nviol, cap)
       i = 8 * (k - 1)
       ! quad x1y1 x2y2 x3y3 x4y4 (the two edges run in opposite directions for facing pairs)
       px(4*k - 3) = nint(pairs(i + 1), int64); py(4*k - 3) = nint(pairs(i + 2), int64)
       px(4*k - 2) = nint(pairs(i + 3), int64); py(4*k - 2) = nint(pairs(i + 4), int64)
       px(4*k - 1) = nint(pairs(i + 5), int64); py(4*k - 1) = nint(pairs(i + 6), int64)
       px(4*k)     = nint(pairs(i + 7), int64); py(4*k)     = nint(pairs(i + 8), int64)
       ar = real((px(4*k-2) - px(4*k-3)) * (py(4*k-1) - py(4*k-3)) - (px(4*k-1) - px(4*k-3)) * (py(4*k-2) - py(4*k-3)), real64) &
          + real((px(4*k-1) - px(4*k-3)) * (py(4*k) - py(4*k-3)) - (px(4*k) - px(4*k-3)) * (py(4*k-1) - py(4*k-3)), real64)
       if (abs(ar) < 2.0_real64) then
          ! degenerate pair (collinear): a 2x2 dbu box at the pair centre
          cx = 0.25_real64 * (pairs(i + 1) + pairs(i + 3) + pairs(i + 5) + pairs(i + 7))
          cy = 0.25_real64 * (pairs(i + 2) + pairs(i + 4) + pairs(i + 6) + pairs(i + 8))
          px(4*k - 3) = nint(cx) - 1; py(4*k - 3) = nint(cy) - 1
          px(4*k - 2) = nint(cx) + 1; py(4*k - 2) = nint(cy) - 1
          px(4*k - 1) = nint(cx) + 1; py(4*k - 1) = nint(cy) + 1
          px(4*k)     = nint(cx) - 1; py(4*k)     = nint(cy) + 1
       end if
       poff(k + 1) = 4 * k + 1
    end do
    st = TrapMergeStats()
    call TrapMergePolygons(min(nviol, cap), poff, px, py, traps, ntrap, st, status)
    if (status /= 0) return
    call AnyAngleStoreTraps(M, traps, ntrap)
  end subroutine PicCheckLayers

  !> cut line (x0,y0)-(x1,y1) in dbu; prints the intervals (um from p0 and widths) and writes
  !> them as CSV (s0_um,s1_um,width_um) when csv is not empty
  subroutine PicXsectLayer(A, x0, y0, x1, y1, prec, label, csv, nint_out, status)
    type(Layer), intent(inout), target :: A
    real(real64), intent(in) :: x0, y0, x1, y1, prec
    character(len=*), intent(in) :: label, csv
    integer(int64), intent(out) :: nint_out
    integer, intent(out) :: status
    integer(int64) :: nr, cap, k
    integer(int64), allocatable :: off(:), x(:), y(:)
    real(c_double), allocatable :: s0(:), s1(:)
    integer :: u, ios
    call layer_rings(A, nr, off, x, y, status)
    if (status /= 0) return
    cap = 4096
    do
       allocate(s0(cap), s1(cap))
       nint_out = pic_xsect(nr, off, x, y, real(x0, c_double), real(y0, c_double), real(x1, c_double), &
            real(y1, c_double), cap, s0, s1)
       if (nint_out <= cap) exit
       cap = nint_out
       deallocate(s0, s1)
    end do
    write(*, '(A,A,A,I0)') 'INFO: XSECT ', trim(label), ' intervals=', nint_out
    do k = 1, nint_out
       write(*, '(A,A,1X,I0,3(1X,F0.4))') 'XSECT ', trim(label), k, s0(k) / prec, s1(k) / prec, (s1(k) - s0(k)) / prec
    end do
    if (len_trim(csv) > 0) then
       open(newunit=u, file=trim(csv), status='replace', action='write', iostat=ios)
       if (ios /= 0) then
          status = 1; return
       end if
       write(u, '(A)') 's0_um,s1_um,width_um'
       do k = 1, nint_out
          write(u, '(F0.4,A,F0.4,A,F0.4)') s0(k) / prec, ',', s1(k) / prec, ',', (s1(k) - s0(k)) / prec
       end do
       close(u)
    end if
  end subroutine PicXsectLayer

end module PicCtrModule
