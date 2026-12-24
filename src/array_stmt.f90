! File   : array_stmt.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: CTR `decl arraydesign`: replicate a cell of a library file COLS x ROWS times,
!          optionally rotated, and load the result exactly like `decl hierdesign`; and
!          `decl isodesign` / `exec isoout`: check one copy of what is repeated in isolation.
!
!   decl arraydesign d = LIB.oas [CELL name] COLS c ROWS r [STEP sx sy] [GAP g] [ROT deg]
!                        [ORIGIN x y] [MIRROR] [WRITE wrapper.oas] [DRYRUN]
!
!   * STEP defaults to the cell's flat bbox size + GAP (dbu); ROT is in degrees (any angle);
!   * the wrapper OASIS (default <temp_folder>/<d>_array.oas) places CELL at the integer
!     offsets round(R(ROT) * (ORIGIN + i*STEP)) (db/array_synth.cpp states the semantics), and
!     the design is then loaded as `decl hierdesign d = LIB.oas wrapper.oas`;
!   * the arrayed extent is checked against the int32 Box range and, when the any-angle
!     engine is on, against the exact-predicate trapezoid range (|c| <= 2^30-1).
!
!   decl isodesign d = CHIP.oas REACH um [WRITE reduced.oas]
!   exec isoout m:layer d [OUT.oas layer datatype]
!
!   * the design keeps one copy of every cell that is placed many times with nothing within REACH
!     (db/iso_cells.cpp has the exact rule); the operations of the file then run on that reduced
!     layout. REACH must cover the distances of the whole chain of operations, twice the sum of
!     the sizings for example;
!   * isoout counts a result, and writes it with a cell for every repeated one, for the whole
!     chip. It is an error when a result comes further than REACH/2 out of a repeated cell.
module ArrayStmtModule
  use iso_fortran_env, only: int64, real64
  use iso_c_binding
  implicit none
  private
  public :: ArrayDeclToHier, IsoDeclToDesign, IsoExpand

  integer(int64), parameter :: K_TRAP_COORD_MAX = 1073741823_int64   !< 2^30 - 1 (exact_predicates)

  integer, parameter :: K_MAX_ISO = 16
  type(c_ptr), save :: iso_handle(K_MAX_ISO) = c_null_ptr
  character(len=256), save :: iso_name(K_MAX_ISO) = ''

  interface
     function ldb_iso_open(path, outp, reach_um, info, err, errsz) result(h) bind(c, name='ldb_iso_open')
       import :: c_ptr, c_char, c_int64_t, c_double, c_size_t
       character(kind=c_char), intent(in) :: path(*), outp(*)
       real(c_double), value :: reach_um
       integer(c_int64_t), intent(out) :: info(4)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
       type(c_ptr) :: h
     end function ldb_iso_open
     subroutine ldb_iso_free(h) bind(c, name='ldb_iso_free')
       import :: c_ptr
       type(c_ptr), value :: h
     end subroutine ldb_iso_free
     integer(c_int) function ldb_iso_expand(h, np, poff, xs, ys, nc, cbox, carea2, outp, layer, dt, counts, area2, err, errsz) &
          bind(c, name='ldb_iso_expand')
       import :: c_ptr, c_char, c_int, c_int64_t, c_double, c_size_t
       type(c_ptr), value :: h
       integer(c_int64_t), value :: np, nc
       integer(c_int64_t), intent(in) :: poff(*), xs(*), ys(*), cbox(4, *), carea2(*)
       character(kind=c_char), intent(in) :: outp(*)
       integer(c_int), value :: layer, dt
       integer(c_int64_t), intent(out) :: counts(2)
       real(c_double), intent(out) :: area2(2)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
     end function ldb_iso_expand
     integer(c_int) function ldb_array_write(lib, cell, outp, top, cols, rows, sx, sy, gap, ang, &
          ox, oy, mirror, ext, info, err, errsz) bind(c, name='ldb_array_write')
       import :: c_char, c_int, c_int64_t, c_double, c_size_t
       character(kind=c_char), intent(in) :: lib(*), cell(*), outp(*), top(*)
       integer(c_int64_t), value :: cols, rows, sx, sy, gap
       real(c_double), value :: ang
       integer(c_int64_t), value :: ox, oy
       integer(c_int), value :: mirror
       integer(c_int64_t), intent(out) :: ext(4), info(5)
       character(kind=c_char), intent(inout) :: err(*)
       integer(c_size_t), value :: errsz
     end function ldb_array_write
  end interface

contains

  !> spec: text after `arraydesign` (e.g. "d = LIB.oas COLS 4 ROWS 4 ROT 15").
  !> hier_spec: the equivalent `hierdesign` text ("d = LIB.oas <wrapper>").
  subroutine ArrayDeclToHier(spec, temp_folder, trap_range, hier_spec)
    character(len=*), intent(in) :: spec, temp_folder
    logical, intent(in) :: trap_range
    character(len=*), intent(out) :: hier_spec
    character(len=1024) :: tok(32), handle, lib, cell, outp
    integer :: nt, i, ios
    integer(int64) :: cols, rows, sx, sy, gap, ox, oy, ext(4), info(5), amax
    real(real64) :: ang
    integer :: mirror
    logical :: dry
    character(kind=c_char) :: err(1024)
    integer(c_int) :: rc
    call split_tokens(spec, tok, nt)
    if (nt < 3 .or. trim(tok(2)) /= '=') error stop 'arraydesign: expected  d = LIB.oas COLS c ROWS r ...'
    handle = tok(1); lib = tok(3)
    cell = '-'; outp = ''
    cols = 0; rows = 0; sx = 0; sy = 0; gap = 0; ox = 0; oy = 0; ang = 0.0_real64; mirror = 0; dry = .false.
    i = 4
    do while (i <= nt)
       select case (upper(tok(i)))
       case ('CELL');   call need(i, 1); cell = tok(i + 1); i = i + 2
       case ('COLS');   call need(i, 1); read(tok(i + 1), *, iostat=ios) cols; call chk(ios, 'COLS'); i = i + 2
       case ('ROWS');   call need(i, 1); read(tok(i + 1), *, iostat=ios) rows; call chk(ios, 'ROWS'); i = i + 2
       case ('STEP')
          call need(i, 2)
          read(tok(i + 1), *, iostat=ios) sx; call chk(ios, 'STEP')
          read(tok(i + 2), *, iostat=ios) sy; call chk(ios, 'STEP'); i = i + 3
       case ('GAP');    call need(i, 1); read(tok(i + 1), *, iostat=ios) gap; call chk(ios, 'GAP'); i = i + 2
       case ('ROT');    call need(i, 1); read(tok(i + 1), *, iostat=ios) ang; call chk(ios, 'ROT'); i = i + 2
       case ('ORIGIN')
          call need(i, 2)
          read(tok(i + 1), *, iostat=ios) ox; call chk(ios, 'ORIGIN')
          read(tok(i + 2), *, iostat=ios) oy; call chk(ios, 'ORIGIN'); i = i + 3
       case ('MIRROR'); mirror = 1; i = i + 1
       case ('DRYRUN'); dry = .true.; i = i + 1
       case ('WRITE');  call need(i, 1); outp = tok(i + 1); i = i + 2
       case default
          write(*, '(A,A)') 'ERROR: arraydesign: unknown keyword ', trim(tok(i))
          error stop 'arraydesign: unknown keyword'
       end select
    end do
    if (cols < 1 .or. rows < 1) error stop 'arraydesign: COLS and ROWS (>= 1) are required'
    if (len_trim(outp) == 0) outp = trim(temp_folder)//trim(handle)//'_array.oas'
    err = c_null_char
    rc = ldb_array_write(cstr(lib), cstr(cell), cstr(outp), cstr(trim(handle)//'_ARRAY'), cols, rows, &
         sx, sy, gap, real(ang, c_double), ox, oy, int(mirror, c_int), ext, info, err, size(err, kind=c_size_t))
    if (rc /= 0) then
       write(*, '(A,A)') 'ERROR: ', trim(fstr(err))
       error stop 'arraydesign: cannot write the array wrapper'
    end if
    write(*, '(A,A,A,I0,A,I0,A,F0.6,A,I0,A,I0,A,I0,A,I0)') 'INFO: arraydesign ', trim(handle), ': ', cols, 'x', rows, &
         ' ROT ', ang, ' cell ', info(1), 'x', info(2), ' step ', info(3), 'x', info(4)
    write(*, '(A,4(1X,I0),A,A)') 'INFO: arraydesign extent', ext, '  wrapper ', trim(outp)
    amax = maxval(abs(ext))
    if (amax > int(huge(0), int64)) then
       write(*, '(A,I0)') 'ERROR: arraydesign extent exceeds the int32 coordinate range: ', amax
       error stop 'arraydesign: extent exceeds int32'
    end if
    if (trap_range .and. amax > K_TRAP_COORD_MAX - 1024_int64) then
       write(*, '(A,I0,A)') 'ERROR: arraydesign extent ', amax, ' exceeds the any-angle trapezoid range (2^30-1 - margin)'
       error stop 'arraydesign: extent exceeds the trapezoid range'
    end if
    hier_spec = trim(handle)//' = '//trim(lib)//' '//trim(outp)
    if (dry) then
       write(*, '(A,I0,A)') 'INFO: arraydesign DRYRUN: ', info(5), ' instances; wrapper written, design not loaded'
       stop
    end if

  contains
    subroutine need(k, m)
      integer, intent(in) :: k, m
      if (k + m > nt) then
         write(*, '(A,A)') 'ERROR: arraydesign: missing value after ', trim(tok(k))
         error stop 'arraydesign: missing value'
      end if
    end subroutine need
    subroutine chk(st, what)
      integer, intent(in) :: st
      character(len=*), intent(in) :: what
      if (st /= 0) then
         write(*, '(A,A)') 'ERROR: arraydesign: bad number for ', what
         error stop 'arraydesign: bad number'
      end if
    end subroutine chk
  end subroutine ArrayDeclToHier

  !> spec: text after `isodesign` ("d = CHIP.oas REACH 0.2"); reduced: the file to load as `decl design`.
  subroutine IsoDeclToDesign(spec, temp_folder, reduced)
    character(len=*), intent(in) :: spec, temp_folder
    character(len=*), intent(out) :: reduced
    character(len=1024) :: tok(32)
    character(kind=c_char) :: err(1024)
    integer(c_int64_t) :: info(4)
    real(real64) :: reach
    integer :: nt, i, k, ios
    call split_tokens(spec, tok, nt)
    if (nt < 3 .or. trim(tok(2)) /= '=') error stop 'isodesign: expected  d = CHIP.oas REACH um'
    reach = -1.0_real64; reduced = trim(temp_folder)//trim(tok(1))//'_iso.oas'
    do i = 4, nt - 1, 2
       select case (upper(tok(i)))
       case ('REACH')
          read(tok(i + 1), *, iostat=ios) reach
          if (ios /= 0) reach = -1.0_real64
       case ('WRITE'); reduced = tok(i + 1)
       case default
          write(*, '(A,A)') 'ERROR: isodesign: unknown keyword ', trim(tok(i))
          error stop 'isodesign: unknown keyword'
       end select
    end do
    if (reach < 0.0_real64 .or. mod(nt, 2) == 0) error stop 'isodesign: REACH <um> is required (>= 0)'
    k = iso_find(tok(1))
    if (k == 0) k = iso_find('')
    if (k == 0) error stop 'isodesign: too many isodesigns'
    if (c_associated(iso_handle(k))) call ldb_iso_free(iso_handle(k))
    iso_name(k) = tok(1); err = c_null_char
    iso_handle(k) = ldb_iso_open(cstr(tok(3)), cstr(reduced), real(reach, c_double), info, err, size(err, kind=c_size_t))
    if (.not. c_associated(iso_handle(k))) then
       iso_name(k) = ''
       write(*, '(A,A)') 'ERROR: isodesign: ', trim(fstr(err))
       error stop 'isodesign: cannot reduce the layout'
    end if
    write(*, '(5A,F0.4,4(A,I0))') 'INFO: isodesign ', trim(tok(1)), ': ', trim(tok(3)), ' reach ', reach, ' um, placements ', info(1), &
         ', isolated ', info(2), ' in ', info(3), ' classes, other shapes ', info(4)
  end subroutine IsoDeclToDesign

  !> A result on the reduced layout of `name` for the whole chip: np interior-disjoint pieces, and the
  !> boxes and doubled areas of its nc connected polygons; outp = '' only counts them.
  !> n(1:2) polygons and area2(1:2) doubled areas in the reduced layout and in the chip.
  subroutine IsoExpand(name, np, poff, xs, ys, nc, cbox, carea2, outp, layer, dt, n, area2, status, msg)
    character(len=*), intent(in) :: name, outp
    integer(int64), intent(in) :: np, poff(:), xs(:), ys(:), nc, cbox(:, :), carea2(:)
    integer, intent(in) :: layer, dt
    integer(int64), intent(out) :: n(2)
    real(real64), intent(out) :: area2(2)
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    character(kind=c_char) :: err(1024)
    integer :: k
    n = 0; area2 = 0.0_real64; status = 1; msg = trim(name)//' is not an isodesign'
    k = iso_find(name)
    if (k == 0 .or. len_trim(name) == 0) return
    err = c_null_char
    status = ldb_iso_expand(iso_handle(k), np, poff, xs, ys, nc, cbox, carea2, cstr(outp), int(layer, c_int), int(dt, c_int), n, area2, &
         err, size(err, kind=c_size_t))
    msg = trim(fstr(err))
  end subroutine IsoExpand

  integer function iso_find(name) result(k)
    character(len=*), intent(in) :: name
    do k = 1, K_MAX_ISO
       if (iso_name(k) == name) return
    end do
    k = 0
  end function iso_find

  subroutine split_tokens(s, tok, nt)
    character(len=*), intent(in) :: s
    character(len=*), intent(out) :: tok(:)
    integer, intent(out) :: nt
    character(len=len(s)) :: r
    integer :: k
    nt = 0; r = adjustl(s)
    do while (len_trim(r) > 0 .and. nt < size(tok))
       k = index(trim(r), ' ')
       nt = nt + 1
       if (k == 0) then
          tok(nt) = trim(r); r = ''
       else
          tok(nt) = r(1:k - 1); r = adjustl(r(k + 1:))
       end if
    end do
  end subroutine split_tokens

  function upper(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len_trim(s)) :: u
    integer :: k
    u = trim(s)
    do k = 1, len(u)
       if (u(k:k) >= 'a' .and. u(k:k) <= 'z') u(k:k) = achar(iachar(u(k:k)) - 32)
    end do
  end function upper

  function cstr(s) result(c)
    character(len=*), intent(in) :: s
    character(kind=c_char) :: c(len_trim(s) + 1)
    integer :: k
    do k = 1, len_trim(s)
       c(k) = s(k:k)
    end do
    c(len_trim(s) + 1) = c_null_char
  end function cstr

  function fstr(c) result(s)
    character(kind=c_char), intent(in) :: c(:)
    character(len=size(c)) :: s
    integer :: k
    s = ''
    do k = 1, size(c)
       if (c(k) == c_null_char) exit
       s(k:k) = c(k)
    end do
  end function fstr

end module ArrayStmtModule
