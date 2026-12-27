! File   : ebeam_pec.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: e-beam lithography proximity-effect correction (PEC) of one layout layer. CTR:
!            exec ebeampec <db:layer> [key=value ...]        (see EbeamPecUsage)
!
! The healed layer (disjoint boxes) is written as a shape table in um; the Python driver
! src/ebeampec/ebeampec.py computes one dose per box so that the absorbed energy at every box's
! boundary control point hits the resist threshold, under the multi-Gaussian proximity PSF
!   psf(r) = sum_k w_k exp(-r^2/s_k^2) / (pi s_k^2),  s = (alpha, beta[, gamma]),
!   w = (1, eta[, nu]) / (1 + eta [+ nu]).
! Forward scattering is evaluated exactly (erf, sparse); backscattering on an FFT grid. The solve
! (GMRES, matrix-free) runs on the CPU (NumPy/SciPy) or a CUDA GPU (CuPy), locally or on an ssh
! host (host=, e.g. a DGX with cuPhoton/CuPy in a venv). The driver writes <out>.dose (dose and
! dose class per box), <out>.report (EBEAMPEC key=value lines, echoed here) and, with gdstk,
! <out>_dose.oas (datatype = dose class, GDS property 1 = dose).
!
! The driver runs as a subprocess: its numerical stack (SciPy, CuPy/cuFFT/cuSPARSE, cuPhoton) is
! Python, and the GPU host is usually another machine.
module EbeamPecModule
  use iso_fortran_env, only: real64, int64, output_unit
  implicit none
  private
  public :: EbeamParams, EbeamResult, EbeamPecParseArgs, EbeamPecUsage, EbeamPecRun

  integer, parameter :: dp = real64

  type :: EbeamParams
     real(dp) :: alpha = 0.03_dp          !> forward scattering range, um (100 kV on Si ~ 0.03)
     real(dp) :: beta = 30.0_dp           !> backscattering range, um (100 kV on Si ~ 30)
     real(dp) :: eta = 0.7_dp             !> backscattered / forward energy
     real(dp) :: gamma = 0.0_dp           !> optional third Gaussian range, um
     real(dp) :: nu = 0.0_dp              !> its weight relative to the forward term
     real(dp) :: thresh = 0.5_dp          !> resist threshold (half-plane units: edge of a pad = 1/2)
     real(dp) :: interior = 2.0_dp        !> target factor for boxes without a boundary edge
     real(dp) :: grid_um = 0.0_dp         !> backscatter grid pitch (0: beta/10)
     real(dp) :: tol = 1.0e-10_dp         !> GMRES relative tolerance
     real(dp) :: unit_um = -1.0_dp        !> layout unit in um (<0: from the file / 0.001)
     real(dp) :: assert_resid = -1.0_dp   !> >0: fail when max |E - target| / T > assert_resid
     real(dp) :: assert_dose(2) = -1.0_dp !> >0: fail unless every dose is in [lo, hi]
     integer :: classes = 0               !> logarithmic dose classes (0: continuous doses)
     integer :: layer_out = -1            !> layer number of the dose layout (<0: source layer)
     logical :: exact = .false.           !> all Gaussians exact (small patterns)
     logical :: correct = .true.          !> correct=0: only report the uniform-dose exposure
     logical :: run = .true.              !> run=0: write the shape table only
     logical :: binary = .false.          !> binary=1: binary float64 IPC (.shapes.bin) instead of ASCII
     character(len=8) :: backend = 'cpu'  !> cpu | gpu
     character(len=256) :: host = ''      !> ssh host for the solve (driver and shapes are copied)
     character(len=512) :: python = 'python3'                         !> local interpreter
     character(len=512) :: remote_python = '~/venv_cuphoton/bin/python'
     character(len=1024) :: driver = ''   !> ebeampec.py (default $EBEAMPEC_DRIVER, then next to the exe)
     character(len=512) :: out = 'ebeampec'
  end type EbeamParams

  type :: EbeamResult
     integer :: shapes = 0, edge_ctrl = 0, interior_ctrl = 0, matvecs = 0, info = 0
     real(dp) :: resid = 0, dose_min = 0, dose_max = 0, dose_mean = 0
     real(dp) :: before_edge(2) = 0, before_rms = 0, before_cd_nm = 0
     real(dp) :: after_edge(2) = 0, after_rms = 0, after_cd_nm = 0
     real(dp) :: quant_rms = 0, quant_cd_nm = 0
     real(dp) :: setup_s = 0, solve_s = 0, total_s = 0, wall_s = 0
     character(len=64) :: backend = '', device = '', grid = ''
     character(len=1024) :: layout = ''
  end type EbeamResult

contains

  subroutine EbeamPecUsage()
    write(output_unit,'(A)') 'usage: exec ebeampec <db:layer> [alpha=um beta=um eta= gamma=um nu= thresh=0.5', &
         '         interior=2 grid=um tol= classes=N layer_out=L exact=0|1 correct=0|1 unit=um', &
         '         backend=cpu|gpu host=<ssh host> python=<exe> remote_python=<exe> driver=<ebeampec.py>', &
         '         out=<prefix> run=0|1 binary=0|1 assert_resid=r assert_dose=lo:hi]'
  end subroutine EbeamPecUsage

  subroutine EbeamPecParseArgs( args, p, status, msg )
    character(len=*), intent(in) :: args
    type(EbeamParams), intent(inout) :: p
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    character(len=1024) :: rest, tok, key, val
    integer :: k, eq, ios, x
    status = 0; msg = ''
    rest = adjustl(args)
    do while( len_trim(rest) > 0 )
       k = index( trim(rest), ' ' )
       if( k == 0 ) then
          tok = rest; rest = ''
       else
          tok = rest(1:k-1); rest = adjustl(rest(k+1:))
       end if
       eq = index( tok, '=' )
       if( eq < 2 ) then
          status = 1; msg = 'ebeampec: expected key=value, got "'//trim(tok)//'"'; return
       end if
       key = tok(1:eq-1); val = tok(eq+1:)
       ios = 0
       select case( trim(key) )
       case( 'alpha' );    read(val,*,iostat=ios) p%alpha
       case( 'beta' );     read(val,*,iostat=ios) p%beta
       case( 'eta' );      read(val,*,iostat=ios) p%eta
       case( 'gamma' );    read(val,*,iostat=ios) p%gamma
       case( 'nu' );       read(val,*,iostat=ios) p%nu
       case( 'thresh' );   read(val,*,iostat=ios) p%thresh
       case( 'interior' ); read(val,*,iostat=ios) p%interior
       case( 'grid' );     read(val,*,iostat=ios) p%grid_um
       case( 'tol' );      read(val,*,iostat=ios) p%tol
       case( 'unit' );     read(val,*,iostat=ios) p%unit_um
       case( 'classes' );  read(val,*,iostat=ios) p%classes
       case( 'layer_out' ); read(val,*,iostat=ios) p%layer_out
       case( 'assert_resid' ); read(val,*,iostat=ios) p%assert_resid
       case( 'assert_dose' )
          x = index( val, ':' )
          if( x < 2 ) then
             ios = 1
          else
             read(val(1:x-1),*,iostat=ios) p%assert_dose(1)
             if( ios == 0 ) read(val(x+1:),*,iostat=ios) p%assert_dose(2)
          end if
       case( 'exact' );    read(val,*,iostat=ios) x; p%exact = ( x /= 0 )
       case( 'correct' );  read(val,*,iostat=ios) x; p%correct = ( x /= 0 )
       case( 'run' );      read(val,*,iostat=ios) x; p%run = ( x /= 0 )
       case( 'binary' );   read(val,*,iostat=ios) x; p%binary = ( x /= 0 )
       case( 'backend' );  p%backend = val
       case( 'host' );     p%host = val
       case( 'python' );   p%python = val
       case( 'remote_python' ); p%remote_python = val
       case( 'driver' );   p%driver = val
       case( 'out' );      p%out = val
       case default
          status = 1; msg = 'ebeampec: unknown key "'//trim(key)//'"'; return
       end select
       if( ios /= 0 ) then
          status = 1; msg = 'ebeampec: bad value for '//trim(key)//': "'//trim(val)//'"'; return
       end if
    end do
    if( p%alpha <= 0 .or. p%beta <= 0 .or. p%eta < 0 .or. p%nu < 0 .or. p%gamma < 0 ) then
       status = 1; msg = 'ebeampec: need alpha > 0, beta > 0, eta >= 0, gamma >= 0, nu >= 0'
    else if( p%thresh <= 0 .or. p%interior <= 0 .or. p%grid_um < 0 .or. p%classes < 0 ) then
       status = 1; msg = 'ebeampec: need thresh > 0, interior > 0, grid >= 0, classes >= 0'
    else if( trim(p%backend) /= 'cpu' .and. trim(p%backend) /= 'gpu' ) then
       status = 1; msg = 'ebeampec: backend must be cpu or gpu'
    end if
  end subroutine EbeamPecParseArgs

  !> box(1:4, i) = x1, y1, x2, y2 in um. status 0 ok, 1 run failure, 2 assertion failure.
  subroutine EbeamPecRun( p, nbox, box, layer, res, status, msg )
    type(EbeamParams), intent(in) :: p
    integer(int64), intent(in) :: nbox
    real(dp), intent(in) :: box(:, :)
    integer, intent(in) :: layer
    type(EbeamResult), intent(out) :: res
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    character(len=1024) :: drv, exe
    character(len=8192) :: cmd
    character(len=64) :: num
    integer :: u, ios, ln, st, ex, sl, lo
    integer(int64) :: i
    logical :: ok
    status = 0; msg = ''
    ! --- shape table (binary float64 stream when binary=1, else legacy ASCII)
    if( p%binary ) then
       open( newunit=u, file=trim(p%out)//'.shapes.bin', access='stream', form='unformatted', &
            status='replace', action='write', iostat=ios )
       if( ios /= 0 ) then
          status = 1; msg = 'ebeampec: cannot write '//trim(p%out)//'.shapes.bin'; return
       end if
       if( nbox > 0_int64 ) write(u) box(1:4, 1:nbox)
       close(u)
    else
       open( newunit=u, file=trim(p%out)//'.shapes', status='replace', action='write', iostat=ios )
       if( ios /= 0 ) then
          status = 1; msg = 'ebeampec: cannot write '//trim(p%out)//'.shapes'; return
       end if
       write(u,'(A,I0,A)') '# ebeampec shape table: ', nbox, ' boxes, x1 y1 x2 y2 in um'
       do i = 1, nbox
          write(u,'(4ES24.16)') box(1:4, i)
       end do
       close(u)
    end if
    res%shapes = int( nbox )
    if( .not. p%run ) return
    ! --- driver
    drv = p%driver
    if( len_trim(drv) == 0 ) then
       call get_environment_variable( 'EBEAMPEC_DRIVER', drv, ln, st )
       if( st /= 0 .or. ln == 0 ) then
          call get_command_argument( 0, exe )
          sl = index( exe, '/', back=.true. )
          drv = exe(1:sl)//'ebeampec/ebeampec.py'
       end if
    end if
    inquire( file=trim(drv), exist=ok )
    if( .not. ok ) then
       status = 1; msg = 'ebeampec: driver not found: '//trim(drv)//' (set EBEAMPEC_DRIVER or driver=)'; return
    end if
    lo = layer
    if( p%layer_out >= 0 ) lo = p%layer_out
    if( p%binary ) then
       write(cmd,'(*(A))') trim(p%python), ' ', trim(drv), ' correct --shapes ', trim(p%out), '.shapes.bin --shapes-bin --out ', &
            trim(p%out), ' --backend ', trim(p%backend), ' --alpha ', g(p%alpha), ' --beta ', g(p%beta), &
            ' --eta ', g(p%eta), ' --gamma ', g(p%gamma), ' --nu ', g(p%nu), ' --thresh ', g(p%thresh), &
            ' --interior ', g(p%interior), ' --grid ', g(p%grid_um), ' --tol ', g(p%tol), &
            ' --classes ', i0(p%classes), ' --layer ', i0(lo), ' --unit-um ', g(p%unit_um)
    else
       write(cmd,'(*(A))') trim(p%python), ' ', trim(drv), ' correct --shapes ', trim(p%out), '.shapes --out ', &
            trim(p%out), ' --backend ', trim(p%backend), ' --alpha ', g(p%alpha), ' --beta ', g(p%beta), &
            ' --eta ', g(p%eta), ' --gamma ', g(p%gamma), ' --nu ', g(p%nu), ' --thresh ', g(p%thresh), &
            ' --interior ', g(p%interior), ' --grid ', g(p%grid_um), ' --tol ', g(p%tol), &
            ' --classes ', i0(p%classes), ' --layer ', i0(lo), ' --unit-um ', g(p%unit_um)
    end if
    if( p%exact ) cmd = trim(cmd)//' --exact'
    if( .not. p%correct ) cmd = trim(cmd)//' --no-correct'
    if( len_trim(p%host) > 0 ) cmd = trim(cmd)//' --host '//trim(p%host)//' --remote-python '//trim(p%remote_python)
    cmd = trim(cmd)//' > '//trim(p%out)//'.log 2>&1'
    write(output_unit,'(A,I0,A,A,A,A,A,A)') 'INFO: ebeampec: ', nbox, ' boxes -> ', trim(drv), ' backend=', &
         trim(p%backend), ' host=', trim(p%host)
    call execute_command_line( trim(cmd), wait=.true., exitstat=ex, cmdstat=st )
    if( st /= 0 .or. ex /= 0 ) then
       write(num,'(A,I0,A,I0,A)') ' (exit ', ex, ', cmdstat ', st, ')'
       status = 1; msg = 'ebeampec: driver failed'//trim(num)//', see '//trim(p%out)//'.log'; return
    end if
    call ReadReport( trim(p%out)//'.report', res, status, msg )
    if( status /= 0 ) return
    if( p%assert_resid > 0 .and. p%correct ) then
       if( .not. ( res%resid <= p%assert_resid ) ) then
          write(num,'(ES10.3)') res%resid
          status = 2; msg = 'ebeampec: residual '//trim(num)//' above assert_resid'
       end if
    end if
    if( p%assert_dose(1) > 0 ) then
       if( .not. ( res%dose_min >= p%assert_dose(1) .and. res%dose_max <= p%assert_dose(2) ) ) then
          status = 2; msg = 'ebeampec: doses outside assert_dose'
       end if
    end if
  contains
    function g( x ) result(s)
      real(dp), intent(in) :: x
      character(len=:), allocatable :: s
      character(len=32) :: b
      write(b,'(ES23.15E3)') x
      s = trim(adjustl(b))
    end function g
    function i0( k ) result(s)
      integer, intent(in) :: k
      character(len=:), allocatable :: s
      character(len=16) :: b
      write(b,'(I0)') k
      s = trim(b)
    end function i0
  end subroutine EbeamPecRun

  !> parse the EBEAMPEC key=value lines of <out>.report
  subroutine ReadReport( path, r, status, msg )
    character(len=*), intent(in) :: path
    type(EbeamResult), intent(inout) :: r
    integer, intent(inout) :: status
    character(len=:), allocatable, intent(inout) :: msg
    character(len=8192) :: line
    character(len=1024) :: tok, key, val
    integer :: u, ios, k, eq
    logical :: seen
    open( newunit=u, file=path, status='old', action='read', iostat=ios )
    if( ios /= 0 ) then
       status = 1; msg = 'ebeampec: no report '//path; return
    end if
    seen = .false.
    do
       read(u,'(A)',iostat=ios) line
       if( ios /= 0 ) exit
       if( line(1:9) /= 'EBEAMPEC ' ) cycle
       line = adjustl(line(10:))
       do while( len_trim(line) > 0 )
          k = index( trim(line), ' ' )
          if( k == 0 ) then
             tok = line; line = ''
          else
             tok = line(1:k-1); line = adjustl(line(k+1:))
          end if
          eq = index( tok, '=' )
          if( eq < 2 ) cycle
          key = tok(1:eq-1); val = tok(eq+1:)
          select case( trim(key) )
          case( 'shapes' );          read(val,*,iostat=ios) r%shapes; seen = .true.
          case( 'edge_ctrl' );       read(val,*,iostat=ios) r%edge_ctrl
          case( 'interior_ctrl' );   read(val,*,iostat=ios) r%interior_ctrl
          case( 'matvecs' );         read(val,*,iostat=ios) r%matvecs
          case( 'gmres_info' );      read(val,*,iostat=ios) r%info
          case( 'resid' );           read(val,*,iostat=ios) r%resid
          case( 'dose_min' );        read(val,*,iostat=ios) r%dose_min
          case( 'dose_max' );        read(val,*,iostat=ios) r%dose_max
          case( 'dose_mean' );       read(val,*,iostat=ios) r%dose_mean
          case( 'before_edge_min' ); read(val,*,iostat=ios) r%before_edge(1)
          case( 'before_edge_max' ); read(val,*,iostat=ios) r%before_edge(2)
          case( 'before_edge_rms' ); read(val,*,iostat=ios) r%before_rms
          case( 'before_cd_err_nm' ); read(val,*,iostat=ios) r%before_cd_nm
          case( 'after_edge_min' );  read(val,*,iostat=ios) r%after_edge(1)
          case( 'after_edge_max' );  read(val,*,iostat=ios) r%after_edge(2)
          case( 'after_edge_rms' );  read(val,*,iostat=ios) r%after_rms
          case( 'after_cd_err_nm' ); read(val,*,iostat=ios) r%after_cd_nm
          case( 'quant_edge_rms' );  read(val,*,iostat=ios) r%quant_rms
          case( 'quant_cd_err_nm' ); read(val,*,iostat=ios) r%quant_cd_nm
          case( 'setup_s' );         read(val,*,iostat=ios) r%setup_s
          case( 'solve_s' );         read(val,*,iostat=ios) r%solve_s
          case( 'total_s' );         read(val,*,iostat=ios) r%total_s
          case( 'wall_s' );          read(val,*,iostat=ios) r%wall_s
          case( 'backend' );         r%backend = val
          case( 'device' );          r%device = val
          case( 'grid' );            r%grid = val
          case( 'layout' );          r%layout = val
          end select
       end do
    end do
    close(u)
    if( .not. seen ) then
       status = 1; msg = 'ebeampec: report '//path//' has no result line'
    end if
  end subroutine ReadReport

end module EbeamPecModule
