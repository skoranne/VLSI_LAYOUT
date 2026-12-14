! File   : wafer_warp.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: wafer-level TSV warpage through NASTRAN MODERN. CTR:
!            exec waferwarp <db:tsv_layer> [key=value ...]        (see WaferWarpUsage)
!
! The TSV layer of one die (the layout) gives an area-density map. The die is stepped over the
! wafer; the TSV layer of depth d becomes an effective layer whose properties come from the local
! Cu / SiO2-liner / Si fractions (biaxial Voigt mixing: iso-strain in the wafer plane). The
! wafer (Si substrate + TSV layer) is cooled by dT, and the CTE mismatch bends it.
!
! FE model (NASTRAN-95 bulk data, units um / uN / MPa): a full disc, polar mesh (nr rings x nt
! sectors, CTRIA3 fan at the centre, CQUAD4 elsewhere), two plate layers at their mid-surfaces
! (Si substrate z = 0, TSV layer z = (t-d)/2 + d/2) joined grid by grid with CRIGD2 rigid links:
! the Kirchhoff "plane sections" assumption of laminate theory, so each layer keeps its own
! membrane and bending stiffness and the offset couples them. One PSHELL/MAT1 per distinct TSV
! layer composition, TEMPD = dT (TREF 0). Rigid-body motion is removed on the centre grid
! (123 45) and one edge grid (2); drilling dof 6 is SPC'd on the substrate grids (PS field).
!
! NASTRAN runs as a subprocess (one process per analysis): NASTRAN-95 keeps its state in COMMON
! blocks and scratch files and is not re-entrant, and its executive expects a deck on stdin and
! its own working directory. The deck, listing and a w-map CSV are kept for inspection.
!
! Closed forms printed with every run (uniform density f = die average):
!   laminate (2 layers, N = M = 0): eps0, kappa from the 2x2 system, = Timoshenko (1925) bimetal
!   Stoney: kappa = -6 M_f (a_f - a_s) dT d / (M_s t_s^2), the thin-layer limit
!   bow (centre minus edge plane) = -kappa R^2 / 2 for uniform curvature
module WaferWarpModule
  use iso_fortran_env, only: real64, int64, output_unit
  implicit none
  private
  public :: WaferParams, DieMap, WaferResult
  public :: WaferWarpParseArgs, WaferWarpUsage, DieMapInit, DieMapAddBox, DieMapFinish, WaferWarpRun
  public :: LaminateCurvature, StoneyCurvature, MixLayer

  integer, parameter :: dp = real64
  real(dp), parameter :: PI = 3.14159265358979323846_dp

  type :: Material
     real(dp) :: E, nu, alpha                 !> MPa, -, 1/K
  end type Material

  type :: WaferParams
     real(dp) :: diameter_mm = 300.0_dp
     real(dp) :: thick_um = 775.0_dp           !> total wafer thickness (substrate + TSV layer)
     real(dp) :: depth_um = 50.0_dp            !> TSV depth = TSV layer thickness
     real(dp) :: dT = -375.0_dp                !> temperature change (400 C anneal -> 25 C)
     real(dp) :: liner_um = 0.0_dp             !> SiO2 liner thickness inside the drawn TSV hole
     real(dp) :: unit_um = -1.0_dp             !> layout unit in um (<0: from the file / 0.001)
     real(dp) :: die_w_mm = -1.0_dp, die_h_mm = -1.0_dp   !> die size (<0: layout extent)
     real(dp) :: scribe_um = 0.0_dp            !> scribe lane between dies
     real(dp) :: excl_mm = 3.0_dp              !> edge exclusion: no complete die beyond R - excl
     character(len=16) :: tiling = 'die'       !> die: stepped dies; uniform: die-average everywhere
     character(len=16) :: submap = 'auto'      !> density inside a die: tile | die (average) | auto
     integer :: nr = 24, nt = 64               !> wafer mesh: rings, sectors
     integer :: tiles = 16                     !> die density map resolution (tiles x tiles)
     integer :: nsub = 8                       !> density samples per element side
     type(Material) :: si = Material(130000.0_dp, 0.28_dp, 2.6e-6_dp)
     type(Material) :: cu = Material(110000.0_dp, 0.34_dp, 17.0e-6_dp)
     type(Material) :: ox = Material(71000.0_dp, 0.16_dp, 0.5e-6_dp)
     character(len=512) :: out = 'waferwarp'   !> file prefix: <out>.inp .out .err .csv
     character(len=512) :: nastran = ''        !> executable (default $NASTRAN_EXE, then built-in)
     real(dp) :: assert_rtol = -1.0_dp         !> >0: fail when |bow/bow_laminate - 1| > rtol
     logical :: run = .true.                   !> run=0: write the deck only
  end type WaferParams

  !> TSV area density of one die on tiles x tiles tiles, and its liner share
  type :: DieMap
     integer :: n = 0
     real(dp) :: w = 0, h = 0                  !> die size, um
     real(dp), allocatable :: area(:, :)       !> drawn TSV area per tile, um^2
     real(dp), allocatable :: dens(:, :)       !> area fraction per tile
     real(dp) :: f_avg = 0                     !> die-average drawn TSV fraction
     real(dp) :: perim_um = 0, area_um2 = 0    !> outline perimeter and area of the TSV layer
     real(dp) :: liner_share = 0               !> fraction of the drawn TSV area that is liner
     integer(int64) :: nbox = 0
  end type DieMap

  type :: WaferResult
     real(dp) :: f_die = 0, f_wafer = 0        !> die-average and wafer-average drawn TSV fraction
     real(dp) :: w_center = 0, w_edge = 0      !> w at the centre, mean w on the edge ring
     real(dp) :: bow = 0                       !> centre minus the plane through the edge ring
     real(dp) :: warp = 0                      !> peak-to-valley about the best-fit plane
     real(dp) :: kappa_fit = 0                 !> w = a + bx + cy + kappa (x^2 + y^2) / 2, 1/um
     real(dp) :: kappa_lam = 0, bow_lam = 0    !> laminate (Timoshenko) closed form, uniform f_die
     real(dp) :: kappa_stoney = 0, bow_stoney = 0
     real(dp) :: s_tsv(2) = 0, s_si(2) = 0     !> min/max principal stress per layer (MPa)
     real(dp) :: s_tsv_c(2) = 0, s_si_c(2) = 0 !> first CQUAD4 element, (bottom, top) fibre, normal-x
     real(dp) :: s_lam_tsv(2) = 0, s_lam_si(2) = 0  !> laminate stresses (bottom, top) per layer
     real(dp) :: s_cu_c = 0                    !> biaxial stress in the Cu at the centre (iso-strain)
     integer :: ngrid = 0, nelem = 0, nprop = 0
     real(dp) :: seconds = 0
  end type WaferResult

contains

  subroutine WaferWarpUsage()
    write(output_unit,'(A)') 'exec waferwarp <db:tsv_layer> [key=value ...]', &
      '  wafer=300 (mm diameter)  thick=775 (um, total)  depth=50 (um TSV depth)  dT=-375 (K)', &
      '  liner=0 (um SiO2 inside drawn hole)  unit=<um per layout unit, default from file or 0.001>', &
      '  die=WxH (mm, default layout extent)  scribe=0 (um)  excl=3 (mm)  tiling=die|uniform', &
      '  submap=auto|tile|die  tiles=16  nr=24  nt=64  nsub=8', &
      '  Esi= nusi= asi= Ecu= nucu= acu= Eox= nuox= aox= (MPa, -, 1/K)', &
      '  out=waferwarp (file prefix)  nastran=<exe> (default $NASTRAN_EXE)  run=1|0  assert_rtol=<r>'
  end subroutine WaferWarpUsage

  !> key=value tokens after the layer spec
  subroutine WaferWarpParseArgs( args, p, status, msg )
    character(len=*), intent(in) :: args
    type(WaferParams), intent(inout) :: p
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
          status = 1; msg = 'waferwarp: expected key=value, got "'//trim(tok)//'"'; return
       end if
       key = tok(1:eq-1); val = tok(eq+1:)
       ios = 0
       select case( trim(key) )
       case( 'wafer' );   read(val,*,iostat=ios) p%diameter_mm
       case( 'thick' );   read(val,*,iostat=ios) p%thick_um
       case( 'depth' );   read(val,*,iostat=ios) p%depth_um
       case( 'dT', 'dt' ); read(val,*,iostat=ios) p%dT
       case( 'liner' );   read(val,*,iostat=ios) p%liner_um
       case( 'unit' );    read(val,*,iostat=ios) p%unit_um
       case( 'scribe' );  read(val,*,iostat=ios) p%scribe_um
       case( 'excl' );    read(val,*,iostat=ios) p%excl_mm
       case( 'nr' );      read(val,*,iostat=ios) p%nr
       case( 'nt' );      read(val,*,iostat=ios) p%nt
       case( 'tiles' );   read(val,*,iostat=ios) p%tiles
       case( 'nsub' );    read(val,*,iostat=ios) p%nsub
       case( 'Esi' );     read(val,*,iostat=ios) p%si%E
       case( 'nusi' );    read(val,*,iostat=ios) p%si%nu
       case( 'asi' );     read(val,*,iostat=ios) p%si%alpha
       case( 'Ecu' );     read(val,*,iostat=ios) p%cu%E
       case( 'nucu' );    read(val,*,iostat=ios) p%cu%nu
       case( 'acu' );     read(val,*,iostat=ios) p%cu%alpha
       case( 'Eox' );     read(val,*,iostat=ios) p%ox%E
       case( 'nuox' );    read(val,*,iostat=ios) p%ox%nu
       case( 'aox' );     read(val,*,iostat=ios) p%ox%alpha
       case( 'assert_rtol' ); read(val,*,iostat=ios) p%assert_rtol
       case( 'out' );     p%out = val
       case( 'nastran' ); p%nastran = val
       case( 'tiling' );  p%tiling = val
       case( 'submap' );  p%submap = val
       case( 'run' )
          read(val,*,iostat=ios) x
          p%run = ( x /= 0 )
       case( 'die' )
          x = scan( val, 'xX' )
          if( x == 0 ) then
             read(val,*,iostat=ios) p%die_w_mm
             p%die_h_mm = p%die_w_mm
          else
             read(val(1:x-1),*,iostat=ios) p%die_w_mm
             if( ios == 0 ) read(val(x+1:),*,iostat=ios) p%die_h_mm
          end if
       case default
          status = 1; msg = 'waferwarp: unknown key "'//trim(key)//'"'; return
       end select
       if( ios /= 0 ) then
          status = 1; msg = 'waferwarp: bad value for '//trim(key)//': "'//trim(val)//'"'; return
       end if
    end do
    if( p%depth_um <= 0 .or. p%depth_um >= p%thick_um ) then
       status = 1; msg = 'waferwarp: need 0 < depth < thick'
    else if( p%nr < 2 .or. p%nt < 8 .or. p%tiles < 1 .or. p%nsub < 1 ) then
       status = 1; msg = 'waferwarp: need nr >= 2, nt >= 8, tiles >= 1, nsub >= 1'
    else if( trim(p%tiling) /= 'die' .and. trim(p%tiling) /= 'uniform' ) then
       status = 1; msg = 'waferwarp: tiling must be die or uniform'
    else if( all( trim(p%submap) /= [character(len=4) :: 'auto', 'tile', 'die'] ) ) then
       status = 1; msg = 'waferwarp: submap must be auto, tile or die'
    end if
  end subroutine WaferWarpParseArgs

  subroutine DieMapInit( m, n, w_um, h_um )
    type(DieMap), intent(out) :: m
    integer, intent(in) :: n
    real(dp), intent(in) :: w_um, h_um
    m%n = n; m%w = w_um; m%h = h_um
    allocate( m%area(n, n), m%dens(n, n) )
    m%area = 0; m%dens = 0
  end subroutine DieMapInit

  !> add one TSV box (um, die coordinates: origin at the die's lower-left corner); the part
  !> outside the die is ignored. Boxes must be interior-disjoint (a healed layer).
  subroutine DieMapAddBox( m, x1, y1, x2, y2 )
    type(DieMap), intent(inout) :: m
    real(dp), intent(in) :: x1, y1, x2, y2
    real(dp) :: tw, th, ax, ay
    integer :: i, j, i1, i2, j1, j2
    tw = m%w / m%n; th = m%h / m%n
    i1 = max( 1, int( x1 / tw ) + 1 ); i2 = min( m%n, int( x2 / tw ) + 1 )
    j1 = max( 1, int( y1 / th ) + 1 ); j2 = min( m%n, int( y2 / th ) + 1 )
    do j = j1, j2
       ay = min( y2, j*th ) - max( y1, (j-1)*th )
       if( ay <= 0 ) cycle
       do i = i1, i2
          ax = min( x2, i*tw ) - max( x1, (i-1)*tw )
          if( ax > 0 ) m%area(i, j) = m%area(i, j) + ax*ay
       end do
    end do
    m%nbox = m%nbox + 1
  end subroutine DieMapAddBox

  !> densities, die average and liner share (liner = perimeter x liner thickness, thin-liner
  !> approximation, inside the drawn hole)
  subroutine DieMapFinish( m, perim_um, liner_um )
    type(DieMap), intent(inout) :: m
    real(dp), intent(in) :: perim_um, liner_um
    m%dens = m%area / ( (m%w / m%n) * (m%h / m%n) )
    m%dens = min( 1.0_dp, max( 0.0_dp, m%dens ) )
    m%area_um2 = sum( m%area )
    m%f_avg = m%area_um2 / ( m%w * m%h )
    m%perim_um = perim_um
    m%liner_share = 0
    if( m%area_um2 > 0 ) m%liner_share = min( 1.0_dp, perim_um * liner_um / m%area_um2 )
  end subroutine DieMapFinish

  !> effective TSV-layer material: Cu fraction fc, SiO2 fraction fo, Si the rest. Biaxial Voigt:
  !> M = sum f_i M_i (M = E/(1-nu)), alpha = sum f_i M_i alpha_i / M, nu = sum f_i nu_i
  pure function MixLayer( p, fc, fo ) result(m)
    type(WaferParams), intent(in) :: p
    real(dp), intent(in) :: fc, fo
    type(Material) :: m
    real(dp) :: fs, Mc, Mo, Ms, Mm
    fs = 1.0_dp - fc - fo
    Mc = p%cu%E / (1 - p%cu%nu); Mo = p%ox%E / (1 - p%ox%nu); Ms = p%si%E / (1 - p%si%nu)
    Mm = fc*Mc + fo*Mo + fs*Ms
    m%nu = fc*p%cu%nu + fo*p%ox%nu + fs*p%si%nu
    m%alpha = ( fc*Mc*p%cu%alpha + fo*Mo*p%ox%alpha + fs*Ms*p%si%alpha ) / Mm
    m%E = Mm * (1 - m%nu)
  end function MixLayer

  !> free two-layer plate, equi-biaxial: eps(z) = eps0 - z kappa (kappa = d2w/dr2, z up), with
  !> N = M = 0. Layer 1 (substrate) on [-t1/2, t1/2], layer 2 on top of it. Returns kappa, eps0
  !> and the layer stresses at (bottom, top) of each layer. Equals Timoshenko's bimetal formula.
  subroutine LaminateCurvature( m1, t1, m2, t2, dT, kappa, eps0, s1, s2 )
    type(Material), intent(in) :: m1, m2
    real(dp), intent(in) :: t1, t2, dT
    real(dp), intent(out) :: kappa, eps0, s1(2), s2(2)
    real(dp) :: M(2), z0(2), z1(2), a(2), A11, A12, A22, b1, b2, det
    integer :: i
    M = [ m1%E/(1-m1%nu), m2%E/(1-m2%nu) ]
    a = [ m1%alpha, m2%alpha ]
    z0 = [ -t1/2, t1/2 ]; z1 = [ t1/2, t1/2 + t2 ]
    A11 = 0; A12 = 0; A22 = 0; b1 = 0; b2 = 0
    do i = 1, 2                       ! int M (eps0 - z k - a dT) dz = 0 and int M z (...) dz = 0
       A11 = A11 + M(i)*(z1(i) - z0(i))
       A12 = A12 - M(i)*(z1(i)**2 - z0(i)**2)/2
       A22 = A22 - M(i)*(z1(i)**3 - z0(i)**3)/3
       b1 = b1 + M(i)*a(i)*dT*(z1(i) - z0(i))
       b2 = b2 + M(i)*a(i)*dT*(z1(i)**2 - z0(i)**2)/2
    end do
    ! [A11 A12; -A12 A22] [eps0; kappa] = [b1; b2]   (second row: int M z eps0 dz = -A12 eps0)
    det = A11*A22 + A12*A12
    eps0 = ( b1*A22 - A12*b2 ) / det
    kappa = ( A11*b2 + A12*b1 ) / det
    s1 = M(1) * ( eps0 - [z0(1), z1(1)]*kappa - a(1)*dT )
    s2 = M(2) * ( eps0 - [z0(2), z1(2)]*kappa - a(2)*dT )
  end subroutine LaminateCurvature

  !> Stoney: thin film (2) of thickness tf on substrate (1) of thickness ts
  pure function StoneyCurvature( ms, ts, mf, tf, dT ) result(kappa)
    type(Material), intent(in) :: ms, mf
    real(dp), intent(in) :: ts, tf, dT
    real(dp) :: kappa
    kappa = -6.0_dp * ( mf%E/(1-mf%nu) ) * ( mf%alpha - ms%alpha ) * dT * tf / ( ( ms%E/(1-ms%nu) ) * ts**2 )
  end function StoneyCurvature

  ! ------------------------------------------------------------------------------------------
  ! wafer model, deck, run, results
  ! ------------------------------------------------------------------------------------------

  !> drawn TSV fraction at wafer point (x, y) um
  pure function DensityAt( p, m, x, y, R, use_tiles ) result(f)
    type(WaferParams), intent(in) :: p
    type(DieMap), intent(in) :: m
    real(dp), intent(in) :: x, y, R
    logical, intent(in) :: use_tiles
    real(dp) :: f, px, py, u, v, cx, cy, ru
    integer :: ix, iy, i, j
    f = 0
    if( trim(p%tiling) == 'uniform' ) then
       f = m%f_avg
       return
    end if
    px = m%w + p%scribe_um; py = m%h + p%scribe_um
    ix = nint( x / px ); iy = nint( y / py )          ! dies centred on (ix px, iy py)
    cx = ix*px; cy = iy*py
    u = x - cx + m%w/2; v = y - cy + m%h/2
    if( u < 0 .or. u > m%w .or. v < 0 .or. v > m%h ) return     ! scribe lane
    ru = R - 1000.0_dp*p%excl_mm                                ! complete dies only
    if( hypot( abs(cx) + m%w/2, abs(cy) + m%h/2 ) > ru ) return
    if( use_tiles ) then
       i = min( m%n, int( u / (m%w/m%n) ) + 1 ); j = min( m%n, int( v / (m%h/m%n) ) + 1 )
       f = m%dens(i, j)
    else
       f = m%f_avg
    end if
  end function DensityAt

  subroutine WaferWarpRun( p, m, res, status, msg )
    type(WaferParams), intent(in) :: p
    type(DieMap), intent(in) :: m
    type(WaferResult), intent(out) :: res
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    real(dp) :: R, tb, d, za, hr, eps0, fsum, asum, r0, r1, th0, th1, rr, tt, dA
    real(dp), allocatable :: fel(:), comp(:)
    integer, allocatable :: pid(:)
    integer :: ne, i, j, e, is, js, nc, k, u, ncm
    logical :: use_tiles
    type(Material) :: mf, mavg
    integer(int64) :: c0, c1, rate
    status = 0; msg = ''; ncm = 0
    call system_clock( c0, rate )
    R = 500.0_dp * p%diameter_mm
    d = p%depth_um; tb = p%thick_um - d; za = tb/2 + d/2
    hr = R / p%nr
    use_tiles = trim(p%submap) == 'tile' .or. &
         ( trim(p%submap) == 'auto' .and. hr <= 0.5_dp*min( m%w, m%h ) )
    ! closed forms with the die-average composition
    res%f_die = m%f_avg
    mavg = MixLayer( p, m%f_avg*(1 - m%liner_share), m%f_avg*m%liner_share )
    call LaminateCurvature( p%si, tb, mavg, d, p%dT, res%kappa_lam, eps0, res%s_lam_si, res%s_lam_tsv )
    res%bow_lam = -res%kappa_lam * R*R / 2
    res%kappa_stoney = StoneyCurvature( p%si, tb, mavg, d, p%dT )
    res%bow_stoney = -res%kappa_stoney * R*R / 2
    ! element compositions: ring i (1..nr) x sector j, ring 1 = centre triangles
    ne = p%nr * p%nt
    allocate( fel(ne) )
    fsum = 0; asum = 0
    e = 0
    do i = 1, p%nr
       r0 = (i-1)*hr; r1 = i*hr
       do j = 1, p%nt
          th0 = 2*PI*(j-1)/p%nt; th1 = 2*PI*j/p%nt
          e = e + 1
          fel(e) = 0; dA = 0
          do is = 1, p%nsub
             rr = r0 + (is - 0.5_dp)*(r1 - r0)/p%nsub
             do js = 1, p%nsub
                tt = th0 + (js - 0.5_dp)*(th1 - th0)/p%nsub
                fel(e) = fel(e) + rr * DensityAt( p, m, rr*cos(tt), rr*sin(tt), R, use_tiles )
                dA = dA + rr
             end do
          end do
          fel(e) = fel(e) / dA
          fsum = fsum + fel(e) * (r1*r1 - r0*r0); asum = asum + (r1*r1 - r0*r0)
       end do
    end do
    res%f_wafer = fsum / asum
    ! distinct compositions (to 1e-7 in fraction) -> one PSHELL/MAT1 each
    allocate( comp(ne), pid(ne) )
    nc = 0
    do e = 1, ne
       k = 0
       do i = 1, nc
          if( abs( comp(i) - fel(e) ) <= 1.0e-7_dp ) then
             k = i; exit
          end if
       end do
       if( k == 0 ) then
          nc = nc + 1; comp(nc) = fel(e); k = nc
       end if
       pid(e) = k
    end do
    res%nprop = nc
    res%ngrid = 2*( 1 + p%nr*p%nt ); res%nelem = 2*ne
    call WriteDeck()
    if( status /= 0 .or. .not. p%run ) return
    call RunNastran()
    if( status /= 0 ) return
    call ReadResults()
    call system_clock( c1 )
    res%seconds = real( c1 - c0, dp ) / rate
    if( status == 0 .and. p%assert_rtol > 0 .and. res%bow_lam /= 0 ) then
       if( abs( res%bow / res%bow_lam - 1 ) > p%assert_rtol ) then
          status = 2
          write(msg,'(A,ES12.5,A,ES12.5,A,ES9.2)') 'waferwarp assert: bow ', res%bow, ' vs laminate ', &
               res%bow_lam, ' beyond rtol ', p%assert_rtol
       end if
    end if

  contains

    integer function gid( layer, ir, jt )
      integer, intent(in) :: layer, ir, jt          ! layer 0 Si, 1 TSV; ring 0..nr; sector 1..nt
      gid = 1 + 1000000*layer
      if( ir > 0 ) gid = gid + (ir - 1)*p%nt + jt
    end function gid

    function f16( x ) result(s)
      real(dp), intent(in) :: x
      character(len=16) :: s
      write(s,'(ES16.9)') x
    end function f16

    function i8f( i ) result(s)
      integer, intent(in) :: i
      character(len=8) :: s
      write(s,'(I8)') i
      s = adjustl(s)
    end function i8f

    subroutine WriteDeck()
      integer :: ios, layer, ir, jt, ncont, jn, eid
      real(dp) :: rad, th, z
      type(Material) :: mt
      character(len=8) :: tag
      open( newunit=u, file=trim(p%out)//'.inp', status='replace', action='write', iostat=ios )
      if( ios /= 0 ) then
         status = 1; msg = 'waferwarp: cannot write '//trim(p%out)//'.inp'; return
      end if
      write(u,'(A)') 'ID    WAFERWARP,MAGPARSER', 'APP   DISP', 'SOL   1,0', 'TIME  600', 'CEND'
      write(u,'(A)') 'TITLE = WAFER WARPAGE FROM TSV LAYOUT (MAGPARSER EXEC WAFERWARP)'
      write(u,'(A,F8.3,A,F7.1,A,F6.1,A,F7.1)') 'SUBTITLE = D(MM)=', p%diameter_mm, ' T(UM)=', p%thick_um, &
           ' TSV DEPTH(UM)=', d, ' DT=', p%dT
      ! output: substrate-grid displacements (SET 1), all plate stresses; no bulk echo
      write(u,'(A)') 'MAXLINES = 99999999', 'ECHO = NONE', 'SPC = 1', 'TEMPERATURE(LOAD) = 10'
      write(u,'(A,I0)') 'SET 1 = 1 THRU ', gid(0, p%nr, p%nt)
      write(u,'(A)') 'DISP = 1', 'STRESS = ALL', 'BEGIN BULK'
      ncont = 0
      do layer = 0, 1
         z = merge( 0.0_dp, za, layer == 0 )
         do ir = 0, p%nr
            do jt = 1, merge( 1, p%nt, ir == 0 )
               rad = ir*hr; th = 2*PI*(jt-1)/p%nt
               ncont = ncont + 1
               write(tag,'(A,I6.6)') '*G', mod( ncont, 1000000 )
               write(u,'(A8,A16,A16,A16,A16,A8)') 'GRID*   ', adjustl(i8f( gid(layer, ir, jt) )), '', &
                    f16( rad*cos(th) ), f16( rad*sin(th) ), tag
               write(u,'(A8,A16,A16,A16)') tag, f16( z ), '', merge( '6               ', '                ', &
                    layer == 0 )
            end do
         end do
      end do
      ! materials: 1 Si substrate, 100+k TSV layer composition k
      call Mat1( 1, p%si )
      write(u,'(A8,A8,A8,A8,A8,A8,A8)') 'PSHELL  ', '1', '1', f8( tb ), '1', '1.0', '1'
      do k = 1, nc
         mt = MixLayer( p, comp(k)*(1 - m%liner_share), comp(k)*m%liner_share )
         call Mat1( 100 + k, mt )
         write(u,'(A8,A8,A8,A8,A8,A8,A8)') 'PSHELL  ', i8f(100+k), i8f(100+k), f8( d ), i8f(100+k), '1.0', &
              i8f(100+k)
      end do
      do layer = 0, 1
         e = 0
         do ir = 1, p%nr
            do jt = 1, p%nt
               e = e + 1
               jn = mod( jt, p%nt ) + 1
               eid = e + 1000000*layer
               k = merge( 1, 100 + pid(e), layer == 0 )
               if( ir == 1 ) then
                  write(u,'(A8,5A8)') 'CTRIA3  ', i8f(eid), i8f(k), i8f(gid(layer,0,1)), i8f(gid(layer,1,jt)), &
                       i8f(gid(layer,1,jn))
               else
                  write(u,'(A8,6A8)') 'CQUAD4  ', i8f(eid), i8f(k), i8f(gid(layer,ir-1,jt)), &
                       i8f(gid(layer,ir,jt)), i8f(gid(layer,ir,jn)), i8f(gid(layer,ir-1,jn))
               end if
            end do
         end do
      end do
      eid = 3000000
      do ir = 0, p%nr
         do jt = 1, merge( 1, p%nt, ir == 0 )
            eid = eid + 1
            write(u,'(A8,4A8)') 'CRIGD2  ', i8f(eid), i8f(gid(0,ir,jt)), i8f(gid(1,ir,jt)), '123456'
         end do
      end do
      write(u,'(A8,3A8)') 'SPC1    ', '1', '12345', i8f(gid(0,0,1))
      write(u,'(A8,3A8)') 'SPC1    ', '1', '2', i8f(gid(0,p%nr,1))
      write(u,'(A8,A8,A8)') 'TEMPD   ', '10', f8( p%dT )
      write(u,'(A)') 'ENDDATA'
      close(u)
    end subroutine WriteDeck

    !> large-field MAT1*: MID E G NU / RHO A TREF
    subroutine Mat1( mid, mt )
      integer, intent(in) :: mid
      type(Material), intent(in) :: mt
      character(len=8) :: tag
      ncm = ncm + 1
      write(tag,'(A,I6.6)') '*M', ncm
      write(u,'(A8,A16,A16,A16,A16,A8)') 'MAT1*   ', adjustl(i8f(mid)), f16(mt%E), '', f16(mt%nu), tag
      write(u,'(A8,A16,A16,A16)') tag, '', f16(mt%alpha), f16(0.0_dp)
    end subroutine Mat1

    function f8( x ) result(s)
      real(dp), intent(in) :: x
      character(len=8) :: s
      if( abs(x) >= 0.1_dp .and. abs(x) < 9999.0_dp ) then
         write(s,'(F8.3)') x
      else
         write(s,'(ES8.1E1)') x
      end if
      s = adjustl(s)
    end function f8

    subroutine RunNastran()
      character(len=1024) :: exe, rf, ev
      character(len=4096) :: cmd
      character(len=:), allocatable :: base, wdir
      integer :: st, ln, ex, sl
      logical :: ex_ok
      if( len_trim(p%nastran) > 0 ) then
         exe = p%nastran
      else
         call get_environment_variable( 'NASTRAN_EXE', exe, ln, st )
         if( st /= 0 .or. ln == 0 ) exe = '/scratch1/skoranne/OSS_EDA_TOOLS/NASTRAN-95/NASTRAN_MODERN/build/modern/nastran'
      end if
      inquire( file=trim(exe), exist=ex_ok )
      if( .not. ex_ok ) then
         status = 1; msg = 'waferwarp: NASTRAN executable not found: '//trim(exe)//' (set NASTRAN_EXE or nastran=)'
         return
      end if
      ! rigid formats: $NASTRAN_RFDIR, else <root>/test/rf for <root>/build/<x>/nastran. RFDIR is
      ! CHARACTER*44 inside NASTRAN, so it is reached through a short link.
      call get_environment_variable( 'NASTRAN_RFDIR', rf, ln, st )
      if( st /= 0 .or. ln == 0 ) then
         sl = index( exe, '/build/', back=.true. )
         if( sl == 0 ) then
            status = 1; msg = 'waferwarp: set NASTRAN_RFDIR (rigid-format directory)'; return
         end if
         rf = exe(1:sl)//'test/rf'
      end if
      call get_environment_variable( 'USER', ev, ln, st )
      base = trim(p%out)
      sl = index( base, '/', back=.true. )
      wdir = base//'.work'
      write(cmd,'(*(A))') 'ln -sfn ', trim(rf), ' /tmp/n95rf_mp_', trim(ev), ' && rm -rf ', wdir, ' && mkdir -p ', &
           wdir, ' && cd ', wdir, ' && env RFDIR=/tmp/n95rf_mp_', trim(ev), &
           ' DIRCTY=. LOGNM=ww.log FTN11=ww.ft11 FTN12=none PUNCHNM=ww.pch NPTPNM=ww.nptp OPTPNM=none', &
           ' PLTNM=ww.plt DICTNM=ww.dict DBMEM=12000000 OCMEM=4000000 SOF1=sof1 SOF2=sof2', &
           ' FTN13=ft13 FTN14=ft14 FTN15=ft15 FTN16=ft16 FTN17=ft17 FTN18=ft18 FTN19=ft19 FTN20=ft20 FTN21=ft21', &
           ' bash -c ''ulimit -s unlimited; exec "$0"'' ', trim(exe), ' < ../', base(sl+1:), '.inp > ../', &
           base(sl+1:), '.out 2> ../', base(sl+1:), '.err; rc=$?; cd .. && rm -rf ', base(sl+1:), '.work; exit $rc'
      write(output_unit,'(A,A,A,I0,A,I0,A,I0,A)') 'INFO: waferwarp: running NASTRAN on ', base//'.inp', &
           ' (', res%ngrid, ' grids, ', res%nelem, ' elements, ', nc, ' TSV-layer compositions)'
      call execute_command_line( trim(cmd), wait=.true., exitstat=ex, cmdstat=st )
      if( st /= 0 .or. ex /= 0 ) then
         write(cmd,'(A,I0,A,I0,A)') 'waferwarp: NASTRAN failed (exit ', ex, ', cmdstat ', st, '), see '
         status = 1; msg = trim(cmd)//base//'.out/.err'
      end if
    end subroutine RunNastran

    subroutine ReadResults()
      character(len=256) :: line
      integer :: ios, gidv, mode, n1, nw, kk
      real(dp) :: v(9), sx(2)
      real(dp), allocatable :: x(:), y(:), w(:)
      logical, allocatable :: edge(:)
      character(len=4) :: ty
      real(dp) :: A(4,4), b(4), cpl(3), Ae(3,3), be(3)
      integer :: ig, jt, ir, eid, last_eid
      allocate( x(1 + p%nr*p%nt), y(1 + p%nr*p%nt), w(1 + p%nr*p%nt), edge(1 + p%nr*p%nt) )
      w = huge(1.0_dp)
      do ir = 0, p%nr
         do jt = 1, merge( 1, p%nt, ir == 0 )
            ig = gid(0, ir, jt)
            x(ig) = ir*hr*cos( 2*PI*(jt-1)/p%nt ); y(ig) = ir*hr*sin( 2*PI*(jt-1)/p%nt )
            edge(ig) = ir == p%nr
         end do
      end do
      res%s_tsv = [huge(1.0_dp), -huge(1.0_dp)]; res%s_si = res%s_tsv
      open( newunit=u, file=trim(p%out)//'.out', status='old', action='read', iostat=ios )
      if( ios /= 0 ) then
         status = 1; msg = 'waferwarp: no listing '//trim(p%out)//'.out'; return
      end if
      mode = 0; nw = 0; last_eid = -1
      do
         read(u,'(A)',iostat=ios) line
         if( ios /= 0 ) exit
         if( index( line, 'FATAL' ) > 0 ) then
            status = 1; msg = 'waferwarp: NASTRAN: '//trim(adjustl(line)); exit
         end if
         if( index( line, 'D I S P L A C E M E N T   V E C T O R' ) > 0 ) then
            mode = 1; cycle
         else if( index( line, 'S T R E S S E S' ) > 0 ) then
            mode = 2; cycle
         else if( index( line, 'POINT ID.' ) > 0 .or. index( line, 'ELEMENT' ) > 0 ) then
            cycle
         end if
         if( mode == 1 ) then
            read(line,*,iostat=ios) gidv, ty, v(1:6)
            if( ios == 0 .and. trim(ty) == 'G' .and. gidv >= 1 .and. gidv <= size(w) ) then
               w(gidv) = v(3); nw = nw + 1
            end if
         else if( mode == 2 ) then
            if( line(1:1) == '0' ) then
               read(line(2:),*,iostat=ios) eid, v(1:8)
               if( ios /= 0 ) cycle
               last_eid = eid; n1 = 1
            else
               read(line,*,iostat=ios) v(1:8)
               if( ios /= 0 .or. last_eid < 0 ) cycle
               n1 = 2
            end if
            ! v: fibre, sx, sy, sxy, angle, major, minor, shear. The centre CTRIA3 fan is
            ! skipped: NASTRAN-95 CTRIA3 stress recovery is wrong under a TEMPD thermal load
            ! (a constant offset; also in the 1995 F77 build) while CQUAD4 matches laminate
            ! theory, and the displacements are unaffected. "Centre" = first CQUAD4 ring.
            if( mod( last_eid, 1000000 ) > p%nt ) then
               if( last_eid >= 1000000 ) then
                  res%s_tsv = [ min( res%s_tsv(1), v(7) ), max( res%s_tsv(2), v(6) ) ]
                  if( last_eid == 1000001 + p%nt ) res%s_tsv_c(n1) = v(2)
               else
                  res%s_si = [ min( res%s_si(1), v(7) ), max( res%s_si(2), v(6) ) ]
                  if( last_eid == 1 + p%nt ) res%s_si_c(n1) = v(2)
               end if
            end if
            if( n1 == 2 ) last_eid = -1
         end if
      end do
      close(u)
      if( status /= 0 ) return
      if( any( w == huge(1.0_dp) ) ) then
         status = 1; msg = 'waferwarp: displacements missing in '//trim(p%out)//'.out'; return
      end if
      ! plane through the edge ring (least squares) -> bow; full fit -> curvature and warp
      Ae = 0; be = 0; A = 0; b = 0
      do ig = 1, size(w)
         if( edge(ig) ) then
            cpl = [ 1.0_dp, x(ig), y(ig) ]
            do kk = 1, 3
               Ae(:, kk) = Ae(:, kk) + cpl * cpl(kk)
            end do
            be = be + cpl * w(ig)
         end if
         v(1:4) = [ 1.0_dp, x(ig), y(ig), 0.5_dp*( x(ig)**2 + y(ig)**2 ) ]
         do kk = 1, 4
            A(:, kk) = A(:, kk) + v(1:4) * v(kk)
         end do
         b = b + v(1:4) * w(ig)
      end do
      call Solve( Ae, be, 3 )
      call Solve( A, b, 4 )
      res%w_center = w(1)
      res%w_edge = sum( w, mask=edge ) / count( edge )
      res%bow = w(1) - be(1)
      res%kappa_fit = b(4)
      ! warp: peak-to-valley of w about the least-squares plane a + bx + cy of all grids
      Ae = 0; be = 0
      do ig = 1, size(w)
         cpl = [ 1.0_dp, x(ig), y(ig) ]
         do kk = 1, 3
            Ae(:, kk) = Ae(:, kk) + cpl * cpl(kk)
         end do
         be = be + cpl * w(ig)
      end do
      call Solve( Ae, be, 3 )
      sx = [ huge(1.0_dp), -huge(1.0_dp) ]
      do ig = 1, size(w)
         v(1) = w(ig) - ( be(1) + be(2)*x(ig) + be(3)*y(ig) )
         sx = [ min( sx(1), v(1) ), max( sx(2), v(1) ) ]
      end do
      res%warp = sx(2) - sx(1)
      ! Cu stress at the centre, iso-strain with the effective layer (mid-surface strain)
      mf = MixLayer( p, comp(pid(1+p%nt))*(1 - m%liner_share), comp(pid(1+p%nt))*m%liner_share )
      res%s_cu_c = ( p%cu%E/(1 - p%cu%nu) ) * ( 0.5_dp*sum(res%s_tsv_c)/( mf%E/(1 - mf%nu) ) + &
           ( mf%alpha - p%cu%alpha )*p%dT )
      open( newunit=u, file=trim(p%out)//'.csv', status='replace', action='write', iostat=ios )
      if( ios /= 0 ) return
      write(u,'(A)') 'grid,x_um,y_um,w_um'
      do ig = 1, size(w)
         write(u,'(I0,3(",",ES15.7))') ig, x(ig), y(ig), w(ig)
      end do
      close(u)
    end subroutine ReadResults

  end subroutine WaferWarpRun

  !> Gaussian elimination with partial pivoting, n <= 4 (b overwritten by the solution)
  subroutine Solve( A, b, n )
    integer, intent(in) :: n
    real(dp), intent(inout) :: A(:, :), b(:)
    integer :: i, k, piv
    real(dp) :: f, t(size(A,2)), tb
    do k = 1, n
       piv = k - 1 + maxloc( abs( A(k:n, k) ), 1 )
       if( piv /= k ) then
          t = A(k, :); A(k, :) = A(piv, :); A(piv, :) = t
          tb = b(k); b(k) = b(piv); b(piv) = tb
       end if
       do i = k + 1, n
          f = A(i, k) / A(k, k)
          A(i, k:n) = A(i, k:n) - f*A(k, k:n)
          b(i) = b(i) - f*b(k)
       end do
    end do
    do k = n, 1, -1
       b(k) = ( b(k) - sum( A(k, k+1:n)*b(k+1:n) ) ) / A(k, k)
    end do
  end subroutine Solve

end module WaferWarpModule
