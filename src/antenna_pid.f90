! File   : antenna_pid.f90
! Author : Sandeep Koranne (C) 2026. All rights reserved.
! Purpose: sky130 antenna-rule check, plasma-induced-damage (PID) charging solver and antenna
!          repair. CTR:
!            exec antenna <db> [diff=65:20 poly=66:20 ... hvi=75:20] [key=value ...]   (AntennaUsage)
!
! 1. Fabrication sequence. sky130 stack, bottom up: diff, poly, licon, li1, mcon, met1, via, met2,
!    via2, met3, via3, met4, via4, met5. Each layer is etched in turn; during the over-etch of
!    layer X the conductor that a gate sees is the connected component of the stack built so far
!    (layers up to and including X). Connectivity: a cut joins the conductors below and above it
!    where it overlaps them with positive area; boxes of one conductor layer join where they
!    overlap or share an edge of positive length. Diffusion is split by poly: diff AND poly = gate
!    (oxide), diff NOT poly = source/drain/diode diffusion (n+/p or p+/n junction to the substrate),
!    which discharges every node it is connected to ("tiedown alldiffnonfet").
!
! 2. Rule check (partial antenna ratios, sky130A magic tech file, "antenna" section):
!      ratio = A_X(node) / A_gate(node),  A_X = perimeter * thickness (sidewall) or area (surface)
!      limit = ratio_X, or max(ratio_X, slope_X * A_diode + offset_X) when a diode is connected
!    poly sidewall 50 (no diode credit), licon surface 3 (none), li1 sidewall 75 (0, 450),
!    mcon surface 3 (0, 18), met1-5 sidewall 400 (2200, 400), via surface 3 (0, 18),
!    via2-4 surface 6 (0, 36). Thicknesses from the tech file "height" section.
!
! 3. Charging (PID) solver. Plasma current density balance on the node during the over-etch of X
!    (Zhong 2001, NJIT, ch. 4: eq. 4.1/4.2 electron flux to a floating vs a biased electrode; the
!    ICP is uniform to +-5 %, damage is charging by the residual imbalance plus, under rf bias,
!    ion bombardment):
!      A_X J_c (1 - exp((V - V_oc)/T_e)) = sum_g A_g J_FN(V / t_ox,g) + A_d J_D(V)
!      J_c  = J_i(n_e, T_e, M) * imb(r) * f_e(V_dc),   J_i = 0.61 e n_e sqrt(k T_e / M) (Bohm)
!      f_e  = exp(-(V_f0 - V_dc) / T_h)                (eq. 4.1 over 4.2; T_h fitted to Table 4.1)
!      J_FN = A E^2 exp(-B/E), A = 1.25e-6 A/V^2, B = 2.33e10 V/m   (Fowler-Nordheim, Si/SiO2)
!      J_D  = J_ph (1 - exp(-V/V_t)) for V > 0 (plasma-assisted reverse conduction),
!             -J_s (exp(-V/V_t) - 1) for V < 0 (forward)
!    imb(r) = imb_c + (imb_e - imb_c) (r/R)^2 over the wafer radius. The left side is the plasma
!    I-V of the exposed conductor (ion saturation minus retarded electrons; open-circuit potential
!    V_oc), the right side the gate-oxide tunnelling and the diode. It is monotone in V, solved by
!    bisection for every node, etch step and wafer site. The injected charge Q_inj = J_FN t_oe
!    accumulates per gate over all etch steps.
!    Calibration (calibrate=pdk, the default): Q_crit is the charge of a thin-oxide gate with a
!    met1 sidewall ratio of 400 (the PDK limit) at the reference recipe (ICP only, Table 4.1 #2)
!    at the wafer edge; J_ph is the current of 2200 um^2 of that antenna per um^2 of diode (the
!    PDK diode credit). The damage index D = Q_inj / Q_crit is then 1 exactly on the rule
!    boundary for that case, and the solver says how the other layers, diodes, oxide
!    thicknesses, recipes, wafer positions and the accumulation over steps compare.
!    Recipe model (Table 4.1, ICP 800 W, bias 0/10/15/35 W, V_dc +16/-70/-132/-203 V; measured
!    D_it 8.9/4.4/2.4/8.1e11 cm^-2 and dV_fb -0.905/-0.67/-0.57/-0.857 V):
!      X(bias) = X_2 exp(-(V_f0 - V_dc)/T_X) + b_X max(0, E_i - E_th),  E_i = V_p - V_dc
!    with T_X from #2/#3, E_th = E_i(#4), b_X from #5: charging dominates without bias, ion
!    bombardment above ~35 W. The fit is printed with the measured values.
!
! 4. Repair: diode insertion (n x sky130_fd_sc_hd__diode_2, 0.4347 um^2 each, li1 strap to the
!    node's li1) where the rule gives diode credit and the node has li1 at that step, otherwise
!    a jumper: the longest box of the violating layer near the gate is cut and bridged on the next
!    layer up (poly->li1 via licon, li1->met1 via mcon, metN->metN+1 via viaN), so the far part
!    joins the gate only after the layer above is etched. Edits go to <out>_repair.csv
!    (add/del, layer, x1, y1, x2, y2 in um); the check runs again on the edited layout.
!    Placement checks clearance against diff/poly/licon/li1 only; the edits are not DRC-checked.
module AntennaPIDModule
  use iso_fortran_env, only: real64, int64, output_unit
  !$ use omp_lib
  implicit none
  private
  public :: AntParams, AntLayout, AntResult, NLAYER, L_HVI, LAYER_NAME, LAYER_GDS
  public :: AntennaParseArgs, AntennaUsage, AntennaRun, AntLayoutAdd

  integer, parameter :: dp = real64
  integer, parameter :: L_DIFF = 1, L_POLY = 2, L_LICON = 3, L_LI = 4, L_MCON = 5, L_M1 = 6, L_V1 = 7, &
       L_M2 = 8, L_V2 = 9, L_M3 = 10, L_V3 = 11, L_M4 = 12, L_V4 = 13, L_M5 = 14, L_HVI = 15, NLAYER = 15
  character(len=5), parameter :: LAYER_NAME(NLAYER) = [character(len=5) :: 'diff', 'poly', 'licon', 'li1', &
       'mcon', 'met1', 'via', 'met2', 'via2', 'met3', 'via3', 'met4', 'via4', 'met5', 'hvi']
  character(len=5), parameter :: LAYER_GDS(NLAYER) = [character(len=5) :: '65:20', '66:20', '66:44', '67:20', &
       '67:44', '68:20', '68:44', '69:20', '69:44', '70:20', '70:44', '71:20', '71:44', '72:20', '75:20']
  !> thickness (um), sky130A.tech "height" section
  real(dp), parameter :: THICK(NLAYER) = [0.12_dp, 0.18_dp, 0.61_dp, 0.10_dp, 0.34_dp, 0.36_dp, 0.27_dp, &
       0.36_dp, 0.42_dp, 0.845_dp, 0.39_dp, 0.845_dp, 0.505_dp, 1.26_dp, 0.0_dp]
  !> rules: style 0 none, 1 surface, 2 sidewall; slope < 0: no diode credit
  integer, parameter :: STYLE(NLAYER) = [0, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 0]
  real(dp), parameter :: RRATIO(NLAYER) = [0._dp, 50._dp, 3._dp, 75._dp, 3._dp, 400._dp, 3._dp, 400._dp, &
       6._dp, 400._dp, 6._dp, 400._dp, 6._dp, 400._dp, 0._dp]
  real(dp), parameter :: RSLOPE(NLAYER) = [-1._dp, -1._dp, -1._dp, 0._dp, 0._dp, 2200._dp, 0._dp, 2200._dp, &
       0._dp, 2200._dp, 0._dp, 2200._dp, 0._dp, 2200._dp, -1._dp]
  real(dp), parameter :: ROFFSET(NLAYER) = [0._dp, 0._dp, 0._dp, 450._dp, 18._dp, 400._dp, 18._dp, 400._dp, &
       36._dp, 400._dp, 36._dp, 400._dp, 36._dp, 400._dp, 0._dp]
  !> cut size of the cut above each conductor (jumper), um
  real(dp), parameter :: CUTUP(NLAYER) = [0._dp, 0.17_dp, 0._dp, 0.17_dp, 0._dp, 0.15_dp, 0._dp, 0.2_dp, &
       0._dp, 0.2_dp, 0._dp, 0.8_dp, 0._dp, 0._dp, 0._dp]
  !> rules=pdk: SkyWater PDK antenna table (docs/rules/antenna, Table Ig S8P12-10R/S8PIR-10R, = sky130 tech
  !> LEF PWL): EGAR = EA/A_gate - K*A_diode - bonus <= MAX_EGAR, i.e. limit = MAX + K*A_d + bonus (A_d > 0);
  !> thickness = FLT column; via1 6 (36); this is the default. The magic sky130A.tech table (rules=magic) reads the
  !> metal K / bonus columns as slope 2200 / offset 400, uses via1 3 (18) and the magic heights.
  real(dp), parameter :: PDK_THICK(NLAYER) = [0.12_dp, 0.18_dp, 0.61_dp, 0.10_dp, 0.34_dp, 0.35_dp, 0.27_dp, &
       0.35_dp, 0.42_dp, 0.8_dp, 0.39_dp, 0.8_dp, 0.505_dp, 1.2_dp, 0.0_dp]
  real(dp), parameter :: PDK_RATIO(NLAYER) = [0._dp, 50._dp, 3._dp, 75._dp, 3._dp, 400._dp, 6._dp, 400._dp, &
       6._dp, 400._dp, 6._dp, 400._dp, 6._dp, 400._dp, 0._dp]
  real(dp), parameter :: PDK_K(NLAYER) = [-1._dp, -1._dp, -1._dp, 450._dp, 18._dp, 400._dp, 36._dp, 400._dp, &
       36._dp, 400._dp, 36._dp, 400._dp, 36._dp, 400._dp, -1._dp]
  real(dp), parameter :: PDK_BONUS(NLAYER) = [0._dp, 0._dp, 0._dp, 0._dp, 0._dp, 2200._dp, 0._dp, 2200._dp, &
       0._dp, 2200._dp, 0._dp, 2200._dp, 0._dp, 2200._dp, 0._dp]
  real(dp), parameter :: DIODE_AREA = 0.4347_dp      !> sky130_fd_sc_hd__diode_2 ANTENNADIFFAREA
  real(dp), parameter :: DIODE_W = 0.69_dp, DIODE_H = 0.63_dp
  real(dp), parameter :: QE = 1.602176634e-19_dp, ME = 9.1093837e-31_dp, AMU = 1.66053907e-27_dp
  real(dp), parameter :: PI = 3.14159265358979323846_dp, EPS0 = 8.8541878128e-12_dp, KOX = 3.9_dp
  real(dp), parameter :: FN_A = 1.25e-6_dp, FN_B = 2.33e10_dp, VT = 0.02585_dp
  real(dp), parameter :: GEPS = 1.0e-6_dp
  !> Zhong 2001, Table 4.1 and section 4.3: ICP 800 W, bias, induced V_dc, D_it, dV_fb
  real(dp), parameter :: TAB_BIAS(4) = [0._dp, 10._dp, 15._dp, 35._dp]
  real(dp), parameter :: TAB_VDC(4) = [16._dp, -70._dp, -132._dp, -203._dp]
  real(dp), parameter :: TAB_DIT(4) = [8.9e11_dp, 4.4e11_dp, 2.4e11_dp, 8.1e11_dp]
  real(dp), parameter :: TAB_DVFB(4) = [-0.905_dp, -0.67_dp, -0.57_dp, -0.857_dp]

  type :: AntParams
     real(dp) :: unit_um = -1.0_dp
     real(dp) :: icp_w = 800.0_dp, bias_w = 0.0_dp, vdc = -1.0e30_dp
     real(dp) :: te_ev = 4.0_dp, ne0 = 1.0e17_dp, mion_amu = 35.0_dp
     real(dp) :: imb_c = 0.01_dp, imb_e = 0.05_dp, voc = 10.0_dp, t_oe = 10.0_dp
     real(dp) :: tox_thin_nm = 4.1_dp, tox_thick_nm = 11.4_dp
     real(dp) :: jph = -1.0_dp                  !> A/cm^2; < 0: calibrated to the PDK diode credit
     real(dp) :: js = 1.0e-4_dp                 !> A/cm^2 forward saturation (plasma-heated, illuminated)
     real(dp) :: qcrit = -1.0_dp                !> C/cm^2; < 0: calibrated (calibrate=pdk)
     real(dp) :: qbd = 10.0_dp                  !> C/cm^2 thin-oxide charge to breakdown
     real(dp) :: dvth_ref_mv = 10.0_dp          !> threshold shift at D = 1
     integer :: nsite = 5
     integer :: maxdiodes = 1
     integer :: maxpass = 3
     character(len=16) :: repair = 'auto'       !> auto | diode | jumper | none
     character(len=512) :: out = 'antenna'
     logical :: verbose = .false.
     logical :: pdk_rules = .true.              !> rules=pdk (default): SkyWater PDK / tech LEF table (see PDK_*)
     logical :: csv = .false.                   !> csv=1: <out>_<tag>_gates.csv / _recs.csv
     logical :: quiet = .false.                 !> quiet=1: no per-net text lines
     real(dp) :: assert_violations = -1.0_dp    !> >= 0: fail unless the repaired layout has this many
  end type AntParams

  type :: AntLayer
     integer :: n = 0
     real(dp), allocatable :: b(:, :)           !> (4, n): x1 y1 x2 y2, um
     logical, allocatable :: dead(:)
  end type AntLayer

  type :: AntLayout
     type(AntLayer) :: L(NLAYER)
  end type AntLayout

  !> one evaluation (net component at one etch step)
  type :: StageRec
     integer :: stage, net, rep                 !> layer, final net id, representative gate
     real(dp) :: area, ag_thin, ag_thick, ad, ratio, limit
     logical :: viol
     real(dp), allocatable :: v(:), q(:)        !> per site: node potential, Q_inj (C/cm^2) thin
  end type StageRec

  type :: AntResult
     integer :: nnet = 0, ngate = 0, nrec = 0, nviol = 0, ndamaged = 0
     integer, allocatable :: gate_net(:)
     real(dp), allocatable :: gate_box(:, :), gate_area(:), gate_tox(:)
     real(dp), allocatable :: qtot(:, :)        !> (ngate, nsite) C/cm^2
     real(dp), allocatable :: dmax(:)           !> per net: max over gates and sites of D
     integer, allocatable :: dsite(:)           !> site of dmax
     logical, allocatable :: net_viol(:)
     type(StageRec), allocatable :: rec(:)
  end type AntResult

  !> analysis work: nodes, union-find
  type :: Nodes
     integer :: n = 0
     integer :: off(NLAYER) = 0, cnt(NLAYER) = 0
     integer, allocatable :: parent(:)
     real(dp), allocatable :: b(:, :)           !> node boxes (diff: S/D pieces)
     real(dp), allocatable :: ep(:)             !> exposed perimeter of the box in its layer
     integer, allocatable :: src(:)             !> index in the layout layer (diff: source box)
     integer :: ngate = 0
     real(dp), allocatable :: gb(:, :), ga(:), gtox(:)
     integer, allocatable :: gpoly(:)           !> node of the poly box over the gate
  end type Nodes

  type :: Physics
     real(dp) :: ji, jc_ref, fe, fe_vfb, vdc, vp, ei, tthin, tthick, jph, js, qcrit, vref
     real(dp) :: t_dit, t_vfb, eth, b_dit, b_vfb
     real(dp), allocatable :: imb(:), r(:)
  end type Physics

contains

  subroutine AntennaUsage()
    write(*,'(A)') 'exec antenna <db> [layer=gds ...] [key=value ...]'
    write(*,'(A)') '  layers (sky130 GDS default): diff=65:20 poly=66:20 licon=66:44 li1=67:20 mcon=67:44 met1=68:20'
    write(*,'(A)') '     via=68:44 met2=69:20 via2=69:44 met3=70:20 via3=70:44 met4=71:20 via4=71:44 met5=72:20 hvi=75:20'
    write(*,'(A)') '  plasma: icp=800 bias=0 vdc=(Table 4.1) te=4 ne0=1e17 mion=35 imb_c=0.01 imb_e=0.05 voc=10 toe=10'
    write(*,'(A)') '  device: tox=4.1 thick_tox=11.4 qbd=10 jph=(pdk) js=1e-4 qcrit=(pdk) dvth=10 sites=5'
    write(*,'(A)') '  repair=auto|diode|jumper|none maxdiodes=1 maxpass=3 out=antenna unit= verbose=0 assert_violations=-1'
  end subroutine AntennaUsage

  subroutine AntennaParseArgs( args, p, gds, status, msg )
    character(len=*), intent(in) :: args
    type(AntParams), intent(inout) :: p
    character(len=32), intent(inout) :: gds(NLAYER)
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    character(len=1024) :: rest, tok, key, val
    integer :: k, eq, ios, x, l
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
          status = 1; msg = 'antenna: expected key=value, got "'//trim(tok)//'"'; return
       end if
       key = tok(1:eq-1); val = tok(eq+1:)
       ios = 0
       do l = 1, NLAYER
          if( trim(key) == trim(LAYER_NAME(l)) ) then
             gds(l) = val
             exit
          end if
       end do
       if( l <= NLAYER ) cycle
       select case( trim(key) )
       case( 'unit' );      read(val,*,iostat=ios) p%unit_um
       case( 'icp' );       read(val,*,iostat=ios) p%icp_w
       case( 'bias' );      read(val,*,iostat=ios) p%bias_w
       case( 'vdc' );       read(val,*,iostat=ios) p%vdc
       case( 'te' );        read(val,*,iostat=ios) p%te_ev
       case( 'ne0' );       read(val,*,iostat=ios) p%ne0
       case( 'mion' );      read(val,*,iostat=ios) p%mion_amu
       case( 'imb_c' );     read(val,*,iostat=ios) p%imb_c
       case( 'imb_e' );     read(val,*,iostat=ios) p%imb_e
       case( 'voc' );       read(val,*,iostat=ios) p%voc
       case( 'toe' );       read(val,*,iostat=ios) p%t_oe
       case( 'tox' );       read(val,*,iostat=ios) p%tox_thin_nm
       case( 'thick_tox' ); read(val,*,iostat=ios) p%tox_thick_nm
       case( 'jph' );       read(val,*,iostat=ios) p%jph
       case( 'js' );        read(val,*,iostat=ios) p%js
       case( 'qcrit' );     read(val,*,iostat=ios) p%qcrit
       case( 'qbd' );       read(val,*,iostat=ios) p%qbd
       case( 'dvth' );      read(val,*,iostat=ios) p%dvth_ref_mv
       case( 'sites' );     read(val,*,iostat=ios) p%nsite
       case( 'maxdiodes' ); read(val,*,iostat=ios) p%maxdiodes
       case( 'maxpass' );   read(val,*,iostat=ios) p%maxpass
       case( 'assert_violations' ); read(val,*,iostat=ios) p%assert_violations
       case( 'repair' );    p%repair = val
       case( 'out' );       p%out = val
       case( 'verbose' )
          read(val,*,iostat=ios) x
          p%verbose = ( x /= 0 )
       case( 'rules' )
          select case( trim(val) )
          case( 'pdk', 'lef' ); p%pdk_rules = .true.
          case( 'magic' );      p%pdk_rules = .false.
          case default;         ios = 1
          end select
       case( 'csv' )
          read(val,*,iostat=ios) x
          p%csv = ( x /= 0 )
       case( 'quiet' )
          read(val,*,iostat=ios) x
          p%quiet = ( x /= 0 )
       case default
          status = 1; msg = 'antenna: unknown key "'//trim(key)//'"'; return
       end select
       if( ios /= 0 ) then
          status = 1; msg = 'antenna: bad value for '//trim(key)//': "'//trim(val)//'"'; return
       end if
    end do
    if( p%nsite < 1 ) p%nsite = 1
    select case( trim(p%repair) )
    case( 'auto', 'diode', 'jumper', 'none' )
    case default
       status = 1; msg = 'antenna: repair must be auto, diode, jumper or none'
    end select
  end subroutine AntennaParseArgs

  subroutine AntLayoutAdd( lay, l, x1, y1, x2, y2 )
    type(AntLayout), intent(inout) :: lay
    integer, intent(in) :: l
    real(dp), intent(in) :: x1, y1, x2, y2
    real(dp), allocatable :: tb(:, :)
    logical, allocatable :: td(:)
    associate( A => lay%L(l) )
      if( .not. allocated( A%b ) ) then
         allocate( A%b(4, 64), A%dead(64) )
      else if( A%n == size( A%b, 2 ) ) then
         allocate( tb(4, 2*A%n), td(2*A%n) )
         tb(:, 1:A%n) = A%b(:, 1:A%n); td(1:A%n) = A%dead(1:A%n)
         call move_alloc( tb, A%b ); call move_alloc( td, A%dead )
      end if
      A%n = A%n + 1
      A%b(:, A%n) = [ min(x1, x2), min(y1, y2), max(x1, x2), max(y1, y2) ]
      A%dead(A%n) = .false.
    end associate
  end subroutine AntLayoutAdd

  ! ------------------------------------------------------------------------------------------
  ! geometry helpers
  ! ------------------------------------------------------------------------------------------
  pure function ovl( a1, a2, b1, b2 ) result( d )
    real(dp), intent(in) :: a1, a2, b1, b2
    real(dp) :: d
    d = min(a2, b2) - max(a1, b1)
  end function ovl

  !> merge sort of keys, returns permutation
  subroutine sort_index( key, idx )
    real(dp), intent(in) :: key(:)
    integer, intent(out) :: idx(:)
    integer, allocatable :: tmp(:)
    integer :: n, width, i, lo, mid, hi, a, b, k
    n = size(key)
    do i = 1, n
       idx(i) = i
    end do
    if( n < 2 ) return
    allocate( tmp(n) )
    width = 1
    do while( width < n )
       lo = 1
       do while( lo <= n )
          mid = min( lo + width - 1, n ); hi = min( lo + 2*width - 1, n )
          a = lo; b = mid + 1; k = lo
          do while( a <= mid .and. b <= hi )
             if( key(idx(b)) < key(idx(a)) ) then
                tmp(k) = idx(b); b = b + 1
             else
                tmp(k) = idx(a); a = a + 1
             end if
             k = k + 1
          end do
          do while( a <= mid )
             tmp(k) = idx(a); a = a + 1; k = k + 1
          end do
          do while( b <= hi )
             tmp(k) = idx(b); b = b + 1; k = k + 1
          end do
          lo = lo + 2*width
       end do
       idx(1:n) = tmp(1:n)
       width = 2*width
    end do
  end subroutine sort_index

  !> all pairs (i in A, j in B) whose boxes intersect with positive area (mode 0) or overlap/touch
  !> along an edge of positive length (mode 1). same = .true.: A is B, report i < j only.
  subroutine find_pairs( A, B, mode, same, np, pa, pb )
    !> Uniform-grid hash of B (CSR). The former x-sorted window used the widest box of B as the
    !> search margin, which is O(n^2) on real layouts (full-row met1/li1 rails, met4/met5 straps
    !> span the die). A pair is reported once, from the grid cell that holds the lower-left corner
    !> of the (closed) intersection of the two boxes; pairs come out grouped by ascending i.
    real(dp), intent(in) :: A(:, :), B(:, :)
    integer, intent(in) :: mode
    logical, intent(in) :: same
    integer, intent(out) :: np
    integer, allocatable, intent(inout) :: pa(:), pb(:)
    integer, allocatable :: t(:), head(:), cell(:)
    real(dp) :: dx, dy, x0, y0, cs, px, py, w, h
    integer :: na, nb, i, j, s, nx, ny, ix, iy, ix1, ix2, iy1, iy2, c, jx, jy
    integer(int64) :: tot, ncell
    logical :: hit
    na = size(A, 2); nb = size(B, 2); np = 0
    if( .not. allocated(pa) ) allocate( pa(1024), pb(1024) )
    if( na == 0 .or. nb == 0 ) return
    x0 = minval( B(1, :) ) - 1.0_dp; y0 = minval( B(2, :) ) - 1.0_dp
    w = maxval( B(3, :) ) - x0 + 1.0_dp; h = maxval( B(4, :) ) - y0 + 1.0_dp
    !> cell size: about 4 boxes per cell on average, at least the mean box extent
    cs = max( sqrt( w * h / real( max(nb, 1), dp ) * 4.0_dp ), &
         sum( max( B(3, :) - B(1, :), B(4, :) - B(2, :) ) ) / real( nb, dp ), 1.0e-3_dp )
    do
       nx = int( w / cs ) + 1; ny = int( h / cs ) + 1
       ncell = int( nx, int64 ) * int( ny, int64 )
       tot = 0
       do j = 1, nb
          tot = tot + int( int( (B(3, j) - x0) / cs ) - int( (B(1, j) - x0) / cs ) + 1, int64 ) * &
               int( int( (B(4, j) - y0) / cs ) - int( (B(2, j) - y0) / cs ) + 1, int64 )
       end do
       if( ncell <= 4_int64 * nb + 1024 .and. tot <= 16_int64 * nb + 4096 ) exit
       cs = cs * 1.5_dp
    end do
    allocate( head(ncell + 1), cell(tot) )
    head = 0
    do j = 1, nb
       do iy = int( (B(2, j) - y0) / cs ), int( (B(4, j) - y0) / cs )
          do ix = int( (B(1, j) - x0) / cs ), int( (B(3, j) - x0) / cs )
             c = iy * nx + ix + 1
             head(c + 1) = head(c + 1) + 1
          end do
       end do
    end do
    do c = 2, int( ncell ) + 1
       head(c) = head(c) + head(c - 1)
    end do
    !> head(c)+1 .. head(c+1): entries of cell c (fill with a running cursor in head(c))
    do c = int( ncell ), 1, -1
       head(c + 1) = head(c)
    end do
    head(1) = 0
    do j = 1, nb
       do iy = int( (B(2, j) - y0) / cs ), int( (B(4, j) - y0) / cs )
          do ix = int( (B(1, j) - x0) / cs ), int( (B(3, j) - x0) / cs )
             c = iy * nx + ix + 1
             head(c + 1) = head(c + 1) + 1
             cell(head(c + 1)) = j
          end do
       end do
    end do
    !> now head(c+1) is the end of cell c and head(c) its start (exclusive)
    do i = 1, na
       ix1 = max( 0, int( (A(1, i) - x0) / cs ) ); ix2 = min( nx - 1, int( (A(3, i) - x0) / cs ) )
       iy1 = max( 0, int( (A(2, i) - y0) / cs ) ); iy2 = min( ny - 1, int( (A(4, i) - y0) / cs ) )
       if( A(3, i) < x0 .or. A(4, i) < y0 ) cycle
       do iy = iy1, iy2
          do ix = ix1, ix2
             c = iy * nx + ix + 1
             do s = head(c) + 1, head(c + 1)
                j = cell(s)
                if( same .and. j <= i ) cycle
                dx = ovl( A(1, i), A(3, i), B(1, j), B(3, j) )
                dy = ovl( A(2, i), A(4, i), B(2, j), B(4, j) )
                if( mode == 0 ) then
                   hit = dx > GEPS .and. dy > GEPS
                else
                   hit = ( dx > GEPS .and. dy > -GEPS ) .or. ( dy > GEPS .and. dx > -GEPS )
                end if
                if( .not. hit ) cycle
                !> report only from the cell of the intersection's lower-left corner
                px = max( A(1, i), B(1, j) ); py = max( A(2, i), B(2, j) )
                jx = min( nx - 1, max( 0, int( (px - x0) / cs ) ) ); jy = min( ny - 1, max( 0, int( (py - y0) / cs ) ) )
                if( jx /= ix .or. jy /= iy ) cycle
                np = np + 1
                if( np > size(pa) ) then
                   allocate( t(2*size(pa)) ); t(1:size(pa)) = pa; call move_alloc( t, pa )
                   allocate( t(2*size(pb)) ); t(1:size(pb)) = pb; call move_alloc( t, pb )
                end if
                pa(np) = i; pb(np) = j
             end do
          end do
       end do
    end do
  end subroutine find_pairs

  integer function uf_find( par, x ) result( r )
    integer, intent(inout) :: par(:)
    integer, intent(in) :: x
    r = x
    do while( par(r) /= r )
       par(r) = par(par(r))
       r = par(r)
    end do
  end function uf_find

  subroutine uf_union( par, a, b )
    integer, intent(inout) :: par(:)
    integer, intent(in) :: a, b
    integer :: ra, rb
    ra = uf_find( par, a ); rb = uf_find( par, b )
    if( ra == rb ) return
    if( ra < rb ) then
       par(rb) = ra
    else
       par(ra) = rb
    end if
  end subroutine uf_union

  !> live boxes of a layout layer as a (4, n) array, with their layout indices
  subroutine live_boxes( A, b, src )
    type(AntLayer), intent(in) :: A
    real(dp), allocatable, intent(out) :: b(:, :)
    integer, allocatable, intent(out) :: src(:)
    integer :: i, n
    n = 0
    do i = 1, A%n
       if( .not. A%dead(i) ) n = n + 1
    end do
    allocate( b(4, n), src(n) )
    n = 0
    do i = 1, A%n
       if( A%dead(i) ) cycle
       n = n + 1
       b(:, n) = A%b(:, i); src(n) = i
    end do
  end subroutine live_boxes

  !> rectangle list minus one rectangle (up to 4 pieces per input)
  subroutine rect_subtract( r, n, c )
    real(dp), allocatable, intent(inout) :: r(:, :)
    integer, intent(inout) :: n
    real(dp), intent(in) :: c(4)
    real(dp), allocatable :: o(:, :)
    integer :: i, m
    real(dp) :: x1, y1, x2, y2, cy1, cy2
    allocate( o(4, 4*n + 4) ); m = 0
    do i = 1, n
       x1 = r(1, i); y1 = r(2, i); x2 = r(3, i); y2 = r(4, i)
       if( ovl(x1, x2, c(1), c(3)) <= GEPS .or. ovl(y1, y2, c(2), c(4)) <= GEPS ) then
          m = m + 1; o(:, m) = r(:, i); cycle
       end if
       cy1 = max(y1, c(2)); cy2 = min(y2, c(4))
       if( c(2) > y1 + GEPS ) then
          m = m + 1; o(:, m) = [x1, y1, x2, c(2)]
       end if
       if( c(4) < y2 - GEPS ) then
          m = m + 1; o(:, m) = [x1, c(4), x2, y2]
       end if
       if( c(1) > x1 + GEPS ) then
          m = m + 1; o(:, m) = [x1, cy1, c(1), cy2]
       end if
       if( c(3) < x2 - GEPS ) then
          m = m + 1; o(:, m) = [c(3), cy1, x2, cy2]
       end if
    end do
    call move_alloc( o, r ); n = m
  end subroutine rect_subtract

  ! ------------------------------------------------------------------------------------------
  ! node construction
  ! ------------------------------------------------------------------------------------------
  subroutine build_nodes( lay, p, nd )
    type(AntLayout), intent(in) :: lay
    type(AntParams), intent(in) :: p
    type(Nodes), intent(out) :: nd
    real(dp), allocatable :: lb(:, :), pb(:, :), pieces(:, :), dpcs(:, :), hb(:, :)
    integer, allocatable :: lsrc(:), psrc(:), pa(:), pq(:), dsrc(:), hsrc(:)
    integer :: l, i, j, k, np, npc, nd_diff, ip, ng, kp
    real(dp), allocatable :: gtmp(:, :), gatmp(:)
    integer, allocatable :: gptmp(:)
    real(dp) :: dx, dy
    !> diff pieces: each live diff box minus every overlapping poly box; gates: diff AND poly
    call live_boxes( lay%L(L_DIFF), lb, lsrc )
    call live_boxes( lay%L(L_POLY), pb, psrc )
    allocate( dpcs(4, 64), dsrc(64) ); nd_diff = 0
    allocate( gtmp(4, 64), gatmp(64), gptmp(64) ); ng = 0
    call find_pairs( lb, pb, 0, .false., np, pa, pq )
    kp = 1
    do i = 1, size(lb, 2)
       allocate( pieces(4, 1) ); pieces(:, 1) = lb(:, i); npc = 1
       do while( kp <= np )                  !> find_pairs groups the pairs by ascending i
          if( pa(kp) > i ) exit
          k = kp; kp = kp + 1
          if( pa(k) /= i ) cycle
          j = pq(k)
          call rect_subtract( pieces, npc, pb(:, j) )
          ng = ng + 1
          if( ng > size(gatmp) ) call grow_g( gtmp, gatmp, gptmp )
          gtmp(:, ng) = [ max(lb(1, i), pb(1, j)), max(lb(2, i), pb(2, j)), min(lb(3, i), pb(3, j)), &
               min(lb(4, i), pb(4, j)) ]
          gatmp(ng) = ( gtmp(3, ng) - gtmp(1, ng) ) * ( gtmp(4, ng) - gtmp(2, ng) )
          gptmp(ng) = j
       end do
       do k = 1, npc
          nd_diff = nd_diff + 1
          if( nd_diff > size(dsrc) ) call grow_d( dpcs, dsrc )
          dpcs(:, nd_diff) = pieces(:, k); dsrc(nd_diff) = lsrc(i)
       end do
       deallocate( pieces )
    end do
    !> node table
    nd%cnt(L_DIFF) = nd_diff
    do l = L_POLY, L_M5
       nd%cnt(l) = count( .not. lay%L(l)%dead(1:lay%L(l)%n) )
    end do
    nd%n = 0
    do l = L_DIFF, L_M5
       nd%off(l) = nd%n; nd%n = nd%n + nd%cnt(l)
    end do
    allocate( nd%parent(nd%n), nd%b(4, nd%n), nd%ep(nd%n), nd%src(nd%n) )
    do i = 1, nd%n
       nd%parent(i) = i
    end do
    nd%b(:, 1:nd_diff) = dpcs(:, 1:nd_diff); nd%src(1:nd_diff) = dsrc(1:nd_diff)
    do l = L_POLY, L_M5
       call live_boxes( lay%L(l), lb, lsrc )
       nd%b(:, nd%off(l)+1:nd%off(l)+nd%cnt(l)) = lb
       nd%src(nd%off(l)+1:nd%off(l)+nd%cnt(l)) = lsrc
    end do
    !> exposed perimeter: box perimeter minus shared edges with touching boxes of the same layer
    do i = 1, nd%n
       nd%ep(i) = 2.0_dp * ( nd%b(3, i) - nd%b(1, i) + nd%b(4, i) - nd%b(2, i) )
    end do
    do l = L_DIFF, L_M5
       if( nd%cnt(l) < 2 ) cycle
       associate( bb => nd%b(:, nd%off(l)+1:nd%off(l)+nd%cnt(l)) )
         call find_pairs( bb, bb, 1, .true., np, pa, pq )
         do k = 1, np
            i = nd%off(l) + pa(k); j = nd%off(l) + pq(k)
            dx = ovl( nd%b(1, i), nd%b(3, i), nd%b(1, j), nd%b(3, j) )
            dy = ovl( nd%b(2, i), nd%b(4, i), nd%b(2, j), nd%b(4, j) )
            if( dx > GEPS .and. dy > GEPS ) then
               if( p%verbose ) write(*,'(A,A)') 'ANTENNA warning overlapping boxes on ', trim(LAYER_NAME(l))
               cycle
            end if
            if( abs(dx) <= GEPS ) then
               nd%ep(i) = nd%ep(i) - dy; nd%ep(j) = nd%ep(j) - dy
            else
               nd%ep(i) = nd%ep(i) - dx; nd%ep(j) = nd%ep(j) - dx
            end if
         end do
       end associate
    end do
    !> gates, with oxide thickness (thick where an hvi marker covers the gate)
    nd%ngate = ng
    allocate( nd%gb(4, ng), nd%ga(ng), nd%gtox(ng), nd%gpoly(ng) )
    nd%gb = gtmp(:, 1:ng); nd%ga = gatmp(1:ng)
    nd%gtox = p%tox_thin_nm
    do k = 1, ng
       nd%gpoly(k) = nd%off(L_POLY) + gptmp(k)
    end do
    call live_boxes( lay%L(L_HVI), hb, hsrc )
    if( size(hb, 2) > 0 .and. ng > 0 ) then
       call find_pairs( nd%gb, hb, 0, .false., np, pa, pq )
       do k = 1, np
          nd%gtox(pa(k)) = p%tox_thick_nm
       end do
    end if
    ip = 0
  contains
    subroutine grow_g( g, a, q )
      real(dp), allocatable, intent(inout) :: g(:, :), a(:)
      integer, allocatable, intent(inout) :: q(:)
      real(dp), allocatable :: t2(:, :), t1(:)
      integer, allocatable :: ti(:)
      allocate( t2(4, 2*size(a)), t1(2*size(a)), ti(2*size(a)) )
      t2(:, 1:size(a)) = g; t1(1:size(a)) = a; ti(1:size(a)) = q
      call move_alloc( t2, g ); call move_alloc( t1, a ); call move_alloc( ti, q )
    end subroutine grow_g
    subroutine grow_d( g, q )
      real(dp), allocatable, intent(inout) :: g(:, :)
      integer, allocatable, intent(inout) :: q(:)
      real(dp), allocatable :: t2(:, :)
      integer, allocatable :: ti(:)
      allocate( t2(4, 2*size(q)), ti(2*size(q)) )
      t2(:, 1:size(q)) = g; ti(1:size(q)) = q
      call move_alloc( t2, g ); call move_alloc( ti, q )
    end subroutine grow_d
  end subroutine build_nodes

  !> join layer l into the union-find: same-layer touching boxes, and cuts with the conductors
  subroutine add_layer( nd, l )
    type(Nodes), intent(inout) :: nd
    integer, intent(in) :: l
    integer, allocatable :: pa(:), pq(:)
    integer :: np, k
    if( nd%cnt(l) == 0 ) return
    associate( bl => nd%b(:, nd%off(l)+1:nd%off(l)+nd%cnt(l)) )
      if( STYLE(l) == 2 .or. l == L_DIFF ) then           !> conductor: touching boxes
         call find_pairs( bl, bl, 1, .true., np, pa, pq )
         do k = 1, np
            call uf_union( nd%parent, nd%off(l) + pa(k), nd%off(l) + pq(k) )
         end do
      end if
      if( l == L_LICON ) then                              !> licon on poly or on diffusion
         call cut_join( L_POLY ); call cut_join( L_DIFF )
      else if( STYLE(l) == 1 ) then                        !> other cuts: conductor below
         call cut_join( l - 1 )
      else if( l >= L_LI ) then                            !> conductor: the cut below it
         call cut_join2( l - 1 )
      end if
    end associate
  contains
    subroutine cut_join( lb )
      integer, intent(in) :: lb
      if( nd%cnt(lb) == 0 ) return
      call find_pairs( nd%b(:, nd%off(l)+1:nd%off(l)+nd%cnt(l)), nd%b(:, nd%off(lb)+1:nd%off(lb)+nd%cnt(lb)), &
           0, .false., np, pa, pq )
      do k = 1, np
         call uf_union( nd%parent, nd%off(l) + pa(k), nd%off(lb) + pq(k) )
      end do
    end subroutine cut_join
    subroutine cut_join2( lc )
      integer, intent(in) :: lc
      if( nd%cnt(lc) == 0 ) return
      call find_pairs( nd%b(:, nd%off(l)+1:nd%off(l)+nd%cnt(l)), nd%b(:, nd%off(lc)+1:nd%off(lc)+nd%cnt(lc)), &
           0, .false., np, pa, pq )
      do k = 1, np
         call uf_union( nd%parent, nd%off(l) + pa(k), nd%off(lc) + pq(k) )
      end do
    end subroutine cut_join2
  end subroutine add_layer

  ! ------------------------------------------------------------------------------------------
  ! physics
  ! ------------------------------------------------------------------------------------------
  pure real(dp) function jfn( v, tox_nm )
    real(dp), intent(in) :: v, tox_nm
    real(dp) :: e
    e = abs(v) / ( tox_nm * 1.0e-9_dp )
    if( e < 1.0e6_dp ) then
       jfn = 0
    else
       jfn = sign( FN_A * e * e * exp( -FN_B / e ), v )
    end if
  end function jfn

  pure real(dp) function jdiode( v, ph )
    real(dp), intent(in) :: v
    type(Physics), intent(in) :: ph
    if( v >= 0 ) then
       jdiode = ph%jph * ( 1.0_dp - exp( -v / VT ) )
    else
       jdiode = -ph%js * ( exp( min( -v / VT, 200.0_dp ) ) - 1.0_dp )
    end if
  end function jdiode

  !> node potential: A_coll jc (1 - exp((s V - voc)/te)) s = A_thin J_FN + A_thick J_FN + A_d J_D,
  !> s = sign(jc). Areas um^2 (only ratios matter), currents A/m^2.
  pure real(dp) function solve_v( acoll, jc, athin, athick, ad, ph, voc, te ) result( v )
    real(dp), intent(in) :: acoll, jc, athin, athick, ad, voc, te
    type(Physics), intent(in) :: ph
    real(dp) :: lo, hi, mid, s, f
    integer :: it
    v = 0
    if( jc == 0 .or. acoll <= 0 ) return
    s = sign( 1.0_dp, jc )
    lo = 0; hi = voc
    do it = 1, 200
       mid = 0.5_dp * ( lo + hi )
       f = acoll * abs(jc) * ( 1.0_dp - exp( (mid - voc) / te ) ) &
            - s * ( athin * jfn( s*mid, ph%tthin ) + athick * jfn( s*mid, ph%tthick ) + ad * jdiode( s*mid, ph ) )
       if( f > 0 ) then
          lo = mid
       else
          hi = mid
       end if
       if( hi - lo < 1.0e-13_dp * max( 1.0_dp, hi ) ) exit
    end do
    v = s * 0.5_dp * ( lo + hi )
  end function solve_v

  subroutine physics_setup( p, ph )
    type(AntParams), intent(in) :: p
    type(Physics), intent(out) :: ph
    real(dp) :: ne, mi, vsh, e3, e4, e5, f5, vref, jgate
    integer :: s, k
    mi = p%mion_amu * AMU
    ne = p%ne0 * p%icp_w / 800.0_dp
    ph%ji = 0.61_dp * QE * ne * sqrt( p%te_ev * QE / mi )          !> A/m^2
    vsh = p%te_ev * log( sqrt( mi / ( 2.0_dp * PI * ME ) ) )        !> floating sheath V_p - V_f
    ph%vdc = p%vdc
    if( ph%vdc < -1.0e29_dp ) ph%vdc = vdc_of_bias( p%bias_w )
    ph%vp = TAB_VDC(1) + vsh
    ph%ei = ph%vp - ph%vdc
    !> recipe fits to Table 4.1 (see header)
    ph%t_dit = ( TAB_VDC(1) - TAB_VDC(2) ) / log( TAB_DIT(1) / TAB_DIT(2) )
    ph%t_vfb = ( TAB_VDC(1) - TAB_VDC(2) ) / log( TAB_DVFB(1) / TAB_DVFB(2) )
    e3 = ph%vp - TAB_VDC(2); e4 = ph%vp - TAB_VDC(3); e5 = ph%vp - TAB_VDC(4)
    ph%eth = e4
    f5 = exp( -( TAB_VDC(1) - TAB_VDC(4) ) / ph%t_dit )
    ph%b_dit = ( TAB_DIT(4) - TAB_DIT(1) * f5 ) / ( e5 - e4 )
    f5 = exp( -( TAB_VDC(1) - TAB_VDC(4) ) / ph%t_vfb )
    ph%b_vfb = ( TAB_DVFB(4) - TAB_DVFB(1) * f5 ) / ( e5 - e4 )
    ph%fe = min( 1.0_dp, exp( -( TAB_VDC(1) - ph%vdc ) / ph%t_dit ) )
    ph%fe_vfb = min( 1.0_dp, exp( -( TAB_VDC(1) - ph%vdc ) / ph%t_vfb ) )
    ph%tthin = p%tox_thin_nm; ph%tthick = p%tox_thick_nm
    ph%js = p%js * 1.0e4_dp
    allocate( ph%imb(p%nsite), ph%r(p%nsite) )
    do s = 1, p%nsite
       if( p%nsite == 1 ) then
          ph%r(s) = 1.0_dp
       else
          ph%r(s) = real( s - 1, dp ) / real( p%nsite - 1, dp )
       end if
       ph%imb(s) = p%imb_c + ( p%imb_e - p%imb_c ) * ph%r(s)**2
    end do
    !> reference: met1 sidewall ratio 400, no diode, thin oxide, ICP-only recipe (f_e = 1), edge
    ph%jc_ref = ph%ji * p%imb_e
    ph%jph = 0
    vref = solve_v( 400.0_dp, ph%jc_ref, 1.0_dp, 0.0_dp, 0.0_dp, ph, p%voc, p%te_ev )
    ph%vref = vref
    jgate = jfn( vref, ph%tthin )
    if( p%jph >= 0 ) then
       ph%jph = p%jph * 1.0e4_dp
    else
       ph%jph = RSLOPE(L_M1) * ph%jc_ref * ( 1.0_dp - exp( (vref - p%voc) / p%te_ev ) )
    end if
    if( p%qcrit > 0 ) then
       ph%qcrit = p%qcrit
    else
       ph%qcrit = jgate * p%t_oe * 1.0e-4_dp                        !> C/cm^2
    end if
    k = 0
  end subroutine physics_setup

  pure real(dp) function vdc_of_bias( b ) result( v )
    real(dp), intent(in) :: b
    integer :: k
    if( b <= TAB_BIAS(1) ) then
       v = TAB_VDC(1); return
    end if
    do k = 1, 3
       if( b <= TAB_BIAS(k+1) .or. k == 3 ) then
          v = TAB_VDC(k) + ( TAB_VDC(k+1) - TAB_VDC(k) ) * ( b - TAB_BIAS(k) ) / ( TAB_BIAS(k+1) - TAB_BIAS(k) )
          return
       end if
    end do
  end function vdc_of_bias

  ! ------------------------------------------------------------------------------------------
  ! analysis
  ! ------------------------------------------------------------------------------------------
  subroutine analyze( lay, p, ph, res )
    type(AntLayout), intent(in) :: lay
    type(AntParams), intent(in) :: p
    type(Physics), intent(in) :: ph
    type(AntResult), intent(out) :: res
    type(Nodes) :: nd
    integer :: l, g, i, r, k, s, nr, nn, ns
    integer, allocatable :: froot(:), netof(:), order(:), rep(:), slot(:)
    real(dp), allocatable :: sa(:), sgt(:), sgk(:), sd(:), key(:)
    type(StageRec), allocatable :: tmp(:)
    real(dp) :: jc, v, q, dlim
    call build_nodes( lay, p, nd )
    res%ngate = nd%ngate; ns = p%nsite
    allocate( res%gate_box(4, nd%ngate), res%gate_area(nd%ngate), res%gate_tox(nd%ngate), &
         res%qtot(nd%ngate, ns), res%gate_net(nd%ngate) )
    res%gate_box = nd%gb; res%gate_area = nd%ga; res%gate_tox = nd%gtox; res%qtot = 0
    !> final nets: full stack, numbered by gate position (y, then x)
    block
      type(Nodes) :: full
      full = nd
      do l = L_DIFF, L_M5
         call add_layer( full, l )
      end do
      allocate( froot(nd%ngate), netof(full%n), key(nd%ngate), order(nd%ngate) )
      netof = 0
      do g = 1, nd%ngate
         froot(g) = uf_find( full%parent, nd%gpoly(g) )
         key(g) = nd%gb(2, g) * 1.0e6_dp + nd%gb(1, g)
      end do
      call sort_index( key, order )
      nn = 0
      do k = 1, nd%ngate
         g = order(k)
         if( netof(froot(g)) == 0 ) then
            nn = nn + 1; netof(froot(g)) = nn
         end if
         res%gate_net(g) = netof(froot(g))
      end do
      res%nnet = nn
    end block
    allocate( res%rec(64) ); res%nrec = 0
    allocate( sa(nd%n), sgt(nd%n), sgk(nd%n), sd(nd%n), rep(nd%n), slot(nd%n) )
    call add_layer( nd, L_DIFF )
    do l = L_POLY, L_M5
       call add_layer( nd, l )
       sa = 0; sgt = 0; sgk = 0; sd = 0; rep = 0
       do g = 1, nd%ngate
          r = uf_find( nd%parent, nd%gpoly(g) )
          if( nd%gtox(g) > p%tox_thin_nm + 1.0e-9_dp ) then
             sgk(r) = sgk(r) + nd%ga(g)
          else
             sgt(r) = sgt(r) + nd%ga(g)
          end if
          if( rep(r) == 0 ) rep(r) = g
       end do
       do i = nd%off(L_DIFF) + 1, nd%off(L_DIFF) + nd%cnt(L_DIFF)
          r = uf_find( nd%parent, i )
          if( rep(r) > 0 ) sd(r) = sd(r) + ( nd%b(3, i) - nd%b(1, i) ) * ( nd%b(4, i) - nd%b(2, i) )
       end do
       do i = nd%off(l) + 1, nd%off(l) + nd%cnt(l)
          r = uf_find( nd%parent, i )
          if( rep(r) == 0 ) cycle
          if( STYLE(l) == 2 ) then
             sa(r) = sa(r) + nd%ep(i) * merge( PDK_THICK(l), THICK(l), p%pdk_rules )
          else
             sa(r) = sa(r) + ( nd%b(3, i) - nd%b(1, i) ) * ( nd%b(4, i) - nd%b(2, i) )
          end if
       end do
       !> one record per gate component that has layer-l area
       nr = res%nrec
       slot = 0
       do g = 1, nd%ngate
          r = uf_find( nd%parent, nd%gpoly(g) )
          if( sa(r) <= 0 .or. slot(r) /= 0 ) cycle
          res%nrec = res%nrec + 1
          if( res%nrec > size(res%rec) ) then
             allocate( tmp(2*size(res%rec)) ); tmp(1:size(res%rec)) = res%rec; call move_alloc( tmp, res%rec )
          end if
          slot(r) = res%nrec
          associate( R1 => res%rec(res%nrec) )
            R1%stage = l; R1%net = res%gate_net(g); R1%rep = rep(r)
            R1%area = sa(r); R1%ag_thin = sgt(r); R1%ag_thick = sgk(r); R1%ad = sd(r)
            R1%ratio = sa(r) / ( sgt(r) + sgk(r) )
            if( p%pdk_rules ) then
               dlim = PDK_RATIO(l)
               if( PDK_K(l) >= 0 .and. sd(r) > 0 ) dlim = PDK_RATIO(l) + PDK_K(l) * sd(r) + PDK_BONUS(l)
            else
               dlim = RRATIO(l)
               if( RSLOPE(l) >= 0 .and. sd(r) > 0 ) dlim = max( RRATIO(l), RSLOPE(l) * sd(r) + ROFFSET(l) )
            end if
            R1%limit = dlim
            R1%viol = R1%ratio > dlim * ( 1.0_dp + 1.0e-9_dp )
            allocate( R1%v(ns), R1%q(ns) )
          end associate
       end do
       !> physics: every new record x every site
       !$omp parallel do private(k, s, jc, v) schedule(dynamic)
       do k = nr + 1, res%nrec
          do s = 1, ns
             jc = ph%ji * ph%imb(s) * ph%fe
             associate( R1 => res%rec(k) )
               v = solve_v( R1%area, jc, R1%ag_thin, R1%ag_thick, R1%ad, ph, p%voc, p%te_ev )
               R1%v(s) = v
               !> charge through the thinnest oxide on the node (thick only when no thin gate)
               if( R1%ag_thin > 0 ) then
                  R1%q(s) = abs( jfn( v, ph%tthin ) ) * p%t_oe * 1.0e-4_dp
               else
                  R1%q(s) = abs( jfn( v, ph%tthick ) ) * p%t_oe * 1.0e-4_dp
               end if
             end associate
          end do
       end do
       !$omp end parallel do
       do g = 1, nd%ngate
          r = uf_find( nd%parent, nd%gpoly(g) )
          if( slot(r) == 0 ) cycle
          do s = 1, ns
             v = res%rec(slot(r))%v(s)
             q = abs( jfn( v, nd%gtox(g) ) ) * p%t_oe * 1.0e-4_dp
             res%qtot(g, s) = res%qtot(g, s) + q
          end do
       end do
    end do
    !> per net: worst damage, violation
    allocate( res%dmax(res%nnet), res%dsite(res%nnet), res%net_viol(res%nnet) )
    res%dmax = 0; res%dsite = 1; res%net_viol = .false.
    do g = 1, nd%ngate
       do s = 1, ns
          q = res%qtot(g, s) / qcrit_of( nd%gtox(g) )
          if( q > res%dmax(res%gate_net(g)) ) then
             res%dmax(res%gate_net(g)) = q; res%dsite(res%gate_net(g)) = s
          end if
       end do
    end do
    res%nviol = 0
    do k = 1, res%nrec
       if( res%rec(k)%viol ) then
          res%nviol = res%nviol + 1
          res%net_viol(res%rec(k)%net) = .true.
       end if
    end do
    res%ndamaged = count( res%dmax > 1.0_dp )
  contains
    pure real(dp) function qcrit_of( tox ) result( qc )
      real(dp), intent(in) :: tox
      !> Q_crit = C_ox dV_th / eta: a thicker oxide (smaller C_ox) shifts V_th more per trapped charge
      qc = ph%qcrit * ph%tthin / tox
    end function qcrit_of
  end subroutine analyze

  ! ------------------------------------------------------------------------------------------
  ! reporting
  ! ------------------------------------------------------------------------------------------
  subroutine report( tag, res, p, ph )
    !> Linear in nets + gates + records (the per-net scans over all gates / records were
    !> O(nnet * ngate) and did not finish on routed blocks). With csv=1 the gates and the
    !> (net, stage) records also go to <out>_<tag>_gates.csv / <out>_<tag>_recs.csv; quiet=1
    !> drops the per-net text lines (summary only).
    character(len=*), intent(in) :: tag
    type(AntResult), intent(in) :: res
    type(AntParams), intent(in) :: p
    type(Physics), intent(in) :: ph
    integer :: n, k, g, s, worst, u
    real(dp), allocatable :: ag(:), ad(:), gx(:), gy(:), qmx(:)
    integer, allocatable :: ng(:), rstart(:), rnext(:), rlast(:)
    integer, allocatable :: order(:)
    real(dp), allocatable :: key(:)
    character(len=12) :: st
    allocate( ag(res%nnet), ad(res%nnet), gx(res%nnet), gy(res%nnet), qmx(res%nnet), ng(res%nnet) )
    ag = 0; ad = 0; ng = 0; qmx = 0; gx = huge(1.0_dp); gy = huge(1.0_dp)
    do g = 1, res%ngate
       n = res%gate_net(g)
       ng(n) = ng(n) + 1; ag(n) = ag(n) + res%gate_area(g)
       qmx(n) = max( qmx(n), maxval( res%qtot(g, :) ) )
       if( res%gate_box(2, g) < gy(n) - GEPS .or. ( abs(res%gate_box(2, g) - gy(n)) <= GEPS .and. &
            res%gate_box(1, g) < gx(n) ) ) then
          gx(n) = res%gate_box(1, g); gy(n) = res%gate_box(2, g)
       end if
    end do
    !> records per net as linked lists in record order
    allocate( rstart(res%nnet), rlast(res%nnet), rnext(max(1, res%nrec)) )
    rstart = 0; rlast = 0; rnext = 0
    do k = 1, res%nrec
       n = res%rec(k)%net
       ad(n) = max( ad(n), res%rec(k)%ad )
       if( rstart(n) == 0 ) then
          rstart(n) = k
       else
          rnext(rlast(n)) = k
       end if
       rlast(n) = k
    end do
    if( p%csv ) then
       open( newunit=u, file=trim(p%out)//'_'//trim(tag)//'_gates.csv', status='replace', action='write' )
       write(u,'(A)') 'gate,net,x1,y1,x2,y2,area_um2,tox_nm'
       do g = 1, res%ngate
          write(u,'(I0,A,I0,6(A,F0.4))') g, ',', res%gate_net(g), ',', res%gate_box(1, g), ',', res%gate_box(2, g), &
               ',', res%gate_box(3, g), ',', res%gate_box(4, g), ',', res%gate_area(g), ',', res%gate_tox(g)
       end do
       close( u )
       open( newunit=u, file=trim(p%out)//'_'//trim(tag)//'_recs.csv', status='replace', action='write' )
       write(u,'(A)') 'net,stage,rep_gate,area_um2,ratio,limit,gate_um2,diode_um2,viol'
       do k = 1, res%nrec
          associate( R1 => res%rec(k) )
            write(u,'(I0,A,A,A,I0,5(A,ES16.9),A,L1)') R1%net, ',', trim(LAYER_NAME(R1%stage)), ',', R1%rep, ',', &
                 R1%area, ',', R1%ratio, ',', R1%limit, ',', R1%ag_thin + R1%ag_thick, ',', R1%ad, ',', R1%viol
          end associate
       end do
       close( u )
    end if
    if( .not. p%quiet ) then
       do n = 1, res%nnet
          write(*,'(A,A,A,I0,A,I0,A,ES12.5,A,ES12.5,A,F0.4,A,F0.4)') 'ANTENNA ', tag, ' net=', n, ' gates=', ng(n), &
               ' gate_area_um2=', ag(n), ' diode_area_um2=', ad(n), ' x=', gx(n), ' y=', gy(n)
          k = rstart(n)
          do while( k > 0 )
             associate( R1 => res%rec(k) )
               st = 'ok'
               if( R1%viol ) st = 'VIOLATION'
               worst = maxloc( R1%q, 1 )
               write(*,'(A,A,A,I0,A,A,A,A,A,ES14.7,A,ES14.7,A,ES14.7,A,ES12.5,A,ES12.5,A,A,A,F0.6,A,ES12.5,A,ES14.7)') &
                    'ANTENNA ', tag, ' net=', n, ' stage=', trim(LAYER_NAME(R1%stage)), ' kind=', &
                    trim(merge('sidewall', 'surface ', STYLE(R1%stage) == 2)), ' area_um2=', R1%area, &
                    ' ratio=', R1%ratio, ' limit=', R1%limit, ' gate_um2=', R1%ag_thin + R1%ag_thick, &
                    ' diode_um2=', R1%ad, ' status=', trim(st), ' V_edge=', R1%v(size(R1%v)), &
                    ' Q_edge=', R1%q(size(R1%q)), ' V_ref_check_acoll_over_ag=', R1%area / ( R1%ag_thin + R1%ag_thick )
             end associate
             k = rnext(k)
          end do
          write(*,'(A,A,A,I0,A,ES12.5,A,ES12.5,A,F0.3,A,ES12.5,A,F0.2,A,L1)') 'ANTENNA ', tag, ' damage net=', n, &
               ' Qinj_C_cm2=', qmx(n), ' D=', res%dmax(n), ' site_r=', ph%r(res%dsite(n)), ' Qinj_over_Qbd=', qmx(n) / p%qbd, &
               ' dVth_mV=', res%dmax(n) * p%dvth_ref_mv, ' rule_violation=', res%net_viol(n)
       end do
       !> ranking by physics, with the rule verdict next to it
       allocate( key(res%nnet), order(res%nnet) )
       key = -res%dmax
       call sort_index( key, order )
       write(*,'(A,A,A)') 'ANTENNA ', tag, ' rank (physics D, worst site) vs rule:'
       do k = 1, res%nnet
          n = order(k)
          write(*,'(A,A,A,I0,A,I0,A,ES12.5,A,L1,A,L1)') 'ANTENNA ', tag, ' rank=', k, ' net=', n, ' D=', res%dmax(n), &
               ' damaged=', res%dmax(n) > 1.0_dp, ' rule_violation=', res%net_viol(n)
       end do
    end if
    write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'ANTENNA ', tag, ' summary nets=', res%nnet, ' gates=', res%ngate, &
         ' violations=', res%nviol, ' violating_nets=', count( res%net_viol ), ' damaged_nets=', res%ndamaged, &
         ' agree=', count( res%net_viol .eqv. ( res%dmax > 1.0_dp ) )
    s = 0
  end subroutine report

  subroutine wafer_csv( fname, res, ph, p )
    character(len=*), intent(in) :: fname
    type(AntResult), intent(in) :: res
    type(Physics), intent(in) :: ph
    type(AntParams), intent(in) :: p
    integer :: u, s, g, nd
    real(dp) :: dm
    open( newunit=u, file=fname, status='replace', action='write' )
    write(u,'(A)') 'site,r_over_R,imbalance,max_D,damaged_nets'
    do s = 1, p%nsite
       dm = 0; nd = 0
       block
         logical, allocatable :: hit(:)
         real(dp) :: dg
         allocate( hit(res%nnet) ); hit = .false.
         do g = 1, res%ngate
            dg = res%qtot(g, s) / ( ph%qcrit * ph%tthin / res%gate_tox(g) )
            dm = max( dm, dg )
            if( dg > 1.0_dp ) hit(res%gate_net(g)) = .true.
         end do
         nd = count( hit )
       end block
       write(u,'(I0,A,F0.4,A,ES12.5,A,ES12.5,A,I0)') s, ',', ph%r(s), ',', ph%imb(s), ',', dm, ',', nd
    end do
    close( u )
  end subroutine wafer_csv

  ! ------------------------------------------------------------------------------------------
  ! repair
  ! ------------------------------------------------------------------------------------------
  subroutine repair( lay, res, p, ucsv, nfix, nfail )
    type(AntLayout), intent(inout) :: lay
    type(AntResult), intent(in) :: res
    type(AntParams), intent(in) :: p
    integer, intent(in) :: ucsv
    integer, intent(out) :: nfix, nfail
    type(Nodes) :: nd
    logical, allocatable :: done(:)
    integer :: k, l, nd_need, g
    character(len=8) :: how
    nfix = 0; nfail = 0
    allocate( done(res%nnet) ); done = .false.
    call build_nodes( lay, p, nd )
    do k = 1, res%nrec
       associate( R1 => res%rec(k) )
         if( .not. R1%viol .or. done(R1%net) ) cycle
         l = R1%stage
         !> rebuild connectivity up to this stage to find the node's boxes
         call stage_nodes( nd, l )
         g = R1%rep
         nd_need = diodes_needed( l, R1%ratio, R1%ad )
         how = 'none'
         select case( trim(p%repair) )
         case( 'diode' )
            if( nd_need > 0 ) how = 'diode'
         case( 'jumper' )
            if( CUTUP(l) > 0 ) how = 'jumper'
         case( 'auto' )
            if( nd_need > 0 .and. nd_need <= p%maxdiodes .and. has_layer( nd, g, L_LI ) ) then
               how = 'diode'
            else if( CUTUP(l) > 0 ) then
               how = 'jumper'
            else if( nd_need > 0 ) then
               how = 'diode'
            end if
         end select
         if( how == 'diode' .and. .not. has_layer( nd, g, L_LI ) ) how = merge( 'jumper', 'none  ', CUTUP(l) > 0 )
         select case( trim(how) )
         case( 'diode' )
            if( insert_diode( nd, g, nd_need ) ) then
               nfix = nfix + 1; done(R1%net) = .true.
               write(*,'(A,I0,A,A,A,I0,A,F0.4)') 'ANTENNA repair net=', R1%net, ' stage=', trim(LAYER_NAME(l)), &
                    ' method=diode n=', nd_need, ' diode_um2=', nd_need * DIODE_AREA
            else
               nfail = nfail + 1
               write(*,'(A,I0,A,A,A)') 'ANTENNA repair net=', R1%net, ' stage=', trim(LAYER_NAME(l)), ' method=diode FAILED (no room)'
            end if
         case( 'jumper' )
            if( insert_jumper( nd, g, l ) ) then
               nfix = nfix + 1; done(R1%net) = .true.
               write(*,'(A,I0,A,A,A,A,A,A)') 'ANTENNA repair net=', R1%net, ' stage=', trim(LAYER_NAME(l)), &
                    ' method=jumper ', trim(LAYER_NAME(l)), '->', trim(LAYER_NAME(l+2))
            else
               nfail = nfail + 1
               write(*,'(A,I0,A,A,A)') 'ANTENNA repair net=', R1%net, ' stage=', trim(LAYER_NAME(l)), &
                    ' method=jumper FAILED (no segment long enough)'
            end if
         case default
            nfail = nfail + 1
            write(*,'(A,I0,A,A,A)') 'ANTENNA repair net=', R1%net, ' stage=', trim(LAYER_NAME(l)), ' method=none (unrepairable)'
         end select
       end associate
    end do
  contains
    subroutine stage_nodes( n2, ls )
      type(Nodes), intent(inout) :: n2
      integer, intent(in) :: ls
      integer :: i, ll
      do i = 1, n2%n
         n2%parent(i) = i
      end do
      do ll = L_DIFF, ls
         call add_layer( n2, ll )
      end do
    end subroutine stage_nodes

    logical function has_layer( n2, gg, ll )
      type(Nodes), intent(inout) :: n2
      integer, intent(in) :: gg, ll
      integer :: i, r
      has_layer = .false.
      r = uf_find( n2%parent, n2%gpoly(gg) )
      do i = n2%off(ll) + 1, n2%off(ll) + n2%cnt(ll)
         if( uf_find( n2%parent, i ) == r ) then
            has_layer = .true.; return
         end if
      end do
    end function has_layer

    integer function diodes_needed( ll, ratio, ad ) result( n )
      integer, intent(in) :: ll
      real(dp), intent(in) :: ratio, ad
      n = 0
      if( p%pdk_rules ) then
         if( PDK_K(ll) <= 0 ) return
         n = max( 1, ceiling( ( ( ratio - PDK_RATIO(ll) - PDK_BONUS(ll) ) / PDK_K(ll) - ad ) / DIODE_AREA - 1.0e-12_dp ) )
         return
      end if
      if( RSLOPE(ll) < 0 ) return
      if( RSLOPE(ll) == 0 ) then
         if( ROFFSET(ll) >= ratio ) n = 1
         return
      end if
      n = max( 1, ceiling( ( ( ratio - ROFFSET(ll) ) / RSLOPE(ll) - ad ) / DIODE_AREA - 1.0e-12_dp ) )
    end function diodes_needed

    !> clearance of a candidate rectangle expanded by c. mode 1 (diode body): against diff and
    !> poly; mode 2 (li1 strap): against li1 and licon boxes that are not on node r (the strap may
    !> cross poly and diff, and may touch its own node)
    logical function clear( x1, y1, x2, y2, c, mode, r )
      real(dp), intent(in) :: x1, y1, x2, y2, c
      integer, intent(in) :: mode, r
      integer :: ll, i, chk(2), j
      clear = .true.
      if( mode == 1 ) then
         chk = [L_DIFF, L_POLY]
      else
         chk = [L_LI, L_LICON]
      end if
      do ll = 1, 2
         do i = 1, lay%L(chk(ll))%n
            if( lay%L(chk(ll))%dead(i) ) cycle
            associate( b => lay%L(chk(ll))%b(:, i) )
              if( ovl( x1 - c, x2 + c, b(1), b(3) ) <= -GEPS .or. ovl( y1 - c, y2 + c, b(2), b(4) ) <= -GEPS ) cycle
            end associate
            if( mode == 2 ) then
               j = node_of( chk(ll), i )
               if( j > 0 ) then
                  if( uf_find( nd%parent, j ) == r ) cycle
               end if
            end if
            clear = .false.; return
         end do
      end do
    end function clear

    integer function node_of( ll, i ) result( j )
      integer, intent(in) :: ll, i
      integer :: k2
      j = 0
      do k2 = nd%off(ll) + 1, nd%off(ll) + nd%cnt(ll)
         if( nd%src(k2) == i ) then
            j = k2; return
         end if
      end do
    end function node_of

    subroutine emit( op, ll, b )
      character(len=*), intent(in) :: op
      integer, intent(in) :: ll
      real(dp), intent(in) :: b(4)
      write(ucsv,'(A,A,A,A,3(F0.4,A),F0.4)') op, ',', trim(LAYER_NAME(ll)), ',', b(1), ',', b(2), ',', b(3), ',', b(4)
    end subroutine emit

    subroutine emit_nsdm( b )
      real(dp), intent(in) :: b(4)
      write(ucsv,'(A,3(F0.4,A),F0.4)') 'add,nsdm,', b(1) - 0.13_dp, ',', b(2) - 0.13_dp, ',', b(3) + 0.13_dp, ',', &
           b(4) + 0.13_dp
    end subroutine emit_nsdm

    logical function insert_diode( n2, gg, nn ) result( ok )
      type(Nodes), intent(inout) :: n2
      integer, intent(in) :: gg, nn
      integer :: i, r, best, side, kd
      real(dp) :: dbest, d, gx, gy, w, h, dist(6), a(4), dbox(4), lic(4), strap(4), cx, cy
      ok = .false.
      r = uf_find( n2%parent, n2%gpoly(gg) )
      gx = 0.5_dp * ( n2%gb(1, gg) + n2%gb(3, gg) ); gy = 0.5_dp * ( n2%gb(2, gg) + n2%gb(4, gg) )
      best = 0; dbest = huge(1.0_dp)
      do i = n2%off(L_LI) + 1, n2%off(L_LI) + n2%cnt(L_LI)
         if( uf_find( n2%parent, i ) /= r ) cycle
         d = hypot( 0.5_dp*(n2%b(1, i) + n2%b(3, i)) - gx, 0.5_dp*(n2%b(2, i) + n2%b(4, i)) - gy )
         if( d < dbest ) then
            dbest = d; best = i
         end if
      end do
      if( best == 0 ) return
      a = n2%b(:, best)
      w = DIODE_W; h = DIODE_H * nn
      dist = [0.4_dp, 0.8_dp, 1.5_dp, 2.5_dp, 4.0_dp, 6.0_dp]
      do kd = 1, size(dist)
         do side = 1, 4
            cy = 0.5_dp * ( a(2) + a(4) ); cx = 0.5_dp * ( a(1) + a(3) )
            select case( side )
            case( 1 )         !> left
               dbox = [ a(1) - dist(kd) - w, cy - 0.5_dp*h, a(1) - dist(kd), cy + 0.5_dp*h ]
            case( 2 )         !> right
               dbox = [ a(3) + dist(kd), cy - 0.5_dp*h, a(3) + dist(kd) + w, cy + 0.5_dp*h ]
            case( 3 )         !> below
               dbox = [ cx - 0.5_dp*w, a(2) - dist(kd) - h, cx + 0.5_dp*w, a(2) - dist(kd) ]
            case default      !> above
               dbox = [ cx - 0.5_dp*w, a(4) + dist(kd), cx + 0.5_dp*w, a(4) + dist(kd) + h ]
            end select
            cx = 0.5_dp * ( dbox(1) + dbox(3) ); cy = 0.5_dp * ( dbox(2) + dbox(4) )
            lic = [ cx - 0.085_dp, cy - 0.085_dp, cx + 0.085_dp, cy + 0.085_dp ]
            select case( side )
            case( 1 )
               strap = [ lic(1) - 0.085_dp, cy - 0.17_dp, a(1), cy + 0.17_dp ]
            case( 2 )
               strap = [ a(3), cy - 0.17_dp, lic(3) + 0.085_dp, cy + 0.17_dp ]
            case( 3 )
               strap = [ cx - 0.17_dp, lic(2) - 0.085_dp, cx + 0.17_dp, a(2) ]
            case default
               strap = [ cx - 0.17_dp, a(4), cx + 0.17_dp, lic(4) + 0.085_dp ]
            end select
            !> the strap must touch the anchor along an edge of positive length
            if( side <= 2 ) then
               if( ovl( strap(2), strap(4), a(2), a(4) ) <= GEPS ) cycle
            else
               if( ovl( strap(1), strap(3), a(1), a(3) ) <= GEPS ) cycle
            end if
            if( .not. clear( dbox(1), dbox(2), dbox(3), dbox(4), 0.27_dp, 1, r ) ) cycle
            if( .not. clear( strap(1), strap(2), strap(3), strap(4), 0.17_dp, 2, r ) ) cycle
            call AntLayoutAdd( lay, L_DIFF, dbox(1), dbox(2), dbox(3), dbox(4) )
            call AntLayoutAdd( lay, L_LICON, lic(1), lic(2), lic(3), lic(4) )
            call AntLayoutAdd( lay, L_LI, strap(1), strap(2), strap(3), strap(4) )
            call emit( 'add', L_DIFF, dbox ); call emit_nsdm( dbox )
            call emit( 'add', L_LICON, lic ); call emit( 'add', L_LI, strap )
            ok = .true.
            return
         end do
      end do
    end function insert_diode

    !> cut the longest layer-ll box of the gate's node and bridge the gap on ll+2 (via ll+1)
    logical function insert_jumper( n2, gg, ll ) result( ok )
      type(Nodes), intent(inout) :: n2
      integer, intent(in) :: gg, ll
      integer :: i, r, best, src
      real(dp) :: blen, len, b(4), gx, gy, pad, cut, gap, s0, c, t(4)
      real(dp) :: pn(4), p1(4), p2(4), pf(4), c1(4), c2(4), st(4)
      logical :: horiz, near_lo
      ok = .false.
      r = uf_find( n2%parent, n2%gpoly(gg) )
      gx = 0.5_dp * ( n2%gb(1, gg) + n2%gb(3, gg) ); gy = 0.5_dp * ( n2%gb(2, gg) + n2%gb(4, gg) )
      cut = CUTUP(ll); pad = cut + 0.2_dp; gap = 0.5_dp; s0 = 0.4_dp
      best = 0; blen = 0
      do i = n2%off(ll) + 1, n2%off(ll) + n2%cnt(ll)
         if( uf_find( n2%parent, i ) /= r ) cycle
         len = max( n2%b(3, i) - n2%b(1, i), n2%b(4, i) - n2%b(2, i) )
         if( len > blen ) then
            blen = len; best = i
         end if
      end do
      if( best == 0 .or. blen < s0 + 2.0_dp*pad + gap + 0.4_dp ) return
      b = n2%b(:, best); src = n2%src(best)
      horiz = ( b(3) - b(1) ) >= ( b(4) - b(2) )
      if( horiz ) then
         near_lo = abs( b(1) - gx ) <= abs( b(3) - gx )
         c = 0.5_dp * ( b(2) + b(4) )
         if( near_lo ) then
            t = [ b(1), b(1) + s0, b(1) + s0 + pad, b(1) + s0 + 2.0_dp*pad + gap ]
            pn = [ b(1), b(2), t(2), b(4) ]
            p1 = [ t(2), c - 0.5_dp*pad, t(3), c + 0.5_dp*pad ]
            p2 = [ t(3) + gap, c - 0.5_dp*pad, t(4), c + 0.5_dp*pad ]
            pf = [ t(4), b(2), b(3), b(4) ]
         else
            t = [ b(3), b(3) - s0, b(3) - s0 - pad, b(3) - s0 - 2.0_dp*pad - gap ]
            pn = [ t(2), b(2), b(3), b(4) ]
            p1 = [ t(3), c - 0.5_dp*pad, t(2), c + 0.5_dp*pad ]
            p2 = [ t(4), c - 0.5_dp*pad, t(3) - gap, c + 0.5_dp*pad ]
            pf = [ b(1), b(2), t(4), b(4) ]
         end if
      else
         near_lo = abs( b(2) - gy ) <= abs( b(4) - gy )
         c = 0.5_dp * ( b(1) + b(3) )
         if( near_lo ) then
            t = [ b(2), b(2) + s0, b(2) + s0 + pad, b(2) + s0 + 2.0_dp*pad + gap ]
            pn = [ b(1), b(2), b(3), t(2) ]
            p1 = [ c - 0.5_dp*pad, t(2), c + 0.5_dp*pad, t(3) ]
            p2 = [ c - 0.5_dp*pad, t(3) + gap, c + 0.5_dp*pad, t(4) ]
            pf = [ b(1), t(4), b(3), b(4) ]
         else
            t = [ b(4), b(4) - s0, b(4) - s0 - pad, b(4) - s0 - 2.0_dp*pad - gap ]
            pn = [ b(1), t(2), b(3), b(4) ]
            p1 = [ c - 0.5_dp*pad, t(3), c + 0.5_dp*pad, t(2) ]
            p2 = [ c - 0.5_dp*pad, t(4), c + 0.5_dp*pad, t(3) - gap ]
            pf = [ b(1), b(2), b(3), t(4) ]
         end if
      end if
      c1 = [ 0.5_dp*(p1(1)+p1(3)) - 0.5_dp*cut, 0.5_dp*(p1(2)+p1(4)) - 0.5_dp*cut, &
             0.5_dp*(p1(1)+p1(3)) + 0.5_dp*cut, 0.5_dp*(p1(2)+p1(4)) + 0.5_dp*cut ]
      c2 = [ 0.5_dp*(p2(1)+p2(3)) - 0.5_dp*cut, 0.5_dp*(p2(2)+p2(4)) - 0.5_dp*cut, &
             0.5_dp*(p2(1)+p2(3)) + 0.5_dp*cut, 0.5_dp*(p2(2)+p2(4)) + 0.5_dp*cut ]
      st = [ min(p1(1), p2(1)), min(p1(2), p2(2)), max(p1(3), p2(3)), max(p1(4), p2(4)) ]
      lay%L(ll)%dead(src) = .true.
      call emit( 'del', ll, b )
      call AntLayoutAdd( lay, ll, pn(1), pn(2), pn(3), pn(4) ); call emit( 'add', ll, pn )
      call AntLayoutAdd( lay, ll, p1(1), p1(2), p1(3), p1(4) ); call emit( 'add', ll, p1 )
      call AntLayoutAdd( lay, ll, p2(1), p2(2), p2(3), p2(4) ); call emit( 'add', ll, p2 )
      call AntLayoutAdd( lay, ll, pf(1), pf(2), pf(3), pf(4) ); call emit( 'add', ll, pf )
      call AntLayoutAdd( lay, ll + 1, c1(1), c1(2), c1(3), c1(4) ); call emit( 'add', ll + 1, c1 )
      call AntLayoutAdd( lay, ll + 1, c2(1), c2(2), c2(3), c2(4) ); call emit( 'add', ll + 1, c2 )
      call AntLayoutAdd( lay, ll + 2, st(1), st(2), st(3), st(4) ); call emit( 'add', ll + 2, st )
      ok = .true.
    end function insert_jumper
  end subroutine repair

  ! ------------------------------------------------------------------------------------------
  ! driver
  ! ------------------------------------------------------------------------------------------
  subroutine AntennaRun( lay, p, status, msg )
    type(AntLayout), intent(inout) :: lay
    type(AntParams), intent(in) :: p
    integer, intent(out) :: status
    character(len=:), allocatable, intent(out) :: msg
    type(Physics) :: ph
    type(AntResult) :: r0, r1
    integer :: l, pass, nfix, nfail, ucsv, k
    real(dp) :: t0, t1, x(4)
    character(len=8) :: tag
    status = 0; msg = ''
    call cpu_time( t0 )
    call physics_setup( p, ph )
    write(*,'(A,15(A,A,I0))') 'ANTENNA layers', ( ' ', trim(LAYER_NAME(l))//'=', lay%L(l)%n, l = 1, NLAYER )
    write(*,'(A,F0.1,A,F0.1,A,F0.1,A,F0.2,A,ES11.4,A,F0.1,A,ES12.5,A,F0.3,A,F0.2,A,F0.2,A,F0.2)') &
         'ANTENNA recipe icp_W=', p%icp_w, ' bias_W=', p%bias_w, ' vdc_V=', ph%vdc, ' te_eV=', p%te_ev, &
         ' ne_m3=', p%ne0 * p%icp_w / 800.0_dp, ' mion_amu=', p%mion_amu, ' Ji_A_m2=', ph%ji, ' f_e=', ph%fe, &
         ' Vp_V=', ph%vp, ' Eion_eV=', ph%ei, ' T_h_eV=', ph%t_dit
    write(*,'(A,ES14.7,A,F0.4,A,F0.4,A,F0.4,A,F0.4,A,ES14.7,A,ES14.7,A,ES14.7,A,ES14.7,A,F0.4,A,F0.4)') &
         'ANTENNA pidparams jc_ref=', ph%jc_ref, ' voc=', p%voc, ' te=', p%te_ev, ' tox=', ph%tthin, &
         ' thick_tox=', ph%tthick, ' fn_a=', FN_A, ' fn_b=', FN_B, ' jph=', ph%jph, ' js=', ph%js, ' toe=', p%t_oe, &
         ' vref=', ph%vref
    write(*,'(A,ES14.7,A,F0.4,A,F0.4,A,F0.4,A,ES14.7,A,ES14.7)') 'ANTENNA calibration qcrit_C_cm2=', ph%qcrit, &
         ' imb_c=', p%imb_c, ' imb_e=', p%imb_e, ' fe=', ph%fe, ' ji=', ph%ji, ' vt=', VT
    !> Table 4.1 recipe model vs the measured values
    do k = 1, 4
       block
         real(dp) :: fd, fv, e, dit, dvfb
         fd = exp( -( TAB_VDC(1) - TAB_VDC(k) ) / ph%t_dit ); fv = exp( -( TAB_VDC(1) - TAB_VDC(k) ) / ph%t_vfb )
         e = ph%vp - TAB_VDC(k)
         dit = TAB_DIT(1) * fd + ph%b_dit * max( 0.0_dp, e - ph%eth )
         dvfb = TAB_DVFB(1) * fv + ph%b_vfb * max( 0.0_dp, e - ph%eth )
         write(*,'(A,I0,A,F0.0,A,F0.0,A,F0.1,A,ES10.3,A,ES10.3,A,ES10.3,A,F0.4,A,F0.4,A,F0.4)') 'ANTENNA zhong sample=', &
              k + 1, ' bias_W=', TAB_BIAS(k), ' vdc=', TAB_VDC(k), ' Eion=', e, ' dit_model=', dit, ' dit_meas=', &
              TAB_DIT(k), ' dit_charging=', TAB_DIT(1) * fd, ' dvfb_model=', dvfb, ' dvfb_meas=', TAB_DVFB(k), &
              ' dvfb_charging=', TAB_DVFB(1) * fv
       end block
    end do
    write(*,'(A,F0.3,A,F0.3,A,F0.2,A,ES11.4,A,ES11.4)') 'ANTENNA zhong fit T_dit_eV=', ph%t_dit, ' T_vfb_eV=', ph%t_vfb, &
         ' E_th_eV=', ph%eth, ' b_dit_per_eV=', ph%b_dit, ' b_vfb_V_per_eV=', ph%b_vfb
    block
      real(dp) :: dit, dvfb
      dit = TAB_DIT(1) * ph%fe + ph%b_dit * max( 0.0_dp, ph%ei - ph%eth )
      dvfb = TAB_DVFB(1) * ph%fe_vfb + ph%b_vfb * max( 0.0_dp, ph%ei - ph%eth )
      write(*,'(A,ES11.4,A,ES11.4,A,F0.4,A,F0.4)') 'ANTENNA recipe blanket_dit_cm2=', dit, ' ion_part=', &
           ph%b_dit * max( 0.0_dp, ph%ei - ph%eth ), ' blanket_dvfb_V=', dvfb, ' charging_factor=', ph%fe
    end block
    call analyze( lay, p, ph, r0 )
    call report( 'check', r0, p, ph )
    call wafer_csv( trim(p%out)//'_wafer.csv', r0, ph, p )
    if( trim(p%repair) == 'none' .or. r0%nviol == 0 ) then
       r1 = r0
    else
       open( newunit=ucsv, file=trim(p%out)//'_repair.csv', status='replace', action='write' )
       write(ucsv,'(A)') '# op,layer,x1,y1,x2,y2 (um): exec antenna repair edits'
       r1 = r0
       do pass = 1, p%maxpass
          call repair( lay, r1, p, ucsv, nfix, nfail )
          write(tag,'(A,I0)') 'after', pass
          call analyze( lay, p, ph, r1 )
          call report( trim(tag), r1, p, ph )
          if( r1%nviol == 0 .or. nfix == 0 ) exit
       end do
       close( ucsv )
       call wafer_csv( trim(p%out)//'_wafer_repaired.csv', r1, ph, p )
    end if
    call cpu_time( t1 )
    write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES12.5,A,ES12.5,A,F0.3)') 'ANTENNA result violations_before=', r0%nviol, &
         ' violations_after=', r1%nviol, ' damaged_before=', r0%ndamaged, ' damaged_after=', r1%ndamaged, &
         ' maxD_before=', maxval( [0.0_dp, r0%dmax] ), ' maxD_after=', maxval( [0.0_dp, r1%dmax] ), ' time=', t1 - t0
    if( p%assert_violations >= 0 ) then
       if( abs( real( r1%nviol, dp ) - p%assert_violations ) > 0.5_dp ) then
          status = 2
          write(msg,'(A,I0,A,F0.0)') 'antenna: violations after repair ', r1%nviol, ' /= expected ', p%assert_violations
       end if
    end if
    x = 0
  end subroutine AntennaRun

end module AntennaPIDModule
