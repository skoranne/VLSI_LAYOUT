!> TSV photon/phonon simulation hook for MAGPARSER (GEANT4/G4CMP bridge).
!> Refs:
!>   D. Brandt et al., "Semiconductor phonon and charge transport Monte Carlo simulation using Geant4",
!>   arXiv:1403.4984v1 (2014).
!>   G4CMP: https://github.com/G4CMP/G4CMP.git
module TSVSimModule
  use, intrinsic :: iso_c_binding
  implicit none
  private
  public :: tsv_sim_available, tsv_sim_run, tsv_sim_report

  type, bind(C) :: tsv_geom_c
     real(c_double) :: tsv_radius_um, tsv_pitch_um, tsv_depth_um
     real(c_double) :: liner_oxide_nm, barrier_nm, wafer_thickness_um, temperature_K
     integer(c_int) :: n_tsv_x, n_tsv_y
  end type

  type, bind(C) :: tsv_beam_c
     integer(c_int) :: primary
     real(c_double) :: energy_eV, x_um, y_um, z_um, dx, dy, dz
     integer(c_int) :: n_events
  end type

  type, bind(C) :: tsv_result_c
     real(c_double) :: edep_eV, phonon_edep_eV, photon_edep_eV
     integer(c_long) :: n_secondaries, n_phonons, n_photons, n_hits_tsv
     real(c_double) :: tsv_escape_fraction
  end type

  interface
     integer(c_int) function tsv_g4_available() bind(C, name="tsv_g4_available")
       import :: c_int
     end function
     function tsv_g4_version() bind(C, name="tsv_g4_version")
       import :: c_ptr
       type(c_ptr) :: tsv_g4_version
     end function
     integer(c_int) function tsv_g4_run(geom, beam, out, err, errlen) bind(C, name="tsv_g4_run")
       import :: c_int, c_ptr, c_char, tsv_geom_c, tsv_beam_c, tsv_result_c
       type(tsv_geom_c), intent(in) :: geom
       type(tsv_beam_c), intent(in) :: beam
       type(tsv_result_c), intent(out) :: out
       character(kind=c_char), intent(out) :: err(*)
       integer(c_int), value :: errlen
     end function
  end interface

contains

  logical function tsv_sim_available()
    tsv_sim_available = (tsv_g4_available() /= 0)
  end function

  subroutine tsv_sim_run(primary, energy_eV, n_events, radius_um, pitch_um, depth_um, temp_K, &
       nx, ny, ok, msg)
    character(len=*), intent(in) :: primary
    real(c_double), intent(in) :: energy_eV, radius_um, pitch_um, depth_um, temp_K
    integer, intent(in) :: n_events, nx, ny
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg
    type(tsv_geom_c) :: g
    type(tsv_beam_c) :: b
    type(tsv_result_c) :: r
    character(kind=c_char) :: errbuf(1024)
    integer(c_int) :: rc, i
    character(len=1024) :: verr
    ok = .false.; msg = ''
    g%tsv_radius_um = radius_um; g%tsv_pitch_um = pitch_um; g%tsv_depth_um = depth_um
    g%liner_oxide_nm = 50.0d0; g%barrier_nm = 20.0d0; g%wafer_thickness_um = max(depth_um + 50.0d0, 300.0d0)
    g%temperature_K = temp_K; g%n_tsv_x = nx; g%n_tsv_y = ny
    b%primary = 1; b%energy_eV = energy_eV; b%x_um = g%tsv_radius_um + 1.0d0; b%y_um = 0.0d0; b%z_um = 0.0d0  ! in Si near TSV (has lattice)
    b%dx = 0.0d0; b%dy = 0.0d0; b%dz = -1.0d0; b%n_events = n_events
    select case (trim(primary))
    case ('phonon','PHONON'); b%primary = 0
    case ('photon','PHOTON','gamma','GAMMA'); b%primary = 1
    case ('optical','OPTICAL'); b%primary = 2
    case ('charge','CHARGE','electron','ELECTRON'); b%primary = 3
    case default; msg = 'tsvsim: unknown primary '//trim(primary); return
    end select
    rc = tsv_g4_run(g, b, r, errbuf, int(size(errbuf), c_int))
    verr = ''
    do i = 1, size(errbuf)
      if (errbuf(i) == c_null_char) exit
      verr(i:i) = errbuf(i)
    end do
    if (rc /= 0) then
      msg = 'tsvsim: GEANT4/G4CMP run failed rc='//trim(itoa(rc))//' '//trim(verr)
      return
    end if
    ok = .true.
    write(msg,'(A,A,A,1PG12.4,A,1PG12.4,A,1PG12.4,A,I0,A,I0,A,I0)') &
      'tsvsim ok primary=', trim(primary), ' edep_eV=', r%edep_eV, &
      ' phonon_eV=', r%phonon_edep_eV, ' photon_eV=', r%photon_edep_eV, &
      ' n_phonon=', r%n_phonons, ' n_photon=', r%n_photons, ' n_tsv_hits=', r%n_hits_tsv
  end subroutine

  subroutine tsv_sim_report()
    character(kind=c_char), pointer :: cstr(:)
    type(c_ptr) :: p
    integer :: i, n
    character(len=256) :: v
    p = tsv_g4_version()
    if (.not. c_associated(p)) then
      print *, 'TSVSIM bridge: (no version)'
      return
    end if
    call c_f_pointer(p, cstr, [256])
    v = ''; n = 0
    do i = 1, 256
      if (cstr(i) == c_null_char) exit
      n = n + 1; v(n:n) = cstr(i)
    end do
    print *, 'TSVSIM bridge: ', trim(v)
  end subroutine

  pure function itoa(i) result(s)
    integer(c_int), intent(in) :: i
    character(len=16) :: s
    write(s,'(I0)') i
  end function

end module TSVSimModule
