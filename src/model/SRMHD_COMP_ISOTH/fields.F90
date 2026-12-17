!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Field setting for SRMHD_COMP_ISOTH
!!          (copied from MHD_COMP_ISOTH and reduced).
!!
!! State (Gallope Fourier layout (kz >= 0, ky local, kx)):
!!   lnD        = ln D, D = rho W the lab-frame rest-mass density (D > 0 by construction)
!!   sx, sy, sz = S = w W^2 v + E x B, the momentum density (E = -v x B)
!!   bx, by, bz = B, the lab-frame magnetic field (k = 0: the mean field)
!! init_type: 'zero' (D = 1, S = 0, B = 0) or 'restart' (restart_dir/{lnD,sx,sy,sz,bx,by,bz}.dat and
!! time.dat, written by io.F90 save_restart or translated from a Calliope checkpoint).
!-----------------------------------------------!
module fields
  implicit none

  public :: init_fields, finish_fields, spectral_slab_layout
  public :: lnD
  public :: sx, sy, sz
  public :: bx, by, bz
  public :: lnD_old
  public :: sx_old, sy_old, sz_old
  public :: bx_old, by_old, bz_old
  public :: nfields
  public :: ilnD
  public :: isx, isy, isz
  public :: ibx, iby, ibz

  private

  complex(8), allocatable, dimension(:,:,:) :: lnD
  complex(8), allocatable, dimension(:,:,:) :: sx, sy, sz
  complex(8), allocatable, dimension(:,:,:) :: bx, by, bz
  complex(8), allocatable, dimension(:,:,:) :: lnD_old
  complex(8), allocatable, dimension(:,:,:) :: sx_old, sy_old, sz_old
  complex(8), allocatable, dimension(:,:,:) :: bx_old, by_old, bz_old
  character(100) :: init_type

  ! Field index
  integer, parameter :: nfields = 7
  integer, parameter :: ilnD = 1
  integer, parameter :: isx  = 2, isy = 3, isz = 4
  integer, parameter :: ibx  = 5, iby = 6, ibz = 7

  !$acc declare create(lnD, sx, sy, sz, bx, by, bz)
  !$acc declare create(lnD_old, sx_old, sy_old, sz_old, bx_old, by_old, bz_old)

contains

  subroutine spectral_slab_layout(sizes, subsizes, starts)
    use grid, only: nkx, nky, nky_local, nkz
    use mp, only: iproc_fft
    integer, intent(out) :: sizes(3), subsizes(3), starts(3)

    sizes = [nkz, nky, nkx]
    subsizes = [nkz, nky_local, nkx]
    starts = [0, nky_local*iproc_fft, 0]
  end subroutine spectral_slab_layout


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialization of fields
!-----------------------------------------------!
  subroutine init_fields
    use grid, only: nkx, nky_local, nkz
    use params, only: inputfile
    use srmhd_util, only: abort_run
    implicit none
    complex(8), allocatable, dimension(:,:,:) :: src

    allocate(src(nkz, nky_local, nkx), source=(0.d0, 0.d0))
    allocate(lnD    , source=src)
    allocate(sx     , source=src)
    allocate(sy     , source=src)
    allocate(sz     , source=src)
    allocate(bx     , source=src)
    allocate(by     , source=src)
    allocate(bz     , source=src)
    allocate(lnD_old, source=src)
    allocate(sx_old , source=src)
    allocate(sy_old , source=src)
    allocate(sz_old , source=src)
    allocate(bx_old , source=src)
    allocate(by_old , source=src)
    allocate(bz_old , source=src)
    deallocate(src)

    call read_parameters(inputfile)

    if(init_type == 'zero') then
      call init_zero
    elseif(init_type == 'restart') then
      call restart
    else
      call abort_run('SRMHD_COMP_ISOTH: unknown init_type (zero or restart): '//trim(init_type))
    endif

    !$acc update device(lnD, sx, sy, sz, bx, by, bz)
    !$acc update device(lnD_old, sx_old, sy_old, sz_old, bx_old, by_old, bz_old)
  end subroutine init_fields


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Read inputfile for initial condition
!!          (a group that exists but cannot be read
!!          stops the run)
!-----------------------------------------------!
  subroutine read_parameters(filename)
    use file, only: get_unused_unit
    use srmhd_util, only: abort_run
    implicit none
    character(len=100), intent(in) :: filename
    integer  :: unit, ierr

    namelist /initial_condition/ init_type

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v    used only when the corresponding value   v!
    !v    does not exist in the input file         v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    init_type = 'zero'
    !^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^!

    call get_unused_unit (unit)
    open(unit=unit,file=filename,status='old')

    read(unit,nml=initial_condition,iostat=ierr)
    if (ierr < 0) write(*,*) "Reading initial_condition failed (not found; init_type = 'zero')"
    if (ierr > 0) call abort_run('SRMHD_COMP_ISOTH: error in &initial_condition (iostat > 0)')
    close(unit)

  end subroutine read_parameters


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Zero initialization: D = 1 (ln D = 0),
!!          S = 0, B = 0
!-----------------------------------------------!
  subroutine init_zero
    use mp, only: proc0
    implicit none

    if(proc0) then
      print *, 'Zero initialization'
    endif

    lnD = 0.d0 ! D = 1

    sx = 0.d0
    sy = 0.d0
    sz = 0.d0
    bx = 0.d0
    by = 0.d0
    bz = 0.d0

    lnD_old = lnD
    sx_old  = sx
    sy_old  = sy
    sz_old  = sz
    bx_old  = bx
    by_old  = by
    bz_old  = bz

  end subroutine init_zero


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Restart
!-----------------------------------------------!
  subroutine restart
    use mp, only: proc0, comm_fft
    use time, only: tt
    use params, only: restart_dir
    use file, only: open_input_file, close_file
    use mpiio, only: mpiio_read_one
    use shearing_box, only: tsc
    implicit none
    integer :: time_unit
    integer, dimension(3) :: sizes, subsizes, starts

    if(proc0) then
      print *, 'Restart'
    endif

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v                   Read time                 v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    call open_input_file (time_unit, trim(restart_dir)//'time.dat')
    read (unit=time_unit, fmt=*)
    read (unit=time_unit, fmt="(100es30.21)") tt, tsc
    call close_file (time_unit)
    !$acc update device(tt, tsc)
    !^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^!

    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    !v               Read Binary file              v!
    !vvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv!
    call spectral_slab_layout(sizes, subsizes, starts)

    call mpiio_read_one(lnD, sizes, subsizes, starts, trim(restart_dir)//'lnD.dat', comm_fft)
    call mpiio_read_one(sx , sizes, subsizes, starts, trim(restart_dir)//'sx.dat', comm_fft)
    call mpiio_read_one(sy , sizes, subsizes, starts, trim(restart_dir)//'sy.dat', comm_fft)
    call mpiio_read_one(sz , sizes, subsizes, starts, trim(restart_dir)//'sz.dat', comm_fft)
    call mpiio_read_one(bx , sizes, subsizes, starts, trim(restart_dir)//'bx.dat', comm_fft)
    call mpiio_read_one(by , sizes, subsizes, starts, trim(restart_dir)//'by.dat', comm_fft)
    call mpiio_read_one(bz , sizes, subsizes, starts, trim(restart_dir)//'bz.dat', comm_fft)

    lnD_old = lnD
    sx_old  = sx
    sy_old  = sy
    sz_old  = sz
    bx_old  = bx
    by_old  = by
    bz_old  = bz
  end subroutine restart


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Finalization of Fields
!-----------------------------------------------!
  subroutine finish_fields
    use srmhd_util, only: report_timers
    implicit none

    call report_timers

    deallocate(lnD)
    deallocate(sx)
    deallocate(sy)
    deallocate(sz)
    deallocate(bx)
    deallocate(by)
    deallocate(bz)
    deallocate(lnD_old)
    deallocate(sx_old)
    deallocate(sy_old)
    deallocate(sz_old)
    deallocate(bx_old)
    deallocate(by_old)
    deallocate(bz_old)

  end subroutine finish_fields

end module fields
