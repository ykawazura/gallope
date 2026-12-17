!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Model specific subroutines of
!!          SRMHD_COMP_ISOTH. Momentum forcing is transverse
!!          to the z axis; the shearing box is unsupported.
!-----------------------------------------------!
module model_specific
  implicit none

  public init_model_specific

contains


!-----------------------------------------------!
!> @author  YK
!! @date    2 Dec 2026
!! @brief   Initialize model specific subroutines
!-----------------------------------------------!
  subroutine init_model_specific
    use force, only: init_force, alloc_force, init_srmhd_force
    use mp, only: nproc_fft
    use grid, only: nlx, nly
    use shearing_box, only: init_shearing_time
    use params, only: shear, P_m, P_s
    use srmhd_util, only: init_srmhd_util, abort_run
    implicit none

    if(shear) call abort_run('SRMHD_COMP_ISOTH: shear = T is not supported')
    if(P_m /= 1 .or. P_s /= 1) call abort_run('SRMHD_COMP_ISOTH supports P_m = P_s = 1 only')
    if(mod(nlx, nproc_fft) /= 0 .or. mod(nly, nproc_fft) /= 0) &
      call abort_run('SRMHD_COMP_ISOTH: nlx and nly must be divisible by P_fft')

    call init_shearing_time
    call init_force
    call alloc_force
    call init_srmhd_util

    call init_srmhd_force

  end subroutine init_model_specific
end module model_specific
