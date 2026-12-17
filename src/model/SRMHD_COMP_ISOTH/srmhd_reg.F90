!-----------------------------------------------!
!! Density-jump regularization for isothermal SRMHD.
!!
!! In real space, add D**(-1) div(nu grad D) to ln D,
!! div(nu grad S) componentwise to S, and -curl(nu curl B) to B.
!! The Fourier derivatives are unfiltered with zero Nyquist wavenumber.
!!
!! nu = reg_C2*Delta times a sensor based on neighboring jumps
!! of ln rho. The clip, three-point maximum, and [1,2,1]/4
!! smoothing follow Calliope, with both pass sequences in y,z,x order.
!-----------------------------------------------!
module srmhd_reg
  use fields, only: nfields, ilnD, isx, isz, ibx, iby, ibz
  use grid, only: nlx, nly, nlz, nlz_padded, nlx_local, nkx, nky_local, nkz
  use cufftmp, only: ftran_r2c, btran_c2r
  use mp, only: proc0, comm_fft, max_allreduce, sum_allreduce
  use params, only: zi, reg_C2
  use srmhd_util, only: kx_d, ky_d, kz_d, active_x, active_y, active_z
  implicit none
  private

  public :: init_reg, finish_reg, reg_rhs, reg_real_terms
  public :: dt_reg, reg_active, reg_terms, reg_r
  public :: reg_nu_max, reg_frac, reg_rlnd_max

  integer, parameter :: sensor_jump = 1, sensor_max = 2, sensor_smooth = 3
  real(8) :: reg_delta = 0.d0
  real(8) :: dt_reg = 0.d0
  logical :: reg_active = .false.
  real(8) :: reg_nu_max = 0.d0, reg_frac = 0.d0, reg_rlnd_max = 0.d0

  complex(8), allocatable :: reg_terms(:,:,:,:), ck(:,:,:), dk(:,:,:)
  real(8), allocatable :: reg_r(:,:,:,:), nu_r(:,:,:), wr(:,:,:), lr(:,:,:)
  real(8), allocatable :: halo_lo(:,:), halo_hi(:,:)

contains

  subroutine init_reg
    use grid, only: dlx, dly, dlz
    use params, only: reg_on, cfl_reg, reg_selftest, budget
    use mp, only: finish_mp
    use srmhd_util, only: abort_run
    implicit none
    real(8) :: dl(3), reg_K2max
    integer :: nd

    if(allocated(reg_terms) .or. .not. (reg_on .or. reg_selftest)) return

    dl = pack([dly, dlz, dlx], [active_y, active_z, active_x], vector=[0.d0, 0.d0, 0.d0])
    nd = count([active_y, active_z, active_x])
    if(nd == 0) call abort_run('srmhd_reg: no active direction')
    reg_delta = dl(1)
    if(any(abs(dl(1:nd) - reg_delta) > 1.d-12*reg_delta)) &
      call abort_run('srmhd_reg: Delta differs between the active directions')

    ! Only ky is distributed. The maximum of the local sums is the global sum of maxima.
    reg_K2max = maxval(kx_d**2) + maxval(ky_d**2) + maxval(kz_d**2)
    call max_allreduce(reg_K2max, comm=comm_fft)
    dt_reg = cfl_reg/(reg_C2*reg_delta*reg_K2max)

    allocate(reg_terms(nkz, nky_local, nkx, nfields), source=(0.d0, 0.d0))
    allocate(ck(nkz, nky_local, nkx), dk(nkz, nky_local, nkx), source=(0.d0, 0.d0))
    allocate(nu_r(nlz_padded, nly, nlx_local), wr(nlz_padded, nly, nlx_local), &
             lr(nlz_padded, nly, nlx_local), source=0.d0)
    allocate(halo_lo(nlz_padded, nly), halo_hi(nlz_padded, nly), source=0.d0)
    !$acc enter data copyin(halo_lo, halo_hi)
    !$acc enter data copyin(reg_terms, ck, dk, nu_r, wr, lr)
    if(budget) then
      allocate(reg_r(nlz_padded, nly, nlx_local, nfields), source=0.d0)
      !$acc enter data copyin(reg_r)
    endif

    if(proc0) then
      print *
      print '("  regularization (density-jump sensor): reg_on = ", l2, &
             &", reg_C2 = ", es12.4, ", cfl_reg = ", es12.4)', reg_on, reg_C2, cfl_reg
      print '("                   Delta = ", es24.16, ", K2max = ", es24.16, ", dt_reg = ", es24.16)', &
             reg_delta, reg_K2max, dt_reg
      print *
    endif

    if(reg_selftest) then
      call selftest
      call finish_reg
      call finish_mp
      stop
    endif
  end subroutine init_reg

  subroutine finish_reg
    implicit none

    if(allocated(reg_r)) then
      !$acc exit data delete(reg_r)
      deallocate(reg_r)
    endif
    if(allocated(halo_lo)) then
      !$acc exit data delete(halo_lo, halo_hi)
      deallocate(halo_lo, halo_hi)
    endif
    if(allocated(reg_terms)) then
      !$acc exit data delete(reg_terms, ck, dk, nu_r, wr, lr)
      deallocate(reg_terms, ck, dk, nu_r, wr, lr)
    endif
    reg_active = .false.
  end subroutine finish_reg

  subroutine reg_rhs(u, rho_r, D_r, want_stats)
    use params, only: reg_stage_stats
    use srmhd_util, only: record_reg_stage_stats
    implicit none
    complex(8), intent(in) :: u(:,:,:,:)
    real(8), intent(in) :: rho_r(:,:,:), D_r(:,:,:)
    logical, intent(in) :: want_stats
    real(8) :: rn, numax, cnt, rmax
    complex(8) :: e1, e2, e3
    integer :: i, j, k, n

    rn = 1.d0/(dble(nlx)*dble(nly)*dble(nlz))

    !$acc parallel loop collapse(3) present(lr, rho_r)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          lr(k,j,i) = log(rho_r(k,j,i))
        enddo
      enddo
    enddo
    call reg_nu

    numax = 0.d0
    cnt = 0.d0
    !$acc parallel loop collapse(3) present(nu_r) reduction(max:numax) reduction(+:cnt)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          numax = max(numax, nu_r(k,j,i))
          if(want_stats .and. nu_r(k,j,i) > 0.d0) cnt = cnt + 1.d0
        enddo
      enddo
    enddo
    call max_allreduce(numax, comm=comm_fft)
    reg_active = numax > 0.d0
    if(reg_stage_stats) call record_reg_stage_stats(numax/(reg_C2*reg_delta), reg_active)
    if(want_stats) then
      reg_nu_max = numax/(reg_C2*reg_delta)
      call sum_allreduce(cnt, comm=comm_fft)
      reg_frac = cnt*rn
      reg_rlnd_max = 0.d0
    endif
    if(.not. reg_active) return

    do n = isx, isz
      call diffuse_scalar(u(:,:,:,n), rn, reg_terms(:,:,:,n))
    enddo

    !$acc parallel loop collapse(3) present(u, reg_terms, kx_d, ky_d, kz_d)
    do i = 1, nkx
      do j = 1, nky_local
        do k = 1, nkz
          reg_terms(k,j,i,ibx) = zi*(ky_d(j)*u(k,j,i,ibz) - kz_d(k)*u(k,j,i,iby))
          reg_terms(k,j,i,iby) = zi*(kz_d(k)*u(k,j,i,ibx) - kx_d(i)*u(k,j,i,ibz))
          reg_terms(k,j,i,ibz) = zi*(kx_d(i)*u(k,j,i,iby) - ky_d(j)*u(k,j,i,ibx))
        enddo
      enddo
    enddo
    do n = ibx, ibz
      call nu_times(reg_terms(:,:,:,n))
    enddo
    !$acc parallel loop collapse(3) present(reg_terms, kx_d, ky_d, kz_d) private(e1, e2, e3)
    do i = 1, nkx
      do j = 1, nky_local
        do k = 1, nkz
          e1 = rn*reg_terms(k,j,i,ibx)
          e2 = rn*reg_terms(k,j,i,iby)
          e3 = rn*reg_terms(k,j,i,ibz)
          reg_terms(k,j,i,ibx) = -zi*(ky_d(j)*e3 - kz_d(k)*e2)
          reg_terms(k,j,i,iby) = -zi*(kz_d(k)*e1 - kx_d(i)*e3)
          reg_terms(k,j,i,ibz) = -zi*(kx_d(i)*e2 - ky_d(j)*e1)
        enddo
      enddo
    enddo

    ! Diffuse the conserved density, then use the chain rule in real space.
    call ftran_r2c(D_r, dk)
    call normalize(dk, rn)
    call diffuse_scalar(dk, rn, reg_terms(:,:,:,ilnD))
    call btran_c2r(reg_terms(:,:,:,ilnD), wr)
    rmax = 0.d0
    !$acc parallel loop collapse(3) present(wr, D_r) reduction(max:rmax)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          wr(k,j,i) = wr(k,j,i)/D_r(k,j,i)
          if(want_stats) rmax = max(rmax, abs(wr(k,j,i)))
        enddo
      enddo
    enddo
    if(want_stats) then
      call max_allreduce(rmax, comm=comm_fft)
      reg_rlnd_max = rmax
    endif
    call ftran_r2c(wr, reg_terms(:,:,:,ilnD))
    call normalize(reg_terms(:,:,:,ilnD), rn)
  end subroutine reg_rhs

  subroutine reg_real_terms(filt_on)
    use dealias, only: filter
    implicit none
    logical, intent(in) :: filt_on(nfields)
    logical :: filter_field
    integer :: i, j, k, n

    do n = 1, nfields
      filter_field = filt_on(n)
      !$acc parallel loop collapse(3) present(ck, reg_terms, filter)
      do i = 1, nkx
        do j = 1, nky_local
          do k = 1, nkz
            ck(k,j,i) = merge(filter(k,j,i), 1.d0, filter_field)*reg_terms(k,j,i,n)
          enddo
        enddo
      enddo
      call btran_c2r(ck, reg_r(:,:,:,n))
    enddo
  end subroutine reg_real_terms

  subroutine diffuse_scalar(field, rn, result)
    implicit none
    complex(8), intent(in) :: field(:,:,:)
    real(8), intent(in) :: rn
    complex(8), intent(out) :: result(:,:,:)
    logical :: active(3)
    integer :: d, i, j, k

    active = [active_x, active_y, active_z]
    !$acc parallel loop collapse(3) present(result)
    do i = 1, nkx
      do j = 1, nky_local
        do k = 1, nkz
          result(k,j,i) = (0.d0, 0.d0)
        enddo
      enddo
    enddo
    do d = 1, 3
      if(.not. active(d)) cycle
      call apply_ikd(field, d, rn, .false., ck)
      call nu_times(ck)
      call apply_ikd(ck, d, rn, .true., result)
    enddo
  end subroutine diffuse_scalar

  subroutine apply_ikd(a, d, rn, accumulate, b)
    implicit none
    complex(8), intent(in) :: a(:,:,:)
    integer, intent(in) :: d
    real(8), intent(in) :: rn
    logical, intent(in) :: accumulate
    complex(8), intent(inout) :: b(:,:,:)
    real(8) :: kd, ex, ey, ez
    integer :: i, j, k

    ex = merge(1.d0, 0.d0, d == 1)
    ey = merge(1.d0, 0.d0, d == 2)
    ez = merge(1.d0, 0.d0, d == 3)
    !$acc parallel loop collapse(3) present(a, b, kx_d, ky_d, kz_d) private(kd)
    do i = 1, nkx
      do j = 1, nky_local
        do k = 1, nkz
          kd = ex*kx_d(i) + ey*ky_d(j) + ez*kz_d(k)
          if(accumulate) then
            b(k,j,i) = b(k,j,i) + zi*kd*(rn*a(k,j,i))
          else
            b(k,j,i) = zi*kd*a(k,j,i)
          endif
        enddo
      enddo
    enddo
  end subroutine apply_ikd

  subroutine nu_times(field)
    implicit none
    complex(8), intent(inout) :: field(:,:,:)
    integer :: i, j, k

    call btran_c2r(field, wr)
    !$acc parallel loop collapse(3) present(wr, nu_r)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          wr(k,j,i) = nu_r(k,j,i)*wr(k,j,i)
        enddo
      enddo
    enddo
    call ftran_r2c(wr, field)
  end subroutine nu_times

  subroutine normalize(field, rn)
    implicit none
    complex(8), intent(inout) :: field(:,:,:)
    real(8), intent(in) :: rn
    integer :: i, j, k

    !$acc parallel loop collapse(3) present(field)
    do i = 1, nkx
      do j = 1, nky_local
        do k = 1, nkz
          field(k,j,i) = rn*field(k,j,i)
        enddo
      enddo
    enddo
  end subroutine normalize

  subroutine reg_nu
    implicit none
    integer, parameter :: dirs(3) = [2, 3, 1]
    logical :: active(3)
    real(8) :: scale
    integer :: i, j, k, d, op

    active = [active_x, active_y, active_z]
    scale = reg_C2*reg_delta
    !$acc parallel loop collapse(3) present(nu_r)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          nu_r(k,j,i) = 0.d0
        enddo
      enddo
    enddo
    do d = 1, 3
      if(active(dirs(d))) call sensor_pass(lr, dirs(d), sensor_jump, nu_r)
    enddo

    !$acc parallel loop collapse(3) present(nu_r)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          nu_r(k,j,i) = min(max(2.d0*nu_r(k,j,i) - 1.d0, 0.d0), 1.d0)
        enddo
      enddo
    enddo
    do op = sensor_max, sensor_smooth
      do d = 1, 3
        if(.not. active(dirs(d))) cycle
        call sensor_pass(nu_r, dirs(d), op, wr)
        !$acc parallel loop collapse(3) present(wr, nu_r)
        do i = 1, nlx_local
          do j = 1, nly
            do k = 1, nlz
              nu_r(k,j,i) = wr(k,j,i)
            enddo
          enddo
        enddo
      enddo
    enddo
    !$acc parallel loop collapse(3) present(nu_r)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          nu_r(k,j,i) = scale*nu_r(k,j,i)
        enddo
      enddo
    enddo
  end subroutine reg_nu

  subroutine sensor_pass(field, dir, op, result)
    use mp, only: halo_exchange_x
    implicit none
    real(8), intent(in) :: field(:,:,:)
    integer, intent(in) :: dir, op
    real(8), intent(inout) :: result(:,:,:)
    real(8) :: lower, upper, center
    integer :: i, j, k

    if(dir == 1) call halo_exchange_x(field, halo_lo, halo_hi)
    ! Halo storage is referenced in the device region even when this pass
    ! is along a local axis. It is allocated for every active grid.
    !$acc parallel loop collapse(3) present(field, result, halo_lo, halo_hi) private(lower, upper, center)
    do i = 1, nlx_local
      do j = 1, nly
        do k = 1, nlz
          center = field(k,j,i)
          select case(dir)
          case(1)
            if(i == 1) then
              lower = halo_lo(k,j)
            else
              lower = field(k,j,i-1)
            endif
            if(i == nlx_local) then
              upper = halo_hi(k,j)
            else
              upper = field(k,j,i+1)
            endif
          case(2)
            lower = field(k,merge(j-1,nly,j>1),i)
            upper = field(k,merge(j+1,1,j<nly),i)
          case default
            lower = field(merge(k-1,nlz,k>1),j,i)
            upper = field(merge(k+1,1,k<nlz),j,i)
          end select
          select case(op)
          case(sensor_jump)
            result(k,j,i) = max(result(k,j,i), abs(lower-center), abs(upper-center))
          case(sensor_max)
            result(k,j,i) = max(lower, center, upper)
          case(sensor_smooth)
            result(k,j,i) = 0.5d0*(center + 0.5d0*(lower + upper))
          end select
        enddo
      enddo
    enddo
  end subroutine sensor_pass

  subroutine selftest
    use grid, only: xx, yy, zz
    use mp, only: iproc_fft, sum_reduce
    use file, only: open_output_file
    implicit none
    real(8), allocatable :: log_all(:,:,:), nu_all(:,:,:)
    real(8) :: ic, jc, kc, r2, v
    integer :: i, j, k, ig, first_x, unit

    allocate(log_all(nly, nlz, nlx), nu_all(nly, nlz, nlx), source=0.d0)
    first_x = nlx_local*iproc_fft
    ic = 0.5d0*dble(nlx + 1)
    jc = 0.5d0*dble(nly + 1)
    kc = 0.5d0*dble(nlz + 1)
    do i = 1, nlx_local
      ig = i + first_x
      do k = 1, nlz
        do j = 1, nly
          v = 0.3d0*sin(xx(i) + 0.3d0)*cos(2.d0*yy(j) + 1.1d0) + 0.2d0*sin(3.d0*zz(k) + 0.5d0)
          r2 = (dble(ig) - ic)**2 + (dble(j) - jc)**2 + (dble(k) - kc)**2
          if(r2 <= 20.25d0) v = v + 0.5d0 + 0.4d0*sin(xx(i) + 0.3d0)
          if((ig <= 2 .or. ig >= nlx - 1) .and. (k <= 2 .or. k >= nlz - 1)) v = v + 1.5d0
          lr(k,j,i) = v
        enddo
      enddo
    enddo
    !$acc update device(lr)
    call reg_nu
    !$acc update self(nu_r)

    do i = 1, nlx_local
      ig = i + first_x
      do k = 1, nlz
        do j = 1, nly
          log_all(j,k,ig) = lr(k,j,i)
          nu_all(j,k,ig) = nu_r(k,j,i)
        enddo
      enddo
    enddo
    call sum_reduce(log_all, 0, comm=comm_fft)
    call sum_reduce(nu_all, 0, comm=comm_fft)

    if(proc0) then
      call open_output_file(unit, 'reg_selftest.dat')
      write(unit, '(a)') '# 1:i 2:j 3:k 4:ln rho 5:nu (reg_C2*Delta*<clip(2J - 1, 0, 1)>)'
      do i = 1, nlx
        do k = 1, nlz
          do j = 1, nly
            write(unit, '(3i6, 2es25.17)') i, j, k, log_all(j,k,i), nu_all(j,k,i)
          enddo
        enddo
      enddo
      close(unit)
      print '("  reg_selftest.dat written: max nu/(reg_C2 Delta) = ", es24.16, ", points with nu > 0: ", i10)', &
            maxval(nu_all)/(reg_C2*reg_delta), count(nu_all > 0.d0)
    endif
  end subroutine selftest

end module srmhd_reg
