subroutine hydro_rad

  use blmod
  use parameters
  use physical_constants
  implicit none

  integer :: i,k,location_max,rad_attempt
  integer :: keytemp,keyerr
  logical :: viscosity_ok
  real*8 :: qforce(imax)
  real*8 :: denom, correction_scale, shell_volume, rho_candidate, node_mass
  real*8 :: dp_matter, dp_radiation, lambda_momentum
  real*8 :: mechanical_work(imax), power_face(imax), adv_flux(imax), vbar(imax)
  real*8 :: bigr, eddington, eface

  external :: dgtsv
  integer :: info
  real*8 :: dl(imax-2), d(imax-1), du(imax-2), b(imax-1)

  real*8 :: delta_max, last_delta_max
  real*8 :: rad_resid_signed, rad_resid_l1, rad_energy_scale, rad_internal_energy
  real*8 :: rad_resid_signed_rel, rad_resid_l1_rel
  real*8 :: rad_abs_energy_tol, previous_residual
  logical :: rad_signed_converged, rad_l1_converged

  real*8 :: Aarray(imax-1), Barray(imax-1), Carray(imax-1), Darray(imax-1)
  real*8 :: p_temp(imax), eps_temp(imax), lum_temp(imax), temp_temp(imax)
  real*8 :: lambda_temp(imax), lum_old(imax)

  real*8, parameter :: RHO_FLOOR        = 1.0d-30
  real*8, parameter :: MAX_REL_TEMP_STEP = 2.5d-1
  real*8, parameter :: RAD_RESID_SIGNED_TOL = 1.0d-6
  real*8, parameter :: RAD_RESID_L1_TOL = 1.0d-4


  diag_rad_energy_residual_erg = 0.0d0
  diag_rad_energy_residual_max = 0.0d0
  lum_old(:) = lum(:)

  theta = 0.5d0
  rad_attempt = 1

  ! save the old state before moving the grid
  rho_p(:) = rho(:)
  vel_p(:) = vel(:)
  r_p(:)   = r(:)
  cr_p(:)  = cr(:)
  eps_p(:) = eps(:)
  p_p(:) = p(:)
  temp_p(:) = temp(:)
  kappa_p(:) = kappa(:)

  if(do_piston .and. time.ge.piston_tstart .and. time.le.piston_tend) then
        vel(1) = piston_vel
        vel(2) = piston_vel
  endif

  ! update nodal momentum before solving the energy equation
  do i=2,imax
    node_mass=delta_cmass(i-1)
    if (i.eq.imax) node_mass=0.5d0*delta_mass(imax-1)
    dp_matter = (p(i)-p_rad(i)) - (p(i-1)-p_rad(i-1))
    dp_radiation = p_rad(i)-p_rad(i-1)
    lambda_momentum = max(0.0d0,min(1.0d0,lambda(i)))

    vel(i) = vel_p(i) &

        - dtime * ggrav*mass(i) / r(i)**2 *gravity_switch   &

        - dtime * 4.0d0*pi*r(i)**2 * &
          (dp_matter + lambda_momentum*dp_radiation) / node_mass

    if (vel(i).ne.vel(i)) then
       scratch_step=.true.
       diag_scratch_reason=3
       diag_scratch_status=1
       diag_scratch_location=i
       return
    endif
  enddo

  if(do_piston.and.time.ge.piston_tend) then
    vel(1) = 0.0d0
  else if(do_bomb) then
    vel(1) = 0.0d0
  endif

  call implicit_artificial_viscosity(vel_p,vel,dtime,qforce,viscosity_ok)
  if (.not.viscosity_ok) then
     scratch_step=.true.
     diag_scratch_reason=2
     diag_scratch_status=2
     return
  endif
  Q=qforce

  ! use the same nodal impulse for kinetic and thermal work
  ! radiation work and advection follow krumholz et al. (2007), eqs. 40--42
  ! the grey lte and non-relativistic approximations remain
  vbar=0.5d0*(vel_p+vel)
  power_face=0.0d0
  adv_flux=0.0d0
  do i=2,imax
     bigr=8.0d0*pi*r(i)**2*abs(temp(i)**4-temp(i-1)**4)*inv_kappa(i) / &
          (delta_cmass(i-1)*max(temp(i)**4+temp(i-1)**4,1.0d-99))
     eddington=lambda(i)/3.0d0+(lambda(i)*bigr/3.0d0)**2
     eddington=max(1.0d0/3.0d0,min(1.0d0,eddington))
     eface=1.5d0*(p_rad(i)+p_rad(i-1))
     adv_flux(i)=4.0d0*pi*r(i)**2*vbar(i)*0.5d0*(1.0d0-eddington)*eface
     power_face(i)=4.0d0*pi*r(i)**2*vbar(i)*lambda(i)*(p_rad(i)-p_rad(i-1))
  enddo
  mechanical_work=0.0d0
  do i=1,imax-1
     mechanical_work(i)=(-dtime*4.0d0*pi*( &
          (p(i)-p_rad(i))*(r(i+1)**2*vbar(i+1)-r(i)**2*vbar(i)) + &
          Q(i)*cr(i)**2*(vbar(i+1)-vbar(i))) + &
          dtime*0.5d0*(power_face(i)+power_face(i+1)) - &
          dtime*(adv_flux(i+1)-adv_flux(i)))/delta_mass(i)
  enddo
  mechanical_work(imax-1)=mechanical_work(imax-1)+ &
       0.5d0*dtime*power_face(imax)/delta_mass(imax-1)
  radiation_work_boundary_power=adv_flux(imax)-adv_flux(1)

  ! reject invalid or crossed radial boundaries
  do i=1,imax
   r(i) = r_p(i) + dtime * vbar(i)
   if (r(i).ne.r(i) .or. r(i).le.0.0d0) then
       scratch_step=.true.
       diag_scratch_reason=4
       diag_scratch_status=1
       diag_scratch_location=i
       return
   endif
   if (i.gt.1) then
      if (r(i).le.r(i-1)) then
         scratch_step=.true.
         diag_scratch_reason=4
         diag_scratch_status=2
         diag_scratch_location=i
         return
      endif
   endif
  enddo

  do i=1,imax-1
     ! derive density from the unchanged cell mass and new volume
     shell_volume = (4.0d0*pi/3.0d0) * (r(i+1)**3 - r(i)**3)
     if (shell_volume.le.0.0d0 .or. shell_volume.ne.shell_volume) then
        scratch_step=.true.
        diag_scratch_reason=5
        diag_scratch_status=1
        diag_scratch_location=i
        return
     endif
     rho_candidate = delta_mass(i) / shell_volume
     if (rho_candidate.ne.rho_candidate .or. rho_candidate.lt.RHO_FLOOR) then
        scratch_step=.true.
        diag_scratch_reason=5
        diag_scratch_status=2
        diag_scratch_location=i
        return
     endif
     rho(i) = rho_candidate
  enddo
  rho(imax) = RHO_FLOOR


  do i=1,imax-1
    cr(i) = ( ( r(i)**3 + r(i+1)**3 ) / 2.0d0 )**(1.0d0/3.0d0)
  enddo
  cr(imax) = r(imax) + (r(imax) - cr(imax-1))


  call artificial_viscosity


  ! refresh radioactive deposition on its own schedule
  if(time.ge.time_Ni) then
      if (time - time_Ni_last_fired .gt. &
           0.5d0 * grid_update_interval_days * 86400.0d0) then
         call nickel_heating
         time_Ni_last_fired = time
         diag_ni_eval_total = diag_ni_eval_total + 1
      endif
      time_Ni = time + Ni_period
  endif

  ! apply bomb heating only during the requested interval
  if(do_bomb .and. time.ge.bomb_tstart .and. time.le.bomb_tend) then
      call bomb_pattern
  else
      bomb_heating(:) = 0.0d0
  endif

200 continue
  p_temp(1:imax) = p(1:imax)
  eps_temp(1:imax) = eps(1:imax)
  temp_temp(1:imax) = temp(1:imax)
  last_delta_max = huge(1.0d0)
  previous_residual=huge(1.0d0)
  location_max = 0

  do k=1, itmax_rad

    keytemp = 1
    call eos(rho(1:imax-1),temp_temp(1:imax-1),ye(1:imax-1), &
         abar(1:imax-1),p_temp(1:imax-1),eps_temp(1:imax-1), &
         cs2(1:imax-1), dpdt(1:imax-1), dedt(1:imax-1), entropy(1:imax-1), &
         p_rad(1:imax-1),keyerr,keytemp,eoskey)
    if (keyerr.ne.0) then
       scratch_step=.true.
       diag_scratch_reason=6
       diag_scratch_status=keyerr
       diag_scratch_location=keyerr
       return
    endif

    ! refresh transport at the current trial temperature
    call opacity(rho(:),temp_temp(:),kappa(:),kappa_table(:),dkappadt(:))
    call luminosity(r(:), temp_temp(:), kappa(:), &
                    lambda_temp(:), inv_kappa(:), lum_temp(:))

    ! assemble the tridiagonal temperature correction
    call matrix_arrays(temp_temp(:), kappa(:), &
        eps_temp(:), lum_temp(:), lum_old(:), mechanical_work, &
        Aarray(:), Barray(:), Carray(:), Darray(:))

    ! require energy residuals and temperature corrections to converge
    rad_resid_signed = 0.0d0
    rad_resid_l1 = 0.0d0
    rad_energy_scale = 0.0d0
    rad_internal_energy=0.0d0
    do i=1,imax-1
       rad_resid_signed = rad_resid_signed + Darray(i)*delta_mass(i)
       rad_resid_l1 = rad_resid_l1 + abs(Darray(i))*delta_mass(i)
       rad_internal_energy=rad_internal_energy+max(abs(eps_p(i)),abs(eps_temp(i)))*delta_mass(i)
       ! scale the solve error by the energy processed in this step
       rad_energy_scale=rad_energy_scale+delta_mass(i)*(abs(mechanical_work(i))+ &
            dtime*(abs(bomb_heating(i))+abs(Ni_heating(i)))) + dtime*( &
            (1.0d0-theta)*abs(lum_old(i+1)-lum_old(i))+theta*abs(lum_temp(i+1)-lum_temp(i)))
    enddo
    rad_resid_signed_rel = abs(rad_resid_signed)/max(rad_energy_scale,1.0d0)
    rad_resid_l1_rel = rad_resid_l1/max(rad_energy_scale,1.0d0)
    rad_abs_energy_tol=64.0d0*epsilon(1.0d0)*rad_internal_energy
    rad_signed_converged = (rad_resid_signed_rel.le.RAD_RESID_SIGNED_TOL) .or. &
         (abs(rad_resid_signed).le.rad_abs_energy_tol)
    rad_l1_converged=rad_resid_l1_rel.le.RAD_RESID_L1_TOL.or.rad_resid_l1.le.rad_abs_energy_tol
    if (k.gt.1 .and. last_delta_max.le.epstol_rad .and. &
         rad_signed_converged .and. rad_l1_converged) then
       diag_hydro_rad_iters = k-1
       diag_rad_energy_residual_erg=-rad_resid_signed
       diag_rad_energy_residual_max=maxval(abs(Darray))
       goto 101
    endif

    ! shorten a correction that increases the physical residual
    if (k.gt.1.and.rad_resid_l1.gt.max(previous_residual,rad_abs_energy_tol)) then
       b(1:imax-1)=0.5d0*b(1:imax-1)
       temp_temp(1:imax-1)=temp_temp(1:imax-1)-b(1:imax-1)
       last_delta_max=0.5d0*last_delta_max
       cycle
    endif
    previous_residual=rad_resid_l1

    if (rad_attempt.eq.1 .and. k.ge.8 .and. last_delta_max.le.epstol_rad .and. &
         ((.not.rad_signed_converged) .or. (.not.rad_l1_converged))) then
       goto 150
    endif

    du(1:imax-2) = Aarray(1:imax-2)
    d(1:imax-1)  = Barray(1:imax-1)
    dl(1:imax-2) = Carray(2:imax-1)

    b(1:imax-1) = Darray(1:imax-1)

    info = 0
    ! solve for the coupled temperature corrections
    call dgtsv(imax-1,1,dl,d,du,b,imax-1,info)

    if(info.ne.0) then
       open(unit=666, &
           file=trim(adjustl(trim(adjustl(outdir))//"/failed_matrix.dat")), &
           status="unknown",form='formatted',position="append")
       do i=1,imax-1
           write(666,*) Aarray(i), Barray(i), Carray(i), Darray(i)
       enddo
       close(666)
       error stop "problem in the matrix inversion (see Data/failed_matrix.dat)"
    endif

    ! keep the coupled correction in one direction
    correction_scale=1.0d0
    do i=1,imax-1
       denom=max(temp_temp(i),evolution_temperature_floor_k)
       if(abs(b(i)).gt.0.0d0) correction_scale=min(correction_scale,MAX_REL_TEMP_STEP*denom/abs(b(i)))
       if(b(i).lt.0.0d0) correction_scale=min(correction_scale,(evolution_temperature_floor_k-temp_temp(i))/b(i))
    enddo
    b(1:imax-1)=max(correction_scale,0.0d0)*b(1:imax-1)
    delta_max=0.0d0
    do i=1,imax-1
       denom=max(temp_temp(i),evolution_temperature_floor_k)
       if(abs(b(i)/denom).gt.delta_max) then
          delta_max=abs(b(i)/denom)
          location_max=i
       endif
    enddo
    do i=1, imax-1
        temp_temp(i) = temp_temp(i) + b(i)
        if(temp_temp(i).lt.evolution_temperature_floor_k) then
            temp_temp(i) = evolution_temperature_floor_k
        end if
    end do
    last_delta_max = delta_max

  enddo

150 continue
  ! retry failed crank-nicolson diffusion once with backward euler
  if (rad_attempt.eq.1) then
     rad_attempt = 2
     theta = 1.0d0
     open(unit=995,file=trim(adjustl(outdir))//'/radiation_stiff_fallback.dat', &
          status='unknown',position='append')
     write(995,'(I10,1X,I6,1X,4ES16.7)') nt,k,time,dtime,rad_resid_signed_rel,rad_resid_l1_rel
     close(995)
     goto 200
  endif

  diag_hydro_rad_iters = itmax_rad
  diag_scratch_reason = 1
  diag_scratch_status = 0
  if (last_delta_max.gt.epstol_rad) diag_scratch_status = diag_scratch_status + 1
  if (.not.rad_signed_converged) diag_scratch_status = diag_scratch_status + 2
  if (.not.rad_l1_converged) diag_scratch_status = diag_scratch_status + 4
  diag_scratch_location = location_max
  open(unit=997,file=trim(adjustl(outdir))//'/hydro_rad_failure.dat', &
       status='unknown',position='append')
  write(997,'(I10,1X,7ES16.7,I8)') nt,time,dtime,last_delta_max, &
       rad_resid_signed_rel,rad_resid_l1_rel,theta,rad_resid_signed,location_max
  close(997)
  scratch_step = .true.

  101 continue


  eps(1:imax-1) = eps_temp(1:imax-1)
  p(1:imax-1)   = p_temp(1:imax-1)
  temp(1:imax-1)  = temp_temp(1:imax-1)
  lum=lum_temp
  lambda=lambda_temp


  temp(imax) = 0.0d0
  eps(imax) = 0.0d0

  p(imax) = 0.0d0


end subroutine hydro_rad
