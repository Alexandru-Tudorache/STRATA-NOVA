subroutine artificial_viscosity

  use blmod, only: vel, rho, Q, cr, cr_p, delta_mass, dtime, Qterm, cs2, mass
  use parameters
  use physical_constants
  use csm_switch, only: csm_generated_active, csm_generated_surface_mass_g
  implicit none

  integer :: i
  real*8, parameter :: cvisc = 2.0d0
  real*8, parameter :: cvisc_linear_constant_shell = 4.0d0
  real*8, parameter :: cvisc_linear_wind = 8.0d0
  real*8 :: dv_comp, sound

! Richtmeyer-Von Neuman artificial viscosity

  do i=1,imax-1
      if(vel(i+1).lt.vel(i)) then
          dv_comp = vel(i) - vel(i+1)
          Q(i) = cvisc*rho(i)*dv_comp**2

          ! add the linear term only in attached shells and winds
          if (csm_generated_active .and. &
               (trim(adjustl(mass_scheme)).eq.'constant_density' .or. &
                trim(adjustl(mass_scheme)).eq.'constant_mass_loss' .or. &
                trim(adjustl(mass_scheme)).eq.'non_constant_mass_loss') .and. &
               mass(i+1).gt.csm_generated_surface_mass_g) then
             sound = sqrt(max(cs2(i),0.0d0)) ! +ve sound speed only
             if (trim(adjustl(mass_scheme)).eq.'non_constant_mass_loss' .or. &
                  trim(adjustl(mass_scheme)).eq.'constant_mass_loss') then
                Q(i) = Q(i) + cvisc_linear_wind*rho(i)*sound*dv_comp
             else
                Q(i) = Q(i) + cvisc_linear_constant_shell*rho(i)*sound*dv_comp 
             endif
          endif
      else
          Q(i) = 0
      endif
  enddo

  ! outer boundary
  Q(imax) = 0.0d0

  ! the term with viscosity at the right hand side of the energy equation
  do i=1,imax-1
      Qterm(i) = - 4.0d0*pi*dtime* (0.5d0 * (cr(i) + cr_p(i)))**2 &
          * Q(i) *(vel(i+1) - vel(i))/delta_mass(i)
  enddo

  ! once again, a hard zero boundary
  Qterm(imax) = 0.0d0

end subroutine artificial_viscosity

subroutine implicit_artificial_viscosity(vold, vtrial, stepdt, qforce, ok)
  use blmod, only: Q, cr, delta_mass, delta_cmass
  use parameters, only: imax
  use physical_constants, only: pi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real*8, intent(in) :: vold(imax), stepdt
  real*8, intent(inout) :: vtrial(imax)
  real*8, intent(out) :: qforce(imax)
  logical, intent(out) :: ok
  real*8 :: eta(imax), force_k(imax), nodal_mass(imax-1), candidate(imax)
  real*8 :: dl(max(1,imax-2)), diagonal(imax-1), du(max(1,imax-2)), rhs(imax-1)
  real*8 :: compression
  integer :: i, pass, info
  logical :: removed
  external :: dgtsv

  ok=.false.
  qforce=0.0d0
  if (imax.lt.2 .or. .not.ieee_is_finite(stepdt) .or. stepdt.lt.0.0d0) return
  if (.not.all(ieee_is_finite(vold)) .or. .not.all(ieee_is_finite(vtrial))) return
  if (.not.all(ieee_is_finite(Q)) .or. any(Q.lt.0.0d0)) return
  nodal_mass=delta_cmass(1:imax-1)
  nodal_mass(imax-1)=0.5d0*delta_mass(imax-1)
  if (.not.all(ieee_is_finite(nodal_mass)) .or. any(nodal_mass.le.0.0d0)) return
  eta=0.0d0
  do i=1,imax-1
     compression=vold(i)-vold(i+1)
     if (compression.gt.0.0d0) eta(i)=Q(i)/compression
  enddo
  force_k=4.0d0*pi*cr**2*eta
  if (.not.all(ieee_is_finite(force_k)) .or. any(force_k.lt.0.0d0)) return

  if (all(force_k.eq.0.0d0)) then
     ok=.true.
     return
  endif

  ! lag the viscosity coefficient and remove expanding faces
  ! keep the original pressure kick when a face is removed
  do pass=1,imax
     dl=0.0d0
     du=0.0d0
     do i=2,imax
        diagonal(i-1)=1.0d0+stepdt*(force_k(i-1)+force_k(i))/nodal_mass(i-1)
        if (i.gt.2) dl(i-2)=-stepdt*force_k(i-1)/nodal_mass(i-1)
        if (i.lt.imax) du(i-1)=-stepdt*force_k(i)/nodal_mass(i-1)
     enddo
     rhs=vtrial(2:imax)
     rhs(1)=rhs(1)+stepdt*force_k(1)*vtrial(1)/nodal_mass(1)
     if (.not.all(ieee_is_finite(diagonal)) .or. .not.all(ieee_is_finite(rhs))) return
     call dgtsv(imax-1,1,dl,diagonal,du,rhs,imax-1,info)
     if (info.ne.0 .or. .not.all(ieee_is_finite(rhs))) return
     candidate(1)=vtrial(1)
     candidate(2:imax)=rhs
     removed=.false.
     do i=1,imax-1
        if (force_k(i).gt.0.0d0 .and. candidate(i).le.candidate(i+1)) then
           force_k(i)=0.0d0
           eta(i)=0.0d0
           removed=.true.
        endif
     enddo
     if (removed) cycle
     qforce(1:imax-1)=eta(1:imax-1)*max(candidate(1:imax-1)-candidate(2:imax),0.0d0)
     if (.not.all(ieee_is_finite(qforce))) return
     vtrial=candidate
     ok=.true.
     return
  enddo
end subroutine implicit_artificial_viscosity
