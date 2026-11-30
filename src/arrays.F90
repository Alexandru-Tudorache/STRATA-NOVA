subroutine matrix_arrays(temp_x, kappa_x, eps_x, lum_x, lum_old_x, &
     mechanical_work, t1_array_x, t2_array_x, t3_array_x, t4_array_x)

  use blmod, only: delta_mass, delta_cmass, dtime, theta, eps_p, dedt, r, &
       bomb_heating, Ni_heating
  use parameters, only: imax
  implicit none
  real*8, intent(in) :: temp_x(imax), kappa_x(imax)
  real*8, intent(in) :: eps_x(imax), lum_x(imax), lum_old_x(imax), mechanical_work(imax)
  real*8, intent(out) :: t1_array_x(imax-1), t2_array_x(imax-1), t3_array_x(imax-1), t4_array_x(imax-1)
  real*8 :: face_left(imax), face_right(imax), weight
  integer :: i

  ! solve the tridiagonal temperature correction
  
  face_left(1)=0.0d0
  face_right(1)=0.0d0
  do i=2,imax
     call face_luminosity_derivatives(temp_x(i-1),temp_x(i),kappa_x(i-1),kappa_x(i), &
          r(i),delta_cmass(i-1),face_left(i),face_right(i))
  enddo
  do i=1,imax-1
     weight=theta*dtime/delta_mass(i)
     t3_array_x(i)=0.0d0
     if (i.gt.1) t3_array_x(i)=-weight*face_left(i)
     t2_array_x(i)=dedt(i)+weight*(face_left(i+1)-face_right(i))
     t1_array_x(i)=0.0d0
     if (i.lt.imax-1) t1_array_x(i)=weight*face_right(i+1)

     ! residual of the discrete energy equation
     t4_array_x(i)=eps_p(i)+mechanical_work(i)-eps_x(i) &
          -dtime/delta_mass(i)*((1.0d0-theta)*(lum_old_x(i+1)-lum_old_x(i)) &
          +theta*(lum_x(i+1)-lum_x(i))) &
          +dtime*(bomb_heating(i)+Ni_heating(i))
  enddo

end subroutine matrix_arrays

! differentiate the limited flux with cell opacities held fixed
subroutine face_luminosity_derivatives(tl,tr,kl,kr,rf,dm,dl,dr)
  use physical_constants, only: pi, a_rad, clite
  implicit none
  real*8, intent(in) :: tl,tr,kl,kr,rf,dm
  real*8, intent(out) :: dl,dr
  real*8 :: el,er,dt4,total,q,rr,denom,aa,rprime,contrast,prefactor

  el=tl**4
  er=tr**4
  total=el+er
  dt4=(tr-tl)*(tr+tl)*(tr**2+tl**2)
  q=(el/kl+er/kr)/total
  rr=8.0d0*pi*rf**2*abs(dt4)*q/(dm*total)
  denom=6.0d0+3.0d0*rr+rr**2
  aa=3.0d0*(rr**2+12.0d0*rr+12.0d0)/denom**2
  rprime=-3.0d0*rr**2*(rr+4.0d0)/denom**2
  contrast=dt4/total
  prefactor=64.0d0*pi**2*rf**4*a_rad*clite/(3.0d0*dm)
  dl=prefactor*tl**3*(q*(aa+rprime*contrast)-aa*contrast*(1.0d0/kl-q))
  dr=-prefactor*tr**3*(q*(aa-rprime*contrast)+aa*contrast*(1.0d0/kr-q))
end subroutine face_luminosity_derivatives
