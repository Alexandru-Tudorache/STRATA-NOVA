program numerical_checks
  use blmod, only: delta_mass, Ni_heating, lum, energy_audit_prev_rad_power, theta, &
       cumulative_ni_deposited_energy, cumulative_boundary_radiated_energy, &
       radiation_work_boundary_power, cumulative_boundary_work_energy, &
       eps_p, dedt, r, delta_cmass, bomb_heating, comp, comp_details, ncomps, &
       zav, ion_fractions
  use parameters, only: imax, radiation, Ni_switch
  use physical_constants, only: mproton, pi, a_rad, clite
  implicit none
  integer :: status,j,direction,exponent
  real*8 :: ne
  real*8 :: tx(4),ex(4),lx(4),old_lx(4),work(4),ones(4)
  real*8 :: a(3),b(3),c(3),rhs(3),expected(3)
  real*8 :: tl,tr,kl,kr,rf,dm,q,dl,dr,fdl,fdr,h

  imax=4
  allocate(delta_mass(4),Ni_heating(4),lum(4),eps_p(4),dedt(4),r(4),delta_cmass(4),bomb_heating(4))
  delta_mass=[2d0,3d0,4d0,100d0]
  Ni_heating=[5d0,7d0,11d0,999d0]
  radiation=.true.
  Ni_switch=1
  theta=0.5d0
  energy_audit_prev_rad_power=10d0
  lum=[0d0,0d0,0d0,30d0]
  radiation_work_boundary_power=2d0
  call clear_budget
  call conservation_update_sources(2d0)
  call close_to(cumulative_ni_deposited_energy,150d0)
  call close_to(cumulative_boundary_radiated_energy,40d0)
  call close_to(cumulative_boundary_work_energy,4d0)
  call clear_budget
  theta=1d0
  call conservation_update_sources(2d0)
  call close_to(cumulative_boundary_radiated_energy,60d0)
  call clear_budget
  radiation=.false.
  call conservation_update_sources(2d0)
  call close_to(cumulative_boundary_radiated_energy,0d0)
  call close_to(cumulative_boundary_work_energy,0d0)

  ! the old flux must not come from a mutable trial array
  theta=0.5d0
  tx=10d0; ex=2d0; eps_p=3d0; dedt=1d0; work=0d0; ones=1d0
  delta_cmass=1d0; r=[1d0,2d0,3d0,4d0]; bomb_heating=0d0
  lx=[0d0,2d0,5d0,9d0]; old_lx=[0d0,1d0,3d0,6d0]
  lum=[100d0,200d0,400d0,800d0]
  block
    use blmod, only: dtime
    dtime=2d0
    expected=eps_p(1:3)-ex(1:3)+dtime*Ni_heating(1:3) &
         -dtime/delta_mass(1:3)*(0.5d0*(old_lx(2:4)-old_lx(1:3))+0.5d0*(lx(2:4)-lx(1:3)))
  end block
  call matrix_arrays(tx,ones,ex,lx,old_lx,work,a,b,c,rhs)
  do j=1,3
     call close_to(rhs(j),expected(j))
  enddo

  ! unselected elements must populate their actual fully ionised state
  ncomps=2
  allocate(comp(4,2),comp_details(2,2),zav(2,4),ion_fractions(2,30,4))
  comp=0.5d0; comp_details(:,1)=[1d0,12d0]; comp_details(:,2)=[1d0,6d0]
  zav=1d0; ion_fractions=0d0
  call simple_saha(0,1,1d4,1d-10,ne,status)
  if (status.ne.0) error stop 'saha rejected valid state'
  call close_to(ne,0.75d0*1d-10/mproton)
  call close_to(ion_fractions(2,7,1),1d0)
  call close_to(sum(ion_fractions(2,:,1)),1d0)
  call simple_saha(0,1,0d0,1d-10,ne,status)
  if (status.eq.0) error stop 'saha accepted zero temperature'

  ! check both flux derivatives independently in diffusion and streaming limits
  kl=0.2d0; kr=2d0; rf=1d14
  do direction=1,2
     tl=5000d0; tr=10000d0
     if (direction.eq.2) then
        tl=10000d0; tr=5000d0
     endif
     q=(tl**4/kl+tr**4/kr)/(tl**4+tr**4)
     do exponent=-6,6,6
        dm=8d0*pi*rf**2*abs(tr**4-tl**4)*q/(10d0**exponent*(tr**4+tl**4))
        call face_luminosity_derivatives(tl,tr,kl,kr,rf,dm,dl,dr)
        h=tl*1d-5
        fdl=(face_flux(tl+h,tr)-face_flux(tl-h,tr))/(2d0*h)
        h=tr*1d-5
        fdr=(face_flux(tl,tr+h)-face_flux(tl,tr-h))/(2d0*h)
        if (max(abs(fdl-dl),abs(fdr-dr)).gt.1d-6*max(abs(dl),abs(dr),1d0)) &
             error stop 'incorrect limited-flux derivatives'
     enddo
  enddo
  print '(A)', 'numerical accounting, frozen flux, ion populations and flux derivatives: passed'
  
contains
  real*8 function face_flux(left,right) result(value)
    real*8, intent(in) :: left,right
    real*8 :: inverse_opacity,gradient,total,ratio,limiter
    gradient=right**4-left**4
    total=left**4+right**4
    inverse_opacity=(left**4/kl+right**4/kr)/total
    ratio=8d0*pi*rf**2*abs(gradient)*inverse_opacity/(dm*total)
    limiter=(6d0+3d0*ratio)/(6d0+3d0*ratio+ratio**2)
    value=-(4d0*pi*rf**2)**2*a_rad*clite*inverse_opacity*limiter*gradient/(3d0*dm)
  end function

  subroutine clear_budget
    cumulative_ni_deposited_energy=0d0
    cumulative_boundary_radiated_energy=0d0
    cumulative_boundary_work_energy=0d0
  end subroutine

  subroutine close_to(actual,wanted)
    real*8, intent(in) :: actual,wanted
    if (.not.abs(actual-wanted).le.1d-12*max(abs(wanted),1d0)) then
       print *, 'actual, expected:',actual,wanted
       error stop 'numerical regression'
    endif
  end subroutine
end program numerical_checks
