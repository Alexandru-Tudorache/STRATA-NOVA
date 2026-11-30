subroutine get_inner_outer_mass_from_profile(prof_name,inner_mass,outer_mass)

  implicit none

  character(*)         :: prof_name

  real*8               :: inner_mass
  real*8               :: outer_mass

  integer              :: profile_zones
  integer              :: i,ibuffer
  real*8, allocatable  :: pmass(:)


  open(666,file=trim(prof_name),status='unknown',&
       form='formatted',action='read')

  read(666,*) profile_zones
  allocate(pmass(profile_zones))

  do i=1,profile_zones
     read(666,*) ibuffer,pmass(i)
  enddo
  close(666)

  outer_mass = pmass(profile_zones)
  inner_mass = pmass(1)

  deallocate(pmass)

end subroutine get_inner_outer_mass_from_profile


subroutine get_inner_outer_radius_from_profile(prof_name,inner_mass, &
        inner_radius,outer_radius)

  implicit none

  character(*)         :: prof_name
  real*8               :: inner_mass

  real*8               :: inner_radius
  real*8               :: outer_radius

  integer              :: profile_zones
  integer              :: i,ibuffer
  real*8, allocatable  :: pradius(:)
  real*8, allocatable  :: pmass(:)


  open(666,file=trim(prof_name),status='unknown',&
       form='formatted',action='read')

  read(666,*) profile_zones
  allocate(pradius(profile_zones))
  allocate(pmass(profile_zones))

  do i=1,profile_zones
     read(666,*) ibuffer, pmass(i), pradius(i)
  enddo
  close(666)

  call map_map(inner_radius,inner_mass,pradius,pmass,profile_zones)

  outer_radius = pradius(profile_zones)

  deallocate(pradius)
  deallocate(pmass)

end subroutine get_inner_outer_radius_from_profile


subroutine get_ncomps_from_profile(prof_name,xncomps)

  implicit none

  character(*)         :: prof_name

  integer              :: xncomps

  integer              :: profile_zones


  open(666,file=trim(prof_name),status='unknown',&
       form='formatted',action='read')
  read(666,*) profile_zones,xncomps
  close(666)

end subroutine get_ncomps_from_profile


subroutine read_profile(prof_name)

  use blmod, only: mass, cmass, vel, rho, temp, ncomps, ye, abar, comp_details,&
                    eps, p, cs2, dedt, dpdt, entropy, zav, p_rad
  use parameters
  use physical_constants
  use eosmodule, only: init_ionpot
  use csm_switch, only: csm_generated_active
  implicit none

  character(*) :: prof_name
  integer :: profile_zones
  integer :: i,l
  integer :: ibuffer
  integer :: keytemp, keyerr
  logical :: preserve_csm_geometry

  real*8,allocatable :: pmass(:), pradius(:), ptemp(:), prho(:), pvel(:)


  open(666,file=trim(prof_name),status='unknown',form='formatted',action='read')

  read(666,*) profile_zones
  write(*,'(A,I0)') ' Profile zones: ',profile_zones

  allocate(pmass(profile_zones))
  allocate(pradius(profile_zones))
  allocate(ptemp(profile_zones))
  allocate(prho(profile_zones))
  allocate(pvel(profile_zones))

  do i=1,profile_zones
     read(666,*) ibuffer, pmass(i), pradius(i), ptemp(i), prho(i), pvel(i)
  enddo

  close(666)
  preserve_csm_geometry = csm_generated_active

  if (preserve_csm_geometry) then
     call read_attached_profile(profile_zones,pmass,pradius,ptemp,pvel)
  else
     do i=1,imax
        call map_map(vel(i),mass(i),pvel,pmass,profile_zones)
     enddo
     do i=1,imax-1
        call map_map(temp(i),cmass(i),ptemp,pmass,profile_zones)
        call map_map(rho(i),cmass(i),prho,pmass,profile_zones)
     enddo
  endif

  rho(imax) = 0.0d0
  temp(imax) = 0.0d0


  deallocate(pmass)
  deallocate(pradius)
  deallocate(ptemp)
  deallocate(prho)
  deallocate(pvel)

  if(ncomps.gt.0) then
     call read_profile_compositions(composition_profile_name)
  endif

  if(eoskey.eq.2) then
     call init_ionpot
  endif


  !initialize zav (for the Saha solver, Paczynski EOS), assuming full ionization
  do l=1, ncomps
    do i=1, imax
        zav(l,i) = comp_details(l,2)
    end do
  end do

  keytemp = 1
  call eos(rho(1:imax-1),temp(1:imax-1),ye(1:imax-1), &
         abar(1:imax-1),p(1:imax-1),eps(1:imax-1), &
         cs2(1:imax-1), dpdt(1:imax-1), dedt(1:imax-1), &
         entropy(1:imax-1),p_rad(1:imax-1),keyerr,keytemp,eoskey)
  if (keyerr.ne.0) error stop 'Initial profile EOS failed'

  eps(imax) = 0.0d0
  p(imax) = 0.0d0

end subroutine read_profile


subroutine map_linterp(x1,x2,y1,y2,x,y)

  implicit none

  real*8 :: slope,x1,x2,y1,y2,x,y

    if (x2.lt.x1) then
       error stop "Error in linterp!"
    endif

    if (x2.ne.x1) then
        slope = (y2 - y1) / (x2 - x1)
    else
        slope = 0
    endif

    y = slope*(x-x1) + y1

end subroutine  map_linterp

subroutine map_find_index(zones,array,goal,upper_index,lower_index)

  implicit none

  integer :: zones
  real*8 :: array(*)
  real*8 :: goal
  integer :: middle_index,upper_index,lower_index

    if(goal.lt.array(1) .or. goal.gt.array(zones)) then
        write(*,*) 'value passed to map_find_index is out of the array'
        stop 1
    end if

    lower_index = 1
    upper_index = zones

    do while ( (upper_index - lower_index) .gt. 1 )
       middle_index = (lower_index + upper_index) * 0.5d0
       if ( goal .le. array(middle_index) ) then
            upper_index = middle_index
       else
            lower_index = middle_index
       end if
    enddo

end subroutine map_find_index


  ! locate a coordinate bracket before mapping the tabulated quantity
subroutine map_map(point_value,point_radius,parray,pradius,zones)

  implicit none

  real*8 :: point_value, point_radius
  real*8 :: pradius(*), parray(*)
  integer :: zones
  integer :: upper_index, lower_index

    if (point_radius .ge. pradius(1) .and. &
       point_radius .le. pradius(zones) )  then

     call map_find_index(zones,pradius,point_radius, &
          upper_index,lower_index)

     call map_linterp( pradius(lower_index),pradius(upper_index), &
          parray(lower_index), parray(upper_index),  &
          point_radius, point_value )

    else if (point_radius .lt. pradius(1)) then
     call map_linterp(pradius(1),pradius(2), &
          parray(1),parray(2),point_radius,point_value)

    else if (point_radius .gt. pradius(zones)) then
     call map_linterp(pradius(zones-1),pradius(zones), &
          parray(zones-1),parray(zones),point_radius,point_value)
    endif


end subroutine map_map

! append the constructed csm without redistributing evolved ejecta
subroutine read_attached_profile(n,pmass,pradius,ptemp,pvel)
  use blmod, only: mass, r, cr, rho, temp, vel, delta_mass, cmass
  use parameters, only: imax, csm_extension_zones, restart_state_file
  use physical_constants, only: pi
  use legacy_grid_pattern, only: build_legacy_mass_grid
  implicit none
  integer, intent(in) :: n
  real*8, intent(in) :: pmass(n),pradius(n),ptemp(n),pvel(n)
  integer :: i,ne,np
  real*8 :: mass_start
  ne=imax-csm_extension_zones
  np=n-csm_extension_zones
  if (ne.lt.2.or.np.lt.2) error stop 'Invalid ejecta grid for CSM attachment'
  if (len_trim(restart_state_file).gt.0) then
     if (n.ne.imax) error stop 'Staged attachment grid size mismatch'
     mass(1:ne)=pmass(1:np)
  else
     mass_start=mass(1)
     call build_legacy_mass_grid(mass(1:ne),ne,mass_start,pmass(np))
  endif
  mass(ne+1:imax)=pmass(np+1:n)
  call grid_differences
  do i=1,ne
     call map_map(r(i),mass(i),pradius(1:np),pmass(1:np),np)
     call map_map(vel(i),mass(i),pvel(1:np),pmass(1:np),np)
  enddo
  do i=1,ne-1
     call map_map(temp(i),cmass(i),ptemp(1:np),pmass(1:np),np)
  enddo
  r(ne+1:imax)=pradius(np+1:n)
  vel(ne+1:imax)=pvel(np+1:n)
  ! appended profile rows describe the interval ending at that row
  temp(ne:imax-1)=ptemp(np+1:n)
  do i=1,imax-1
     if (r(i+1).le.r(i)) error stop 'Non-monotone attached-CSM radius'
     rho(i)=delta_mass(i)/((4.0d0*pi/3.0d0)*(r(i+1)**3-r(i)**3))
     cr(i)=((r(i)**3+r(i+1)**3)/2.0d0)**(1.0d0/3.0d0)
  enddo
  cr(imax)=r(imax)+(r(imax)-cr(imax-1))
end subroutine read_attached_profile

  ! recover radial boundaries from fixed cell masses and densities
subroutine integrate_radius_initial

  use blmod, only: r, rho, cr, delta_mass
  use parameters
  use physical_constants
  implicit none

  integer :: i


  do i=1,imax-1
   r(i+1) = ( 3.0d0/(4.0d0*pi) * delta_mass(i)/rho(i) + r(i)**3 )**(1.0d0/3.0d0)

   if(rho(i).le.0.0d0) then
      error stop "Negative density. Profile extends not to large enough radii."
   endif
  enddo


  do i=1,imax-1
    cr(i) = ( ( r(i)**3 + r(i+1)**3 ) / 2.0d0 )**(1.0d0/3.0d0)
  enddo

  cr(imax) = r(imax) + (r(imax) - cr(imax-1))


end subroutine integrate_radius_initial
