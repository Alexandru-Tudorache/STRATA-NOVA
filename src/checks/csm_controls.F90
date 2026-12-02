! check csm construction without evolving the hydrodynamics
program csm_controls_check
  use csm_profile_builders
  use parameters, only: csm_surface_mix_zones
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  type(csm_profile_data) :: base, plain, refined, changed
  type(csm_composition_data) :: composition, extended
  type(csm_boundary_diagnostics) :: dp, dr, dc
  character(len=24) :: schemes(4)
  real*8 :: mix(7), surface_mix(7), target, duration, first_rate, last_rate, ratio
  integer :: i, j, n

  ! uniform, r^-3, steady r^-2, and the fixed wind history
  schemes=[character(len=24) :: 'constant_density','continuous_mass', &
       'constant_mass_loss','non_constant_mass_loss']
  ! a small artificial ejecta profile for the tests
  base%n_zones=4
  allocate(base%idx(4),base%mass(4),base%radius(4),base%temp(4), &
       base%rho(4),base%vel(4),base%ye(4),base%omega(4))
  base%idx=[1,2,3,4]
  base%mass=[0.2d0,0.6d0,1.0d0,1.4d0]*msun_cgs
  base%radius=[1d13,2d14,4d14,6d14]
  base%temp=7000d0; base%rho=1d-12
  base%vel=base%radius/2d5; base%ye=0.5d0; base%omega=0d0
  ! varying c/o fractions let us check the surface mixture window
  composition%n_zones=4; composition%n_isotopes=7
  allocate(composition%mass_numbers(7),composition%charge_numbers(7), &
       composition%species(7),composition%mass(4),composition%radius(4),composition%fractions(4,7))
  composition%mass_numbers=[1d0,4d0,12d0,16d0,20d0,52d0,56d0]
  composition%charge_numbers=[1d0,2d0,6d0,8d0,10d0,26d0,28d0]
  composition%species=[character(len=16) :: 'h1','he4','c12','o16','ne20','fe52','ni56']
  composition%mass=base%mass; composition%radius=base%radius
  composition%fractions=0d0
  composition%fractions(:,3)=[0.2d0,0.3d0,0.5d0,0.8d0]
  composition%fractions(:,4)=1d0-composition%fractions(:,3)

  ! repeat the same control checks for every density prescription
  do j=1,4
     mass_scheme=schemes(j)
     csm_mass_msun=1d-3; csm_mdot_msun_per_yr=5d-4
     csm_wind_velocity_kms=100d0; csm_temperature_k=10000d0
     csm_outer_radius_cm=1.3d15; csm_extension_zones=32; csm_blend_zones=0
     call get_preset_mix(composition,'solar',mix)
     call build_single_attached(base,composition,mix,plain,dp)
     call check_profile(plain)
     ! zero refinement should keep the original logarithmic grid
     do i=1,31
        call require(abs(plain%radius(4+i)/(6d14*exp(log(1.3d15/6d14)*dble(i)/32d0))-1d0).lt.2d-15, &
             'zero retains original grid')
     enddo
     ! concentrate cells near the contact without smoothing the physical profile
     do i=1,31
        csm_blend_zones=i
        call build_single_attached(base,composition,mix,refined,dr)
        call check_profile(refined)
        call require(refined%radius(5).lt.plain%radius(5),'positive contact refinement moves grid')
        ! allow rounding differences between optimized evaluations of the same grid
        call require(all(abs(refined%radius(5+i:)-plain%radius(5+i:)).le. &
             8d0*epsilon(1d0)*plain%radius(5+i:)),'exterior grid retained')
        call require(abs(dr%csm_mass_msun/dp%csm_mass_msun-1d0).lt.1d-9,'refinement retains total mass')
        call require(dr%contact_refinement_zones.eq.i,'effective refinement recorded')
        call require(dr%density_transition_zones.eq.0.and.dr%velocity_transition_zones.eq.0, &
             'no physical transition introduced')
     enddo
     ! more csm cells should change resolution, not total mass
     csm_blend_zones=8; csm_extension_zones=64
     call build_single_attached(base,composition,mix,changed,dc)
     call check_profile(changed)
     call require(changed%n_zones.eq.68,'extension resolution changes count')
     call require(abs(dc%csm_mass_msun/dp%csm_mass_msun-1d0).lt.1d-9,'extension retains mass')
     csm_extension_zones=32
     ! double the applicable mass or mass-loss input
     csm_mass_msun=2d-3; csm_mdot_msun_per_yr=1d-3
     call build_single_attached(base,composition,mix,changed,dc)
     ratio=2d0
     ! the fixed history ignores the steady mass-loss and direct mass inputs
     if (j.eq.4) ratio=1d0
     call require(abs(dc%csm_mass_msun/dp%csm_mass_msun-ratio).lt.1d-9,'scheme mass control')
     csm_mass_msun=1d-3; csm_mdot_msun_per_yr=5d-4
     ! check the requested shell temperature and velocity
     csm_wind_velocity_kms=200d0; csm_temperature_k=12000d0
     call build_single_attached(base,composition,mix,changed,dc)
     call check_profile(changed)
     call require(all(changed%temp(5:).eq.12000d0),'temperature affects appended cells')
     ! r^-3 follows the ejecta surface velocity instead of the wind setting
     if (j.eq.2) then
        call require(all(changed%vel(5:).eq.base%vel(4)),'r3 remains comoving')
     else
        call require(all(changed%vel(5:).eq.2d7),'requested CSM velocity used')
     endif
     ! the outer boundary must follow the input radius
     csm_outer_radius_cm=2d15
     call build_single_attached(base,composition,mix,changed,dc)
     call check_profile(changed)
     call require(changed%radius(changed%n_zones).eq.2d15,'outer radius control')
     ! compare one surface zone with the mean of the outer two
     csm_surface_mix_zones=1
     call get_preset_mix(composition,'wd_surface_mean',surface_mix)
     call require(abs(surface_mix(3)-0.8d0).lt.1d-14,'one surface zone')
     csm_surface_mix_zones=2
     call get_preset_mix(composition,'wd_surface_mean',surface_mix)
     call require(abs(surface_mix(3)-0.65d0).lt.1d-14,'surface mixture window')
     call build_single_attached(base,composition,surface_mix,changed,dc)
     ! append the chosen mixture while keeping the ejecta composition
     call extend_composition(composition,changed,surface_mix,extended)
     call require(all(extended%fractions(1:4,:).eq.composition%fractions),'ejecta composition retained')
     call require(maxval(abs(extended%fractions(5,:)-surface_mix)).lt.1d-14,'CSM composition preset')
     call require(abs(changed%ye(5)-0.5d0).lt.1d-14,'composition sets electron fraction')
     print '(a,a)', 'PASS: CSM controls, integrated density law and unchanged ejecta: ',trim(schemes(j))
  enddo

contains
  subroutine check_profile(p)
    type(csm_profile_data),intent(in) :: p
    real*8 :: rin, rout, volume, expected, wind, lookback
    ! reject bad cells and any unintended changes to the input ejecta
    call require(all(ieee_is_finite(p%rho)).and.all(p%rho.gt.0d0),'finite positive densities')
    call require(all(p%radius(2:).gt.p%radius(:p%n_zones-1)),'ordered radii')
    call require(all(p%mass(2:).gt.p%mass(:p%n_zones-1)),'ordered masses')
    call require(all(p%radius(1:4).eq.base%radius).and.all(p%mass(1:4).eq.base%mass), &
         'ejecta grid unchanged')
    call require(all(p%rho(1:4).eq.base%rho).and.all(p%temp(1:4).eq.base%temp), &
         'ejecta thermodynamics unchanged')
    call require(all(p%vel(1:4).eq.base%vel),'ejecta velocity unchanged')
    call derive_target_csm_mass(base%radius(4),trim(mass_scheme),target,duration,first_rate,last_rate)
    rin=base%radius(4); wind=csm_wind_velocity_kms*1d5
    ! compare cell averages, using the volume between successive radii
    do n=5,p%n_zones
       rout=p%radius(n); volume=(4d0*pi_cgs/3d0)*(rout**3-rin**3)
       select case(trim(mass_scheme))
       case('constant_density')
          expected=csm_mass_msun*msun_cgs/((4d0*pi_cgs/3d0)*(csm_outer_radius_cm**3-base%radius(4)**3))
       case('continuous_mass')
          expected=csm_mass_msun*msun_cgs*log(rout/rin)/log(csm_outer_radius_cm/base%radius(4))/volume
       case('constant_mass_loss')
          expected=csm_mdot_msun_per_yr*msun_cgs*(rout-rin)/(wind*year_cgs*volume)
       case default
          ! map radius to wind ejection time with the same midpoint sampling
          lookback=(0.5d0*(rin+rout)-base%radius(4))/(wind*year_cgs)
          expected=wind_history_mdot(wind_history_tsn_yr-lookback)*msun_cgs*(rout-rin)/(wind*year_cgs*volume)
       end select
       call require(abs(p%rho(n)/expected-1d0).lt.2d-8,'cell-average density follows requested law')
       rin=rout
    enddo
    ! the appended mass must match the prescription
    call require(abs((p%mass(p%n_zones)-p%mass(4))/(target*msun_cgs)-1d0).lt.1d-9, &
         'integrated mass matches input')
  end subroutine

  subroutine require(condition,label)
    logical,intent(in) :: condition
    character(*),intent(in) :: label
    ! stop at the first failed check
    if (.not.condition) then
       print *, 'FAIL: '//trim(mass_scheme)//': '//label
       error stop 1
    endif
  end subroutine
end program
