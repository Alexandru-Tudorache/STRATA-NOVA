program check_implicit_viscosity
  use blmod, only: Q, cr, delta_mass, delta_cmass
  use parameters, only: imax
  use physical_constants, only: pi
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  real*8 :: old(5), trial(5), before(5), qforce(5), saved_q(5), mass_node(4)
  real*8 :: dt, momentum_before, momentum_after, kinetic_before, kinetic_after, heat, expected
  real*8 :: residual(4), force(5), midpoint(5)
  logical :: ok

  imax=5
  allocate(Q(5),cr(5),delta_mass(5),delta_cmass(4))
  cr=[1.0d0,2.0d0,3.0d0,4.0d0,5.0d0]
  delta_mass=[2.0d0,3.0d0,4.0d0,5.0d0,0.0d0]
  delta_cmass=[2.5d0,3.5d0,4.5d0,1234.0d0]
  mass_node=delta_cmass
  mass_node(4)=0.5d0*delta_mass(4)
  old=[0.0d0,4.0d0,3.0d0,2.0d0,1.0d0]

  Q=0.0d0
  trial=old
  call implicit_artificial_viscosity(old,trial,100.0d0,qforce,ok)
  call require(ok.and.all(trial.eq.old).and.all(qforce.eq.0.0d0),'zero Q identity')

  old=[0.0d0,1.0d0,2.0d0,3.0d0,4.0d0]
  trial=old
  Q=1.0d0
  Q(5)=0.0d0
  saved_q=Q
  call implicit_artificial_viscosity(old,trial,100.0d0,qforce,ok)
  call require(ok.and.all(trial.eq.old).and.all(qforce.eq.0.0d0),'old expansion inactive')
  call require(all(Q.eq.saved_q),'global Q unchanged')

  old=[0.0d0,4.0d0,3.0d0,2.0d0,1.0d0]
  trial=old
  Q=[0.0d0,2.0d0,1.0d0,3.0d0,0.0d0]
  saved_q=Q
  dt=100.0d0
  momentum_before=sum(mass_node*old(2:5))
  kinetic_before=0.5d0*sum(mass_node*old(2:5)**2)
  call implicit_artificial_viscosity(old,trial,dt,qforce,ok)
  call require(ok.and.all(qforce.ge.0.0d0),'high dt solution')
  momentum_after=sum(mass_node*trial(2:5))
  kinetic_after=0.5d0*sum(mass_node*trial(2:5)**2)
  midpoint=0.5d0*(old+trial)
  force=4.0d0*pi*cr**2*qforce
  heat=dt*sum(force(1:4)*(midpoint(1:4)-midpoint(2:5)))
  residual=mass_node*(trial(2:5)-old(2:5))-dt*(force(1:4)-force(2:5))
  call require(abs(momentum_after-momentum_before).lt.1.0d-9,'momentum conservation')
  call require(kinetic_after.lt.kinetic_before.and.heat.ge.0.0d0,'high dt damping')
  call require(abs(kinetic_after-kinetic_before+heat).lt.1.0d-9,'matched work energy conservation')
  call require(maxval(abs(residual)).lt.1.0d-9,'matched force residual')
  call require(all(Q.eq.saved_q),'global Q unchanged after damping')
  print '(a,3es15.6)', 'high dt: momentum error, energy error, force residual = ', &
       momentum_after-momentum_before,kinetic_after-kinetic_before+heat,maxval(abs(residual))

  ! The first solve makes every old-compressive face expansive. Removing all
  ! faces must restore the original pressure/gravity trial, not the first solve.
  ! Removal is one-way: a face that recompresses after later removals stays off.
  ! This bounded frozen-coefficient update is dissipative, not a full nonlinear
  ! complementarity solve, and does not create viscosity on newly shocked faces.
  trial=[0.0d0,1.0d0,2.0d0,3.0d0,4.0d0]
  before=trial
  call implicit_artificial_viscosity(old,trial,dt,qforce,ok)
  call require(ok.and.all(qforce.eq.0.0d0).and.all(trial.eq.before),'active flip restores original RHS')

  trial=old
  before=trial
  Q(2)=ieee_value(0.0d0,ieee_quiet_nan)
  call implicit_artificial_viscosity(old,trial,dt,qforce,ok)
  call require(.not.ok.and.all(trial.eq.before),'nonfinite failure preserves trial')

  ! Smallest grid checks DGTSV N=1 and the nonzero fixed inner-node RHS term.
  deallocate(Q,cr,delta_mass,delta_cmass)
  imax=2
  allocate(Q(2),cr(2),delta_mass(2),delta_cmass(1))
  cr=[2.0d0,3.0d0]
  delta_mass=[4.0d0,0.0d0]
  delta_cmass=999.0d0
  Q=[2.0d0,0.0d0]
  old(1:2)=[4.0d0,1.0d0]
  trial(1:2)=old(1:2)
  expected=(1.0d0+dt*(4.0d0*pi*4.0d0*2.0d0/3.0d0)/2.0d0*4.0d0) / &
       (1.0d0+dt*(4.0d0*pi*4.0d0*2.0d0/3.0d0)/2.0d0)
  call implicit_artificial_viscosity(old,trial,dt,qforce,ok)
  call require(ok.and.trial(1).eq.4.0d0.and.abs(trial(2)-expected).lt.1.0d-14,'fixed boundary N=1 solve')
  print '(a)', 'PASS: zero Q, expansion, high dt damping, momentum, energy, active flip, nonfinite, fixed boundary'
contains
  subroutine require(condition,label)
    logical, intent(in) :: condition
    character(*), intent(in) :: label
    if (.not.condition) then
       print '(a)', 'FAIL: '//label
       stop 1
    endif
  end subroutine require
end program check_implicit_viscosity
