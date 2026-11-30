! same-executable handoff of the live grid and eos state
module staged_state
  use blmod, only: mass, cmass, delta_mass, delta_cmass, r, cr, rho, temp, &
       vel, eps, p, cs2, dpdt, dedt, entropy, p_rad, comp, comp_details, &
       ye, abar, metallicity, zav, ncomps, ion_fractions, free_electron_frac
  use parameters, only: imax, eoskey, csm, restart_state_file, outdir, csm_extension_zones
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: write_staged_state, restore_staged_state, attach_csm_contact
contains
  subroutine write_staged_state(path)
    character(len=*), intent(in) :: path
    integer :: u
    open(newunit=u,file=path,status='replace',access='stream',form='unformatted')
    write(u) 'STRATA_STATE_002', imax, ncomps, eoskey
    write(u) comp_details
    write(u) mass, cmass, delta_mass, delta_cmass, r, cr, rho, temp, vel, &
         eps, p, cs2, dpdt, dedt, entropy, p_rad, comp, ye, abar, metallicity, zav, &
         ion_fractions, free_electron_frac
    close(u)
  end subroutine

  subroutine restore_staged_state(restored)
    logical, intent(out) :: restored
    character(len=16) :: magic
    integer :: u, stat, nz, nc, ek
    real*8, allocatable :: species(:,:), skip(:), old_comp(:,:), skip_ions(:,:)
    real*8 :: unused
    logical :: attached
    restored=.false.
    if (len_trim(restart_state_file).eq.0) return
    attached=trim(csm).eq.'active'
    open(newunit=u,file=trim(restart_state_file),status='old',access='stream',form='unformatted',iostat=stat)
    if (stat.ne.0) error stop 'Cannot open staged state'
    read(u,iostat=stat) magic, nz, nc, ek
    if (stat.ne.0) error stop 'Cannot read staged state header'
    if (magic.ne.'STRATA_STATE_002' .or. nc.ne.ncomps .or. ek.ne.eoskey .or. nz.lt.2) &
         error stop 'Incompatible staged state'
    if ((.not.attached.and.nz.ne.imax).or.(attached.and.nz.ne.imax-csm_extension_zones)) &
         error stop 'Incompatible staged grid'
    allocate(species(size(comp_details,1),size(comp_details,2)))
    read(u,iostat=stat) species
    if (stat.ne.0) error stop 'Cannot read staged species'
    if (any(species.ne.comp_details)) error stop 'Staged species mismatch'
    if (attached) then
       allocate(skip(nz),old_comp(nz,nc),skip_ions(nc,30))
       ! the old exterior sentinel becomes a new physical csm cell
       read(u,iostat=stat) mass(1:nz),skip,skip,skip,r(1:nz),cr(1:nz-1),unused, &
            rho(1:nz-1),unused,temp(1:nz-1),unused,vel(1:nz), &
            eps(1:nz-1),unused,p(1:nz-1),unused,cs2(1:nz-1),unused, &
            dpdt(1:nz-1),unused,dedt(1:nz-1),unused,entropy(1:nz-1),unused, &
            p_rad(1:nz-1),unused,old_comp,ye(1:nz-1),unused,abar(1:nz-1),unused, &
            metallicity(1:nz-1),unused,zav(:,1:nz-1),species(:,1), &
            ion_fractions(:,:,1:nz-1),skip_ions,free_electron_frac(1:nz-1),unused
    else
       read(u,iostat=stat) mass,cmass,delta_mass,delta_cmass,r,cr,rho,temp,vel, &
            eps,p,cs2,dpdt,dedt,entropy,p_rad,comp,ye,abar,metallicity,zav, &
            ion_fractions,free_electron_frac
    endif
    if (stat.ne.0) error stop 'Incomplete staged state'
    close(u)
    if (attached) then
       comp(1:nz-1,:)=old_comp(1:nz-1,:)
       call grid_differences
       call attach_csm_contact(nz)
    endif
    restored=.true.
    write(*,'(A)') ' Preserving live staged grid and thermodynamic state.'
  end subroutine

  ! join the two half-cell masses without losing momentum or energy
  subroutine attach_csm_contact(nz)
    integer, intent(in) :: nz
    integer :: k(2),i,u,stat
    real*8 :: ml,mr,vl,vr,heat,target(2),correction(2),relative_error
    k=[nz-1,nz]
    ml=0.5d0*delta_mass(nz-1)
    mr=0.5d0*delta_mass(nz)
    vl=vel(nz)
    vr=vel(nz+1)
    heat=0.5d0*(ml*mr/(ml+mr))*(vl-vr)**2
    vel(nz)=(ml*vl+mr*vr)/(ml+mr)
    if (heat.gt.0.0d0) then
       target=eps(nz-1:nz)+heat/(2.0d0*(ml+mr))
       do i=1,128
          if (eoskey.eq.1) then
             call ideal_eos(rho(nz-1:nz),temp(nz-1:nz),p(nz-1:nz),eps(nz-1:nz), &
                  cs2(nz-1:nz),dpdt(nz-1:nz),dedt(nz-1:nz),2)
             p_rad(nz-1:nz)=0.0d0
          else
             call paczynski_eos(rho(nz-1:nz),temp(nz-1:nz),ye(nz-1:nz),abar(nz-1:nz), &
                  p(nz-1:nz),eps(nz-1:nz),cs2(nz-1:nz),dpdt(nz-1:nz),dedt(nz-1:nz),p_rad(nz-1:nz),k,2,stat)
             if (stat.ne.0) error stop 'Contact EOS failed'
          endif
          if (any(.not.ieee_is_finite(eps(nz-1:nz))).or. &
               any(.not.ieee_is_finite(dedt(nz-1:nz))).or.any(dedt(nz-1:nz).le.0.0d0)) &
               error stop 'Invalid contact EOS energy derivative'
          relative_error=maxval(abs(eps(nz-1:nz)-target)/max(abs(target),1.0d0))
          if (relative_error.le.1.0d-10) exit
          correction=(target-eps(nz-1:nz))/dedt(nz-1:nz)
          correction=max(-0.25d0*temp(nz-1:nz),min(0.25d0*temp(nz-1:nz),correction))
          temp(nz-1:nz)=temp(nz-1:nz)+correction
       enddo
       if (i.gt.128) error stop 'Contact EOS energy inversion did not converge'
       entropy(nz-1:nz)=0.0d0
    endif
    open(newunit=u,file=trim(outdir)//'/info.dat',status='unknown',position='append')
    write(u,'(A,ES24.15)') 'attachment_contact_heat_erg = ',heat
    write(u,'(A,ES24.15)') 'attachment_contact_velocity_cms = ',vel(nz)
    close(u)
  end subroutine
end module staged_state
