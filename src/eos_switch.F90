subroutine eos(rhox, t, y, abar, &
                px, ex, cs2x, dpdtx, dedtx, sx, pradx,&
                keyerr, keytemp, eoskeyx)

  use parameters
  use physical_constants
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  real*8 :: rhox(imax-1), t(imax-1), y(imax-1), abar(imax-1)
  real*8 :: px(imax-1), ex(imax-1), cs2x(imax-1), dpdtx(imax-1), dedtx(imax-1),&
         sx(imax-1), pradx(imax-1)
  integer :: keyerr,keytemp,eoskeyx

  integer :: k(imax-1)
  integer :: i


  keyerr=0
  do i=1,imax-1
     if (.not.all(ieee_is_finite([rhox(i),t(i)])) .or. rhox(i).le.0.0d0 .or. t(i).le.0.0d0) then
        keyerr=i
        return
     endif
  enddo

  ! select the requested eos
  if(eoskeyx.eq.1) then

    call ideal_eos(rhox,t,px,ex,cs2x,dpdtx,dedtx,imax-1)

    ! this eos branch does not return entropy
    sx = 0.0d0
    pradx = 0.0d0


!***************************** PACZYNSKI EOS *********************************
  else if(eoskeyx.eq.2) then

    do i=1, imax-1
        k(i) = i
    end do

    call paczynski_eos(rhox,t,y,abar,px,ex,cs2x,dpdtx,dedtx, &
                        pradx,k,imax-1,keyerr)

    sx = 0.0d0

 else
    error stop "eos choice not implemented, check parameter eoskey"

 endif

 if (keyerr.ne.0) return
 do i=1,imax-1
    if (.not.all(ieee_is_finite([px(i),ex(i),cs2x(i),dpdtx(i),dedtx(i),pradx(i)])) .or. &
         px(i).lt.0.0d0 .or. ex(i).lt.0.0d0 .or. cs2x(i).lt.0.0d0 .or. dedtx(i).le.0.0d0) then
       keyerr=i
       return
    endif
 enddo

end subroutine eos
