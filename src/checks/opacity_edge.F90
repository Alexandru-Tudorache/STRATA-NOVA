program opacity_edge_check ! check edges of opacity tables for consistency and fidelity
 use blmod, only: logT, logR_op, logR_array, logT_array, opacity_floor, opacity_tables, &
      op_rows, op_cols, tpoints, rpoints
 use parameters, only: imax
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 real*8 :: density(4),temperature(4),opacity_value(4),table_value(4),derivative(4)
 real*8 :: above,below,saved,expected_logr(3)
 integer :: i,j,l
 imax=4
 tpoints=8
 rpoints=4
 allocate(logT(4),logR_op(4),opacity_floor(4),opacity_tables(4,8,4), &
      logT_array(8),logR_array(4),op_rows(8,2),op_cols(4,2))
 logT_array=[3d0,3.2d0,3.4d0,3.6d0,3.8d0,4d0,4.2d0,4.4d0]
 logR_array=[-8d0,-6d0,-4d0,-2d0]
 op_rows(:,1)=1; op_rows(:,2)=4
 op_cols(:,1)=1; op_cols(:,2)=8

 do l=1,4
  do j=1,4
   do i=1,8
    opacity_tables(l,i,j)=0.4d0*logT_array(i)+0.1d0*logR_array(j)+dble(l-1)
   enddo
  enddo
 enddo

 opacity_floor=1d-8
 temperature=[1d4,1d4,1d4,0d0]
 expected_logr=[-7.5d0,-8d0-1d-7,-12d0]
 density(1:3)=10d0**expected_logr*1d-6
 density(4)=1d-30

 ! checks start here
 call opacity(density,temperature,opacity_value,table_value,derivative)
 call require(all(ieee_is_finite(opacity_value)),'finite edge values')
 call require(maxval(abs(logR_op(1:3)-expected_logr)).lt.1d-12,'physical log r retained')
 call require(abs(log10(opacity_value(2))-1.8d0).lt.1d-12,'local composition retained below edge')
 call require(abs(log10(opacity_value(3))-2.8d0).lt.1d-12,'local composition retained far below edge')
 saved=opacity_value(2)
 opacity_tables(1,:,:)=opacity_tables(1,:,:)+1d0
 call opacity(density,temperature,opacity_value,table_value,derivative)
 call require(opacity_value(2).eq.saved,'low r opacity independent of inward composition')
 density(2)=10d0**(-8d0+1d-7)*1d-6
 call opacity(density,temperature,opacity_value,table_value,derivative)
 above=opacity_value(2)
 density(2)=10d0**(-8d0-1d-7)*1d-6
 call opacity(density,temperature,opacity_value,table_value,derivative)
 below=opacity_value(2)
 call require(abs(above/below-1d0).lt.3d-8,'continuous low r boundary')
 temperature(2)=1d6
 call opacity(density,temperature,opacity_value,table_value,derivative)
 call require(opacity_value(2).eq.opacity_value(1),'other missing coverage fallback retained')
 print '(a,es15.6)', 'PASS: finite, local composition, physical log r, unchanged other fallback; edge jump = ', &
       above/below-1d0

contains
 subroutine require(condition,label)
 logical,intent(in) :: condition
 character(*),intent(in) :: label
 if (.not.condition) then ! stop if anything goes wrong
  print *, 'FAIL: '//label
  error stop 1
 endif
 end subroutine
end program
