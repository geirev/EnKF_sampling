program main
   use, intrinsic :: iso_c_binding, only: c_ptr,c_associated
   use mod_fftw3, only: FFTW_ESTIMATE,fft_plan_r2c_1d,fft_plan_c2r_1d, &
                       fft_execute_r2c,fft_execute_c2r,fft_destroy_plan
   implicit none
   integer, parameter :: n=100
   real, parameter :: pi=acos(-1.0),rd=5.0,dx=0.5
   real :: input(0:n-1),back(0:n-1),original(0:n-1),err
   complex :: coeff(0:n/2)
   type(c_ptr) :: plan_c2r,plan_r2c
   integer i,u

   plan_r2c=fft_plan_r2c_1d(n,input,coeff,FFTW_ESTIMATE)
   plan_c2r=fft_plan_c2r_1d(n,coeff,back,FFTW_ESTIMATE)
   if (.not.c_associated(plan_r2c) .or. .not.c_associated(plan_c2r)) error stop 'FFTW plan failed'

   do i=0,n-1
      input(i)=(dx/sqrt(pi*rd**2))*exp(-(real(min(i,n-i))*dx/rd)**2)
   enddo
   original=input
   open(newunit=u,file='in.dat',status='replace')
   do i=0,n-1
      write(u,'(2es20.10)') real(i),input(i)
   enddo
   close(u)

   call fft_execute_r2c(plan_r2c,input,coeff)
   open(newunit=u,file='out.dat',status='replace')
   do i=0,n/2
      write(u,'(3es20.10)') real(2*i),real(coeff(i)),aimag(coeff(i))
   enddo
   close(u)
   open(newunit=u,file='anaFFT.dat',status='replace')
   do i=0,n/2
      write(u,'(2es20.10)') real(2*i),exp(-(pi*rd*real(i)/(real(n)*dx))**2)
   enddo
   close(u)

   call fft_execute_c2r(plan_c2r,coeff,back)
   back=back/real(n)
   err=maxval(abs(back-original))
   print '(a,es12.4)','FFTW round-trip maximum error: ',err
   if (err>100.0*epsilon(1.0)*maxval(abs(original))) error stop 'FFTW round trip failed'
   open(newunit=u,file='back.dat',status='replace')
   do i=0,n-1
      write(u,'(2es20.10)') real(i),back(i)
   enddo
   close(u)
   call fft_destroy_plan(plan_r2c)
   call fft_destroy_plan(plan_c2r)
   print *,'PASS: FFTW round trip'
end program main
