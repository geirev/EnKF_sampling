module m_pseudo1D
   use, intrinsic :: iso_c_binding, only: c_ptr,c_null_ptr,c_associated
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mod_fftw3, only: FFTW_ESTIMATE,fft_plan_c2r_1d,fft_execute_c2r,fft_destroy_plan
   implicit none
   private
   public :: pseudo1D,pseudo1D_finalize

   real, parameter :: pi=acos(-1.0)
   type(c_ptr), save :: plan=c_null_ptr
   integer, save :: cached_n1=0
   real, allocatable, save :: ampl(:),phi(:),y(:)
   complex, allocatable, save :: x(:)
contains
   subroutine pseudo1D_finalize()
      if (c_associated(plan)) call fft_destroy_plan(plan)
      plan=c_null_ptr
      if (allocated(x)) deallocate(x,y,ampl,phi)
      cached_n1=0
   end subroutine

   ! n1 is the periodic FFT dimension, nx is the size of the returned crop.
   ! Odd and even FFT dimensions are both supported.
   ! lmean=.false. excludes the DC mode (zero mean on the full FFT grid).
   ! The cached workspace is serial, like the default pseudo2D workspace.
   subroutine pseudo1D(A,nx,nrfields,rx,dx,n1,lmean)
      integer, intent(in) :: nx,nrfields,n1
      real, intent(out) :: A(nx,nrfields)
      real, intent(in) :: rx,dx
      logical, optional, intent(in) :: lmean
      integer l,i,last
      real amax,total,angle
      logical lm

      if (min(nx,nrfields)<1 .or. n1<nx) error stop 'pseudo1D: invalid dimensions'
      if (.not.all(ieee_is_finite([rx,dx]))) error stop 'pseudo1D: nonfinite input'
      if (min(rx,dx)<=0.0) error stop 'pseudo1D: nonpositive length or spacing'
      lm=.true.
      if (present(lmean)) lm=lmean
      if (.not.lm .and. n1==1) error stop 'pseudo1D: no nonzero frequency'
      if (n1/=cached_n1 .or. .not.c_associated(plan)) then
         call pseudo1D_finalize()
         allocate(x(0:n1/2),y(n1),ampl(0:n1/2),phi(0:n1/2))
         plan=fft_plan_c2r_1d(n1,x,y,FFTW_ESTIMATE)
         if (.not.c_associated(plan)) error stop 'pseudo1D: FFTW plan failed'
         cached_n1=n1
      endif

      do l=0,n1/2
         ampl(l)=-0.5*(pi*(rx/dx)*(real(l)/real(n1)))**2
      enddo
      if (.not.all(ieee_is_finite(ampl))) error stop 'pseudo1D: invalid spectrum'
      if (.not.lm) ampl(0)=-huge(1.0)
      amax=maxval(ampl)
      if (.not.lm) ampl(0)=amax
      ampl=exp(ampl-amax)
      if (.not.lm) ampl(0)=0.0
      last=(n1-1)/2
      total=ampl(0)**2+2.0*sum(ampl(1:last)**2)
      if (mod(n1,2)==0) total=total+ampl(n1/2)**2
      if (.not.ieee_is_finite(total) .or. total<=tiny(1.0)) error stop 'pseudo1D: zero spectral power'
      ampl=ampl/sqrt(total)

      do i=1,nrfields
         call random_number(phi)
         do l=1,last
            angle=2.0*pi*phi(l)
            x(l)=ampl(l)*cmplx(cos(angle),sin(angle),kind=kind(x))
         enddo
         x(0)=cmplx(ampl(0)*merge(1.0,-1.0,phi(0)<0.5),0.0,kind=kind(x))
         if (mod(n1,2)==0) then
            l=n1/2
            x(l)=cmplx(ampl(l)*merge(1.0,-1.0,phi(l)<0.5),0.0,kind=kind(x))
         endif
         call fft_execute_c2r(plan,x,y)
         A(:,i)=y(1:nx)
      enddo
   end subroutine pseudo1D
end module m_pseudo1D
