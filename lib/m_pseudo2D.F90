module m_pseudo2D
   use, intrinsic :: iso_c_binding, only: c_ptr,c_null_ptr,c_associated
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use mod_fftw3, only: FFTW_ESTIMATE,fft_plan_c2r_2d,fft_execute_c2r,fft_destroy_plan
   implicit none
   private
   public :: pseudo2D,pseudo2D_finalize,pseudo2D_prepare,pseudo2D_prepare_fast,pseudo2D_prepare_phases

   real, parameter :: pi=acos(-1.0), pi2=2.0*pi
   type :: fft_workspace
      type(c_ptr) :: plan=c_null_ptr
      integer :: cached_n1=0,cached_n2=0
      real, allocatable :: ampl(:,:),phi(:,:),y(:,:),phases(:,:,:)
      complex, allocatable :: x(:,:)
   end type
   type(fft_workspace), save :: work(0:3)
contains
   subroutine release_workspace(w)
      type(fft_workspace), intent(inout) :: w
      if (c_associated(w%plan)) call fft_destroy_plan(w%plan)
      w%plan=c_null_ptr
      if (allocated(w%x)) deallocate(w%x,w%y,w%phi,w%ampl)
      if (allocated(w%phases)) deallocate(w%phases)
      w%cached_n1=0
      w%cached_n2=0
   end subroutine

   ! FFTW planning/destruction must occur outside parallel regions.
   subroutine pseudo2D_finalize()
      integer slot
      do slot=0,3
         call release_workspace(work(slot))
      enddo
   end subroutine

   ! nx,ny are the FFT dimensions (including any padding), rounded up to even.
   subroutine pseudo2D_prepare(nx,ny,slot)
      integer, intent(in) :: nx,ny,slot
      integer n1,n2
      if (slot < 0 .or. slot > 3) error stop 'pseudo2D: invalid workspace slot'
      if (min(nx,ny)<1) error stop 'pseudo2D: invalid FFT dimensions'
      n1=nx+mod(nx,2)
      n2=ny+mod(ny,2)
      associate(w=>work(slot))
         if (.not.c_associated(w%plan) .or. n1/=w%cached_n1 .or. n2/=w%cached_n2) then
            call release_workspace(w)
            allocate(w%x(0:n1/2,0:n2-1),w%y(0:n1-1,0:n2-1))
            allocate(w%phi(0:n1/2,-n2/2:n2/2),w%ampl(0:n1/2,0:n2-1))
            w%plan=fft_plan_c2r_2d(n2,n1,w%x,w%y,FFTW_ESTIMATE)
            if (.not.c_associated(w%plan)) error stop 'pseudo2D: FFTW plan failed'
            w%cached_n1=n1
            w%cached_n2=n2
         endif
      end associate
   end subroutine

   subroutine pseudo2D_prepare_fast(nx,ny,slot)
      integer, intent(in) :: nx,ny,slot
      call pseudo2D_prepare(nx,ny,slot)
      if (allocated(work(slot)%phases)) deallocate(work(slot)%phases)
   end subroutine

   ! Generate one complete phase block on the calling thread, in RNG order.
   ! Optional, for reproducible component sampling using distinct workspaces.
   subroutine pseudo2D_prepare_phases(nx,ny,lde,slot)
      integer, intent(in) :: nx,ny,lde,slot
      integer j,n1,n2
      if (slot<1 .or. slot>3 .or. lde<1) error stop 'pseudo2D: invalid phase block'
      call pseudo2D_prepare(nx,ny,slot)
      associate(w=>work(slot))
         n1=w%cached_n1
         n2=w%cached_n2
         if (allocated(w%phases)) then
            if (size(w%phases,3)/=lde) deallocate(w%phases)
         endif
         if (.not.allocated(w%phases)) allocate(w%phases(0:n1/2,-n2/2:n2/2,lde))
         do j=1,lde
            call random_number(w%phases(:,:,j))
         enddo
      end associate
   end subroutine

   ! Evaluate the rotated Gaussian log-amplitude. Squaring the spectrum
   ! gives the Fourier transform of the covariance exp(-s1**2/rx**2-s2**2/ry**2).
   pure real function log_amplitude(kx,ky,rx,ry,ct,st) result(a)
      real, intent(in) :: kx,ky,rx,ry,ct,st
      a=-0.125*((rx*(kx*ct+ky*st))**2+(ry*(-kx*st+ky*ct))**2)
   end function

   ! Build the half-spectrum once, using the actual rotated discrete grid.
   ! Its weighted squared norm is 1 (FFTW's inverse is unnormalized).
   subroutine spectrum(ampl,n1,n2,rx,ry,dx,dy,theta,lm)
      integer, intent(in) :: n1,n2
      real, intent(out) :: ampl(0:n1/2,0:n2-1)
      real, intent(in) :: rx,ry,dx,dy,theta
      logical, intent(in) :: lm
      integer l,p,q
      real kx,ky,dkx,dky,ct,st,amax,total,a,b
      dkx=pi2/real(n1)/dx
      dky=pi2/real(n2)/dy
      ct=cos(modulo(theta,360.0)*pi/180.0)
      st=sin(modulo(theta,360.0)*pi/180.0)

      do p=0,n2-1
         q=p
         if (p>=n2/2) q=p-n2
         ky=dky*real(q)
         do l=0,n1/2
            kx=dkx*real(l)
            ampl(l,p)=log_amplitude(kx,ky,rx,ry,ct,st)
            ! The two signs of the y Nyquist frequency alias to one bin.
            if (p==n2/2) then
               a=ampl(l,p)
               b=log_amplitude(kx,-ky,rx,ry,ct,st)
               ampl(l,p)=max(a,b)+0.5*log(0.5*(1.0+exp(-2.0*abs(a-b))))
            endif
         enddo
      enddo

      if (.not.all(ieee_is_finite(ampl))) error stop 'pseudo2D: invalid spectrum'
      if (.not.lm) ampl(0,0)=-huge(1.0)
      amax=maxval(ampl)
      ! Rescaling avoids subtracting the DC power and losing tiny nonzero modes.
      if (.not.lm) ampl(0,0)=amax
      ampl=exp(ampl-amax)
      if (.not.lm) ampl(0,0)=0.0

      ! At x Nyquist the two signs of ky must be conjugates. Average their
      ! powers (not amplitudes) to respect the rotated, aliased spectrum.
      do p=1,n2/2-1
         a=sqrt(0.5*(ampl(n1/2,p)**2+ampl(n1/2,n2-p)**2))
         ampl(n1/2,p)=a
         ampl(n1/2,n2-p)=a
      enddo

      total=sum(ampl(0,:)**2)+sum(ampl(n1/2,:)**2)
      total=total+2.0*sum(ampl(1:n1/2-1,:)**2)
      if (.not.ieee_is_finite(total) .or. total<=tiny(1.0)) error stop 'pseudo2D: zero spectral power'
      ampl=ampl/sqrt(total)
   end subroutine

   ! Evensen (1994, 2009); analytic Gaussian spectrum.
   ! nx,ny define the returned crop; n1,n2 define the periodic FFT grid.
   ! For nonperiodic fields pad enough to suppress wrap-around correlations.
   ! lmean=.false. excludes the DC mode (zero mean on the full FFT grid).
   recursive subroutine pseudo2D(Amat,nx,ny,lde,rx,ry,dx,dy,n1,n2,theta,verbose,lmean,workspace)
      integer, intent(in) :: nx,ny,lde
      real, intent(out) :: Amat(nx,ny,lde)
      real, intent(in) :: rx,ry,dx,dy,theta
      integer, intent(inout) :: n1,n2
      logical, intent(in) :: verbose
      logical, optional, intent(in) :: lmean
      integer, optional, intent(in) :: workspace
      integer slot,j,l,p,q
      real angle
      logical lm,precomputed

      if (min(nx,ny,lde)<1 .or. n1<nx .or. n2<ny) error stop 'pseudo2D: invalid dimensions'
      if (.not.all(ieee_is_finite([rx,ry,dx,dy,theta]))) error stop 'pseudo2D: nonfinite input'
      if (min(rx,ry,dx,dy)<=0.0) error stop 'pseudo2D: nonpositive length or spacing'
      n1=n1+mod(n1,2)
      n2=n2+mod(n2,2)
      lm=.true.
      if (present(lmean)) lm=lmean
      slot=0
      if (present(workspace)) slot=workspace
      if (slot<0 .or. slot>3) error stop 'pseudo2D: invalid workspace slot'
      if (slot==0) then
         call pseudo2D_prepare(n1,n2,slot)
      else
         if (.not.c_associated(work(slot)%plan) .or. work(slot)%cached_n1/=n1 .or. &
             work(slot)%cached_n2/=n2) error stop 'pseudo2D: prepare workspace before use'
      endif

      associate(w=>work(slot))
         precomputed=allocated(w%phases)
         if (precomputed) then
            if (size(w%phases,3)/=lde) error stop 'pseudo2D: phase block size mismatch'
         endif
         call spectrum(w%ampl,n1,n2,rx,ry,dx,dy,theta,lm)
         if (verbose) then
            print *,'pseudo2D: nx,ny,n1,n2,lde = ',nx,ny,n1,n2,lde
            print *,'pseudo2D: rx,ry,dx,dy,theta = ',rx,ry,dx,dy,theta
         endif
         do j=1,lde
            if (precomputed) then
               w%phi=w%phases(:,:,j)
            else
!$omp critical(pseudo2d_rng)
               call random_number(w%phi)
!$omp end critical(pseudo2d_rng)
            endif

            ! Interior modes have their conjugates in the omitted half-plane.
            do p=0,n2-1
               q=p
               if (p>=n2/2) q=p-n2
               do l=1,n1/2-1
                  angle=pi2*w%phi(l,q)
                  w%x(l,p)=w%ampl(l,p)*cmplx(cos(angle),sin(angle),kind=kind(w%x))
               enddo
            enddo

            ! On the two self-conjugate x columns, enforce Hermitian symmetry.
            ! Fully self-conjugate bins have random signs, not cos(random phase):
            ! this preserves their specified energy instead of halving it.
            do l=0,n1/2,n1/2
               do p=1,n2/2-1
                  angle=pi2*w%phi(l,p)
                  w%x(l,p)=w%ampl(l,p)*cmplx(cos(angle),sin(angle),kind=kind(w%x))
                  w%x(l,n2-p)=conjg(w%x(l,p))
               enddo
               w%x(l,0)=cmplx(w%ampl(l,0)*merge(1.0,-1.0,w%phi(l,0)<0.5),0.0,kind=kind(w%x))
               p=n2/2
               w%x(l,p)=cmplx(w%ampl(l,p)*merge(1.0,-1.0,w%phi(l,-p)<0.5),0.0,kind=kind(w%x))
            enddo

            call fft_execute_c2r(w%plan,w%x,w%y)
            Amat(:,:,j)=w%y(0:nx-1,0:ny-1)
         enddo
         ! Prepared blocks are one-shot; do not silently repeat old random fields.
         if (precomputed) deallocate(w%phases)
      end associate
   end subroutine pseudo2D
end module m_pseudo2D
