program test_sampling
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use m_pseudo1D, only: pseudo1D,pseudo1D_finalize
   use m_pseudo2D, only: pseudo2D,pseudo2D_prepare_fast,pseudo2D_prepare_phases,pseudo2D_finalize
   use m_fixsample1D, only: fixsample1D
   use m_fixsample2D, only: fixsample2D
   use m_random, only: random
   implicit none
   real, parameter :: tol=500.0*epsilon(1.0)
   integer, parameter :: nx=64,ny=48,nr=16
   real :: a(nx,ny,nr),b(nx,ny,nr),c(nx,ny,nr),d(nx,ny,nr)
   real :: padded(19,17,3),full(24,20,3),small(2,2,8),crop(1,1,1)
   real :: v(64,nr),odd(63,nr),single(1,512),w(64,nr),normal(50000)
   real :: corr_parallel,corr_perpendicular,corr1,dc
   real :: f(4,3),g(2,2,3)
   integer n1,n2,i,n1a,n2a,n1b,n2b
   character(len=32) mode

   if (command_argument_count()>0) then
      call get_command_argument(1,mode)
      select case(trim(mode))
      case('bad-n1')
         call pseudo1D(v,64,nr,6.0,1.0,63)
      case('bad-dx')
         n1=nx
         n2=ny
         call pseudo2D(a,nx,ny,nr,8.0,3.0,0.0,2.0,n1,n2,45.0,.false.)
      case('zero-variance')
         f=1.0
         call fixsample1D(f,4,3)
      case('one-member')
         call fixsample2D(g(:,:,1:1),2,2,1)
      case('empty-spectrum')
         call pseudo1D(single,1,512,1.0,1.0,1,.false.)
      case('unprepared-slot')
         n1=nx
         n2=ny
         call pseudo2D(a,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,workspace=1)
      case default
         error stop 'unknown test mode'
      end select
      stop 0
   endif

   call seed()
   call pseudo1D(v,64,nr,6.0,1.0,64,.false.)
   call check(all(ieee_is_finite(v)),'1D finite fields')
   call check(maxval(abs(sum(v,dim=1)/64.0))<tol,'1D zero DC')
   call check(maxval(abs(sum(v**2,dim=1)/64.0-1.0))<tol,'1D even-grid unit raw variance')
   corr1=sum(v(:,1)*cshift(v(:,1),4))/64.0
   ! For the resolved periodic Gaussian the DC power is sqrt(pi)*rx/L.
   dc=sqrt(acos(-1.0))*6.0/64.0
   call check(abs(corr1-(exp(-16.0/36.0)-dc)/(1.0-dc))<0.005,'1D Gaussian covariance without DC')
   call seed()
   call pseudo1D(w,64,nr,6.0,1.0,64,.false.)
   call check(maxval(abs(w-v))<tol,'1D seeded cached-plan reproducibility')
   call pseudo1D(odd,63,nr,6.0,1.0,63)
   call check(maxval(abs(sum(odd**2,dim=1)/63.0-1.0))<tol,'1D odd-grid unit raw second moment')
   call pseudo1D(single,1,512,1.0,1.0,1)
   call check(maxval(abs(single**2-1.0))<tol,'1D DC-only spectrum')
   call check(abs(sum(single)/512.0)<0.2,'1D random DC sign')
   call pseudo1D_finalize()
   call pseudo1D_finalize()
   call seed()
   call pseudo1D(w,64,nr,6.0,1.0,64,.false.)
   call check(maxval(abs(w-v))<tol,'1D rebuild after finalize')

   n1=nx
   n2=ny
   call seed()
   call pseudo2D(a,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.)
   call check(all(ieee_is_finite(a)),'2D finite fields')
   call check(maxval(abs(sum(sum(a,dim=1),dim=1)/real(nx*ny)))<tol,'2D zero DC')
   call check(maxval(abs(sum(sum(a**2,dim=1),dim=1)/real(nx*ny)-1.0))<tol,'2D rotated unit raw variance')
   ! Use the periodic full-grid autocovariance: exactly fixed by Fourier powers.
   ! Physical displacements (4,4) and (4,-4) for dx=1,dy=2.
   corr_parallel=sum(a(:,:,1)*cshift(cshift(a(:,:,1),4,dim=1),2,dim=2))/real(nx*ny)
   corr_perpendicular=sum(a(:,:,1)*cshift(cshift(a(:,:,1),4,dim=1),-2,dim=2))/real(nx*ny)
   ! Removing DC subtracts its power and slightly renormalizes covariance.
   dc=acos(-1.0)*8.0*3.0/(real(nx*ny)*2.0)
   call check(abs(corr_parallel-(exp(-32.0/64.0)-dc)/(1.0-dc))<0.005,'2D parallel covariance')
   call check(abs(corr_perpendicular-(exp(-32.0/9.0)-dc)/(1.0-dc))<0.005,'2D perpendicular covariance')
   print '(a,2f10.5)','2D covariance, parallel/perpendicular: ',corr_parallel,corr_perpendicular
   call seed()
   call pseudo2D(b,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.)
   call check(maxval(abs(a-b))<tol,'2D seeded cached-plan reproducibility')

   call seed()
   call pseudo2D_prepare_phases(n1,n2,nr,1)
   call pseudo2D(b,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.,1)
   call check(maxval(abs(a-b))<tol,'2D precomputed phase block matches serial RNG')
   call pseudo2D(c,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.,1)
   call check(maxval(abs(b-c))>0.01,'2D phase block is consumed once')
   call seed()
   call pseudo2D_prepare_fast(n1,n2,2)
   call pseudo2D(c,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.,2)
   call check(maxval(abs(a-c))<tol,'2D separate fast workspace')
   ! Compare two serial components to two independently prepared workspaces.
   ! The directives also exercise concurrent execution in an OpenMP build.
   call seed()
   call pseudo2D(b,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.)
   call pseudo2D(c,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.)
   call seed()
   call pseudo2D_prepare_phases(n1,n2,nr,1)
   call pseudo2D_prepare_phases(n1,n2,nr,2)
   n1a=n1
   n2a=n2
   n1b=n1
   n2b=n2
!$omp parallel sections default(shared) num_threads(2)
!$omp section
   call pseudo2D(a,nx,ny,nr,8.0,3.0,1.0,2.0,n1a,n2a,45.0,.false.,.false.,1)
!$omp section
   call pseudo2D(d,nx,ny,nr,8.0,3.0,1.0,2.0,n1b,n2b,45.0,.false.,.false.,2)
!$omp end parallel sections
   call check(maxval(abs(a-b))<tol .and. maxval(abs(d-c))<tol,'2D independent prepared workspaces')
   call seed()
   call pseudo2D(c,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,-45.0,.false.)
   call check(maxval(abs(a-c))>0.01,'2D reused plan with changed spectrum')
   call check(maxval(abs(sum(sum(c**2,dim=1),dim=1)/real(nx*ny)-1.0))<tol,'2D random-mean second moment')

   n1=23
   n2=19
   call seed()
   call pseudo2D(padded,19,17,3,5.0,2.0,1.0,1.0,n1,n2,25.0,.false.)
   call check(n1==24 .and. n2==20,'2D odd FFT dimensions rounded up')
   call seed()
   call pseudo2D(full,24,20,3,5.0,2.0,1.0,1.0,n1,n2,25.0,.false.)
   call check(maxval(abs(padded-full(1:19,1:17,:)))<tol,'2D padded crop')
   n1=2
   n2=2
   call pseudo2D(small,2,2,8,1.0,2.0,1.0,1.0,n1,n2,35.0,.false.)
   call check(maxval(abs(sum(sum(small**2,dim=1),dim=1)/4.0-1.0))<tol,'2D all self-conjugate modes')
   n1=1
   n2=1
   call pseudo2D(crop,1,1,1,2.0,3.0,1.0,1.0,n1,n2,0.0,.false.)
   call check(all(ieee_is_finite(crop)) .and. n1==2 .and. n2==2,'2D minimum crop')
   n1=2
   n2=2
   call pseudo2D(small,2,2,8,1000.0,1000.0,1.0,1.0,n1,n2,0.0,.false.,.false.)
   call check(maxval(abs(sum(sum(small**2,dim=1),dim=1)/4.0-1.0))<tol,'2D tiny nonzero modes')
   call pseudo2D_finalize()
   call pseudo2D_finalize()
   n1=nx
   n2=ny
   call seed()
   call pseudo2D(b,nx,ny,nr,8.0,3.0,1.0,2.0,n1,n2,45.0,.false.,.false.)
   call check(maxval(abs(a-b))<tol,'2D rebuild after finalize')

   do i=1,3
      f(:,i)=[real(i),2.0*real(i),-real(i)**2,10.0-real(i)]
   enddo
   g=reshape(f,shape(g))
   call fixsample1D(f,4,3)
   call fixsample2D(g,2,2,3)
   call check(maxval(abs(sum(f,dim=2)/3.0))<tol,'fixsample1D zero mean')
   call check(maxval(abs(sum(f**2,dim=2)/3.0-1.0))<tol,'fixsample1D unit population variance')
   call check(maxval(abs(reshape(g,shape(f))-f))<tol,'fixsample2D matches 1D state vector')
   call fixsample2D(a,nx,ny,nr)
   call check(maxval(abs(sum(a,dim=3)/real(nr)))<tol,'2D ensemble zero mean')
   call check(maxval(abs(sum(a**2,dim=3)/real(nr)-1.0))<tol,'2D ensemble unit population variance')

   call seed()
   call random(normal,size(normal))
   call check(all(ieee_is_finite(normal)),'Gaussian RNG finite')
   call check(abs(sum(normal)/real(size(normal)))<0.025,'Gaussian RNG mean')
   call check(abs(sum(normal**2)/real(size(normal))-1.0)<0.04,'Gaussian RNG second moment')
   call pseudo1D_finalize()
   call pseudo2D_finalize()
   print *,'All sampling regression tests passed.'

contains
   subroutine seed()
      integer n,j
      integer, allocatable :: seeds(:)
      call random_seed(size=n)
      allocate(seeds(n))
      do j=1,n
         seeds(j)=1729+31*j
      enddo
      call random_seed(put=seeds)
   end subroutine
   subroutine check(ok,name)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: name
      if (.not.ok) then
         print '(a)','FAIL: '//name
         error stop 1
      endif
      print '(a)','PASS: '//name
   end subroutine
end program test_sampling
