program benchmark_pseudo2D
   ! Identical driver can be compiled against the old or new sampling library.
   use, intrinsic :: iso_fortran_env, only: int64
   use m_pseudo2D, only: pseudo2D
   implicit none
   integer, parameter :: nx=256,ny=128,nr=100,repeats=5
   real, allocatable :: a(:,:,:)
   real :: check
   integer n1,n2,j,nseed,i
   integer, allocatable :: seed(:)
   integer(int64) t0,t1,rate

   allocate(a(nx,ny,nr))
   call random_seed(size=nseed)
   allocate(seed(nseed))
   do i=1,nseed
      seed(i)=391+31*i
   enddo
   call random_seed(put=seed)
   n1=nx
   n2=ny
   ! Warm up the library, including its FFTW plan.
   call pseudo2D(a,nx,ny,nr,12.0,5.0,1.0,1.0,n1,n2,35.0,.false.)
   check=0.0
   call system_clock(t0,rate)
   do j=1,repeats
      call pseudo2D(a,nx,ny,nr,12.0,5.0,1.0,1.0,n1,n2,35.0,.false.)
      check=check+a(1,1,1)
   enddo
   call system_clock(t1)
   print '(a,f10.4,a)','Elapsed: ',real(t1-t0)/real(rate),' s'
   print '(a,es14.6)','Checksum: ',check
end program benchmark_pseudo2D
