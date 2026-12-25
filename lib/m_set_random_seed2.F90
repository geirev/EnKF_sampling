module m_set_random_seed2
   implicit none
contains
subroutine set_random_seed2
! Sets a random seed based on the system and wall clock time
   implicit none 

   logical ex
   real x
   INTEGER :: i, n, clock, unit, ios
   INTEGER, DIMENSION(:), ALLOCATABLE :: seed

   CALL RANDOM_SEED(size = n)
   ALLOCATE(seed(n))

   inquire(file='seed.dat',exist=ex)
   if (ex) then
      open(newunit=unit,file='seed.dat',status='old',action='read',iostat=ios)
      if (ios/=0) error stop 'set_random_seed2: cannot open seed.dat'
      read(unit,*,iostat=ios)seed
      close(unit)
      if (ios/=0) error stop 'set_random_seed2: invalid seed.dat (remove or regenerate it)'
      CALL RANDOM_SEED(PUT = seed)
      call random_number(x)
      print '(a,f20.18)','Random seed set using stored seed from seed.dat:',x

   else
      CALL SYSTEM_CLOCK(COUNT=clock)
      seed = clock + 37 * (/ (i - 1, i = 1, n) /)
      CALL RANDOM_SEED(PUT = seed)
      call random_number(x)
      print '(a,f20.18)','New random seed set using system clock and stored to seed.dat:',x
      open(newunit=unit,file='seed.dat',status='replace',action='write',iostat=ios)
      if (ios/=0) error stop 'set_random_seed2: cannot write seed.dat'
      write(unit,*,iostat=ios)seed
      close(unit)
      if (ios/=0) error stop 'set_random_seed2: cannot write seed.dat'
   endif

   DEALLOCATE(seed)

end subroutine set_random_seed2
end module m_set_random_seed2
