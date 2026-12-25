module m_fixsample2D
   use m_fixsample1D, only: fixsample1D
   implicit none
   private
   public :: fixsample2D
contains
   subroutine fixsample2D(E,nx,ny,nrens,verbose)
      integer, intent(in) :: nx,ny,nrens
      real, intent(inout) :: E(nx,ny,nrens)
      logical, optional, intent(in) :: verbose
      if (min(nx,ny)<1) error stop 'fixsample2D: invalid dimensions'
      ! Sequence association: each 2D field is contiguous in the state vector.
      call fixsample1D(E,nx*ny,nrens,verbose)
   end subroutine fixsample2D
end module m_fixsample2D
