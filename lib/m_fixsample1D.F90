module m_fixsample1D
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: fixsample1D
contains
   ! Pointwise zero ensemble mean and unit population variance (1/m).
   ! This intentionally retains the historical denominator m, not m-1.
   subroutine fixsample1D(E,n,m,verbose)
      integer, intent(in) :: n,m
      real, intent(inout) :: E(n,m)
      logical, optional, intent(in) :: verbose
      integer iens
      real, allocatable :: average(:),variance(:)

      if (n<1 .or. m<2) error stop 'fixsample1D: need at least two ensemble members'
      if (.not.all(ieee_is_finite(E))) error stop 'fixsample1D: nonfinite input'
      allocate(average(n),variance(n))
      average=0.0
      do iens=1,m
         average=average+E(:,iens)
      enddo
      average=average/real(m)
      do iens=1,m
         E(:,iens)=E(:,iens)-average
      enddo

      variance=0.0
      do iens=1,m
         variance=variance+E(:,iens)**2
      enddo
      variance=variance/real(m)
      if (.not.all(ieee_is_finite(variance)) .or. any(variance<=tiny(1.0))) &
         error stop 'fixsample1D: zero or nonfinite ensemble variance'
      if (present(verbose)) then
         if (verbose) print *,'Mean pointwise variance before normalization = ',sum(variance)/real(n)
      endif
      variance=1.0/sqrt(variance)
      do iens=1,m
         E(:,iens)=variance*E(:,iens)
      enddo
   end subroutine fixsample1D
end module m_fixsample1D
