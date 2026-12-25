module m_tecfld
   implicit none
contains
   subroutine tecfld(fname,ii,jj,nr,fld)
      character(len=*), intent(in) :: fname
      integer, intent(in) :: ii,jj,nr
      real, intent(in) :: fld(ii,jj,nr)
      integer m,i,j,u

      open(newunit=u,file='tec_'//trim(fname)//'.dat',status='replace',action='write')
      write(u,'(a)') 'TITLE = "'//trim(fname)//'"'
      write(u,'(a)',advance='no') 'VARIABLES = "i-index" "j-index"'
      do i=1,nr
         write(u,'(a,i0,a)',advance='no') ' "F',i,'"'
      enddo
      write(u,*)
      write(u,'(a,i0,a,i0,a)') 'ZONE F=BLOCK, I=',ii,', J=',jj,', K=1'
      write(u,'(30i8)') ((i,i=1,ii),j=1,jj)
      write(u,'(30i8)') ((j,i=1,ii),j=1,jj)
      do m=1,nr
         write(u,'(10(1x,es16.8))') ((fld(i,j,m),i=1,ii),j=1,jj)
      enddo
      close(u)
   end subroutine tecfld
end module m_tecfld
