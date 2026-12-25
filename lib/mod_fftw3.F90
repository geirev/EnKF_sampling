module mod_fftw3
   ! Minimal FFTW3 C bindings. Fortran arrays use column-major order, so
   ! callers reverse the two dimensions when creating a 2D C plan.
   use, intrinsic :: iso_c_binding, only: c_ptr, c_int, c_double, c_float, &
                                         c_double_complex, c_float_complex
   implicit none
#ifdef SINGLE_PRECISION
   integer, parameter :: fft_rk=c_float, fft_ck=c_float_complex
#else
   integer, parameter :: fft_rk=c_double, fft_ck=c_double_complex
#endif
   integer, parameter :: FFTW_R2HC=0
   integer, parameter :: FFTW_HC2R=1
   integer, parameter :: FFTW_DHT=2
   integer, parameter :: FFTW_REDFT00=3
   integer, parameter :: FFTW_REDFT01=4
   integer, parameter :: FFTW_REDFT10=5
   integer, parameter :: FFTW_REDFT11=6
   integer, parameter :: FFTW_RODFT00=7
   integer, parameter :: FFTW_RODFT01=8
   integer, parameter :: FFTW_RODFT10=9
   integer, parameter :: FFTW_RODFT11=10
   integer, parameter :: FFTW_FORWARD=-1
   integer, parameter :: FFTW_BACKWARD=+1
   integer, parameter :: FFTW_MEASURE=0
   integer, parameter :: FFTW_DESTROY_INPUT=1
   integer, parameter :: FFTW_UNALIGNED=2
   integer, parameter :: FFTW_CONSERVE_MEMORY=4
   integer, parameter :: FFTW_EXHAUSTIVE=8
   integer, parameter :: FFTW_PRESERVE_INPUT=16
   integer, parameter :: FFTW_PATIENT=32
   integer, parameter :: FFTW_ESTIMATE=64
   integer, parameter :: FFTW_ESTIMATE_PATIENT=128
   integer, parameter :: FFTW_BELIEVE_PCOST=256
   integer, parameter :: FFTW_DFT_R2HC_ICKY=512
   integer, parameter :: FFTW_NONTHREADED_ICKY=1024
   integer, parameter :: FFTW_NO_BUFFERING=2048
   integer, parameter :: FFTW_NO_INDIRECT_OP=4096
   integer, parameter :: FFTW_ALLOW_LARGE_GENERIC=8192
   integer, parameter :: FFTW_NO_RANK_SPLITS=16384
   integer, parameter :: FFTW_NO_VRANK_SPLITS=32768
   integer, parameter :: FFTW_NO_VRECURSE=65536
   integer, parameter :: FFTW_NO_SIMD=131072
   interface
      function fft_plan_c2r_1d(n,x,y,flags) result(plan) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_plan_dft_c2r_1d")
#else
         bind(C,name="fftw_plan_dft_c2r_1d")
#endif
         import c_ptr,c_int,fft_rk,fft_ck
         integer(c_int), value :: n,flags
         complex(fft_ck), intent(inout) :: x(*)
         real(fft_rk), intent(inout) :: y(*)
         type(c_ptr) :: plan
      end function
      function fft_plan_c2r_2d(n2,n1,x,y,flags) result(plan) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_plan_dft_c2r_2d")
#else
         bind(C,name="fftw_plan_dft_c2r_2d")
#endif
         import c_ptr,c_int,fft_rk,fft_ck
         integer(c_int), value :: n2,n1,flags
         complex(fft_ck), intent(inout) :: x(*)
         real(fft_rk), intent(inout) :: y(*)
         type(c_ptr) :: plan
      end function
      function fft_plan_r2c_1d(n,y,x,flags) result(plan) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_plan_dft_r2c_1d")
#else
         bind(C,name="fftw_plan_dft_r2c_1d")
#endif
         import c_ptr,c_int,fft_rk,fft_ck
         integer(c_int), value :: n,flags
         real(fft_rk), intent(inout) :: y(*)
         complex(fft_ck), intent(inout) :: x(*)
         type(c_ptr) :: plan
      end function
      subroutine fft_execute_c2r(plan,x,y) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_execute_dft_c2r")
#else
         bind(C,name="fftw_execute_dft_c2r")
#endif
         import c_ptr,fft_rk,fft_ck
         type(c_ptr), value :: plan
         complex(fft_ck), intent(inout) :: x(*)
         real(fft_rk), intent(out) :: y(*)
      end subroutine
      subroutine fft_execute_r2c(plan,y,x) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_execute_dft_r2c")
#else
         bind(C,name="fftw_execute_dft_r2c")
#endif
         import c_ptr,fft_rk,fft_ck
         type(c_ptr), value :: plan
         real(fft_rk), intent(inout) :: y(*)
         complex(fft_ck), intent(out) :: x(*)
      end subroutine
      subroutine fft_destroy_plan(plan) &
#ifdef SINGLE_PRECISION
         bind(C,name="fftwf_destroy_plan")
#else
         bind(C,name="fftw_destroy_plan")
#endif
         import c_ptr
         type(c_ptr), value :: plan
      end subroutine
   end interface
end module mod_fftw3
