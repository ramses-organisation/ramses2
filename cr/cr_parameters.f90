module cr_parameters
  use amr_parameters, only: ndim

#ifdef NCRGRP
  integer,parameter::ncrgrp=NCRGRP       ! # of CR groups (set in Makefile)
#else
  integer,parameter::ncrgrp=1
#endif
  integer,parameter::ncruvar=ncrgrp*ndim    ! # of CR flux variables, stored in cruold and crunew
  real(kind=8),parameter::smallEcr=1d-50 !  Minimum CR density
  ! CR cooling rates per hydrogen atom (Fitz Axen + 24) [cm^3 s^-1]: Coulomb and hadronic losses, and their
  ! radiated part. This can easily be improved by using actual ne and neutral fraction.
  real(kind=8),parameter::cr_zeta=7.51d-16, cr_fneut=0.875d0, cr_ne=1.0d-3
  real(kind=8),parameter::cr_lambda=cr_zeta*(1d0 + 0.22d0*cr_ne + 0.125d0*cr_fneut)
  real(kind=8),parameter::cr_lambda_rad=cr_zeta*(1d0-0.667d0)

end module cr_parameters
