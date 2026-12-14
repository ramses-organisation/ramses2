!############################################################
!############################################################
!############################################################
!############################################################
subroutine boundana(r,g,x,u,dx,ibound,ncell)
  use amr_parameters, only: ndim, nvector
  use hydro_parameters, only: nvar, nener
  use amr_commons, only: run_t, global_t
  implicit none
  type(run_t)::r
  type(global_t)::g
  integer ::ibound                            ! Index of boundary region
  integer ::ncell                             ! Number of active cells
  real(kind=8)::dx                            ! Cell size
  real(kind=8),dimension(1:nvector,1:nvar)::u ! Conservative variables
  real(kind=8),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !================================================================
  ! This routine generates boundary conditions for RAMSES.
  ! Positions are in user (aka code) units:
  ! x(i,1:ndim) are in [0,box_size]**ndim.
  ! U is the conservative variable vector. Conventions are here:
  ! U(i,1): d, U(i,2:4): d.u,d.v,d.w and U(i,5): E.
  ! U is in user (aka code) units.
  ! ibound is the index of the boundary region defined in the namelist.
  !================================================================
#if NVAR>5
  integer::i
  if(r%cr_test_setup=='streaming_triangle') then
     do i=1,ncell
        u(i,6)=(2d0+r%gamma_rad(1)*g%t-abs(x(i,1)-r%box_size(1)*0.5d0))
        u(i,5)=2.+u(i,6)
        u(i,1)=1.0
        u(i,2:4)=0.0
     end do
  endif
#endif

  ! Add here, if you wish, some user-defined boudary conditions
  ! ........

end subroutine boundana
