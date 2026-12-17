module phi_fine_cg_module
#ifdef _CUDA
  use gpu_runner, only: gpu_init_phi
#endif
#ifdef _METAL
  use metal_runner, only: metal_init_phi
#endif
  use multigrid_fine_coarse, only: level_count_t
  type recurrence_t
     integer::ilevel
     real(kind=8)::cg
  end type recurrence_t
contains
#ifdef GRAV
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine m_phi_fine_cg(pst,ilevel,icount)
#ifdef MPI_HALO
  use nbors_utils, only: r_grid_halo
#endif
  use amr_parameters, only: ndim, twondim, twotondim, threetondim, nvector
  use ramses_commons, only: pst_t
  use cache_commons
  implicit none
  type(pst_t)::pst
  integer::ilevel,icount
  !=========================================================
  ! Iterative Poisson solver with Conjugate Gradient method
  ! to solve A x = b
  ! r  : stored in f(1)
  ! p  : stored in f(2)
  ! A p: stored in f(3)
  ! x  : stored in phi
  ! b  : BC-modified RHS from rho and coarse phi (as in MG)
  ! A  : zero-BC operator (as in MG)
  !=========================================================
  integer,parameter::MAXITER=10000
  integer::iter
  real(kind=8)::err
  real(kind=8)::r2_old=0,alpha_cg,beta_cg
  real(kind=8)::r2,pAp,rhs_norm2,dx2
  type(level_count_t)::level_count
  type(recurrence_t)::recurrence

  associate(r=>pst%s%r,g=>pst%s%g,m=>pst%s%m,mdl=>pst%s%mdl)

  if(r%gravity_type>0)return
  if(m%noct_tot(ilevel)==0)return
  if(r%verbose) print '(A,I2)','Entering CG at level ',ilevel

  !===============================
  ! Compute initial phi
  !===============================
  level_count%ilevel=ilevel
  level_count%icount=icount
  call r_make_initial_phi(pst,level_count,storage_size(level_count)/32)

  !==============================================
  ! Compute r = b - Ax and store it into f(i,1)
  ! Also set p = r and store it into f(i,2)
  ! Also compute the norm of the BC-modified RHS
  !==============================================
  call r_cmp_residual_cg(pst,level_count,storage_size(level_count)/32,rhs_norm2,storage_size(rhs_norm2)/32)
  if(r%verbose) print '(A,1pE10.3)','RHS norm2=',rhs_norm2

  dx2=(r%boxlen/2.0d0**ilevel)**2
  rhs_norm2=rhs_norm2+1d-20*g%rho_tot**2*dx2/dble(twondim)**2

  !====================================
  ! Main iteration loop
  !====================================
  iter=0
  do

     !====================================
     ! Compute residual norm
     !====================================
     call r_cmp_r2_cg(pst,ilevel,1,r2,storage_size(r2)/32)
     err=sqrt(r2/rhs_norm2)
     if(r%verbose.and.iter>0) print '(A,I0,A,1pE10.3)','   ==> Step ',iter,' Error=',err
     if(err<r%epsilon .or. iter>=MAXITER) exit

     iter=iter+1

     !====================================
     ! Compute beta factor
     !====================================
     if(iter==1)then
        beta_cg=0.
     else
        beta_cg=r2/r2_old
     end if
     r2_old=r2

     !====================================
     ! Recurrence on p
     !====================================
     recurrence%ilevel=ilevel
     recurrence%cg=beta_cg
     call r_recurrence_on_p(pst,recurrence,storage_size(recurrence)/32)

     !==============================================
     ! Compute z = Ap and store it into f(i,3)
     !==============================================
     call r_cmp_Ap_cg(pst,ilevel,1)

     !====================================
     ! Compute p.Ap scalar product
     !====================================
     call r_cmp_pAp_cg(pst,ilevel,1,pAp,storage_size(pAp)/32)

     !====================================
     ! Compute alpha factor
     !====================================
     alpha_cg = r2/pAp

     !====================================
     ! Recurrence on x and r
     !====================================
     recurrence%ilevel=ilevel
     recurrence%cg=alpha_cg
     call r_recurrence_x_and_r(pst,recurrence,storage_size(recurrence)/32)

  end do
  ! End main iteration loop
#ifdef MPI_HALO
  if(m%halo%active/=0)call r_grid_halo(pst,(/0,0/),2)
#endif

  print '(A,I0,A,I0,A,1pE10.3)','   ==> Level ',ilevel,' Step ',iter,' Error=',err
  if(iter>=MAXITER) print *,'WARN: Fine CG Poisson failed to converge...'

  end associate

end subroutine m_phi_fine_cg
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_recurrence_on_p(pst,input,input_size)
  use mdl_module
  use amr_parameters, only: twotondim
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  type(recurrence_t)::input

  integer::ind,igrid,ilevel
  real(kind=8)::beta_cg
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_RECURRENCE_ON_P,pst%iUpper+1,input_size,0,input)
     call r_recurrence_on_p(pst%pLower,input,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     ilevel=input%ilevel
     beta_cg=input%cg
     do igrid=pst%s%m%head(ilevel),pst%s%m%tail(ilevel)
        do ind=1,twotondim
           pst%s%m%f(ind,2,igrid)=pst%s%m%f(ind,1,igrid)+beta_cg*pst%s%m%f(ind,2,igrid)
        end do
     end do
  endif

end subroutine r_recurrence_on_p
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_recurrence_x_and_r(pst,input,input_size)
  use mdl_module
  use amr_parameters, only: twotondim
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  type(recurrence_t)::input

  integer::ind,igrid,ilevel
  real(kind=8)::alpha_cg
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_RECURRENCE_X_AND_R,pst%iUpper+1,input_size,0,input)
     call r_recurrence_x_and_r(pst%pLower,input,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     ilevel=input%ilevel
     alpha_cg=input%cg
     ! Recurrence on x
     do igrid=pst%s%m%head(ilevel),pst%s%m%tail(ilevel)
        do ind=1,twotondim
           pst%s%m%phi(ind,igrid)=pst%s%m%phi(ind,igrid)+alpha_cg*pst%s%m%f(ind,2,igrid)
        end do
     end do
     ! Recurrence on r
     do igrid=pst%s%m%head(ilevel),pst%s%m%tail(ilevel)
        do ind=1,twotondim
           pst%s%m%f(ind,1,igrid)=pst%s%m%f(ind,1,igrid)-alpha_cg*pst%s%m%f(ind,3,igrid)
        end do
     end do
  endif

end subroutine r_recurrence_x_and_r
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_cmp_residual_cg(pst,input,input_size,rhs_norm2,output_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  use call_back
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  type(level_count_t)::input
  real(kind=8)::rhs_norm2,next_rhs_norm2

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_CMP_RESIDUAL_CG,pst%iUpper+1,input_size,output_size,input)
     call r_cmp_residual_cg(pst%pLower,input,input_size,rhs_norm2,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_rhs_norm2)
     rhs_norm2=rhs_norm2+next_rhs_norm2
  else
     call cmp_residual_cg(pst%s,input%ilevel,input%icount,rhs_norm2)
  endif

end subroutine r_cmp_residual_cg

subroutine cmp_residual_cg(s,ilevel,icount,rhs_norm2)
  use mdl_module
  use amr_parameters, only: ndim, twondim, twotondim, threetondim, nvector
  use ramses_commons, only: ramses_t
  use interpol_phi_module, only: interpol_phi
  use nbors_utils
  use cache_commons
  use cache
  use boundaries, only: init_bound_phi
  implicit none
  type(ramses_t)::s
  integer::ilevel,icount
  real(kind=8)::rhs_norm2
  !------------------------------------------------------------------
  ! This routine computes the residual for the Conjugate Gradient
  ! Poisson solver. The residual is stored in f(i,1) and f(i,2).
  ! As in MG, the coarse boundary values are imposed on the cell faces
  ! and moved into the BC-modified RHS b, so that r = b - A x with A
  ! the zero-BC operator used in cmp_Ap_cg. The norm of b is returned
  ! in rhs_norm2.
  !------------------------------------------------------------------
  integer::inbor,igrid,idim,ind,igridn
  integer::id,ig
  integer,dimension(1:8,1:8)::ccc
  real(kind=8)::dx2,fourpi,oneoversix,fact,residu,bc_rhs,phi_b,offset
  logical::in_box
  real(kind=8)::aa,bb,cc,dd,tfrac
  real(kind=8),dimension(1:8)::bbb
  integer,dimension(1:3,1:2,1:8)::iii,jjj
  real(kind=8),dimension(1:twotondim,0:twondim)::phi_nbor
  logical,dimension(0:twondim)::bc_nbor
  integer(kind=8),dimension(0:ndim)::hash_nbor
  integer,dimension(1:threetondim)::ind_nbor
  integer,dimension(1:threetondim)::igrid_nbor
  integer,dimension(1:3,1:6),save::shift=reshape(&
       & (/-1,0,0,1,0,0,0,-1,0,0,1,0,0,0,-1,0,0,1/),(/3,6/))
  type(msg_three_realdp)::dummy_three_realdp

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ! Set constants
  dx2=(r%boxlen/2**ilevel)**2
  fourpi=4.D0*ACOS(-1.0D0)
  if(r%cosmo)fourpi=1.5D0*g%omega_m*g%aexp
  oneoversix=1.0D0/dble(twondim)
  fact=oneoversix*fourpi*dx2
  offset=g%rho_tot
  if(any(.not.r%periodic(1:ndim)))offset=0d0

  iii(1,1,1:8)=(/1,0,1,0,1,0,1,0/); jjj(1,1,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(1,2,1:8)=(/0,2,0,2,0,2,0,2/); jjj(1,2,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(2,1,1:8)=(/3,3,0,0,3,3,0,0/); jjj(2,1,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(2,2,1:8)=(/0,0,4,4,0,0,4,4/); jjj(2,2,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(3,1,1:8)=(/5,5,5,5,0,0,0,0/); jjj(3,1,1:8)=(/5,6,7,8,1,2,3,4/)
  iii(3,2,1:8)=(/0,0,0,0,6,6,6,6/); jjj(3,2,1:8)=(/5,6,7,8,1,2,3,4/)

  ! CIC method constants
  aa = 1.0D0/4.0D0**ndim
  bb = 3.0D0*aa
  cc = 9.0D0*aa
  dd = 27.D0*aa
  bbb(:)  =(/aa ,bb ,bb ,cc ,bb ,cc ,cc ,dd/)

  ! Sampling positions in the 3x3x3 father cell cube
  ccc(:,1)=(/1 ,2 ,4 ,5 ,10,11,13,14/)
  ccc(:,2)=(/3 ,2 ,6 ,5 ,12,11,15,14/)
  ccc(:,3)=(/7 ,8 ,4 ,5 ,16,17,13,14/)
  ccc(:,4)=(/9 ,8 ,6 ,5 ,18,17,15,14/)
  ccc(:,5)=(/19,20,22,23,10,11,13,14/)
  ccc(:,6)=(/21,20,24,23,12,11,15,14/)
  ccc(:,7)=(/25,26,22,23,16,17,13,14/)
  ccc(:,8)=(/27,26,24,23,18,17,15,14/)

  if (icount .ne. 1 .and. icount .ne. 2)then
     write(*,*)'icount has bad value'
     call mdl_abort(mdl)
  endif

  ! Compute fraction of time steps for interpolation
  if (g%dtold(ilevel-1)>0.0)then
     tfrac=g%dtnew(ilevel)/g%dtold(ilevel-1)*(icount-1)
  else
     tfrac=0.0
  end if

  call open_cache(mdl, m, pack_size=storage_size(dummy_three_realdp)/32, &
       pack=pack_fetch_interpol, unpack=unpack_fetch_interpol, bound=init_bound_phi)

  hash_nbor(0)=ilevel

  rhs_norm2=0.0d0

  ! Loop over grids
  do igrid=m%head(ilevel),m%tail(ilevel)

     ! Get central oct potential
     do ind=1,twotondim
        phi_nbor(ind,0)=m%phi(ind,igrid)
     end do
     bc_nbor(0)=.false.

     ! Get neighboring octs potential
     do inbor=1,twondim

        ! Get neighboring grid
        hash_nbor(1:ndim)=m%grid(igrid)%ckey(1:ndim)+shift(1:ndim,inbor)

        ! Periodic boundary conditions
        in_box=.true.
        do idim=1,ndim
           if(r%periodic(idim))then
              if(hash_nbor(idim)< m%box_ckey_min(idim,ilevel))hash_nbor(idim)=m%box_ckey_max(idim,ilevel)-1
              if(hash_nbor(idim)>=m%box_ckey_max(idim,ilevel))hash_nbor(idim)=m%box_ckey_min(idim,ilevel)
           endif
           in_box=in_box.and.hash_nbor(idim)>=m%box_ckey_min(idim,ilevel) &
                &       .and.hash_nbor(idim)< m%box_ckey_max(idim,ilevel)
        enddo

        ! Get neighbouring grid using a read-only cache
        call get_grid(s,hash_nbor,igridn,flush_cache=.false.,fetch_cache=.true.)

        ! If grid exists, then copy into array
        if(igridn>0)then
           do ind=1,twotondim
              phi_nbor(ind,inbor)=m%phi(ind,igridn)
           end do
           bc_nbor(inbor)=.not.in_box

        ! Otherwise interpolate from coarser level
        else
           ! Get 3**ndim neighbouring parent cell using a read-only cache
           call get_threetondim_nbor_parent_cell(s,hash_nbor,igrid_nbor,ind_nbor,flush_cache=.false.,fetch_cache=.true.)
           call interpol_phi(m,igrid_nbor,ind_nbor,ccc,bbb,tfrac,phi_nbor(1,inbor))
           do ind=1,threetondim
              call unlock_cache(m,igrid_nbor(ind))
           end do
           bc_nbor(inbor)=.true.
        endif

     end do
     ! End loop over neighboring octs

     ! Loop over cells
     do ind=1,twotondim

        ! BC-modified RHS: source term plus boundary values
        bc_rhs=fact*(m%rho(ind,igrid)-offset)

        ! Zero-BC operator applied to the current potential
        residu=m%phi(ind,igrid)
        do idim=1,ndim
           do inbor=1,2
              id=jjj(idim,inbor,ind); ig=iii(idim,inbor,ind)
              if(bc_nbor(ig))then
                 ! Boundary value on the face, ghost value is -phi
                 phi_b=0.5d0*(phi_nbor(id,ig)+m%phi(ind,igrid))
                 bc_rhs=bc_rhs-2.0d0*oneoversix*phi_b
                 residu=residu+oneoversix*m%phi(ind,igrid)
              else
                 residu=residu-oneoversix*phi_nbor(id,ig)
              endif
           end do
        end do
        residu=residu+bc_rhs
        rhs_norm2=rhs_norm2+bc_rhs**2

        ! Store results in f(ind,1)
        m%f(ind,1,igrid)=residu

        ! Store results in f(ind,2)
        m%f(ind,2,igrid)=residu

     end do
     ! End loop over cells

  end do
  ! End loop over grids

  call close_cache(mdl)

  end associate

end subroutine cmp_residual_cg
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_cmp_Ap_cg(pst,ilevel,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::ilevel

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_CMP_AP_CG,pst%iUpper+1,input_size,0,ilevel)
     call r_cmp_Ap_cg(pst%pLower,ilevel,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call cmp_Ap_cg(pst%s,ilevel)
  endif

end subroutine r_cmp_Ap_cg

subroutine cmp_Ap_cg(s,ilevel)
  use amr_parameters, only: ndim, twondim, twotondim, threetondim, nvector
  use ramses_commons, only: ramses_t
  use nbors_utils
  use cache_commons
  use cache
  implicit none
  type(ramses_t)::s
  integer::ilevel
  !------------------------------------------------------------------
  ! This routine computes Ap for the Conjugate Gradient
  ! Poisson Solver and store the result into f(i,3).
  !------------------------------------------------------------------
  integer::inbor,igrid,idim,ind,igridn
  integer::id1,id2,ig1,ig2
  real(kind=8)::oneoversix,residu
  logical::in_box
#ifdef MPI_HALO
  logical::first_ap
#endif
  integer,dimension(1:3,1:2,1:8)::iii,jjj
  real(kind=8),dimension(1:twotondim,0:twondim)::phi_nbor
  integer(kind=8),dimension(0:ndim)::hash_nbor
  integer,dimension(1:3,1:6),save::shift=reshape(&
       & (/-1,0,0,1,0,0,0,-1,0,0,1,0,0,0,-1,0,0,1/),(/3,6/))
  type(msg_small_realdp)::dummy_small_realdp

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ! Set constants
  oneoversix=1.0D0/dble(twondim)

  iii(1,1,1:8)=(/1,0,1,0,1,0,1,0/); jjj(1,1,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(1,2,1:8)=(/0,2,0,2,0,2,0,2/); jjj(1,2,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(2,1,1:8)=(/3,3,0,0,3,3,0,0/); jjj(2,1,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(2,2,1:8)=(/0,0,4,4,0,0,4,4/); jjj(2,2,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(3,1,1:8)=(/5,5,5,5,0,0,0,0/); jjj(3,1,1:8)=(/5,6,7,8,1,2,3,4/)
  iii(3,2,1:8)=(/0,0,0,0,6,6,6,6/); jjj(3,2,1:8)=(/5,6,7,8,1,2,3,4/)

#ifdef MPI_HALO
  first_ap=m%halo%active==0
  if(m%halo%ready)then
     call update_grid_halo(mdl,m,ilevel,m%f(:,2,:))
  else
     call open_cache(mdl, m, pack_size=storage_size(dummy_small_realdp)/32, &
          pack=pack_fetch_cg, unpack=unpack_fetch_cg)
  endif
#else
  call open_cache(mdl, m, pack_size=storage_size(dummy_small_realdp)/32, &
       pack=pack_fetch_cg, unpack=unpack_fetch_cg)
#endif

  hash_nbor(0)=ilevel

  ! Loop over grids
  do igrid=m%head(ilevel),m%tail(ilevel)

     ! Get central oct potential
     do ind=1,twotondim
        phi_nbor(ind,0)=m%f(ind,2,igrid)
     end do

     ! Get neighboring octs potential
     do inbor=1,twondim

        ! Get neighboring grid
        hash_nbor(1:ndim)=m%grid(igrid)%ckey(1:ndim)+shift(1:ndim,inbor)

        ! Periodic boundary conditions
        in_box=.true.
        do idim=1,ndim
           if(r%periodic(idim))then
              if(hash_nbor(idim)< m%box_ckey_min(idim,ilevel))hash_nbor(idim)=m%box_ckey_max(idim,ilevel)-1
              if(hash_nbor(idim)>=m%box_ckey_max(idim,ilevel))hash_nbor(idim)=m%box_ckey_min(idim,ilevel)
           endif
           in_box=in_box.and.hash_nbor(idim)>=m%box_ckey_min(idim,ilevel) &
                &       .and.hash_nbor(idim)< m%box_ckey_max(idim,ilevel)
        enddo

        ! Get neighbouring grid using read-only cache
        igridn=0
#ifdef MPI_HALO
        if(in_box)then
           if(m%halo%ready)then
              igridn=hash_getp(m%grid_dict,hash_nbor)
              ! A remote miss is explicitly marked -1. Only a local key may be absent.
              if(first_ap.and.igridn==0)then
                 if(.not.m%domain(ilevel)%in_rank(hilbert_key(hash_nbor(1:ndim),ilevel-1)))then
                    write(*,*)'Missing halo key on CPU',mdl_self(mdl),hash_nbor
                    call mdl_abort(mdl)
                 endif
              endif
           else
              call get_grid(s,hash_nbor,igridn,flush_cache=.false.,fetch_cache=.true.)
           endif
        endif

        ! If grid exists, then copy into array
        if(m%halo%ready.and.igridn>m%ngridmax)then
           phi_nbor(:,inbor)=m%halo%value(:,igridn-m%ngridmax)
        else if(igridn>0)then
#else
        if(in_box)call get_grid(s,hash_nbor,igridn,flush_cache=.false.,fetch_cache=.true.)

        ! If grid exists, then copy into array
        if(igridn>0)then
#endif
           do ind=1,twotondim
              phi_nbor(ind,inbor)=m%f(ind,2,igridn)
           end do

        ! Otherwise zero on the face (as in MG): ghost value is minus the adjacent cell
        else
           idim=(inbor+1)/2
           do ind=1,twotondim
              phi_nbor(ind,inbor)=-phi_nbor(jjj(idim,1,ind),0)
           end do
        endif

     end do
     ! End loop over neighboring octs

     ! Loop over cells
     do ind=1,twotondim

        ! Compute Ap using neighbors potential
        residu=-m%f(ind,2,igrid)
        do idim=1,ndim
           id1=jjj(idim,1,ind); ig1=iii(idim,1,ind)
           id2=jjj(idim,2,ind); ig2=iii(idim,2,ind)
           residu=residu+oneoversix*(phi_nbor(id1,ig1)+phi_nbor(id2,ig2))
        end do

        ! Store results in f(ind,3)
        m%f(ind,3,igrid)=residu

     end do
     ! End loop over cells

  end do
  ! End loop over grids

#ifdef MPI_HALO
  if(.not.m%halo%ready)call close_cache(mdl)
#else
  call close_cache(mdl)
#endif

  end associate

end subroutine cmp_Ap_cg
!###########################################################
!###########################################################
!###########################################################
!###########################################################
recursive subroutine r_make_initial_phi(pst,input,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  use call_back
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  type(level_count_t)::input

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_MAKE_INITIAL_PHI,pst%iUpper+1,input_size,0,input)
     call r_make_initial_phi(pst%pLower,input,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
#ifdef _CUDA
     call gpu_init_phi(pst%s,input%ilevel,input%icount)
#elif defined(_METAL)
     call metal_init_phi(pst%s,input%ilevel,input%icount)
#else
     call make_initial_phi(pst%s,input%ilevel,input%icount)
#endif
  endif

end subroutine r_make_initial_phi
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine make_initial_phi(s,ilevel,icount)
  use mdl_module
  use amr_parameters, only: ndim, twondim, twotondim, threetondim, nvector
  use ramses_commons, only: ramses_t
  use interpol_phi_module, only: interpol_phi
  use nbors_utils
  use cache_commons
  use cache
  use boundaries, only: init_bound_phi
  implicit none
  type(ramses_t)::s
  integer::ilevel,icount
  !
  !
  !
  integer::igrid,idim,ind, nstride
  integer,dimension(1:8,1:8)::ccc
  real(kind=8)::aa,bb,cc,dd,tfrac,dx
  real(kind=8),dimension(1:8)::bbb
  real(kind=8),dimension(1:nvector,1:ndim)::xx
  real(kind=8),dimension(1:nvector)::pp
  integer(kind=8),dimension(0:ndim)::hash_key
  integer,dimension(1:threetondim)::ind_nbor
  integer,dimension(1:threetondim)::igrid_nbor
  real(kind=8),dimension(1:twotondim)::phi_int
  type(msg_three_realdp)::dummy_three_realdp

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ! CIC method constants
  aa = 1.0D0/4.0D0**ndim
  bb = 3.0D0*aa
  cc = 9.0D0*aa
  dd = 27.D0*aa
  bbb(:)  =(/aa ,bb ,bb ,cc ,bb ,cc ,cc ,dd/)

  ! Sampling positions in the 3x3x3 father cell cube
  ccc(:,1)=(/1 ,2 ,4 ,5 ,10,11,13,14/)
  ccc(:,2)=(/3 ,2 ,6 ,5 ,12,11,15,14/)
  ccc(:,3)=(/7 ,8 ,4 ,5 ,16,17,13,14/)
  ccc(:,4)=(/9 ,8 ,6 ,5 ,18,17,15,14/)
  ccc(:,5)=(/19,20,22,23,10,11,13,14/)
  ccc(:,6)=(/21,20,24,23,12,11,15,14/)
  ccc(:,7)=(/25,26,22,23,16,17,13,14/)
  ccc(:,8)=(/27,26,24,23,18,17,15,14/)

  if (icount .ne. 1 .and. icount .ne. 2)then
     write(*,*)'icount has bad value'
     call mdl_abort(mdl)
  endif

  ! Compute fraction of time steps for interpolation
  if (g%dtold(ilevel-1)>0.0)then
     tfrac=g%dtnew(ilevel)/g%dtold(ilevel-1)*(icount-1)
  else
     tfrac=0.0
  end if

  call open_cache(mdl, m, pack_size=storage_size(dummy_three_realdp)/32, &
       pack=pack_fetch_interpol, unpack=unpack_fetch_interpol, &
       bound=init_bound_phi)

  hash_key(0)=ilevel

  ! Mesh size at level ilevel in code units
  dx=r%boxlen/2**ilevel

  ! Loop over grids
  do igrid=m%head(ilevel),m%tail(ilevel)

     ! By default, initial phi is equal to zero

     ! Loop over cells
     do ind=1,twotondim
        m%phi(ind,igrid)=0.0d0
        do idim=1,ndim
           m%f(ind,idim,igrid)=0.0
        end do
     end do
     ! End loop over cells

     ! For fine levels, initial phi is interpolated from coarser level
     if(ilevel.GT.r%levelmin)then

        hash_key(1:ndim)=m%grid(igrid)%ckey(1:ndim)
        ! Get 3**ndim neghbouring parent cell using read-only cache
        call get_threetondim_nbor_parent_cell(s,hash_key,igrid_nbor,ind_nbor,flush_cache=.false.,fetch_cache=.true.)
        call interpol_phi(m,igrid_nbor,ind_nbor,ccc,bbb,tfrac,phi_int)
        do ind=1,threetondim
           call unlock_cache(m,igrid_nbor(ind))
        end do

        ! Loop over cells
        do ind=1,twotondim
           m%phi(ind,igrid)=phi_int(ind)
        end do
        ! End loop over cells

     ! For coarse level and for non-periodic boundary conditions, set multipole potential
     else if (any(.not. r%periodic(1:ndim)))  then

        ! Loop over cells
        do ind=1,twotondim
           do idim=1,ndim
              nstride=2**(idim-1)
              xx(1,idim)=(2*m%grid(igrid)%ckey(idim)+MOD((ind-1)/nstride,2)+0.5)*dx-m%skip(idim)
           end do
           ! Call analytical potential routine
           call phiana(r,g,xx,pp,dx,1)
           m%phi(ind,igrid)=pp(1)
        end do
        ! End loop over cells

     end if

  end do
  ! End loop over grids

  call close_cache(mdl)

  end associate

end subroutine make_initial_phi

subroutine pack_fetch_interpol(mesh,igrid,msg_size,msg_array)
  use amr_parameters, only: twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_three_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  integer::ind
  type(msg_three_realdp)::msg

#ifdef GRAV
  do ind=1,twotondim
     msg%realdp_phi(ind)=mesh%phi(ind,igrid)
     msg%realdp_phi_old(ind)=mesh%phi_old(ind,igrid)
     msg%realdp_dis(ind)=mesh%f(ind,3,igrid)
  end do
#endif

  msg_array=transfer(msg,msg_array)

end subroutine pack_fetch_interpol

subroutine unpack_fetch_interpol(mesh,igrid,msg_size,msg_array,hash_key)
  use amr_parameters, only: ndim,twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_three_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array
  integer(kind=8),dimension(0:ndim)::hash_key

  integer::ind
  type(msg_three_realdp)::msg

  mesh%grid(igrid)%lev=hash_key(0)
  mesh%grid(igrid)%ckey(1:ndim)=hash_key(1:ndim)
  msg=transfer(msg_array,msg)

#ifdef GRAV
  do ind=1,twotondim
     mesh%phi(ind,igrid)=msg%realdp_phi(ind)
     mesh%phi_old(ind,igrid)=msg%realdp_phi_old(ind)
     mesh%f(ind,3,igrid)=msg%realdp_dis(ind)
  end do
#endif

end subroutine unpack_fetch_interpol
! ########################################################################
! ########################################################################
! ########################################################################
! ########################################################################
subroutine pack_fetch_cg(mesh,igrid,msg_size,msg_array)
  use amr_parameters, only: twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_small_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array

  integer::ind
  type(msg_small_realdp)::msg

#ifdef GRAV
  do ind=1,twotondim
     msg%realdp(ind)=mesh%f(ind,2,igrid)
  end do
#endif

  msg_array=transfer(msg,msg_array)

end subroutine pack_fetch_cg
! ########################################################################
! ########################################################################
! ########################################################################
! ########################################################################
subroutine unpack_fetch_cg(mesh,igrid,msg_size,msg_array,hash_key)
  use amr_parameters, only: ndim, twotondim
  use amr_commons, only: mesh_t
  use cache_commons, only: msg_small_realdp
  type(mesh_t)::mesh
  integer::igrid
  integer::msg_size
  integer,dimension(1:msg_size),optional::msg_array
  integer(kind=8),dimension(0:ndim)::hash_key

  integer::ind
  type(msg_small_realdp)::msg

  mesh%grid(igrid)%lev=hash_key(0)
  mesh%grid(igrid)%ckey(1:ndim)=hash_key(1:ndim)
  msg=transfer(msg_array,msg)

#ifdef GRAV
  do ind=1,twotondim
     mesh%f(ind,2,igrid)=msg%realdp(ind)
  end do
#endif

end subroutine unpack_fetch_cg
! ########################################################################
! ########################################################################
! ########################################################################
! ########################################################################
recursive subroutine r_cmp_r2_cg(pst,ilevel,input_size,r2,output_size)
  use mdl_module
  use amr_parameters, only: twotondim
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  ! ------------------------------------------------------------------------
  ! Compute norm of residual
  ! ------------------------------------------------------------------------
  integer::ind,igrid,ilevel
  real(kind=8)::r2,next_r2
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_CMP_R2_CG,pst%iUpper+1,input_size,output_size,ilevel)
     call r_cmp_r2_cg(pst%pLower,ilevel,input_size,r2,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_r2)
     r2=r2+next_r2
  else
     r2=0.0d0
     do igrid=pst%s%m%head(ilevel),pst%s%m%tail(ilevel)
        do ind=1,twotondim
           r2=r2+pst%s%m%f(ind,1,igrid)**2
        end do
     end do
  endif

end subroutine r_cmp_r2_cg
! ########################################################################
! ########################################################################
! ########################################################################
! ########################################################################
recursive subroutine r_cmp_pAp_cg(pst,ilevel,input_size,pAp,output_size)
  use mdl_module
  use amr_parameters, only: twotondim
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  ! ------------------------------------------------------------------------
  ! Compute norm of residual
  ! ------------------------------------------------------------------------
  integer::igrid,ind,ilevel
  real(kind=8)::pAp,next_pAp
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_CMP_PAP_CG,pst%iUpper+1,input_size,output_size,ilevel)
     call r_cmp_pAp_cg(pst%pLower,ilevel,input_size,pAp,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_pAp)
     pAp=pAp+next_pAp
  else
     pAp=0.0d0
     do igrid=pst%s%m%head(ilevel),pst%s%m%tail(ilevel)
        do ind=1,twotondim
           pAp=pAp+pst%s%m%f(ind,2,igrid)*pst%s%m%f(ind,3,igrid)
        end do
     end do
  endif

end subroutine r_cmp_pAp_cg
! ########################################################################
! ########################################################################
! ########################################################################
! ########################################################################
#endif
end module phi_fine_cg_module
