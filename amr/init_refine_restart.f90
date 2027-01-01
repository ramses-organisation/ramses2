module init_refine_restart_module
contains
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine m_init_refine_restart(pst)
  use amr_parameters, only: nhilbert, flen
  use ramses_commons, only: pst_t
  use hilbert
  use params_module, only: m_broadcast_params, m_broadcast_global
  use init_refine_basegrid_module, only:r_init_refine_basegrid,r_noct_max,r_noct_min,r_noct_tot,r_noct_used_max
  use load_balance_module, only: r_broadcast_bound_key
#ifdef GRAV
  use rho_fine_module, only: m_rho_fine
#endif
  use output_amr_module, only: input_params
  use output_rt_module, only: input_rt_groups
  implicit none
  type(pst_t)::pst
  !--------------------------------------------------------------------
  ! This routine is the master procedure to set the base grid
  ! and initialize all cell-based variables within it.
  !--------------------------------------------------------------------
  character(LEN=flen)::file_params,file_amr,file_rt
  character(LEN=5)::nchar,ncharcpu
  integer(kind=8),dimension(1:nhilbert)::zero_key
  integer(kind=8),dimension(1:nhilbert,0:pst%s%g%ncpu)::bound_key
  integer::i,ilevel,icpu,ilun,ipos,dummy(1)
  integer::levelmin_file,nlevelmax_file
  integer::levelmin_max,nlevelmax_min,noct_tmp
  integer::nfile_file,ncpu_file,input_size,output_size
  integer,dimension(:),allocatable::noct_file
  integer(kind=8),dimension(:),allocatable::noct_skip
  integer,dimension(:),allocatable::input_array,output_array

  associate(r=>pst%s%r,g=>pst%s%g,m=>pst%s%m,p=>pst%s%p,mdl=>pst%s%mdl)

  if(r%verbose)write(*,*)'Building adaptive grid from restart file',r%nrestart

  ! Set local constants
  zero_key=0

  ! Read parameters from restart file
  call title(r%nrestart,nchar)
  file_params='backup_'//TRIM(nchar)//'/params.bin'
  call input_params(mdl,r,g,file_params,nfile_file,ncpu_file,levelmin_file,nlevelmax_file)
  ! Read back the photon group properties
  if(r%rt)then
     file_rt='backup_'//TRIM(nchar)//'/rt_groups.bin'
     call input_rt_groups(r,g,file_rt)
  endif
  write(*,'(" Restart snapshot has levelmin = ",I0)')levelmin_file
  write(*,'(" Restart snapshot has levelmax = ",I0)')nlevelmax_file

  ! Broadcast parameters to all CPUs.
  call m_broadcast_params(pst)

  ! Broadcast global variables to all CPUs.
  call m_broadcast_global(pst)

  if(r%verbose)write(*,*)'Broadcast completed'

  ! Compute the proper level interval
  levelmin_max=MAX(r%levelmin,levelmin_file)
  nlevelmax_min=MIN(r%nlevelmax,nlevelmax_file)

  ! Create base grids if necessary
  if(levelmin_max>r%levelmin)then

     do ilevel=r%levelmin,levelmin_max-1

        ! Set unigrid at coarser levels
        call r_init_refine_basegrid(pst,ilevel,1)

        ! Get total, min and max grid count (only in master)
        call r_noct_tot(pst,ilevel,1,m%noct_tot(ilevel),2)
        call r_noct_min(pst,ilevel,1,m%noct_min(ilevel),1)
        call r_noct_max(pst,ilevel,1,m%noct_max(ilevel),1)

     end do

     ! Get maximum used memory (only in master)
     call r_noct_used_max(pst,r%levelmin,1,m%noct_used_max,1)

  endif

  ! Allocate local variables
  allocate(noct_file(1:ncpu_file))
  allocate(noct_skip(1:ncpu_file))

  ! Loop over relevant levels
  do ilevel=levelmin_max,nlevelmax_min

     ! Count number of octs in each CPU file
     do icpu=1,ncpu_file
        call title(icpu,ncharcpu)
        file_amr='backup_'//TRIM(nchar)//'/amr.'//TRIM(ncharcpu)
        ilun=10
        noct_skip(icpu)=0
        open(unit=ilun,file=file_amr,access="stream",action="read",form='unformatted')
        do i=levelmin_file,ilevel-1
           ipos=13+4*(i-levelmin_file)
           read(ilun,POS=ipos)noct_tmp
           noct_skip(icpu)=noct_skip(icpu)+noct_tmp
        end do
        ipos=13+4*(ilevel-levelmin_file)
        read(ilun,POS=ipos)noct_file(icpu)
        close(ilun)
     end do

     ! Allocate input array
     input_size=3*ncpu_file+4
     allocate(input_array(1:input_size))
     input_array(1)=ilevel
     input_array(2)=ncpu_file
     input_array(3)=levelmin_file
     input_array(4)=nlevelmax_file
     input_array(5:ncpu_file+4)=noct_file
     input_array(ncpu_file+5:3*ncpu_file+4)=transfer(noct_skip,input_array)

     ! Allocate output array
     output_size=2*nhilbert*(g%ncpu+1)
     allocate(output_array(1:output_size))

     ! Call recursive slave routine
     call r_init_refine_restart(pst,input_array,input_size,output_array,output_size)

     bound_key=reshape(transfer(output_array,zero_key),[nhilbert,g%ncpu+1])
     deallocate(input_array,output_array)

     ! Get total, min and max grid count (only in master).
     call r_noct_tot(pst,ilevel,1,m%noct_tot(ilevel),2)
     call r_noct_min(pst,ilevel,1,m%noct_min(ilevel),1)
     call r_noct_max(pst,ilevel,1,m%noct_max(ilevel),1)

     ! Finalize new domain decomposition
     bound_key(1:nhilbert,0)=zero_key
     do icpu=1,g%ncpu
        if(gt_keys(bound_key(1:nhilbert,icpu-1),bound_key(1:nhilbert,icpu)))then
           bound_key(1:nhilbert,icpu)=bound_key(1:nhilbert,icpu-1)
        endif
     end do
     bound_key(1:nhilbert,g%ncpu)=m%hkey_max(1:nhilbert,ilevel)

     ! Scatter new domain decomposition to all processors
     input_size=2*nhilbert*(g%ncpu+1)+1
     allocate(input_array(1:input_size))
     input_array(1)=ilevel
     input_array(2:input_size)=transfer(reshape(bound_key,[nhilbert*(g%ncpu+1)]),input_array)
     call r_broadcast_bound_key(pst,input_array,input_size,dummy,0)
     deallocate(input_array)

  end do
  ! End loop over relevant levels

  ! Get maximum used memory (only in master)
  call r_noct_used_max(pst,r%levelmin,1,m%noct_used_max,1)

  ! Deallocate local variables
  deallocate(noct_file,noct_skip)

#ifdef GRAV
  ! Compute total mass density from gas and particles on the grid
  call m_rho_fine(pst,r%levelmin,0)
#endif

  end associate

end subroutine m_init_refine_restart
!###############################################
!###############################################
!###############################################
!###############################################
recursive subroutine r_init_refine_restart(pst,input_array,input_size,output_array,output_size)
  use mdl_module
  use amr_parameters, only: nhilbert
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input_array
  integer,dimension(1:output_size)::output_array

  integer,dimension(:),allocatable::next_output_array

  integer::ilevel,ncpu_file
  integer::levelmin_file,nlevelmax_file
  integer,dimension(:),allocatable::noct_file
  integer(kind=8),dimension(:),allocatable::nskip_file
  integer(kind=8),dimension(1)::dummy
  integer(kind=8),dimension(:,:),allocatable::bound_key
  integer(kind=8),dimension(:,:),allocatable::next_bound_key
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_INIT_REFINE_RESTART,pst%iUpper+1,input_size,output_size,input_array)
     call r_init_refine_restart(pst%pLower,input_array,input_size,output_array,output_size)
     allocate(next_output_array(1:output_size))
     call mdl_get_reply(pst%s%mdl,rID,output_size,next_output_array)
     allocate(bound_key(1:nhilbert,0:pst%s%g%ncpu))
     allocate(next_bound_key(1:nhilbert,0:pst%s%g%ncpu))
     bound_key=reshape(transfer(output_array,dummy),[nhilbert,pst%s%g%ncpu+1])
     next_bound_key=reshape(transfer(next_output_array,dummy),[nhilbert,pst%s%g%ncpu+1])
     bound_key=bound_key+next_bound_key
     output_array=transfer(reshape(bound_key,[nhilbert*(pst%s%g%ncpu+1)]),output_array)
     deallocate(bound_key)
     deallocate(next_bound_key)
     deallocate(next_output_array)
  else
     ilevel=input_array(1)
     ncpu_file=input_array(2)
     levelmin_file=input_array(3)
     nlevelmax_file=input_array(4)
     allocate(noct_file(1:ncpu_file))
     noct_file=input_array(5:ncpu_file+4)
     allocate(nskip_file(1:ncpu_file))
     nskip_file=transfer(input_array(ncpu_file+5:3*ncpu_file+4),dummy)
     allocate(bound_key(1:nhilbert,0:pst%s%g%ncpu))
     bound_key=0
     call init_refine_restart(pst%s,ilevel,ncpu_file,levelmin_file,nlevelmax_file,noct_file,nskip_file,bound_key)
     output_array=transfer(reshape(bound_key,[nhilbert*(pst%s%g%ncpu+1)]),output_array)
     deallocate(bound_key)
     deallocate(noct_file,nskip_file)
  endif

end subroutine r_init_refine_restart
!################################################################
!################################################################
!################################################################
!################################################################
subroutine init_refine_restart(s,ilevel,ncpu_file,levelmin_file,nlevelmax_file,noct_file,nskip_file,bound_key_target)
  !--------------------------------------------------------------
  ! This routine builds from a RAMSES restart file
  ! the initial AMR grid.
  !--------------------------------------------------------------
  use mdl_module, only: mdl_abort
  use amr_parameters, only: dp, nhilbert, ndim, twotondim, nvector, flen, nsubgrid
  use hydro_parameters, only: nvar
  use rt_parameters, only: nrtvar
  use cr_parameters, only: ncruvar
  use ramses_commons, only: ramses_t
  use hash
  use hilbert
  use init_refine_basegrid_module, only: check_subgrid
  implicit none
  type(ramses_t)::s
  integer::ilevel,ncpu_file
  integer::levelmin_file,nlevelmax_file
  integer,dimension(1:ncpu_file)::noct_file
  integer(kind=8),dimension(1:ncpu_file)::nskip_file
  integer(kind=8),dimension(1:nhilbert,0:s%g%ncpu)::bound_key_target

  ! Local variables
  integer::icpu
  integer::nout
  integer::nbyte=storage_size(1.0_dp)/8
  integer(kind=8)::iskip_amr,iskip_hydro,iskip_grav,iskip_rt,iskip_cr
  integer::i,ind,istart,iend
  integer::igrid,igrid_start,ileft,iright
  integer(kind=8)::nleft,nright
  character(LEN=flen)::file_amr,file_hydro,file_grav,file_rt,file_cr
  character(LEN=5)::nchar,ncharcpu

  integer(kind=8),dimension(1:ncpu_file)::noct_cum
  integer(kind=8)::nblock
  integer(kind=8),dimension(1:s%g%ncpu)::ntarget_cum

  integer(kind=8),dimension(1:nhilbert)::hk
  integer(kind=8),dimension(1:ndim)::ix
  integer(kind=8),dimension(0:ndim)::hash_key
  integer(kind=8),dimension(1:nhilbert)::one_key
  integer(kind=8)::ipos

  integer,dimension(1:ndim)::ckey
  integer::refined_int
  logical,dimension(1:twotondim)::refined
  real(dp),dimension(1:twotondim,1:nvar)::uold
  real(dp),dimension(1:twotondim,1:nrtvar)::rtuold
  real(dp),dimension(1:twotondim,1:ncruvar)::cruold
#ifdef MHD
  real(dp),dimension(1:twotondim,1:6)::bold
#endif
  real(dp),dimension(1:twotondim,1:ndim)::f
  real(dp),dimension(1:twotondim)::phi

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ! Set some constants
  one_key=0
  one_key(1)=1
  iskip_amr=0; iskip_hydro=0; iskip_grav=0; iskip_rt=0; iskip_cr=0

  ! Compute starting grid index at that level
  if(ilevel.EQ.r%levelmin)then
     igrid_start=1
!!$     m%head_clean(ilevel)=1
!!$     m%head_dirty(ilevel)=1
  else
     igrid_start=m%tail(ilevel-1)+1
!!$     m%head_clean(ilevel)=m%head_clean(ilevel-1)+m%noct_clean(ilevel-1)
!!$     m%head_dirty(ilevel)=m%head_dirty(ilevel-1)+m%noct_dirty(ilevel-1)
  endif

  ! Base grid levels built below the file levelmin are fully refined;
  ! set flag1 to preserve these refinements, as for the levels read below
  if(ilevel==levelmin_file)then
     do i=r%levelmin,ilevel-1
        do igrid=m%head(i),m%tail(i)
           m%grid(igrid)%refined(1:twotondim)=.true.
           m%flag1(1:twotondim,igrid)=1
        end do
     end do
  endif

  ! Set grid at current level
  igrid=igrid_start-1
  ! Head and tail are set even if no oct is read at this level
  m%head(ilevel)=igrid_start
  m%tail(ilevel)=igrid

  !-------------------------------------------
  ! Count cumulative numbers of octs per file
  !-------------------------------------------
  noct_cum(1)=noct_file(1)
  do icpu=2,ncpu_file
     noct_cum(icpu)=noct_cum(icpu-1)+noct_file(icpu)
  end do

  !------------------------------------------
  ! New cumulative numbers of octs per cpu,
  ! in whole blocks of nsubgrid**ndim octs
  !------------------------------------------
  nblock=int(nsubgrid,kind=8)**ndim
  do icpu=1,g%ncpu
     ntarget_cum(icpu)=int(dble(icpu)*dble(noct_cum(ncpu_file)/nblock)/dble(g%ncpu),kind=8)*nblock
  end do
  ! Without load balancing, each rank reads its own file
  if(g%ncpu>1.and..not.r%load_balance)ntarget_cum=noct_cum

  if(g%myid>1)then
     nleft=ntarget_cum(g%myid-1)
  else
     nleft=0
  endif
  nright=ntarget_cum(g%myid)

  !-----------------------------------------------------
  ! Compute interval of file to open for current process
  !-----------------------------------------------------
  ileft=0
  iright=-1
  bound_key_target=0
  if(nright.GT.nleft)then
     do icpu=1,ncpu_file
        if(icpu>1)then
           if(noct_cum(icpu).GT.nleft.AND.noct_cum(icpu-1).LT.nright)then
              if(ileft==0)ileft=icpu
              iright=MAX(icpu,iright)
           endif
        else
           if(noct_cum(icpu).GT.nleft)then
              if(ileft==0)ileft=icpu
              iright=MAX(icpu,iright)
           endif
        endif
     end do
  endif

  !----------------------------
  ! Read octs data in files
  !----------------------------
  ! Restart filename
  call title(r%nrestart,nchar)

  ! Loop over relevant files (if any)
  do icpu=ileft,iright
     if(icpu>1)then
        istart=int(MAX(nleft-noct_cum(icpu-1),0_8)+1,kind=4)
        iend=int(MIN(nright-noct_cum(icpu-1),int(noct_file(icpu),kind=8)),kind=4)
     else
        istart=int(nleft+1,kind=4)
        iend=int(MIN(nright,int(noct_file(icpu),kind=8)),kind=4)
     endif
     call title(icpu,ncharcpu)

     ! Prepare reading the AMR file
     file_amr='backup_'//TRIM(nchar)//'/amr.'//TRIM(ncharcpu)
     open(unit=10,file=file_amr,access="stream",action="read",form='unformatted')
     iskip_amr=13+4*(nlevelmax_file-levelmin_file+1)+(4*ndim+4)*int(nskip_file(icpu),8)

     ! Prepare reading the HYDRO file
     if(r%hydro)then
        file_hydro='backup_'//TRIM(nchar)//'/hydro.'//TRIM(ncharcpu)
        open(unit=11,file=file_hydro,access="stream",action="read",form='unformatted')
#ifdef MHD
        iskip_hydro=17+4*(nlevelmax_file-levelmin_file+1)+(nbyte*twotondim*(nvar+6))*int(nskip_file(icpu),8)
#else
        iskip_hydro=17+4*(nlevelmax_file-levelmin_file+1)+(nbyte*twotondim*nvar)*int(nskip_file(icpu),8)
#endif
     endif

     ! Prepare reading the GRAV file
     if(r%poisson)then
        file_grav='backup_'//TRIM(nchar)//'/grav.'//TRIM(ncharcpu)
        open(unit=12,file=file_grav,access="stream",action="read",form='unformatted')
        iskip_grav=17+4*(nlevelmax_file-levelmin_file+1)+(nbyte*twotondim*(ndim+1))*int(nskip_file(icpu),8)
     endif

     ! Prepare reading the RT file
     if(r%rt)then
        file_rt='backup_'//TRIM(nchar)//'/rt.'//TRIM(ncharcpu)
        open(unit=13,file=file_rt,access="stream",action="read",form='unformatted')
        iskip_rt=17+4*(nlevelmax_file-levelmin_file+1)+(nbyte*twotondim*nrtvar)*int(nskip_file(icpu),8)
     endif

     ! Prepare reading the CR file
     if(r%cr)then
        file_cr='backup_'//TRIM(nchar)//'/cr.'//TRIM(ncharcpu)
        open(unit=14,file=file_cr,access="stream",action="read",form='unformatted')
        iskip_cr=17+4*(nlevelmax_file-levelmin_file+1)+(nbyte*twotondim*ncruvar)*int(nskip_file(icpu),8)
     endif

     ! Loop over useful octs in file
     do i=istart,iend

        ! Read values from AMR files
        ipos=iskip_amr+(4*ndim+4)*int(i-1,8)
        read(10,POS=ipos)ckey
        ipos=iskip_amr+(4*ndim+4)*int(i-1,8)+4*ndim
        read(10,POS=ipos)refined_int
        do ind=1,twotondim
           refined(ind)=btest(refined_int,ind-1)
        end do

        ! Read values from HYDRO files
        if(r%hydro)then
#ifdef MHD
           ipos=iskip_hydro+(nbyte*twotondim*(nvar+6))*int(i-1,8)
#else
           ipos=iskip_hydro+(nbyte*twotondim*nvar)*int(i-1,8)
#endif
           read(11,POS=ipos)uold
#ifdef MHD
           ipos=ipos+nbyte*twotondim*nvar
           read(11,POS=ipos)bold
#endif
        endif

        ! Read values from GRAV files
        if(r%poisson)then
           ipos=iskip_grav+(nbyte*twotondim*(ndim+1))*int(i-1,8)
           read(12,POS=ipos)phi
           ipos=ipos+nbyte*twotondim
           read(12,POS=ipos)f
        endif

        ! Read values from RT files
        if(r%rt)then
           ipos=iskip_rt+(nbyte*twotondim*nrtvar)*int(i-1,8)
           read(13,POS=ipos)rtuold
        endif
        ! Read values from CR files
        if(r%cr)then
           ipos=iskip_cr+(nbyte*twotondim*ncruvar)*int(i-1,8)
           read(14,POS=ipos)cruold
        endif
        ! Create new oct in memory
        igrid=igrid+1
        if(igrid.GT.m%ngridmax)then
           write(*,*)'No more free memory'
           write(*,*)'Increase ngridmax'
           call mdl_abort(mdl)
        end if
        if(igrid==igrid_start)m%head(ilevel)=igrid
        m%tail(ilevel)=igrid
        m%noct(ilevel)=m%noct(ilevel)+1
        m%noct_used=m%noct_used+1

        ! Fill values from files
        m%grid(igrid)%lev=ilevel
        m%grid(igrid)%ckey=ckey
        m%grid(igrid)%refined=refined
        if(r%hydro)then
#ifdef HYDRO
           m%uold(:,:,igrid)=uold(:,:)
#ifdef MHD
           m%bold(:,:,igrid)=bold(:,:)
#endif
#endif
        endif
#ifdef GRAV
        if(r%poisson)then
           m%phi(:,igrid)=phi(:)
           m%f(:,:,igrid)=0d0
           m%f(:,1:ndim,igrid)=f(:,1:ndim)
        else
           m%phi(:,igrid)=0d0
           m%f(:,:,igrid)=0d0
        endif
#endif
        if(r%rt)then
#ifdef DO_RT
           m%rtuold(:,:,igrid)=rtuold(:,:)
#endif
        endif
        if(r%cr)then
#ifdef DO_CR
           m%cruold(:,:,igrid)=cruold(:,:)
#endif
        endif
        ! Set flag1 to preserve refinements
        do ind=1,twotondim
           if(m%grid(igrid)%refined(ind))then
              m%flag1(ind,igrid)=1
           else
              m%flag1(ind,igrid)=0
           endif
        end do

        ! Insert in hash table
        hash_key(0)=ilevel
        hash_key(1:ndim)=ckey
        call hash_setp(m%grid_dict,hash_key,igrid)

        ! Compute Hilbert keys of new octs
        ix(1:ndim)=ckey(1:ndim)
        hk(1:nhilbert)=hilbert_key(ix,ilevel-1)
        m%grid(igrid)%hkey(1:nhilbert)=hk(1:nhilbert)
        bound_key_target(1:nhilbert,g%myid)=hk(1:nhilbert)+one_key
     end do
     close(10)
     if(r%hydro)then
        close(11)
     endif
     if(r%poisson)then
        close(12)
     endif
     if(r%rt)then
        close(13)
     endif
  end do
  if(g%ncpu>1.and..not.r%load_balance)then
     ! Stop if octs of the file lie outside the domain, and keep its bounds
     nout=0
     do igrid=m%head(ilevel),m%tail(ilevel)
        if(gt_keys(m%domain(ilevel)%b(1:nhilbert,g%myid-1),m%grid(igrid)%hkey).or. &
             & ge_keys(m%grid(igrid)%hkey,m%domain(ilevel)%b(1:nhilbert,g%myid)))nout=nout+1
     end do
     if(nout>0)then
        write(*,*)'Error: load_balance=.false. needs files written with load_balance=.false.'
        write(*,*)'Rank ',g%myid,' has ',nout,' octs outside its domain at level ',ilevel
        call mdl_abort(mdl)
     endif
     bound_key_target(1:nhilbert,g%myid)=m%domain(ilevel)%b(1:nhilbert,g%myid)
  endif
  m%ifree=m%noct_used+1

  ! Check that the level is made of complete blocks
  call check_subgrid(s,ilevel)

!!$  !---------------------
!!$  ! Clean and dirty octs
!!$  !---------------------
!!$  m%noct_clean(ilevel)=0
!!$  m%noct_dirty(ilevel)=0
!!$  hash_key(0)=ilevel
!!$  do ioct=m%head(ilevel),m%tail(ilevel)
!!$     clean=.true.
!!$#if NDIM>2
!!$     do k1=-1,1
!!$     hash_key(3)=m%grid(ioct)%ckey(3)+k1
!!$#endif
!!$#if NDIM>1
!!$     do j1=-1,1
!!$     hash_key(2)=m%grid(ioct)%ckey(2)+j1
!!$#endif
!!$     do i1=-1,1
!!$        hash_key(1)=m%grid(ioct)%ckey(1)+i1
!!$        clean=clean.and.hash_is_clean(m%grid_dict,hash_key)
!!$     end do
!!$#if NDIM>1
!!$     end do
!!$#endif
!!$#if NDIM>2
!!$     end do
!!$#endif
!!$     if(clean)then
!!$        m%indx_clean(m%head_clean(ilevel)+m%noct_clean(ilevel))=ioct
!!$        m%noct_clean(ilevel)=m%noct_clean(ilevel)+1
!!$     else
!!$        m%indx_dirty(m%head_dirty(ilevel)+m%noct_dirty(ilevel))=ioct
!!$        m%noct_dirty(ilevel)=m%noct_dirty(ilevel)+1
!!$     endif
!!$  end do

  end associate

end subroutine init_refine_restart
!################################################################
!################################################################
!################################################################
!################################################################
end module init_refine_restart_module
