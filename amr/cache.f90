module cache
  use amr_parameters, only: ndim, twotondim, nhilbert, nsubgrid
  use amr_commons, only: mesh_t, halo_level_t
  use clfind_commons, only: clump_t
  use cache_commons
  use hash
  use hilbert
  use mdl_module
#ifndef WITHOUTMPI
  use mpi
#endif

  integer,parameter,private::halo_pending=-2

  type cache_oct
     integer(kind=8),dimension(0:ndim)::key
     integer::igrid
  end type cache_oct

contains
! Release only the occupied slots. Keep the hash storage and exchange buffers.
subroutine clear_grid_halo(m,first)
  use amr_parameters, only: MAXLEVEL
  implicit none
  type(mesh_t)::m
  integer,intent(in)::first
  integer::l
  associate(h=>m%halo)
  do l=first,MAXLEVEL
     call release(h%level(l),l)
  end do
  if(allocated(h%hydro))then
     ! In a mixed run the start of the Hydro workspace can move.
     do l=merge(h%hydro_min,first,h%gravity),ubound(h%hydro,1)
        call release(h%hydro(l),l)
        call release(h%hydro(-l),-l)
     end do
  endif
  if(first==1)then
     h%ready=.false.
     h%known_max=0
  endif
  end associate

contains
  subroutine release(a,tag)
    type(halo_level_t)::a
    integer::tag,i
    integer(kind=8)::key(0:ndim)
    if(a%first==0)return
    key(0)=tag
    do i=a%first,a%known
       key(1:ndim)=m%grid(m%ngridmax+m%ncachemax+i)%ckey
       call hash_free(m%halo_dict,key)
    end do
    a=halo_level_t() ! Also deallocates the list arrays.
  end subroutine release
end subroutine clear_grid_halo

! Gravity gets the original face lists first. The remaining slots hold
! Hydro neighbours and parents, so their offsets can change after remapping.
subroutine build_grid_halo(mdl,m,capacity,periodic,first,last,debug)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t)::m
  integer::capacity,first,last
  logical::periodic(3)
  logical,intent(in)::debug
#ifndef WITHOUTMPI
  integer::l,ncpu,nr,ns,base,nwork,info,start
  integer(kind=8)::nmax
  integer(kind=8),allocatable::keys_out(:,:)
  integer,allocatable::work(:)

  associate(h=>m%halo)
  if(mdl%cache_opened.or.mdl%cache_opened_clump)call mdl_abort(mdl)
  ncpu=mdl_threads(mdl)
  base=m%ngridmax+m%ncachemax
  ! No active or previously allocated level above the refinement.
  if(last<first.and.h%ready.and.allocated(h%hydro))then
     if(first>ubound(h%hydro,1))return
     if(h%hydro(first)%first==0)return
  endif
  if(h%ready)call clear_grid_halo(m,first)
  nr=0
  start=first
  if(allocated(h%hydro).and.h%gravity)start=h%hydro_min
  if(first>1)then
     if(h%gravity)then
        nr=h%level(first-1)%known
     else
        nr=max(h%hydro(first-1)%known,h%hydro(1-first)%known)
     endif
  endif
  if(last<start)then
     call MPI_ALLREDUCE(nr,h%known_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(debug.and.h%ready)call check_grid_halo(mdl,m,base)
     return
  endif
  if(.not.allocated(h%request))allocate(h%request(2*ncpu))
  nmax=maxval(m%tail(start:last)-m%head(start:last)+1)
  if(allocated(h%hydro))then
     nmax=((nmax+nsubgrid**ndim-1)/nsubgrid**ndim)*((nsubgrid+2)**ndim-nsubgrid**ndim)*(ndim+1)
  else
     nmax=nmax*2*ndim
  endif
  nwork=max(1,int(min(int(capacity-nr,8),nmax)))
  allocate(keys_out(ndim,nwork),work(nwork))
  ! Keep the original face lists and their capacity across all gravity levels.
  if(h%gravity)then
     do l=first,last
        call build_halo_level(mdl,m,h%level(l),l,periodic,ncpu,capacity,nr,keys_out,work,.false.)
     end do
  endif
  if(allocated(h%hydro))then
     do l=start,last
        call build_halo_level(mdl,m,h%hydro(l),l,periodic,ncpu,capacity,nr,keys_out,work,.true.)
        if(l>h%hydro_min)call build_halo_level(mdl,m,h%hydro(-l),-l,periodic,ncpu,capacity,nr,keys_out,work,.true.)
     end do
  endif
  deallocate(keys_out,work)
  ! Most keys held by any rank, for the memory report.
  call MPI_ALLREDUCE(nr,h%known_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)

  ! Only one level exchanges values at a time. Keep its workspace between solves.
  nr=0
  ns=0
  if(h%gravity)then
     do l=first,last
        nr=max(nr,h%level(l)%last-h%level(l)%first+1)
        ns=max(ns,size(h%level(l)%index))
     end do
  endif
  call reserve_halo_buffer(h%recv_buf,nr)
  call reserve_halo_buffer(h%send_buf,ns)
  if(debug)call check_grid_halo(mdl,m,base)
  h%ready=.true.
  end associate
#endif
end subroutine build_grid_halo

#ifndef WITHOUTMPI
subroutine check_grid_halo(mdl,m,base)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t),intent(in)::m
  integer,intent(in)::base
  integer::l,n

  n=0
  associate(h=>m%halo)
  do l=1,size(h%level)
     call check(h%level(l),l)
  end do
  if(allocated(h%hydro))then
     do l=lbound(h%hydro,1),ubound(h%hydro,1)
        call check(h%hydro(l),l)
     end do
  endif
  end associate
  associate(d=>m%halo_dict)
  if(d%total_size-d%nfree-d%nfree_chain/=n)then
     write(*,*)'check_grid_halo: inconsistent key count'
     call mdl_abort(mdl)
  endif
  end associate

contains
  subroutine check(a,tag)
    type(halo_level_t),intent(in)::a
    integer::tag,i,slot
    integer(kind=8)::key(0:ndim)
    if(a%first==0)return
    key(0)=tag
    do i=a%first,a%known
       key(1:ndim)=m%grid(base+i)%ckey
       slot=hash_getp(m%halo_dict,key)
       if(m%grid(base+i)%lev/=merge(tag,-tag-1,tag>0).or.slot/=merge(base+i,-1,i<=a%last))then
          write(*,*)'check_grid_halo: inconsistent halo slot',key,slot,base+i
          call mdl_abort(mdl)
       endif
    end do
    n=n+a%known-a%first+1
  end subroutine check
end subroutine check_grid_halo
#endif

subroutine reserve_halo_buffer(buf,n)
  use amr_parameters, only: dp
  implicit none
  real(dp),allocatable::buf(:,:)
  integer::n

  if(allocated(buf))then
     if(size(buf,2)>=n)return
     deallocate(buf)
  endif
  allocate(buf(twotondim,n))
end subroutine reserve_halo_buffer

integer function hydro_halo_fields(parent) result(n)
  implicit none
  logical,intent(in)::parent
  n=nvar
#ifdef GRAV
  n=n+ndim
#endif
  if(.not.parent)n=n+1 ! Refinement flags
end function hydro_halo_fields

#ifndef WITHOUTMPI
subroutine build_halo_level(mdl,m,a,list,periodic,ncpu,cap,nr,keys_out,work,hydro)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t)::m
  type(halo_level_t)::a
  logical::hydro
  integer::list,l,ncpu,cap,nr,ns
  logical::periodic(3)
  integer(kind=8)::keys_out(:,:),key(0:ndim),hk(nhilbert)
  integer(kind=8),allocatable::keys_in(:,:)
  integer,allocatable::idx(:)
  integer::work(:)
  integer,allocatable::outgoing(:,:),incoming(:,:)
  integer::nreq(ncpu),nin(ncpu),qoff(0:ncpu),ioff(0:ncpu),next(ncpu)
  integer::i,j,k,d,r,nout,nkeys,np,info,base,nfield,max_peer
  logical::truncated

  ! List -l belongs to the fine sweep on l, but routes keys using domain(l-1).
  l=merge(list,-list-1,list>0)
  base=m%ngridmax+m%ncachemax
  nout=0
  nreq=0
  truncated=.false.
  if(list<0)then
     ! Put writable face parents first. The rest are only used for interpolation.
     allocate(outgoing(2,ncpu),incoming(2,ncpu))
     call hydro_keys(.true.)
     outgoing(2,:)=nreq
     if(.not.truncated)call hydro_keys(.false.)
  else if(hydro)then
     call hydro_keys(.false.)
  else
     grids: do i=m%head(l),m%tail(l)
        do j=1,2*ndim
           d=(j+1)/2
           key(1:ndim)=m%grid(i)%ckey
           key(d)=key(d)+merge(-1,1,mod(j,2)==1)
           if(key(d)<m%box_ckey_min(d,l).or.key(d)>=m%box_ckey_max(d,l))then
              if(.not.periodic(d))cycle
              key(d)=merge(m%box_ckey_max(d,l)-1,m%box_ckey_min(d,l),mod(j,2)==1)
           endif
           call add_key(key(1:ndim))
           if(truncated)exit grids
        end do
     end do grids
  endif
  key(0)=list
  ! Group Cartesian keys by owner in the same order as gpu_halo_build.
  qoff(0)=0
  do r=1,ncpu
     qoff(r)=qoff(r-1)+nreq(r)
  end do
  next=qoff(0:ncpu-1)
  do i=1,nout
     r=work(i)
     next(r)=next(r)+1
     key(1:ndim)=m%grid(base+nr+i)%ckey
     keys_out(:,next(r))=key(1:ndim)
     call hash_free(m%halo_dict,key)
  end do

  ! All ranks must agree before transferring keys, including empty ranks.
  if(list<0)then
     outgoing(1,:)=nreq
     call MPI_ALLTOALL(outgoing,2,MPI_INTEGER,incoming,2,MPI_INTEGER,MPI_COMM_WORLD,info)
     nin=incoming(1,:)
  else
     call MPI_ALLTOALL(nreq,1,MPI_INTEGER,nin,1,MPI_INTEGER,MPI_COMM_WORLD,info)
  endif
  ! Multiple ranks may need the same oct. Size exports from the requests,
  ! independently of the fixed number of keys stored on the receiving side.
  if(sum(int(nin,8))>huge(1)/max(ndim,twotondim))call mdl_abort(mdl)
  nkeys=sum(nin)
  allocate(keys_in(ndim,max(1,nkeys)),idx(max(1,nkeys)))
  ioff(0)=0
  do r=1,ncpu
     ioff(r)=ioff(r-1)+nin(r)
  end do
  call MPI_ALLTOALLV(keys_out,ndim*nreq,ndim*qoff(0:ncpu-1),MPI_INTEGER8, &
       keys_in,ndim*nin,ndim*ioff(0:ncpu-1),MPI_INTEGER8,MPI_COMM_WORLD,info)
  key(0)=l
  do i=1,nkeys
     key(1:ndim)=keys_in(:,i)
     idx(i)=hash_getp(m%grid_dict,key)
  end do
  ! Parents must exist. Compacting a missing parent would shift the face prefix.
  if(list<0)then
     if(any(idx(1:nkeys)<=0))call mdl_abort(mdl)
     ! Only the owner uses the indices. Every parent is present.
     work(1:nout)=1
  else
     call MPI_ALLTOALLV(idx,nin,ioff,MPI_INTEGER,work,nreq,qoff,MPI_INTEGER,MPI_COMM_WORLD,info)
  endif
  deallocate(keys_in)
  np=count(nreq+nin>0)
  allocate(a%peer(np),a%recv(0:np),a%send(0:np),a%index(count(idx(1:nkeys)>0)))
  if(list<0)allocate(a%return_count(np),a%accept_count(np))
  ! Skip cache synchronisation only for levels fully covered on every rank.
  call MPI_ALLREDUCE(.not.truncated,a%complete,1,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,info)

  ! Compact present keys in peer order. Missing keys need no payload.
  key(0)=list
  a%first=nr+1
  a%known=nr+nout
  k=a%known
  a%recv(0)=0
  a%send(0)=0
  ns=0
  np=0
  max_peer=0
  do r=1,ncpu
     if(nreq(r)+nin(r)==0)cycle
     np=np+1
     a%peer(np)=r
     if(list<0)then
        a%return_count(np)=outgoing(2,r)
        a%accept_count(np)=incoming(2,r)
     endif
     do i=qoff(r-1)+1,qoff(r)
        key(1:ndim)=keys_out(:,i)
        if(work(i)>0)then
           nr=nr+1
           m%grid(base+nr)%ckey=key(1:ndim)
           call hash_setp(m%halo_dict,key,base+nr)
        else if(work(i)==0)then
           m%grid(base+k)%ckey=key(1:ndim)
           call hash_setp(m%halo_dict,key,-1)
           k=k-1
        else
           write(*,*)'build_halo_level: invalid owner reply',key,work(i)
           call mdl_abort(mdl)
        endif
     end do
     do i=ioff(r-1)+1,ioff(r)
        if(idx(i)==0)cycle
        ns=ns+1
        a%index(ns)=idx(i)
     end do
     a%recv(np)=nr-a%first+1
     a%send(np)=ns
     max_peer=max(max_peer,a%recv(np)-a%recv(np-1),a%send(np)-a%send(np-1))
  end do
  a%last=nr
  nr=a%known

  ! Buffer offsets count columns, MPI counts elements per peer.
  if(allocated(m%halo%hydro))then
     nfield=hydro_halo_fields(list<0)
     if(max(ns,a%last-a%first+1)>huge(1)/nfield.or.max_peer>huge(1)/nfield/twotondim)then
        write(*,*)'build_halo_level: Hydro halo too large for list',list
        call mdl_abort(mdl)
     endif
  endif

contains
  subroutine add_key(x)
    integer(kind=8),intent(in)::x(ndim)
    integer(kind=8)::q(0:ndim)
    q(0)=l
    q(1:ndim)=x
    if(hash_getp(m%grid_dict,q)/=0)return
    q(0)=list
    if(hash_getp(m%halo_dict,q)/=0)return
    hk=hilbert_key(x,l-1)
    if(m%domain(l)%in_rank(hk))return
    if(nr+nout>=cap)then
       truncated=.true.
       return
    endif
    r=m%domain(l)%get_rank(hk)
    nout=nout+1
    work(nout)=r
    m%grid(base+nr+nout)%lev=l
    m%grid(base+nr+nout)%ckey=x
    nreq(r)=nreq(r)+1
    call hash_setp(m%halo_dict,q,halo_pending)
  end subroutine add_key

  subroutine hydro_keys(faces)
    logical,intent(in)::faces
    integer::lev,ib,jb,axis,side,outer
    integer(kind=8)::corner(ndim),q(0:ndim),x(ndim),lo(ndim),width(ndim)
    integer::offset(ndim)
    lev=abs(list)
    lo=m%box_ckey_min(1:ndim,lev)
    width=m%box_ckey_max(1:ndim,lev)-lo
    q(0)=lev
    ! Match the one-oct shell gathered by godfine1, including corners.
    do ib=m%head(lev),m%tail(lev),nsubgrid**ndim
       corner=(m%grid(ib)%ckey/nsubgrid)*nsubgrid
       do jb=0,(nsubgrid+2)**ndim-1
          do axis=1,ndim
             offset(axis)=mod(jb/(nsubgrid+2)**(axis-1),nsubgrid+2)-1
          end do
          outer=count(offset<0.or.offset>=nsubgrid)
          if(outer==0.or.(faces.and.outer/=1))cycle
          if(list>0.and.m%halo%gravity.and.outer==1)cycle
          q(1:ndim)=lo+modulo(corner+offset-lo,width)
          if(list>0)then
             call add_key(q(1:ndim))
          else
             ! Only missing children need the parent interpolation stencil.
             if(hash_getp(m%grid_dict,q)>0)cycle
             if(hash_getp(m%halo_dict,q)>0)cycle
             if(faces.or.outer>1)call add_key(q(1:ndim)/2)
             ! Of the two neighbours along each axis, one shares q's parent.
             if(.not.faces)then
                do axis=1,ndim
                   x=q(1:ndim)
                   side=merge(-1,1,mod(x(axis),2_8)==0)
                   x(axis)=lo(axis)+modulo(x(axis)+side-lo(axis),width(axis))
                   call add_key(x/2)
                end do
             endif
          endif
          if(truncated)return
       end do
    end do
  end subroutine hydro_keys
end subroutine build_halo_level
#endif

! Exchange a scalar field or a strided component slice of the mesh.
subroutine update_grid_halo(h,l,base,field)
  use amr_commons, only: halo_t
  use amr_parameters, only: dp
  implicit none
  type(halo_t)::h
  integer::l,base
  real(dp),intent(inout)::field(:,:)
#ifndef WITHOUTMPI
  integer::i

  associate(a=>h%level(l))
  call exchange_halo(a%peer,a%recv,a%send,h%recv_buf,h%send_buf,1,h%request,field=field,index=a%index)
  do i=a%first,a%last
     field(1:twotondim,base+i)=h%recv_buf(1:twotondim,i-a%first+1)
  end do
  end associate
#endif
end subroutine update_grid_halo

! Swap offsets and buffers for the return trip.
subroutine exchange_halo(peer,recv,send,recv_buf,send_buf,nfield,request,nrecv,nsend,field,index)
  use amr_parameters, only: dp
  implicit none
  integer,intent(in)::peer(:),recv(0:),send(0:),nfield
  integer::request(:)
  integer,optional::nrecv(:),nsend(:),index(:)
  real(dp),optional,intent(in)::field(:,:)
  real(dp)::recv_buf(twotondim,*),send_buf(twotondim,*)
#ifndef WITHOUTMPI
  integer,parameter::halo_tag=703,real_type=merge(MPI_REAL,MPI_DOUBLE_PRECISION,dp==kind(1.e0))
  integer::i,n,nmsg,info,r,off

  nmsg=0
  do r=1,size(peer)
     off=recv(r-1)
     n=recv(r)-off
     if(present(nrecv))n=nrecv(r)
     if(n==0)cycle
     nmsg=nmsg+1
     call MPI_IRECV(recv_buf(1,off*nfield+1),n*nfield*twotondim,real_type,peer(r)-1,halo_tag,MPI_COMM_WORLD,request(nmsg),info)
  end do
  do r=1,size(peer)
     off=send(r-1)
     n=send(r)-off
     if(present(nsend))n=nsend(r)
     if(n==0)cycle
     ! Start scalar sends as soon as each peer's values are ready.
     if(present(field))then
        do i=off+1,off+n
           send_buf(:,i)=field(1:twotondim,index(i))
        end do
     endif
     nmsg=nmsg+1
     call MPI_ISEND(send_buf(1,off*nfield+1),n*nfield*twotondim,real_type,peer(r)-1,halo_tag,MPI_COMM_WORLD,request(nmsg),info)
  end do
  if(nmsg>0)call MPI_WAITALL(nmsg,request,MPI_STATUSES_IGNORE,info)
#endif
end subroutine exchange_halo

!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine get_tile(m,igrid,tile,ntile)
  implicit none
  type(mesh_t)::m
  integer,intent(in)::igrid
  type(cache_oct),dimension(1:ntilemax),intent(out)::tile
  integer,intent(out)::ntile

  integer::ilevel,itile,ipos,i

  ilevel=m%grid(igrid)%lev
  if(igrid.GE.m%head(ilevel).and.igrid.LE.m%tail(ilevel))then
     itile=(igrid-m%head(ilevel))/ntilemax
     ntile=MIN(m%tail(ilevel)-itile*ntilemax-m%head(ilevel)+1,ntilemax)
     do i=1,ntile
        ipos=m%head(ilevel)+itile*ntilemax+i-1
        tile(i)%key(0)=ilevel
        tile(i)%key(1:ndim)=m%grid(ipos)%ckey(1:ndim)
        tile(i)%igrid=ipos
     end do
  else
     ntile=1
     tile(1)%key(0)=ilevel
     tile(1)%key(1:ndim)=m%grid(igrid)%ckey(1:ndim)
     tile(1)%igrid=igrid
  endif

end subroutine get_tile
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine close_cache(mdl,flush_halo)
  implicit none
  type(mdl_t)::mdl
  procedure(halo_function),optional::flush_halo

  ! With a partial halo, finish servicing demand requests before waiting
  ! for peers in the reverse exchange. A full halo needs no cache barrier.
  if(.not.mdl%halo_only)call drain_cache(mdl)
  if(mdl%halo_parent)then
     if(.not.present(flush_halo))call mdl_abort(mdl)
     call flush_halo(mdl%m,mdl%halo_level)
  endif
  mdl%halo_parent=.false.
  mdl%use_halo=.false.
  mdl%halo_only=.false.
  mdl%halo_level=0
  nullify(mdl%m)
end subroutine close_cache

subroutine drain_cache(mdl)
  implicit none
  type(mdl_t)::mdl
  !
  ! This routine closes all cache operations.
  ! It purges all remaining flush messages.
  !
  integer::icache,igrid,ipeak
  integer(kind=8),dimension(0:ndim)::hash_child
#ifndef WITHOUTMPI
  integer::info,icpu,ibuf,iskip
  integer::send_flush_id,send_flush_id_clump,nflush
  integer::close_id
  integer::i,ilevel,child,flush_guard,flush_clump_guard
  integer::local_peak_id
  integer(kind=8)::global_peak_id
  integer(kind=8),dimension(1:ndim)::ix
  integer(kind=8),dimension(1:nhilbert)::hk
  integer,dimension(MPI_STATUS_SIZE)::reply_status,request_status,flush_status
  integer,dimension(MPI_STATUS_SIZE)::reply_status_clump,request_status_clump,flush_status_clump
  logical::flush_cancelled,flush_clump_cancelled
#endif

  associate(m=>mdl%m,c=>mdl%c)

  ! EMPTY AND CLEAN THE GRID CACHE
  if(mdl%cache_opened)then
     do icache=1,m%ncache
        igrid=m%ngridmax+icache
        m%locked(icache)=.false.
        if(m%occupied(icache))call destage(mdl,igrid)
        m%occupied(icache)=.false.
        m%dirty(icache)=.false.
        m%ghost_parent_grid(icache)=0
        m%ghost_parent_cell(icache)=0
     end do
     m%free_cache=1
     m%ncache=0
     m%nlocked=0
     do icache=1,m%nnull
        if(m%occupied_null(icache))then
           hash_child(0)=m%lev_null(icache)
           hash_child(1:ndim)=m%ckey_null(1:ndim,icache)
           call hash_free(m%grid_dict,hash_child)
        endif
        m%occupied_null(icache)=.false.
     end do
     m%free_null=1
     m%nnull=0
  endif

  ! EMPTY AND CLEAN THE CLUMP CACHE
  if(mdl%cache_opened_clump)then
     do icache=1,c%ncache
        ipeak=c%npeak+icache
        c%locked(icache)=.false.
        if(c%occupied(icache))call destage_clump(mdl,ipeak)
        c%occupied(icache)=.false.
        c%dirty(icache)=.false.
     end do
     c%free_cache=1
     c%ncache=0
  endif

#ifndef WITHOUTMPI

  if(mdl%cache_opened)then
     ! COMPLETE THE LAST GRID FLUSH
     do icpu=1,mdl_threads(mdl)
        ibuf=mdl%cpu2buf_flush(icpu)
        if(ibuf>0)then
           iskip=1
           nflush=mdl%send_flush(ibuf)%array(iskip)
           if(nflush>0)then
              ! Post send
              call MPI_ISSEND(mdl%send_flush(ibuf)%array(iskip),mdl%size_flush_array,MPI_INTEGER,icpu-1,flush_tag,MPI_COMM_WORLD,send_flush_id,info)
              ! While waiting for completion, check on incoming messages and perform actions
              call check_mail(mdl,send_flush_id)
              mdl%send_flush(ibuf)%array(iskip)=0
           endif
        endif
     end do
  endif

  if(mdl%cache_opened_clump)then
     ! COMPLETE THE LAST CLUMP FLUSH
     do icpu=1,mdl_threads(mdl)
        ibuf=mdl%cpu2buf_flush_clump(icpu)
        if(ibuf>0)then
           iskip=1
           nflush=mdl%send_flush_clump(ibuf)%array(iskip)
           if(nflush>0)then
              ! Post send
              call MPI_ISSEND(mdl%send_flush_clump(ibuf)%array(iskip),mdl%size_flush_array_clump,MPI_INTEGER,icpu-1,flush_tag_clump,MPI_COMM_WORLD,send_flush_id_clump,info)
              ! While waiting for completion, check on incoming messages and perform actions
              call check_mail(mdl,send_flush_id_clump)
              mdl%send_flush_clump(ibuf)%array(iskip)=0
           endif
        endif
     end do
  endif

  ! Wait for all ranks to complete their flush, serving their requests meanwhile
  call MPI_IBARRIER(mdl%close_comm,close_id,info)
  call check_mail(mdl,close_id)
  call check_mail(mdl,MPI_REQUEST_NULL)

  ! Finally CANCEL THE 2 GRID RECV
  if(mdl%cache_opened)then

     call MPI_CANCEL(mdl%request_id,info)
     call MPI_WAIT(mdl%request_id,request_status,info)

     flush_guard=0
     do
        call MPI_CANCEL(mdl%flush_id,info)
        call MPI_WAIT(mdl%flush_id,flush_status,info)
        call MPI_TEST_CANCELLED(flush_status,flush_cancelled,info)
        if(flush_cancelled)exit

        ! Cancellation failed: a flush message was matched and received.
        ! Process it before reposting a receive and trying to close again.
        if(mdl%combiner_rule.eq.COMBINER_EXIST)then
           iskip=1
           nflush=mdl%recv_flush_array(iskip)
           iskip=iskip+1

           do i=1,nflush
              ilevel=mdl%recv_flush_array(iskip)
              hash_child(0)=ilevel
              hash_child(1:ndim)=mdl%recv_flush_array(iskip+1:iskip+ndim)
              iskip=iskip+ndim+1
              child=hash_getp(m%grid_dict,hash_child)
              if(child>0)then
                 call unpack_flush%proc(m,child,mdl%size_msg_array, &
                      mdl%recv_flush_array(iskip:iskip+mdl%size_msg_array-1),hash_child)
              endif
              iskip=iskip+mdl%size_msg_array
           end do
        endif

        if(mdl%combiner_rule.eq.COMBINER_CREATE)then
           iskip=1
           nflush=mdl%recv_flush_array(iskip)
           iskip=iskip+1

           do i=1,nflush
              ilevel=mdl%recv_flush_array(iskip)
              hash_child(0)=ilevel
              hash_child(1:ndim)=mdl%recv_flush_array(iskip+1:iskip+ndim)
              iskip=iskip+ndim+1

              if(hash_getp(m%grid_dict,hash_child)<=0)then
                 ix(1:ndim)=hash_child(1:ndim)
                 hk(1:nhilbert)=hilbert_key(ix,ilevel-1)

                 child=m%ifree
                 m%ifree=m%ifree+1
                 if(m%ifree.GT.m%ngridmax)then
                    write(*,*)'No more free memory'
                    if(m%multigrid)then
                       write(*,*)'in multigrid'
                       write(*,*)'Increase ngridmax_mg'
                    else
                       write(*,*)'Increase ngridmax'
                    endif
                    call mdl_abort(mdl)
                 endif
                 m%grid(child)%hkey(1:nhilbert)=hk(1:nhilbert)
                 m%flag1(1:twotondim,child)=0
                 m%flag2(1:twotondim,child)=0
                 call hash_setp(m%grid_dict,hash_child,child)

                 call unpack_flush%proc(m,child,mdl%size_msg_array, &
                      mdl%recv_flush_array(iskip:iskip+mdl%size_msg_array-1),hash_child)
              endif

              iskip=iskip+mdl%size_msg_array
           end do
        endif

        call MPI_IRECV(mdl%recv_flush_array,mdl%size_flush_array,MPI_INTEGER, &
             MPI_ANY_SOURCE,flush_tag,MPI_COMM_WORLD,mdl%flush_id,info)

        flush_guard=flush_guard+1
        if(flush_guard>100000)then
           write(*,'(A,I0)')'CACHE_CLOSE_FLUSH_DRAIN_GUARD rank=',mdl_self(mdl)
           call mdl_abort(mdl)
        endif
     end do

     ! Test to free memory in corresponding MPI buffer
     do icpu=1,mdl_threads(mdl)
        call MPI_WAIT(mdl%reply_id(icpu),reply_status,info)
     end do

     ! Reset cpu mapping to flush and fetch buffers
     do icpu=1,mdl_threads(mdl)
        mdl%cpu2buf_fetch(icpu)=0
        mdl%cpu2buf_flush(icpu)=0
     end do
     mdl%ibuffer_fetch=0
     mdl%ibuffer_flush=0
  endif

  ! Finally CANCEL THE 2 CLUMP RECV
  if(mdl%cache_opened_clump)then

     call MPI_CANCEL(mdl%request_id_clump,info)
     call MPI_WAIT(mdl%request_id_clump,request_status_clump,info)

     flush_clump_guard=0
     do
        call MPI_CANCEL(mdl%flush_id_clump,info)
        call MPI_WAIT(mdl%flush_id_clump,flush_status_clump,info)
        call MPI_TEST_CANCELLED(flush_status_clump,flush_clump_cancelled,info)
        if(flush_clump_cancelled)exit

        ! Cancellation failed: a clump flush was received and must be applied.
        iskip=1
        nflush=mdl%recv_flush_array_clump(iskip)
        iskip=iskip+1
        do i=1,nflush
           global_peak_id=transfer(mdl%recv_flush_array_clump(iskip:iskip+1),global_peak_id)
           iskip=iskip+2
           local_peak_id=int(global_peak_id-c%npeak_cum(mdl_self(mdl)-1),kind=4)
           call unpack_flush_clump%proc(c,local_peak_id,mdl%size_msg_array_clump, &
                mdl%recv_flush_array_clump(iskip:iskip+mdl%size_msg_array_clump-1))
           iskip=iskip+mdl%size_msg_array_clump
        end do

        call MPI_IRECV(mdl%recv_flush_array_clump,mdl%size_flush_array_clump,MPI_INTEGER, &
             MPI_ANY_SOURCE,flush_tag_clump,MPI_COMM_WORLD,mdl%flush_id_clump,info)

        flush_clump_guard=flush_clump_guard+1
        if(flush_clump_guard>100000)then
           write(*,'(A,I0)')'CACHE_CLOSE_CLUMP_FLUSH_DRAIN_GUARD rank=',mdl_self(mdl)
           call mdl_abort(mdl)
        endif
     end do

     ! Test to free memory in corresponding MPI buffer
     do icpu=1,mdl_threads(mdl)
        call MPI_WAIT(mdl%reply_id_clump(icpu),reply_status_clump,info)
     end do

     ! Reset cpu mapping to flush and fetch buffers
     do icpu=1,mdl_threads(mdl)
        mdl%cpu2buf_fetch_clump(icpu)=0
        mdl%cpu2buf_flush_clump(icpu)=0
     end do
     mdl%ibuffer_fetch_clump=0
     mdl%ibuffer_flush_clump=0
  endif

  ! Barrier to prevent interference with the next cache
  call MPI_BARRIER(MPI_COMM_WORLD,info)
#endif

  mdl%cache_opened=.false.
  mdl%cache_opened_clump=.false.
  nullify(mdl%c)

  end associate

end subroutine drain_cache
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine open_cache(mdl, m, pack_size, pack, unpack, init, flush, combine, bound, level, update_halo, hydro_halo)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t),target::m
  integer::pack_size
  procedure(cache_function_unpack),optional::unpack
  procedure(cache_function),optional::pack
  procedure(cache_function),optional::flush
  procedure(cache_function_init),optional::init
  procedure(cache_function_unpack),optional::combine
  procedure(cache_function_bound),optional::bound
  integer,optional::level
  procedure(halo_function),optional::update_halo,hydro_halo

#ifndef WITHOUTMPI
  integer::info,icpu
#endif

  mdl%m => m
  if((present(update_halo).or.present(hydro_halo)).neqv.present(level))call mdl_abort(mdl)
  if(m%halo%ready.and.present(level))then
     associate(h=>m%halo)
     if(present(hydro_halo).and.allocated(h%hydro))then
        if(.not.allocated(h%hydro(level)%peer))call mdl_abort(mdl)
        call hydro_halo(m,level)
        mdl%halo_parent=level>h%hydro_min
        mdl%halo_only=h%hydro(level)%complete
        if(h%gravity)mdl%halo_only=mdl%halo_only.and.h%level(level)%complete
        if(mdl%halo_parent)mdl%halo_only=mdl%halo_only.and.h%hydro(-level)%complete
        mdl%use_halo=.true.
     else if(present(update_halo))then
        if(.not.allocated(h%level(level)%peer))then
           write(*,*)'open_cache: no halo list for level',level
           call mdl_abort(mdl)
        endif
        call update_halo(m,level)
        mdl%use_halo=.true.
        mdl%halo_only=h%level(level)%complete
     endif
     if(mdl%use_halo)mdl%halo_level=level
     if(mdl%halo_only)return
     end associate
  endif
  mdl%size_msg_array = pack_size

  pack_fetch%proc => null()
  init_flush%proc => null()
  pack_flush%proc => null()
  init_bound%proc => null()
  unpack_fetch%proc => null()
  unpack_flush%proc => null()
  if (present(pack))      pack_fetch%proc => pack
  if (present(init))      init_flush%proc => init
  if (present(flush))     pack_flush%proc => flush
  if (present(bound))     init_bound%proc => bound
  if (present(unpack))  unpack_fetch%proc => unpack
  if (present(combine)) unpack_flush%proc => combine

  mdl%cache_opened=.true.

#ifndef WITHOUTMPI
  do icpu=1,mdl_threads(mdl)
     mdl%reply_id(icpu)=MPI_REQUEST_NULL
  end do

  mdl%mail_counter=0

  if (.not.present(init) .and. present(flush)) then
     mdl%combiner_rule = COMBINER_CREATE
  else
     mdl%combiner_rule = COMBINER_EXIST
  end if
  mdl%size_request_array=1+ndim
  mdl%size_flush_array=1+(1+ndim+mdl%size_msg_array)*nflushmax
  mdl%size_fetch_array=2+(1+ndim+mdl%size_msg_array)*ntilemax

  ! Set communication counters to zero
  do icpu=1,mdl%nbuffer_flush
     mdl%send_flush(icpu)%array(1)=0
  end do

  ! Post the first RECV for request
  call MPI_IRECV(mdl%recv_request_array,mdl%size_request_array,MPI_INTEGER,MPI_ANY_SOURCE,request_tag,MPI_COMM_WORLD,mdl%request_id,info)

  ! Post the first RECV for flush
  call MPI_IRECV(mdl%recv_flush_array,mdl%size_flush_array,MPI_INTEGER,MPI_ANY_SOURCE,flush_tag,MPI_COMM_WORLD,mdl%flush_id,info)
#endif

end subroutine open_cache
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine open_cache_clump(mdl, c, pack_size, pack, unpack, init, flush, combine)
  implicit none
  type(mdl_t)::mdl
  type(clump_t),target::c
  integer::pack_size
  procedure(cache_function_clump),optional::pack
  procedure(cache_function_unpack_clump),optional::unpack
  procedure(cache_function_clump),optional::flush
  procedure(cache_function_init_clump),optional::init
  procedure(cache_function_unpack_clump),optional::combine

#ifndef WITHOUTMPI
  integer::info,icpu
#endif

  mdl%size_msg_array_clump = pack_size

  mdl%c => c

  pack_fetch_clump%proc => null()
  unpack_fetch_clump%proc => null()
  init_flush_clump%proc => null()
  pack_flush_clump%proc => null()
  unpack_flush_clump%proc => null()
  if (present(pack))      pack_fetch_clump%proc => pack
  if (present(unpack))  unpack_fetch_clump%proc => unpack
  if (present(init))      init_flush_clump%proc => init
  if (present(flush))     pack_flush_clump%proc => flush
  if (present(combine)) unpack_flush_clump%proc => combine

  mdl%cache_opened_clump = .true.

#ifndef WITHOUTMPI
  do icpu=1,mdl_threads(mdl)
     mdl%reply_id_clump(icpu)=MPI_REQUEST_NULL
  end do

  mdl%mail_counter=0

  mdl%size_request_array_clump=2
  mdl%size_flush_array_clump=1+(2+mdl%size_msg_array_clump)*nflushmax
  mdl%size_fetch_array_clump=2+(2+mdl%size_msg_array_clump)*ntilemax

  ! Set communication counters to zero
  do icpu=1,mdl%nbuffer_flush_clump
     mdl%send_flush_clump(icpu)%array(1)=0
  end do

  ! Post the first RECV for request
  call MPI_IRECV(mdl%recv_request_array_clump,mdl%size_request_array_clump,MPI_INTEGER,MPI_ANY_SOURCE,request_tag_clump,MPI_COMM_WORLD,mdl%request_id_clump,info)

  ! Post the first RECV for flush
  call MPI_IRECV(mdl%recv_flush_array_clump,mdl%size_flush_array_clump,MPI_INTEGER,MPI_ANY_SOURCE,flush_tag_clump,MPI_COMM_WORLD,mdl%flush_id_clump,info)
#endif

end subroutine open_cache_clump
!##############################################################
!##############################################################
!##############################################################
!##############################################################
end module cache
