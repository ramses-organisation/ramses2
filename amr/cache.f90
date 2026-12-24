module cache
  use amr_parameters, only: ndim, twotondim, nhilbert, nsubgrid
  use amr_commons, only: mesh_t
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
  use amr_commons, only: halo_level_t
  use amr_parameters, only: MAXLEVEL
  implicit none
  type(mesh_t)::m
  integer,intent(in)::first
  integer::l,i,base
  integer(kind=8)::key(0:ndim)

  associate(h=>m%halo)
  base=m%ngridmax+m%ncachemax
  do l=first,MAXLEVEL
     if(h%level(l)%first==0)cycle
     key(0)=l
     do i=h%level(l)%first,h%level(l)%known
        key(1:ndim)=m%grid(base+i)%ckey
        call hash_free(m%halo_dict,key)
     end do
     ! Assignment also deallocates the level lists.
     h%level(l)=halo_level_t()
  end do
  if(first==1)then
     h%ready=.false.
     h%known_max=0
  endif
  end associate
end subroutine clear_grid_halo

! Build after redistribution. Lower levels retain their offsets and lists.
subroutine build_grid_halo(mdl,m,capacity,periodic,first,last,debug)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t)::m
  integer::capacity,first,last
  logical::periodic(3)
  logical,intent(in)::debug
#ifndef WITHOUTMPI
  integer::l,ncpu,nr,base,nwork,info
  integer(kind=8),allocatable::keys_out(:,:)
  integer,allocatable::work(:)

  associate(h=>m%halo)
  if(mdl%cache_opened.or.mdl%cache_opened_clump)call mdl_abort(mdl)
  ncpu=mdl_threads(mdl)
  base=m%ngridmax+m%ncachemax
  if(h%ready)call clear_grid_halo(m,first)
  nr=0
  if(first>1)nr=h%level(first-1)%known
  if(last<first)then
     call MPI_ALLREDUCE(nr,h%known_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(debug.and.h%ready)call check_grid_halo(mdl,m,base)
     return
  endif
  if(.not.allocated(h%request))allocate(h%request(2*ncpu))
  nwork=max(1,int(min(int(capacity-nr,8),(3_8**ndim-1)*maxval(m%tail(first:last)-m%head(first:last)+1))))
  allocate(keys_out(ndim,nwork),work(nwork))
  do l=first,last
     call build_halo_level(mdl,m,l,periodic,ncpu,capacity,nr,keys_out,work)
  end do
  deallocate(keys_out,work)
  ! Most keys held by any rank, for the memory report.
  call MPI_ALLREDUCE(h%level(last)%known,h%known_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)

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
  integer::l,i,n,slot
  integer(kind=8)::key(0:ndim)

  n=0
  do l=1,size(m%halo%level)
     associate(a=>m%halo%level(l))
     if(a%first==0)cycle
     key(0)=l
     do i=a%first,a%known
        key(1:ndim)=m%grid(base+i)%ckey
        slot=hash_getp(m%halo_dict,key)
        if(m%grid(base+i)%lev/=l.or.slot/=merge(base+i,-1,i<=a%last))then
           write(*,*)'check_grid_halo: inconsistent halo slot',key,slot,base+i
           call mdl_abort(mdl)
        endif
     end do
     n=n+a%known-a%first+1
     end associate
  end do
  associate(d=>m%halo_dict)
  if(d%total_size-d%nfree-d%nfree_chain/=n)then
     write(*,*)'check_grid_halo: inconsistent key count'
     call mdl_abort(mdl)
  endif
  end associate
end subroutine check_grid_halo

subroutine reserve_halo_buffer(mdl,buf,n,words)
  implicit none
  type(mdl_t)::mdl
  integer,allocatable::buf(:)
  integer::n,words

  if(n>huge(1)/words)call mdl_abort(mdl)
  if(allocated(buf))then
     if(size(buf)>=n*words)return
     deallocate(buf)
  endif
  allocate(buf(n*words))
end subroutine reserve_halo_buffer

! Visit a whole order before moving on. A key shared by several octs
! is entered only at its lowest order.
subroutine collect_halo_keys(m,l,periodic,order,base,cap,work,nout,nreq,truncated)
  implicit none
  type(mesh_t)::m
  integer::l,order,base,cap,work(:),nout,nreq(:)
  logical::periodic(3),truncated
  integer::i,j,d,r,ib,offset(ndim)
  integer(kind=8)::key(0:ndim),hk(nhilbert),corner(ndim),lo(ndim),hi(ndim)

  key(0)=l
  lo=m%box_ckey_min(1:ndim,l)
  hi=m%box_ckey_max(1:ndim,l)
  if(order==1)then
     do i=m%head(l),m%tail(l)
        do j=1,2*ndim
           d=(j+1)/2
           key(1:ndim)=m%grid(i)%ckey
           key(d)=key(d)+merge(-1,1,mod(j,2)==1)
           if(key(d)<lo(d).or.key(d)>=hi(d))then
              if(.not.periodic(d))cycle
              key(d)=merge(hi(d)-1,lo(d),mod(j,2)==1)
           endif
           call add_key()
           if(truncated)return
        end do
     end do
  else
     ! Only the outer shell of a locally owned subgrid can be remote.
     do ib=m%head(l),m%tail(l),nsubgrid**ndim
        corner=(m%grid(ib)%ckey/nsubgrid)*nsubgrid
        do j=0,(nsubgrid+2)**ndim-1
           do d=1,ndim
              offset(d)=mod(j/(nsubgrid+2)**(d-1),nsubgrid+2)-1
           end do
           if(count(offset<0.or.offset>=nsubgrid)/=order)cycle
           key(1:ndim)=lo+modulo(corner+offset-lo,hi-lo)
           call add_key()
           if(truncated)return
        end do
     end do
  endif

contains
  subroutine add_key()
    if(hash_getp(m%grid_dict,key)/=0)return
    if(hash_getp(m%halo_dict,key)/=0)return
    hk=hilbert_key(key(1:ndim),l-1)
    if(m%domain(l)%in_rank(hk))return
    if(nout>=cap)then
       truncated=.true.
       return
    endif
    r=m%domain(l)%get_rank(hk)
    nout=nout+1
    work(nout)=r
    m%grid(base+nout)%lev=l
    m%grid(base+nout)%ckey=key(1:ndim)
    nreq(r)=nreq(r)+1
    call hash_setp(m%halo_dict,key,halo_pending)
  end subroutine add_key
end subroutine collect_halo_keys

subroutine build_halo_level(mdl,m,l,periodic,ncpu,cap,nr,keys_out,work)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t)::m
  integer::l,ncpu,cap,nr,ns
  logical::periodic(3)
  integer(kind=8)::keys_out(:,:),key(0:ndim)
  integer(kind=8),allocatable::keys_in(:,:)
  integer,allocatable::idx(:)
  integer::work(:)
  integer::nreq(ncpu),nin(ncpu),qoff(0:ncpu),ioff(0:ncpu),next(ncpu)
  integer::outgoing(m%halo%order,ncpu),incoming(m%halo%order,ncpu)
  integer::i,j,k,r,nout,nkeys,np,info,base,order
  logical::truncated,local(m%halo%order)

  associate(a=>m%halo%level(l))
  base=m%ngridmax+m%ncachemax
  nout=0
  nreq=0
  truncated=.false.
  key(0)=l
  do order=1,m%halo%order
     if(.not.truncated)then
        call collect_halo_keys(m,l,periodic,order,base+nr,cap-nr,work,nout,nreq,truncated)
     endif
     outgoing(order,:)=nreq
     local(order)=.not.truncated
  end do
  allocate(a%slot(nout))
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
     a%slot(i)=next(r)
     call hash_free(m%halo_dict,key)
  end do

  ! All ranks must agree before transferring keys, including empty ranks.
  order=m%halo%order
  call MPI_ALLTOALL(outgoing,order,MPI_INTEGER,incoming,order,MPI_INTEGER,MPI_COMM_WORLD,info)
  nin=incoming(order,:)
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
  do i=1,nkeys
     key(1:ndim)=keys_in(:,i)
     idx(i)=hash_getp(m%grid_dict,key)
  end do
  ! After grouping, the owner array is free to receive the replies.
  call MPI_ALLTOALLV(idx,nin,ioff,MPI_INTEGER,work,nreq,qoff,MPI_INTEGER,MPI_COMM_WORLD,info)
  deallocate(keys_in)
  np=count(nreq+nin>0)
  allocate(a%peer(np),a%recv(0:np),a%send(0:np),a%index(count(idx(1:nkeys)>0)))
  allocate(a%recv_count(order,np),a%send_count(order,np))
  call MPI_ALLREDUCE(local,a%complete,order,MPI_LOGICAL,MPI_LAND,MPI_COMM_WORLD,info)

  ! Compact in stencil order. The reply positions now hold the slots
  ! in message order. Absent keys have no payload.
  a%first=nr+1
  a%known=nr+nout
  k=a%known
  do i=1,nout
     j=a%slot(i)
     key(1:ndim)=keys_out(:,j)
     if(work(j)>0)then
        nr=nr+1
        m%grid(base+nr)%ckey=key(1:ndim)
        work(j)=base+nr
        call hash_setp(m%halo_dict,key,base+nr)
     else if(work(j)==0)then
        m%grid(base+k)%ckey=key(1:ndim)
        call hash_setp(m%halo_dict,key,-1)
        k=k-1
     else
        call mdl_abort(mdl)
     endif
  end do

  a%recv(0)=0
  a%send(0)=0
  k=0
  ns=0
  np=0
  do r=1,ncpu
     if(nreq(r)+nin(r)==0)cycle
     np=np+1
     a%peer(np)=r
     do order=1,m%halo%order
        a%recv_count(order,np)=count(work(qoff(r-1)+1:qoff(r-1)+outgoing(order,r))>0)
        a%send_count(order,np)=count(idx(ioff(r-1)+1:ioff(r-1)+incoming(order,r))>0)
     end do
     do i=qoff(r-1)+1,qoff(r)
        if(work(i)==0)cycle
        k=k+1
        a%slot(k)=work(i)
     end do
     do i=ioff(r-1)+1,ioff(r)
        if(idx(i)==0)cycle
        ns=ns+1
        a%index(ns)=idx(i)
     end do
     a%recv(np)=k
     a%send(np)=ns
  end do
  a%last=nr
  nr=a%known
  end associate
end subroutine build_halo_level
#endif

! Use the same message for an oct fetched on demand or through the halo.
subroutine exchange_halo(mdl,m,l,order,words,pack,unpack)
  implicit none
  type(mdl_t)::mdl
  type(mesh_t)::m
  integer::l,order,words
  procedure(cache_function)::pack
  procedure(cache_function_unpack)::unpack
#ifndef WITHOUTMPI
  integer,parameter::halo_tag=703
  integer::i,j,n,nmsg,info,r,off
  integer(kind=8)::key(0:ndim)

  associate(h=>m%halo,a=>m%halo%level(l))
  call reserve_halo_buffer(mdl,h%recv_buf,a%last-a%first+1,words)
  call reserve_halo_buffer(mdl,h%send_buf,size(a%index),words)
  nmsg=0
  do r=1,size(a%peer)
     off=a%recv(r-1)
     n=a%recv_count(order,r)
     if(n==0)cycle
     nmsg=nmsg+1
     call MPI_IRECV(h%recv_buf(off*words+1),n*words,MPI_INTEGER,a%peer(r)-1,halo_tag,MPI_COMM_WORLD,h%request(nmsg),info)
  end do
  do r=1,size(a%peer)
     off=a%send(r-1)
     n=a%send_count(order,r)
     if(n==0)cycle
     do i=off+1,off+n
        call pack(m,a%index(i),words,msg_array=h%send_buf((i-1)*words+1:i*words))
     end do
     nmsg=nmsg+1
     call MPI_ISEND(h%send_buf(off*words+1),n*words,MPI_INTEGER,a%peer(r)-1,halo_tag,MPI_COMM_WORLD,h%request(nmsg),info)
  end do
  if(nmsg>0)call MPI_WAITALL(nmsg,h%request,MPI_STATUSES_IGNORE,info)
  key(0)=l
  do r=1,size(a%peer)
     off=a%recv(r-1)
     n=a%recv_count(order,r)
     do i=off+1,off+n
        j=a%slot(i)
        key(1:ndim)=m%grid(j)%ckey
        call unpack(m,j,words,msg_array=h%recv_buf((i-1)*words+1:i*words),hash_key=key)
     end do
  end do
  end associate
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
subroutine close_cache(mdl)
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

  mdl%use_halo=.false.
  mdl%halo_level=0
  if(mdl%halo_only)then
     mdl%halo_only=.false.
     nullify(mdl%m)
     return
  endif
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
  nullify(mdl%m)
  mdl%cache_opened_clump=.false.
  nullify(mdl%c)

  end associate

end subroutine close_cache
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine open_cache(mdl, m, pack_size, pack, unpack, init, flush, combine, bound, halo_level, halo_order)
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
  integer,optional::halo_level,halo_order
  integer::order

#ifndef WITHOUTMPI
  integer::info,icpu
#endif

  mdl%m => m
  if(present(halo_level).and.m%halo%ready)then
     order=m%halo%order
     if(present(halo_order))order=halo_order
     if(order>=1.and.order<=m%halo%order)then
        ! Finish the halo exchange before posting any demand-cache receives.
        associate(a=>m%halo%level(halo_level))
        if(.not.allocated(a%peer))then
           write(*,*)'open_cache: no halo list for level',halo_level
           call mdl_abort(mdl)
        endif
        call exchange_halo(mdl,m,halo_level,order,pack_size,pack,unpack)
        mdl%use_halo=.true.
        mdl%halo_level=halo_level
        ! A complete same-level halo does not cover parent updates.
        mdl%halo_only=a%complete(order).and..not.present(flush)
        end associate
        if(mdl%halo_only)return
     endif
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
