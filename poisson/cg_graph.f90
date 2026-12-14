module poisson_graph_module
#if defined(GRAV) && NDIM == 3 && !defined(_CUDA) && !defined(_METAL)
  use amr_parameters,only:ndim,twondim
  use iso_fortran_env,only:int64
  use iso_c_binding,only:c_int,c_double
  use ramses_commons,only:ramses_t,pst_t
  use mdl_module,only:mdl_abort,mdl_send_request,mdl_get_reply,mdl_self,mdl_threads
  use mdl_parameters
#ifndef WITHOUTMPI
  use mpi
#endif
#endif
  implicit none
  private
#if defined(GRAV) && NDIM == 3 && !defined(_CUDA) && !defined(_METAL)
  public::r_build_cg_graph,r_destroy_cg_graph,r_step_cg_graph_A,r_step_cg_graph_B
  public::cg_graph_step_t,CG_GRAPH_STEP_WORDS
  type,bind(C)::cg_graph_step_t
     integer(c_int)::level,update
     real(c_double)::coefficient
  end type
  integer,parameter::CG_GRAPH_STEP_WORDS=storage_size(cg_graph_step_t(0,0,0d0))/32
  ! Signed neighbors index either owned octs (>0) or remote halo slots (<0).
  ! A missing oct (0) contributes zero to the correction, not to the physical boundary potential.
  type graph_plan_t
     logical::active=.false.,busy=.false.
     logical::use_threads=.true.
     integer::level=0,head=0,tail=-1,nowned=0,noct_used=0
     integer::rank=0,nrank=0,nghost=0,nexport=0,comm=-1
     integer::nrecv_peer=0,nsend_peer=0
     integer::box_min(3)=0,box_max(3)=0
     integer(int64)::stamp(7)=0_int64,steps(2)=0_int64,global_octs=0_int64
     integer,allocatable::neighbor(:,:),owned_key(:,:)
     integer(int64),allocatable::ghost_key(:,:)
     integer,allocatable::ghost_owner(:),ghost_hash(:),ghost_slot(:),send_index(:)
     integer,allocatable::recv_peer(:),recv_count(:),recv_disp(:)
     integer,allocatable::send_peer(:),send_count(:),send_disp(:),requests(:)
     real(kind=8),allocatable::recv_value(:,:),send_value(:,:)
  end type
  type key_packet_t
     integer,allocatable::words(:)
  end type
  ! Each rank owns one plan from the build service through the end of this level solve.
  type(graph_plan_t),save,asynchronous::plan
#endif
contains
#if defined(GRAV) && NDIM == 3 && !defined(_CUDA) && !defined(_METAL)
  subroutine graph_require(s,okay,where)
    type(ramses_t),intent(in)::s
    logical,intent(in)::okay
    character(len=*),intent(in)::where
    if(okay)return
    write(*,'(A,I0,A,I0,2A)')'CG_GRAPH_ERROR rank=',s%g%myid,' level=',plan%level,' ',trim(where)
    call mdl_abort(s%mdl)
  end subroutine

  function graph_stamp(s,level)result(stamp)
    type(ramses_t),intent(in)::s
    integer,intent(in)::level
    integer(int64)::stamp(7)
    stamp=[transfer(s%g%t,0_int64),transfer(s%g%aexp,0_int64), &
         transfer(s%g%dtnew(level),0_int64),transfer(s%g%dtold(level-1),0_int64), &
         transfer(s%g%rho_tot,0_int64),transfer(s%g%omega_m,0_int64),transfer(s%r%boxlen,0_int64)]
  end function

  subroutine graph_check(s,level)
    type(ramses_t),intent(in)::s
    integer,intent(in)::level
    call graph_require(s,plan%active.and..not.plan%busy,'inactive or busy plan')
    call graph_require(s,level==plan%level,'level changed')
    call graph_require(s,s%m%head(level)==plan%head.and.s%m%tail(level)==plan%tail,'owned interval changed')
    call graph_require(s,s%m%noct_used==plan%noct_used,'owned mesh count changed')
    call graph_require(s,int(s%m%noct_tot(level),int64)==plan%global_octs,'global level count changed')
    call graph_require(s,all(graph_stamp(s,level)==plan%stamp),'time or physical context changed')
    call graph_require(s,all([int(s%g%nstep,int64),int(s%g%nstep_coarse,int64)]==plan%steps),'step changed')
    call graph_require(s,all(s%m%box_ckey_min(1:3,level)==plan%box_min),'lower box changed')
    call graph_require(s,all(s%m%box_ckey_max(1:3,level)==plan%box_max),'upper box changed')
    call graph_require(s,all(s%r%periodic(1:3)),'nonperiodic physical boundary unsupported')
  end subroutine

#ifndef WITHOUTMPI
  subroutine graph_mpi_check(s,info,where)
    type(ramses_t),intent(in)::s
    integer,intent(in)::info
    character(len=*),intent(in)::where
    call graph_require(s,info==MPI_SUCCESS,where)
  end subroutine
#endif

  pure function graph_hash(key)result(value)
    integer(int64),intent(in)::key(3)
    integer(int64)::value
    value=ieor(key(1),shiftl(key(2),21))
    value=ieor(value,shiftl(key(3),42))
    value=ieor(value,shiftr(value,33))
    value=ieor(value,shiftl(value,13))
    value=ieor(value,shiftr(value,17))
  end function

  integer function graph_ghost_find(key)result(id)
    integer(int64),intent(in)::key(3)
    integer::slot,trial,n
    id=0
    n=size(plan%ghost_hash)
    slot=1+int(iand(graph_hash(key),int(n-1,int64)))
    do trial=1,n
       id=plan%ghost_hash(slot)
       if(id==0)return
       if(all(plan%ghost_key(:,id)==key))return
       slot=slot+1
       if(slot>n)slot=1
    enddo
    id=0
  end function

  subroutine graph_rehash(s)
    type(ramses_t),intent(in)::s
    integer,allocatable::table(:)
    integer::n,id,slot,io
    call graph_require(s,size(plan%ghost_hash)<=huge(0)/2,'ghost hash overflow')
    n=2*size(plan%ghost_hash)
    allocate(table(n),stat=io)
    call graph_require(s,io==0,'ghost hash allocation')
    table=0
    do id=1,plan%nghost
       slot=1+int(iand(graph_hash(plan%ghost_key(:,id)),int(n-1,int64)))
       do while(table(slot)/=0)
          slot=slot+1
          if(slot>n)slot=1
       enddo
       table(slot)=id
    enddo
    call move_alloc(table,plan%ghost_hash)
  end subroutine

  integer function graph_ghost_add(s,key,owner)result(id)
    type(ramses_t),intent(in)::s
    integer(int64),intent(in)::key(3)
    integer,intent(in)::owner
    integer(int64),allocatable::keys(:,:)
    integer,allocatable::owners(:)
    integer::n,slot,io
    id=graph_ghost_find(key)
    if(id>0)then
       call graph_require(s,plan%ghost_owner(id)==owner,'remote owner changed during setup')
       return
    endif
    call graph_require(s,int(plan%nghost,int64)+1_int64<=int(huge(0)/8,int64),'ghost count overflow')
    if(plan%nghost>=size(plan%ghost_hash)/2)call graph_rehash(s)
    if(plan%nghost==size(plan%ghost_owner))then
       call graph_require(s,size(plan%ghost_owner)<=huge(0)/2,'ghost storage overflow')
       n=2*size(plan%ghost_owner)
       allocate(keys(3,n),owners(n),stat=io)
       call graph_require(s,io==0,'ghost storage allocation')
       keys(:,1:plan%nghost)=plan%ghost_key(:,1:plan%nghost)
       owners(1:plan%nghost)=plan%ghost_owner(1:plan%nghost)
       call move_alloc(keys,plan%ghost_key)
       call move_alloc(owners,plan%ghost_owner)
    endif
    id=plan%nghost+1
    plan%nghost=id
    plan%ghost_key(:,id)=key
    plan%ghost_owner(id)=owner
    n=size(plan%ghost_hash)
    slot=1+int(iand(graph_hash(key),int(n-1,int64)))
    do while(plan%ghost_hash(slot)/=0)
       slot=slot+1
       if(slot>n)slot=1
    enddo
    plan%ghost_hash(slot)=id
  end function

  recursive subroutine r_build_cg_graph(pst,level,input_size)
    type(pst_t)::pst
    integer,VALUE::input_size
    integer::level,rID
    call graph_require(pst%s,input_size==1,'sparse build protocol')
    if(pst%nLower>0)then
       rID=mdl_send_request(pst%s%mdl,MDL_BUILD_CG_GRAPH,pst%iUpper+1,input_size,0,level)
       call r_build_cg_graph(pst%pLower,level,input_size)
       call mdl_get_reply(pst%s%mdl,rID,0)
    else
       call build_cg_graph(pst%s,level)
    endif
  end subroutine

  subroutine build_cg_graph(s,level)
    use multigrid_fine_coarse,only:pack_fetch_phi,unpack_fetch_phi
    use cache,only:open_cache,close_cache
    use cache_commons,only:msg_small_realdp
    use nbors_utils,only:get_grid
    use hash,only:hash_getp
    type(ramses_t)::s
    integer,intent(in)::level
    type(msg_small_realdp)::dummy
    integer(int64)::key(0:ndim),total,ngrid
    integer,parameter::shift(3,6)=reshape([-1,0,0,1,0,0,0,-1,0,0,1,0,0,0,-1,0,0,1],[3,6])
    integer::i,j,d,grid,child,cache_id,owner,id,io,p,pos,base
#ifndef WITHOUTMPI
    integer::rank,info
#ifdef _OPENMP
    integer::thread_support
#endif
#endif
    integer::nrecv,nsend,nreq,recvpos,sendpos
    integer,allocatable::need(:),incoming(:),need_disp(:),incoming_disp(:),cursor(:)
    integer,allocatable,asynchronous::requested_key(:),incoming_key(:)
    call graph_require(s,.not.plan%active.and..not.plan%busy,'plan already exists')
    call graph_require(s,level>s%r%levelmin.and.level<=s%r%nlevelmax,'invalid fine level')
    call graph_require(s,all(s%r%periodic(1:3)),'nonperiodic physical boundary unsupported')
    call graph_require(s,size(s%m%f,1)==8.and.size(s%m%f,2)>=3,'invalid three-slot work array')
    plan%busy=.true.
    plan%level=level
    plan%head=s%m%head(level);plan%tail=s%m%tail(level)
    ngrid=max(0_int64,int(plan%tail,int64)-int(plan%head,int64)+1_int64)
    call graph_require(s,ngrid<=int(huge(0)/6,int64),'neighbor size overflow')
    plan%nowned=int(ngrid)
    call graph_require(s,plan%head>=1.and.plan%tail<=size(s%m%f,3),'invalid owned range')
    plan%noct_used=s%m%noct_used
    plan%global_octs=int(s%m%noct_tot(level),int64)
    plan%rank=mdl_self(s%mdl);plan%nrank=mdl_threads(s%mdl)
    plan%box_min=s%m%box_ckey_min(1:3,level);plan%box_max=s%m%box_ckey_max(1:3,level)
    plan%stamp=graph_stamp(s,level)
    plan%steps=[int(s%g%nstep,int64),int(s%g%nstep_coarse,int64)]
    call graph_require(s,all(plan%box_max>plan%box_min),'invalid periodic extent')
    allocate(plan%neighbor(6,plan%nowned),plan%owned_key(3,plan%nowned), &
         plan%ghost_key(3,64),plan%ghost_owner(64),plan%ghost_hash(128),stat=io)
    call graph_require(s,io==0,'graph allocation')
    plan%neighbor=0;plan%ghost_hash=0;plan%nghost=0
    do i=1,plan%nowned
       grid=plan%head+i-1
       call graph_require(s,s%m%grid(grid)%lev==level,'owned level mismatch')
       plan%owned_key(:,i)=s%m%grid(grid)%ckey(1:3)
    enddo
    call open_cache(s%mdl,s%m,pack_size=storage_size(dummy)/32,pack=pack_fetch_phi,unpack=unpack_fetch_phi)
    key(0)=level
    do i=1,plan%nowned
       do j=1,6
          key(1:3)=int(plan%owned_key(:,i),int64)+int(shift(:,j),int64)
          do d=1,3
             if(key(d)<plan%box_min(d))key(d)=int(plan%box_max(d),int64)-1_int64
             if(key(d)>=plan%box_max(d))key(d)=int(plan%box_min(d),int64)
          enddo
          id=graph_ghost_find(key(1:3))
          if(id>0)then
             plan%neighbor(j,i)=-id
             cycle
          endif
          call get_grid(s,key,child,flush_cache=.false.,fetch_cache=.true.)
          if(child==0)then
             cycle
          endif
          call graph_require(s,child>0,'negative cache grid')
          call graph_require(s,s%m%grid(child)%lev==level,'fetched level mismatch')
          call graph_require(s,all(int(s%m%grid(child)%ckey(1:3),int64)==key(1:3)),'fetched key mismatch')
          if(child<=s%m%ngridmax)then
             call graph_require(s,child>=plan%head.and.child<=plan%tail,'local neighbor outside level')
             plan%neighbor(j,i)=child-plan%head+1
          else
             cache_id=child-s%m%ngridmax
             call graph_require(s,cache_id>=1.and.cache_id<=size(s%m%parent_cpu),'invalid owner slot')
             owner=s%m%parent_cpu(cache_id)
             call graph_require(s,owner>=1.and.owner<=plan%nrank.and.owner/=plan%rank,'invalid remote owner')
             id=graph_ghost_add(s,key(1:3),owner)
             plan%neighbor(j,i)=-id
          endif
       enddo
    enddo
    ! The AMR cache identifies neighbors once. Only owned indices and remote keys survive its close.
    call close_cache(s%mdl)
#ifndef WITHOUTMPI
    call MPI_COMM_DUP(MPI_COMM_WORLD,plan%comm,info)
    call graph_mpi_check(s,info,'communicator duplicate')
    call MPI_COMM_SET_ERRHANDLER(plan%comm,MPI_ERRORS_RETURN,info)
    call graph_mpi_check(s,info,'communicator error handler')
    call MPI_COMM_SIZE(plan%comm,rank,info)
    call graph_mpi_check(s,info,'communicator size')
    call graph_require(s,rank==plan%nrank,'PST and MPI sizes differ')
    call MPI_COMM_RANK(plan%comm,rank,info)
    call graph_mpi_check(s,info,'communicator rank')
    call graph_require(s,rank+1==plan%rank,'PST and MPI ranks differ')
#ifdef _OPENMP
    call MPI_QUERY_THREAD(thread_support,info)
    call graph_mpi_check(s,info,'MPI thread support')
    plan%use_threads=thread_support>=MPI_THREAD_FUNNELED
#endif
#else
    call graph_require(s,plan%nrank==1.and.plan%nghost==0,'nonMPI remote graph')
#endif
    allocate(need(plan%nrank),incoming(plan%nrank),need_disp(plan%nrank),incoming_disp(plan%nrank), &
         cursor(plan%nrank),stat=io)
    call graph_require(s,io==0,'peer count allocation')
    need=0;incoming=0
    do id=1,plan%nghost
       owner=plan%ghost_owner(id)
       call graph_require(s,need(owner)<huge(0)/8,'peer count overflow')
       need(owner)=need(owner)+1
    enddo
    total=0_int64
    do p=1,plan%nrank
       need_disp(p)=int(total)
       total=total+int(need(p),int64)
       call graph_require(s,total<=int(huge(0)/8,int64),'requested key displacement overflow')
    enddo
    call graph_require(s,total==int(plan%nghost,int64),'ghost count mismatch')
    allocate(requested_key(max(1,4*plan%nghost)),plan%ghost_slot(max(1,plan%nghost)),stat=io)
    call graph_require(s,io==0,'request key allocation')
    cursor=0
    do id=1,plan%nghost
       owner=plan%ghost_owner(id)
       pos=need_disp(owner)+cursor(owner)+1
       cursor(owner)=cursor(owner)+1
       plan%ghost_slot(id)=pos
       base=4*(pos-1)
       requested_key(base+1)=level
       call graph_require(s,all(plan%ghost_key(:,id)>=int(-huge(0),int64)).and. &
            all(plan%ghost_key(:,id)<=int(huge(0),int64)),'Cartesian key narrowing')
       requested_key(base+2:base+4)=int(plan%ghost_key(:,id))
    enddo
    call discover_graph_requests(s,need,need_disp,requested_key,incoming,incoming_disp,incoming_key)
    allocate(plan%send_index(max(1,plan%nexport)),stat=io)
    call graph_require(s,io==0,'export index allocation')
    do pos=1,plan%nexport
       base=4*(pos-1)
       call graph_require(s,incoming_key(base+1)==level,'requested level mismatch')
       key=int(incoming_key(base+1:base+4),int64)
       grid=hash_getp(s%m%grid_dict,key)
       call graph_require(s,grid>=plan%head.and.grid<=plan%tail,'requested key is not owned')
       call graph_require(s,s%m%grid(grid)%lev==level,'export level mismatch')
       call graph_require(s,all(int(s%m%grid(grid)%ckey(1:3),int64)==key(1:3)),'export key mismatch')
       plan%send_index(pos)=grid-plan%head+1
    enddo
    nrecv=count(need>0);nsend=count(incoming>0)
    plan%nrecv_peer=nrecv;plan%nsend_peer=nsend
    call graph_require(s,int(nrecv,int64)+int(nsend,int64)<=int(huge(0),int64),'request handle overflow')
    nreq=max(1,nrecv+nsend)
    allocate(plan%recv_peer(max(1,nrecv)),plan%recv_count(max(1,nrecv)),plan%recv_disp(max(1,nrecv)), &
         plan%send_peer(max(1,nsend)),plan%send_count(max(1,nsend)),plan%send_disp(max(1,nsend)), &
         plan%requests(nreq),plan%recv_value(8,max(1,plan%nghost)),plan%send_value(8,max(1,plan%nexport)),stat=io)
    call graph_require(s,io==0,'halo buffer allocation')
    recvpos=0;sendpos=0
    do p=1,plan%nrank
       if(need(p)>0)then
          recvpos=recvpos+1
          plan%recv_peer(recvpos)=p-1;plan%recv_count(recvpos)=8*need(p);plan%recv_disp(recvpos)=need_disp(p)
       endif
       if(incoming(p)>0)then
          sendpos=sendpos+1
          plan%send_peer(sendpos)=p-1;plan%send_count(sendpos)=8*incoming(p)
          plan%send_disp(sendpos)=incoming_disp(p)
       endif
    enddo
    deallocate(plan%ghost_key,plan%ghost_owner,plan%ghost_hash)
    plan%active=.true.;plan%busy=.false.
    call graph_check(s,level)
  end subroutine

  subroutine discover_graph_requests(s,need,need_disp,requested_key,incoming,incoming_disp,incoming_key)
    type(ramses_t)::s
    integer,intent(in)::need(:),need_disp(:)
    integer,contiguous,asynchronous,intent(in)::requested_key(:)
    integer,intent(out)::incoming(:),incoming_disp(:)
    integer,allocatable,asynchronous,intent(out)::incoming_key(:)
    integer(int64)::total
    integer::p,io
#ifndef WITHOUTMPI
    integer::first,last
    type(key_packet_t),allocatable::packet(:)
    integer,allocatable,asynchronous::send_request(:)
    integer,asynchronous::barrier_request
    integer::nsend,nreq,peer,words,info,status(MPI_STATUS_SIZE)
    integer,parameter::request_tag=3
    logical::present_packet,sends_done,barrier_posted,barrier_done
#endif
    incoming=0;incoming_disp=0
#ifndef WITHOUTMPI
    ! Every synchronous key send must be matched before all ranks can finish the barrier.
    ! This discovers receive peers without exchanging counts with every rank.
    nsend=count(need>0)
    allocate(packet(plan%nrank),send_request(max(1,nsend)),stat=io)
    call graph_require(s,io==0,'sparse setup allocation')
    nreq=0
    do p=1,plan%nrank
       if(need(p)==0)cycle
       call graph_require(s,p/=plan%rank.and.need(p)>0.and.need(p)<=huge(0)/8,'sparse owner count')
       nreq=nreq+1
       first=4*need_disp(p)+1
       words=4*need(p)
       call graph_require(s,first>=1.and.int(first,int64)+int(words,int64)-1_int64<= &
            int(size(requested_key),int64),'sparse send extent')
       call MPI_ISSEND(requested_key(first:first+words-1),words,MPI_INTEGER,p-1,request_tag, &
            plan%comm,send_request(nreq),info)
       call graph_mpi_check(s,info,'sparse synchronous request send')
    enddo
    call graph_require(s,nreq==nsend,'sparse send request count')
    sends_done=nsend==0
    barrier_posted=.false.;barrier_done=.false.
    barrier_request=MPI_REQUEST_NULL
    do while(.not.barrier_done)
       do
          call MPI_IPROBE(MPI_ANY_SOURCE,request_tag,plan%comm,present_packet,status,info)
          call graph_mpi_check(s,info,'sparse request probe')
          if(.not.present_packet)exit
          peer=status(MPI_SOURCE)+1
          call graph_require(s,peer>=1.and.peer<=plan%nrank.and.peer/=plan%rank,'sparse client rank')
          call graph_require(s,incoming(peer)==0,'duplicate sparse client packet')
          call MPI_GET_COUNT(status,MPI_INTEGER,words,info)
          call graph_mpi_check(s,info,'sparse request word count')
          call graph_require(s,words>0.and.mod(words,4)==0,'sparse key packet schema')
          call graph_require(s,words/4<=huge(0)/8,'sparse client count overflow')
          allocate(packet(peer)%words(words),stat=io)
          call graph_require(s,io==0,'sparse client packet allocation')
          call MPI_RECV(packet(peer)%words,words,MPI_INTEGER,peer-1,request_tag,plan%comm,status,info)
          call graph_mpi_check(s,info,'sparse request receive')
          incoming(peer)=words/4
       enddo
       if(.not.sends_done)then
          call MPI_TESTALL(nsend,send_request,sends_done,MPI_STATUSES_IGNORE,info)
          call graph_mpi_check(s,info,'sparse synchronous send completion')
       endif
       if(sends_done.and..not.barrier_posted)then
          call MPI_IBARRIER(plan%comm,barrier_request,info)
          call graph_mpi_check(s,info,'sparse setup termination barrier')
          barrier_posted=.true.
       endif
       if(barrier_posted)then
          call MPI_TEST(barrier_request,barrier_done,MPI_STATUS_IGNORE,info)
          call graph_mpi_check(s,info,'sparse termination progress')
       endif
    enddo
#else
    call graph_require(s,plan%nrank==1.and.plan%nghost==0,'nonMPI sparse remote request')
#endif
    total=0_int64
    do p=1,plan%nrank
       incoming_disp(p)=int(total)
       total=total+int(incoming(p),int64)
       call graph_require(s,total<=int(huge(0)/8,int64),'sparse total export overflow')
    enddo
    plan%nexport=int(total)
    allocate(incoming_key(max(1,4*plan%nexport)),stat=io)
    call graph_require(s,io==0,'sparse canonical key allocation')
#ifndef WITHOUTMPI
    do p=1,plan%nrank
       if(incoming(p)==0)cycle
       first=4*incoming_disp(p)+1
       last=4*(incoming_disp(p)+incoming(p))
       call graph_require(s,size(packet(p)%words)==last-first+1,'sparse canonical extent')
       incoming_key(first:last)=packet(p)%words
       deallocate(packet(p)%words)
    enddo
    deallocate(packet,send_request)
#endif
  end subroutine

  subroutine prepare_cg_graph_step(s,slot,coefficient,update)
    type(ramses_t)::s
    integer,intent(in)::slot,update
    real(kind=8),intent(in)::coefficient
    integer::i,k,grid
!$omp parallel default(none) if(plan%use_threads.and.max(plan%nowned,plan%nexport)>=64) &
!$omp shared(s,slot,coefficient,update,plan) private(i,k,grid)
    if(slot==2)then
!$omp do schedule(static)
       do i=1,plan%nowned
          grid=plan%head+i-1
          do k=1,8
             s%m%f(k,2,grid)=s%m%f(k,3,grid)+coefficient*s%m%f(k,2,grid)
          enddo
       enddo
!$omp end do
    else if(update==1)then
!$omp do schedule(static)
       do i=1,plan%nowned
          grid=plan%head+i-1
          do k=1,8
             s%m%phi(k,grid)=s%m%phi(k,grid)+coefficient*s%m%f(k,2,grid)
             s%m%f(k,1,grid)=s%m%f(k,1,grid)-coefficient*s%m%f(k,3,grid)
          enddo
       enddo
!$omp end do
    endif
!$omp do schedule(static)
    do i=1,plan%nexport
       grid=plan%head+plan%send_index(i)-1
       plan%send_value(:,i)=s%m%f(1:8,slot,grid)
    enddo
!$omp end do
!$omp end parallel
  end subroutine

  subroutine exchange_cg_graph_prepacked(s,slot)
    type(ramses_t)::s
    integer,intent(in)::slot
#ifndef WITHOUTMPI
    integer::peer,nreq,info
    nreq=0
    do peer=1,plan%nrecv_peer
       nreq=nreq+1
       call MPI_IRECV(plan%recv_value(1,plan%recv_disp(peer)+1),plan%recv_count(peer),MPI_DOUBLE_PRECISION, &
            plan%recv_peer(peer),slot,plan%comm,plan%requests(nreq),info)
       call graph_mpi_check(s,info,'prepacked halo receive')
    enddo
    do peer=1,plan%nsend_peer
       nreq=nreq+1
       call MPI_ISEND(plan%send_value(1,plan%send_disp(peer)+1),plan%send_count(peer),MPI_DOUBLE_PRECISION, &
            plan%send_peer(peer),slot,plan%comm,plan%requests(nreq),info)
       call graph_mpi_check(s,info,'prepacked halo send')
    enddo
    if(nreq>0)then
       call MPI_WAITALL(nreq,plan%requests,MPI_STATUSES_IGNORE,info)
       call graph_mpi_check(s,info,'prepacked halo completion')
    endif
#endif
  end subroutine

  subroutine step_cg_graph_A(s,input,pAp)
    use,intrinsic::ieee_arithmetic,only:ieee_is_finite
    type(ramses_t)::s
    type(cg_graph_step_t),intent(in)::input
    real(kind=8),intent(out)::pAp
    real(kind=8)::norms(2)
    integer::i,k,grid
    call graph_check(s,int(input%level))
    call graph_require(s,input%update==0,'A step update flag')
    call graph_require(s,ieee_is_finite(input%coefficient).and.input%coefficient>=0d0,'A step beta')
    plan%busy=.true.
    call prepare_cg_graph_step(s,2,input%coefficient,0)
    call exchange_cg_graph_prepacked(s,2)
    call graph_numeric(s,2,-1d0,norms)
    pAp=0d0
    do i=1,plan%nowned
       grid=plan%head+i-1
       do k=1,8
          pAp=pAp+s%m%f(k,2,grid)*s%m%f(k,3,grid)
       enddo
    enddo
    plan%busy=.false.
  end subroutine

  subroutine step_cg_graph_B(s,input,norms)
    use,intrinsic::ieee_arithmetic,only:ieee_is_finite
    type(ramses_t)::s
    type(cg_graph_step_t),intent(in)::input
    real(kind=8),intent(out)::norms(2)
    call graph_check(s,int(input%level))
    call graph_require(s,input%update==0.or.input%update==1,'B step update flag')
    call graph_require(s,ieee_is_finite(input%coefficient),'B step alpha finite')
    if(input%update==0)then
       call graph_require(s,input%coefficient==0d0,'B step skipped alpha')
    else
       call graph_require(s,input%coefficient<0d0,'B step alpha sign')
    endif
    plan%busy=.true.
    call prepare_cg_graph_step(s,1,input%coefficient,int(input%update))
    call exchange_cg_graph_prepacked(s,1)
    call graph_numeric(s,1,1d0+0.5d0*(1d0/dble(twondim)),norms)
    plan%busy=.false.
  end subroutine

  recursive subroutine r_step_cg_graph_A(pst,input,input_size,pAp,output_size)
    type(pst_t)::pst
    type(cg_graph_step_t)::input
    integer,VALUE::input_size
    integer::output_size,rID,reply_words(2)
    real(kind=8)::pAp,next_pAp
    call graph_require(pst%s,input_size==CG_GRAPH_STEP_WORDS.and.output_size==2.and. &
         storage_size(input)/32==CG_GRAPH_STEP_WORDS,'A step protocol')
    if(pst%nLower>0)then
       rID=mdl_send_request(pst%s%mdl,MDL_STEP_CG_GRAPH_A,pst%iUpper+1,input_size,output_size,input)
       call r_step_cg_graph_A(pst%pLower,input,input_size,pAp,output_size)
       call mdl_get_reply(pst%s%mdl,rID,output_size,reply_words)
       next_pAp=transfer(reply_words,next_pAp)
       pAp=pAp+next_pAp
    else
       call step_cg_graph_A(pst%s,input,pAp)
    endif
  end subroutine

  recursive subroutine r_step_cg_graph_B(pst,input,input_size,norms,output_size)
    type(pst_t)::pst
    type(cg_graph_step_t)::input
    integer,VALUE::input_size
    integer::output_size,rID,reply_words(4)
    real(kind=8)::norms(2),next_norms(2)
    call graph_require(pst%s,input_size==CG_GRAPH_STEP_WORDS.and.output_size==4.and. &
         storage_size(input)/32==CG_GRAPH_STEP_WORDS,'B step protocol')
    if(pst%nLower>0)then
       rID=mdl_send_request(pst%s%mdl,MDL_STEP_CG_GRAPH_B,pst%iUpper+1,input_size,output_size,input)
       call r_step_cg_graph_B(pst%pLower,input,input_size,norms,output_size)
       call mdl_get_reply(pst%s%mdl,rID,output_size,reply_words)
       next_norms=transfer(reply_words,next_norms)
       norms=norms+next_norms
    else
       call step_cg_graph_B(pst%s,input,norms)
    endif
  end subroutine

  pure subroutine graph_stencil(center,face,coefficient,value)
    real(kind=8),intent(in)::center(8),face(8,6),coefficient
    real(kind=8),intent(out)::value(8)
    real(kind=8),parameter::oneoversix=1d0/6d0
    ! S averages the six face neighbors. The same stencil applies A=S-I or the IP B=S+(13/12)I.
    value=coefficient*center
    value=value+oneoversix*[face(2,1)+center(2),center(1)+face(1,2), &
         face(4,1)+center(4),center(3)+face(3,2),face(6,1)+center(6),center(5)+face(5,2), &
         face(8,1)+center(8),center(7)+face(7,2)]
    value=value+oneoversix*[face(3,3)+center(3),face(4,3)+center(4), &
         center(1)+face(1,4),center(2)+face(2,4),face(7,3)+center(7),face(8,3)+center(8), &
         center(5)+face(5,4),center(6)+face(6,4)]
    value=value+oneoversix*[face(5,5)+center(5),face(6,5)+center(6), &
         face(7,5)+center(7),face(8,5)+center(8),center(1)+face(1,6),center(2)+face(2,6), &
         center(3)+face(3,6),center(4)+face(4,6)]
  end subroutine

  subroutine graph_numeric(s,slot,coefficient,norms)
    type(ramses_t)::s
    integer,intent(in)::slot
    real(kind=8),intent(in)::coefficient
    real(kind=8),intent(out)::norms(2)
    real(kind=8)::center(8),face(8,6),value(8),r2,gamma
    integer::i,j,k,id,grid,other
    r2=0d0;gamma=0d0
!$omp parallel default(none) if(plan%use_threads.and.plan%nowned>=64) &
!$omp shared(s,slot,coefficient,plan) private(i,j,k,id,grid,other,center,face,value) reduction(+:r2,gamma)
!$omp do schedule(static)
    do i=1,plan%nowned
       grid=plan%head+i-1
       center=s%m%f(1:8,slot,grid)
       do j=1,6
          id=plan%neighbor(j,i)
          if(id>0)then
             other=plan%head+id-1
             face(:,j)=s%m%f(1:8,slot,other)
          else if(id<0)then
             face(:,j)=plan%recv_value(:,plan%ghost_slot(-id))
          else
             face(:,j)=0d0
          endif
       enddo
       call graph_stencil(center,face,coefficient,value)
       s%m%f(1:8,3,grid)=value
       if(slot==1)then
          do k=1,8
             r2=r2+center(k)**2
             gamma=gamma+center(k)*s%m%f(k,3,grid)
          enddo
       endif
    enddo
!$omp end do
!$omp end parallel
    norms=[r2,gamma]
  end subroutine

  recursive subroutine r_destroy_cg_graph(pst,level,input_size)
    type(pst_t)::pst
    integer,VALUE::input_size
    integer::level,rID
    call graph_require(pst%s,input_size==1,'destroy protocol')
    if(pst%nLower>0)then
       rID=mdl_send_request(pst%s%mdl,MDL_DESTROY_CG_GRAPH,pst%iUpper+1,input_size,0,level)
       call r_destroy_cg_graph(pst%pLower,level,input_size)
       call mdl_get_reply(pst%s%mdl,rID,0)
    else
       call destroy_cg_graph(pst%s,level)
    endif
  end subroutine

  subroutine destroy_cg_graph(s,level)
    type(ramses_t)::s
    integer,intent(in)::level
    integer::i,grid
#ifndef WITHOUTMPI
    integer::info
#endif
    call graph_check(s,level)
    plan%busy=.true.
    do i=1,plan%nowned
       grid=plan%head+i-1
       call graph_require(s,s%m%grid(grid)%lev==level,'owned level changed before cleanup')
       call graph_require(s,all(s%m%grid(grid)%ckey(1:3)==plan%owned_key(:,i)),'owned key changed before cleanup')
    enddo
#ifndef WITHOUTMPI
    call MPI_COMM_FREE(plan%comm,info)
    call graph_mpi_check(s,info,'communicator free')
#endif
    deallocate(plan%neighbor,plan%owned_key,plan%ghost_slot,plan%send_index)
    deallocate(plan%recv_peer,plan%recv_count,plan%recv_disp,plan%send_peer,plan%send_count,plan%send_disp)
    deallocate(plan%requests,plan%recv_value,plan%send_value)
    plan%active=.false.;plan%busy=.false.;plan%comm=-1
    plan%level=0;plan%nghost=0;plan%nexport=0;plan%nrecv_peer=0;plan%nsend_peer=0
  end subroutine
#endif
end module poisson_graph_module
