module hilbert_index
  !--------------------------------------------------------------------------
  ! Use a RAMSES Hilbert index file (amr.hilbert, part.hilbert, star.hilbert...)
  ! to read only the parts of the output files that overlap a sub-box.
  !
  ! call get_segments(indexfile,ilevel,box,nseg,seg_file,seg_first,seg_count)
  !
  ! box(1:2,1:ndim) holds the box bounds in units of the box size, in [0,1].
  ! On return, segment k covers the items seg_first(k)+1 to
  ! seg_first(k)+seg_count(k) of the level-ilevel block of file seg_file(k)
  ! (seg_first is 0-based). Files without a segment need not be opened.
  ! nseg=-1 means there is no index file (output_sort='none'): read everything.
  !
  ! call get_part_segments(indexfile,box,nseg,seg_file,seg_first,seg_count)
  !
  ! Same for particle files, over all levels at once: seg_first is counted
  ! from the first particle of the file (its level blocks follow each other),
  ! and the segments are sorted by file, then by position in the file.
  !
  ! The box is covered by at most 2**ndim cells at the coarsest level whose
  ! cell size is at least the box size. All octs (or particles) of level
  ! ilevel in such a cell have keys in one interval, so a chunk of the index
  ! is kept when its key range [hkey_first,hkey_last] meets one of them.
  ! An oct or particle of level ilevel has the key hilbert_key(ix,ilevel-1),
  ! with ix its Cartesian index at level ilevel-1. The key ranges of the
  ! chunks may overlap (ranks are not perfectly load balanced), so every
  ! chunk is tested, never a binary search.
  !--------------------------------------------------------------------------
  implicit none
  private
  public::get_segments,get_part_segments,hilbert_key

  ! Content of the last index file read
  character(len=512)::current=' '
  integer::ndim,nhilbert,levelmin,nlevelmax,nfile,hchunk
  integer(kind=8),allocatable,dimension(:,:)::nchunk,ichunk,lstart
  integer(kind=8),allocatable,dimension(:)::kfirst,klast,istart
  integer,allocatable,dimension(:)::ncount

contains
  !==========================================================================
  subroutine get_segments(indexfile,ilevel,box,nseg,seg_file,seg_first,seg_count)
    character(len=*),intent(in)::indexfile
    integer,intent(in)::ilevel
    real(kind=8),dimension(1:2,1:3),intent(in)::box
    integer,intent(out)::nseg
    integer,allocatable,dimension(:),intent(out)::seg_file
    integer(kind=8),allocatable,dimension(:),intent(out)::seg_first,seg_count

    integer::b,idim,icorner,ifile,nint_box,ncorner
    integer(kind=8)::j,ic,kc,nmax
    integer(kind=8),dimension(1:3)::ix,i0,i1
    integer(kind=8),dimension(1:8)::int_lo,int_hi
    real(kind=8)::dmax
    logical::ok,keep,extend

    inquire(file=indexfile,exist=ok)
    if(.not.ok)then
       nseg=-1
       return
    endif
    if(indexfile/=current)call read_index(indexfile)

    nseg=0
    if(ilevel<levelmin.or.ilevel>nlevelmax)then
       allocate(seg_file(0),seg_first(0),seg_count(0))
       return
    endif

    ! Coarsest level b (cells of size 0.5**b >= box size), at most ilevel-1
    dmax=maxval(box(2,1:ndim)-box(1,1:ndim))
    b=0
    do while(b<ilevel-1.and.0.5d0**(b+1)>=dmax)
       b=b+1
    end do

    ! Key intervals at level ilevel of the cells of level b touching the box
    ncorner=2**ndim
    do idim=1,ndim
       i0(idim)=min(int(box(1,idim)*2d0**b,kind=8),2_8**b-1)
       i1(idim)=min(int(box(2,idim)*2d0**b,kind=8),2_8**b-1)
    end do
    nint_box=0
    do icorner=0,ncorner-1
       do idim=1,ndim
          if(btest(icorner,idim-1))then
             ix(idim)=i1(idim)
          else
             ix(idim)=i0(idim)
          endif
       end do
       kc=hilbert_key(ix,b,ndim)
       nint_box=nint_box+1
       int_lo(nint_box)=ishft(kc,ndim*(ilevel-1-b))
       int_hi(nint_box)=ishft(kc+1,ndim*(ilevel-1-b))-1
    end do

    ! Keep the chunks meeting an interval, merge neighbours in the same file
    nmax=sum(nchunk(ilevel,:))
    allocate(seg_file(nmax),seg_first(nmax),seg_count(nmax))
    do ifile=1,nfile
       extend=.false.
       do j=1,nchunk(ilevel,ifile)
          ic=ichunk(ilevel,ifile)+j
          keep=any(kfirst(ic)<=int_hi(1:nint_box).and.klast(ic)>=int_lo(1:nint_box))
          if(keep.and.extend)then
             seg_count(nseg)=seg_count(nseg)+ncount(ic)
          else if(keep)then
             nseg=nseg+1
             seg_file(nseg)=ifile
             seg_first(nseg)=istart(ic)
             seg_count(nseg)=ncount(ic)
          endif
          extend=keep
       end do
    end do

  end subroutine get_segments
  !==========================================================================
  subroutine get_part_segments(indexfile,box,nseg,seg_file,seg_first,seg_count)
    character(len=*),intent(in)::indexfile
    real(kind=8),dimension(1:2,1:3),intent(in)::box
    integer,intent(out)::nseg
    integer,allocatable,dimension(:),intent(out)::seg_file
    integer(kind=8),allocatable,dimension(:),intent(out)::seg_first,seg_count

    integer::ilevel,nl,k,ifile,nall
    integer,allocatable,dimension(:)::lfile,afile
    integer(kind=8),allocatable,dimension(:)::lfirst,lcount,afirst,acount
    real(kind=8),dimension(1:2,1:3)::wbox
    logical::ok

    inquire(file=indexfile,exist=ok)
    if(.not.ok)then
       nseg=-1
       return
    endif
    if(indexfile/=current)call read_index(indexfile)

    ! Particle files store single precision positions, while the keys of the
    ! index come from double precision ones: widen the box so that particles
    ! rounded onto a face of the box are kept.
    wbox(1,:)=box(1,:)-1d-6
    wbox(2,:)=box(2,:)+1d-6

    ! Segments of all levels, positions counted from the start of the file
    allocate(afile(sum(nchunk)),afirst(sum(nchunk)),acount(sum(nchunk)))
    nall=0
    do ilevel=levelmin,nlevelmax
       call get_segments(indexfile,ilevel,wbox,nl,lfile,lfirst,lcount)
       do k=1,nl
          nall=nall+1
          afile(nall)=lfile(k)
          afirst(nall)=lstart(ilevel,lfile(k))+lfirst(k)
          acount(nall)=lcount(k)
       end do
    end do

    ! Sort by file (positions already increase with level within a file)
    allocate(seg_file(nall),seg_first(nall),seg_count(nall))
    nseg=0
    do ifile=1,nfile
       do k=1,nall
          if(afile(k)/=ifile)cycle
          nseg=nseg+1
          seg_file(nseg)=afile(k)
          seg_first(nseg)=afirst(k)
          seg_count(nseg)=acount(k)
       end do
    end do

  end subroutine get_part_segments
  !==========================================================================
  subroutine read_index(indexfile)
    character(len=*),intent(in)::indexfile
    integer::ilun,ifile,ilevel
    integer(kind=8)::n,ntot

    if(allocated(nchunk))deallocate(nchunk,ichunk,lstart,kfirst,klast,istart,ncount)
    open(newunit=ilun,file=indexfile,access='stream',action='read',form='unformatted')
    read(ilun)ndim,nhilbert,levelmin,nlevelmax,nfile,hchunk
    if(nhilbert/=1)then
       write(*,*)'get_segments: ',trim(indexfile),' has nhilbert=',nhilbert
       stop 'get_segments: only nhilbert=1 is supported'
    endif
    allocate(nchunk(levelmin:nlevelmax,1:nfile),ichunk(levelmin:nlevelmax,1:nfile))
    allocate(lstart(levelmin:nlevelmax,1:nfile))
    read(ilun)nchunk
    ntot=sum(nchunk)
    allocate(kfirst(ntot),klast(ntot),istart(ntot),ncount(ntot))
    ntot=0
    do ifile=1,nfile
       do ilevel=levelmin,nlevelmax
          n=nchunk(ilevel,ifile)
          ichunk(ilevel,ifile)=ntot
          read(ilun)kfirst(ntot+1:ntot+n)
          read(ilun)klast(ntot+1:ntot+n)
          read(ilun)istart(ntot+1:ntot+n)
          read(ilun)ncount(ntot+1:ntot+n)
          ntot=ntot+n
       end do
       ! First item of each level block in the file (level-major files)
       lstart(levelmin,ifile)=0
       do ilevel=levelmin+1,nlevelmax
          lstart(ilevel,ifile)=lstart(ilevel-1,ifile) &
               & +sum(int(ncount(ichunk(ilevel-1,ifile)+1:ichunk(ilevel-1,ifile)+nchunk(ilevel-1,ifile)),kind=8))
       end do
    end do
    close(ilun)
    current=indexfile

  end subroutine read_index
  !==========================================================================
  function hilbert_key(ix,nbit,nd) result(key)
    !------------------------------------------------------------------------
    ! Hilbert key of the cell of integer coordinates ix(1:nd) on a grid of
    ! 2**nbit cells per dimension, as hilbert_key(ix,nbit) in amr/hilbert.f90
    ! (nd*nbit <= 63).
    !------------------------------------------------------------------------
    integer(kind=8),dimension(1:3),intent(in)::ix
    integer,intent(in)::nbit,nd
    integer(kind=8)::key
    integer,dimension(0:7,0:1,0:11),parameter::state3d=reshape( (/ &
         &  1, 2, 3, 2, 4, 5, 3, 5,   0, 1, 3, 2, 7, 6, 4, 5, &
         &  2, 6, 0, 7, 8, 8, 0, 7,   0, 7, 1, 6, 3, 4, 2, 5, &
         &  0, 9,10, 9, 1, 1,11,11,   0, 3, 7, 4, 1, 2, 6, 5, &
         &  6, 0, 6,11, 9, 0, 9, 8,   2, 3, 1, 0, 5, 4, 6, 7, &
         & 11,11, 0, 7, 5, 9, 0, 7,   4, 3, 5, 2, 7, 0, 6, 1, &
         &  4, 4, 8, 8, 0, 6,10, 6,   6, 5, 1, 2, 7, 4, 0, 3, &
         &  5, 7, 5, 3, 1, 1,11,11,   4, 7, 3, 0, 5, 6, 2, 1, &
         &  6, 1, 6,10, 9, 4, 9,10,   6, 7, 5, 4, 1, 0, 2, 3, &
         & 10, 3, 1, 1,10, 3, 5, 9,   2, 5, 3, 4, 1, 6, 0, 7, &
         &  4, 4, 8, 8, 2, 7, 2, 3,   2, 1, 5, 6, 3, 0, 4, 7, &
         &  7, 2,11, 2, 7, 5, 8, 5,   4, 5, 7, 6, 3, 2, 0, 1, &
         & 10, 3, 2, 6,10, 3, 4, 4,   6, 1, 7, 0, 5, 2, 4, 3 /), (/8,2,12/) )
    integer,dimension(0:3,0:1,0:3),parameter::state2d=reshape( (/ &
         & 1, 0, 2, 0,   0, 1, 3, 2,   0, 3, 1, 1,   0, 3, 1, 2, &
         & 2, 2, 0, 3,   2, 1, 3, 0,   3, 1, 3, 2,   2, 3, 1, 0 /), (/4,2,4/) )
    integer::i,cstate,sdigit,hdigit

    key=0
    cstate=0
    do i=nbit-1,0,-1
       select case(nd)
       case(3)
          sdigit=int(4*ibits(ix(1),i,1)+2*ibits(ix(2),i,1)+ibits(ix(3),i,1))
          hdigit=state3d(sdigit,1,cstate)
          cstate=state3d(sdigit,0,cstate)
       case(2)
          sdigit=int(2*ibits(ix(1),i,1)+ibits(ix(2),i,1))
          hdigit=state2d(sdigit,1,cstate)
          cstate=state2d(sdigit,0,cstate)
       case default
          hdigit=int(ibits(ix(1),i,1))
       end select
       key=ishft(key,nd)+hdigit
    end do

  end function hilbert_key
  !==========================================================================
end module hilbert_index
