module output_part_module
  interface write_part_column
     module procedure write_part_column_r4,write_part_column_i4,write_part_column_i8
  end interface write_part_column
contains
!#######################################################
!#######################################################
!#######################################################
!#######################################################
recursive subroutine r_output_part(pst,input_array,input_size,output_array,output_size)
  use mdl_module
  use amr_parameters, only: flen
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  integer::output_size
  integer,dimension(1:input_size)::input_array
  integer,dimension(1:output_size)::output_array

  character(LEN=flen)::filename,filename2
  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_OUTPUT_PART,pst%iUpper+1,input_size,output_size,input_array)
     call r_output_part(pst%pLower,input_array,input_size,output_array,output_size)
     call mdl_get_reply(pst%s%mdl,rID,output_size)
  else
     filename=transfer(input_array,filename)
     if(index(filename,'output')==0)then !backup dump
        if(pst%s%r%part)then
           filename2=TRIM(filename)//'part.'
           call backup_part(pst%s%r,pst%s%g,pst%s%p,filename2)
        endif
        if(pst%s%r%star)then
           filename2=TRIM(filename)//'star.'
           call backup_part(pst%s%r,pst%s%g,pst%s%star,filename2)
        endif
        if(pst%s%r%sink)then
           filename2=TRIM(filename)//'sink.'
           call backup_part(pst%s%r,pst%s%g,pst%s%sink,filename2)
        endif
        if(pst%s%r%core)then
           filename2=TRIM(filename)//'core.'
           call backup_part(pst%s%r,pst%s%g,pst%s%core,filename2)
        endif
        if(pst%s%r%tree)then
           filename2=TRIM(filename)//'tree.'
           call backup_part(pst%s%r,pst%s%g,pst%s%tree,filename2)
        endif
        if(pst%s%r%trac)then
           filename2=TRIM(filename)//'trac.'
           call backup_part(pst%s%r,pst%s%g,pst%s%trac,filename2)
        endif
        if(pst%s%r%dust)then
           filename2=TRIM(filename)//'dust.'
           call backup_part(pst%s%r,pst%s%g,pst%s%dust,filename2)
        endif
     else !regular output dump
        !only output dark matter particle data if requested
        if(pst%s%r%part .and. pst%s%r%output_part)then
           filename2=TRIM(filename)//'part.'
           call output_part(pst%s,pst%s%p,filename2)
        endif
        if(pst%s%r%star)then
           filename2=TRIM(filename)//'star.'
           call output_part(pst%s,pst%s%star,filename2)
        endif
        if(pst%s%r%sink)then
           filename2=TRIM(filename)//'sink.'
           call output_part(pst%s,pst%s%sink,filename2)
        endif
        if(pst%s%r%core)then
           filename2=TRIM(filename)//'core.'
           call output_part(pst%s,pst%s%core,filename2)
        endif
        if(pst%s%r%tree)then
           filename2=TRIM(filename)//'tree.'
           call output_part(pst%s,pst%s%tree,filename2)
        endif
        if(pst%s%r%trac)then
           filename2=TRIM(filename)//'trac.'
           call output_part(pst%s,pst%s%trac,filename2)
        endif
        if(pst%s%r%dust)then
           filename2=TRIM(filename)//'dust.'
           call output_part(pst%s,pst%s%dust,filename2)
        endif
     endif
  endif

end subroutine r_output_part
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine output_part(s,p,filename)
  use amr_parameters, only: ndim,i8b,flen,nhilbert
  use ramses_commons, only: ramses_t,open_part_file,close_part_file,write_hilbert_index
  use hilbert, only: hilbert_key
  use pm_commons, only: part_t
  use posix_io, only: pio_t,pio_open,pio_close
  implicit none
  type(ramses_t)::s
  type(part_t)::p
  character(LEN=flen)::filename
  !-----------------------------------
  ! Output part data to file
  !-----------------------------------
  integer::i,idim,ilun,ivar
  integer(kind=8),dimension(1:p%nvaralloc+1)::nskip
  integer(kind=8)::offset
  real(kind=4),allocatable,dimension(:)::xsp
  integer(i8b),allocatable,dimension(:)::ii8
  integer,allocatable,dimension(:)::ll
  type(pio_t)::f
  integer::ilevel,ipart
  integer(kind=8)::k
  integer(kind=8),dimension(1:ndim)::ix8
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::ishift
  integer(kind=8),allocatable,dimension(:,:)::hrec
  real(kind=8)::ckey_factor
  character(LEN=flen)::fileidx

  associate(r=>s%r,g=>s%g,m=>s%m)

  ! Sort the particles of each level by Hilbert key into p%sortp
  if(r%output_sort=='hilbert')then
     call hilbert_sort_part(s,p,hrec,ishift)
  endif

  call open_part_file(s,p,filename,nskip,ilun)
  call pio_open(f,ilun)

  allocate(xsp(1:p%npart))

  ! Write position
  do idim=1,ndim
     do i=1,p%npart
        xsp(i)=p%xp(i,idim)
     end do
     offset=nskip(idim)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  end do

  ! Write velocity
  do idim=1,ndim
     do i=1,p%npart
        xsp(i)=p%vp(i,idim)
     end do
     offset=nskip(idim+ndim)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  end do
  ivar=2*ndim

  ! Write mass
  do i=1,p%npart
     xsp(i)=p%mp(i)
  end do
  ivar=ivar+1
  offset=nskip(ivar)-1
  call write_part_column(s,p,f,xsp,offset,ishift)

  ! Write potential (optional)
  if(allocated(p%phip))then
     do i=1,p%npart
        xsp(i)=p%phip(i)
     end do
     if(g%nstep==0)xsp=0.0 ! Potential not computed before the first kick
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  ! Write metallicity
  if(allocated(p%zp))then
     do i=1,p%npart
        xsp(i)=p%zp(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  ! Write acceleration
  if(allocated(p%fp))then
     do idim=1,ndim
        do i=1,p%npart
           xsp(i)=p%fp(i,idim)
        end do
        ivar=ivar+1
        offset=nskip(ivar)-1
        call write_part_column(s,p,f,xsp,offset,ishift)
     end do
  endif

  ! Write angular momentum
  if(allocated(p%jp))then
     do idim=1,ndim
        do i=1,p%npart
           xsp(i)=p%jp(i,idim)
        end do
        ivar=ivar+1
        offset=nskip(ivar)-1
        call write_part_column(s,p,f,xsp,offset,ishift)
     end do
  endif

  ! Write birth time
  if(allocated(p%tp))then
     do i=1,p%npart
        xsp(i)=p%tp(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  ! Write merging time
  if(allocated(p%tm))then
     do i=1,p%npart
        xsp(i)=p%tm(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  ! Write specific internal energy
  if(allocated(p%up))then
     do i=1,p%npart
        xsp(i)=p%up(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  allocate(ll(1:p%npart))

  ! Write level
  do i=1,p%npart
     ll(i)=p%levelp(i)
  end do
  ivar=ivar+1
  offset=nskip(ivar)-1
  call write_part_column(s,p,f,ll,offset,ishift)

  ! Write last accretion step
  if(allocated(p%nacc))then
     do i=1,p%npart
        ll(i)=p%nacc(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,ll,offset,ishift)
  endif

  deallocate(ll)

  allocate(ii8(1:p%npart))

  ! Write identity
  do i=1,p%npart
     ii8(i)=p%idp(i)
  end do
  ivar=ivar+1
  offset=nskip(ivar)-1
  call write_part_column(s,p,f,ii8,offset,ishift)

  ! Write merging identity
  if(allocated(p%idm))then
     do i=1,p%npart
        ii8(i)=p%idm(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,ii8,offset,ishift)
  endif

  ! Write tracking identity
  if(allocated(p%idt))then
     do i=1,p%npart
        ii8(i)=p%idt(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,ii8,offset,ishift)
  endif

  deallocate(ii8)

  ! Write size
  if(allocated(p%size))then
     do i=1,p%npart
        xsp(i)=p%size(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  ! Write charge
  if(allocated(p%charge))then
     do i=1,p%npart
        xsp(i)=p%charge(i)
     end do
     ivar=ivar+1
     offset=nskip(ivar)-1
     call write_part_column(s,p,f,xsp,offset,ishift)
  endif

  deallocate(xsp)

  call pio_close(f)
  call close_part_file(s,p,filename,nskip,ilun)

  ! Write the Hilbert index of this particle type. The key is computed
  ! exactly as in sort_hilbert at its last level (ilevel-1).
  if(r%output_sort=='hilbert')then
     do k=1,size(hrec,2)
        ilevel=int(hrec(1,k))
        ipart=p%sortp(p%headp(ilevel)+hrec(2,k)-1)
        ckey_factor=2.0**(ilevel-1)/r%boxlen
        ix8=int((p%xp(ipart,1:ndim)+m%skip(1:ndim))*ckey_factor,kind=8)
        hrec(5:4+nhilbert,k)=hilbert_key(ix8,ilevel-1)
     end do
     fileidx=TRIM(filename)//'hilbert'
     call write_hilbert_index(s,fileidx,hrec)
     deallocate(hrec)
  endif

  end associate

end subroutine output_part
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine hilbert_sort_part(s,p,hrec,ishift)
  use amr_parameters, only: ndim
  use ramses_commons, only: ramses_t,sort_hilbert,hilbert_index_records
  use pm_commons, only: part_t
  implicit none
  type(ramses_t)::s
  type(part_t)::p
  integer(kind=8),allocatable,dimension(:,:),intent(out)::hrec
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(out)::ishift
  !-----------------------------------------------------------
  ! Sort the particles of each level by Hilbert key into p%sortp,
  ! which is scratch until the next rho_fine. The particle arrays
  ! are not touched: each column is written level by level in that
  ! order by write_part_column. Returns the index records and the
  ! level offsets of hilbert_index_records. Used by output_part and
  ! output_peak_part, so that both files list particles in the same order.
  !-----------------------------------------------------------
  integer::ilevel,i
  integer,dimension(1:ndim)::ix
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::npart_lev

  associate(r=>s%r,g=>s%g,m=>s%m)

  if(r%output_sort=='hilbert')then
     do ilevel=r%levelmin,r%nlevelmax
        npart_lev(ilevel)=p%tailp(ilevel)-p%headp(ilevel)+1
        do i=p%headp(ilevel),p%tailp(ilevel)
           p%sortp(i)=i
        end do
        ix=0
        call sort_hilbert(r,g,m,p,p%headp(ilevel),p%tailp(ilevel),ix,0,1,ilevel-1)
     end do
     call hilbert_index_records(s,npart_lev,hrec,ishift)
  endif

  end associate

end subroutine hilbert_sort_part
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine write_part_column_r4(s,p,f,x,offset,ishift)
  use ramses_commons, only: ramses_t
  use pm_commons, only: part_t
  use posix_io, only: pio_t,pio_write_array
  implicit none
  type(ramses_t)::s
  type(part_t)::p
  type(pio_t)::f
  real(kind=4),dimension(1:p%npart)::x
  integer(kind=8)::offset
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::ishift
  !-----------------------------------------------------------
  ! Write one particle column. With output_sort=='hilbert', the
  ! column is written level by level in p%sortp order, each level
  ! at its place in the level-major file (see output_part).
  !-----------------------------------------------------------
  real(kind=4),allocatable,dimension(:)::xl
  integer::ilevel,i
  integer(kind=8)::off

  if(s%r%output_sort=='hilbert')then
     do ilevel=s%r%levelmin,s%r%nlevelmax
        allocate(xl(p%headp(ilevel):p%tailp(ilevel)))
        do i=p%headp(ilevel),p%tailp(ilevel)
           xl(i)=x(p%sortp(i))
        end do
        off=offset+storage_size(xl)/8*ishift(ilevel)
        call pio_write_array(f,xl,off)
        deallocate(xl)
     end do
  else
     call pio_write_array(f,x,offset)
  endif

end subroutine write_part_column_r4
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine write_part_column_i4(s,p,f,x,offset,ishift)
  use ramses_commons, only: ramses_t
  use pm_commons, only: part_t
  use posix_io, only: pio_t,pio_write_array
  implicit none
  type(ramses_t)::s
  type(part_t)::p
  type(pio_t)::f
  integer(kind=4),dimension(1:p%npart)::x
  integer(kind=8)::offset
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::ishift
  !-----------------------------------------------------------
  ! Same as write_part_column_r4 for an integer(kind=4) column.
  !-----------------------------------------------------------
  integer(kind=4),allocatable,dimension(:)::xl
  integer::ilevel,i
  integer(kind=8)::off

  if(s%r%output_sort=='hilbert')then
     do ilevel=s%r%levelmin,s%r%nlevelmax
        allocate(xl(p%headp(ilevel):p%tailp(ilevel)))
        do i=p%headp(ilevel),p%tailp(ilevel)
           xl(i)=x(p%sortp(i))
        end do
        off=offset+storage_size(xl)/8*ishift(ilevel)
        call pio_write_array(f,xl,off)
        deallocate(xl)
     end do
  else
     call pio_write_array(f,x,offset)
  endif

end subroutine write_part_column_i4
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine write_part_column_i8(s,p,f,x,offset,ishift)
  use ramses_commons, only: ramses_t
  use pm_commons, only: part_t
  use posix_io, only: pio_t,pio_write_array
  implicit none
  type(ramses_t)::s
  type(part_t)::p
  type(pio_t)::f
  integer(kind=8),dimension(1:p%npart)::x
  integer(kind=8)::offset
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::ishift
  !-----------------------------------------------------------
  ! Same as write_part_column_r4 for an integer(kind=8) column.
  !-----------------------------------------------------------
  integer(kind=8),allocatable,dimension(:)::xl
  integer::ilevel,i
  integer(kind=8)::off

  if(s%r%output_sort=='hilbert')then
     do ilevel=s%r%levelmin,s%r%nlevelmax
        allocate(xl(p%headp(ilevel):p%tailp(ilevel)))
        do i=p%headp(ilevel),p%tailp(ilevel)
           xl(i)=x(p%sortp(i))
        end do
        off=offset+storage_size(xl)/8*ishift(ilevel)
        call pio_write_array(f,xl,off)
        deallocate(xl)
     end do
  else
     call pio_write_array(f,x,offset)
  endif

end subroutine write_part_column_i8
!#######################################################
!#######################################################
!#######################################################
!#######################################################
subroutine backup_part(r,g,p,filename)
  use amr_parameters, only: ndim, dp, i8b, flen
  use amr_commons, only: run_t, global_t
  use pm_commons, only: part_t
  use posix_io, only: pio_t, pio_open, pio_write_array, pio_close
  implicit none
  type(run_t)::r
  type(global_t)::g
  type(part_t)::p
  character(LEN=flen)::filename

  integer::i,idim,ilun,ierr
  character(LEN=flen)::fileloc
  character(LEN=5)::nchar
  integer(kind=8)::offset
  real(dp),allocatable,dimension(:)::xdp
  integer(i8b),allocatable,dimension(:)::ii8
  integer,allocatable,dimension(:)::ll
  logical::file_exist
  type(pio_t)::f

  ilun=10

  call title(g%myid,nchar)
  fileloc=TRIM(filename)//TRIM(nchar)
  inquire(file=fileloc, exist=file_exist)
  if (file_exist) then
     open(unit=ilun,file=fileloc,iostat=ierr)
     close(ilun,status="delete")
  end if
  open(unit=ilun,file=TRIM(fileloc),access="stream",action="write",form='unformatted')
  rewind(ilun)

  ! Write header
  write(ilun)ndim
  write(ilun)p%npart

  ! Bulk data starts right after the header
  inquire(unit=ilun,pos=offset)
  offset=offset-1
  call pio_open(f,ilun)

  allocate(xdp(1:p%npart))

  ! Write position
  do idim=1,ndim
     do i=1,p%npart
        xdp(i)=p%xp(i,idim)
     end do
     call pio_write_array(f,xdp,offset)
  end do

  ! Write velocity
  do idim=1,ndim
     do i=1,p%npart
        xdp(i)=p%vp(i,idim)
     end do
     call pio_write_array(f,xdp,offset)
  end do

  ! Write mass
  do i=1,p%npart
     xdp(i)=p%mp(i)
  end do
  call pio_write_array(f,xdp,offset)

  ! Write metallicity
  if(allocated(p%zp))then
     do i=1,p%npart
        xdp(i)=p%zp(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  ! Write acceleration
  if(allocated(p%fp))then
     do idim=1,ndim
        do i=1,p%npart
           xdp(i)=p%fp(i,idim)
        end do
        call pio_write_array(f,xdp,offset)
     end do
  endif

  ! Write angular momentum
  if(allocated(p%jp))then
     do idim=1,ndim
        do i=1,p%npart
           xdp(i)=p%jp(i,idim)
        end do
        call pio_write_array(f,xdp,offset)
     end do
  endif

  ! Write birth time
  if(allocated(p%tp))then
     do i=1,p%npart
        xdp(i)=p%tp(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  ! Write merging time
  if(allocated(p%tm))then
     do i=1,p%npart
        xdp(i)=p%tm(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  ! Write specific internal energy
  if(allocated(p%up))then
     do i=1,p%npart
        xdp(i)=p%up(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  allocate(ll(1:p%npart))

  ! Write level
  do i=1,p%npart
     ll(i)=p%levelp(i)
  end do
  call pio_write_array(f,ll,offset)

  ! Write last accretion step
  if(allocated(p%nacc))then
     do i=1,p%npart
        ll(i)=p%nacc(i)
     end do
     call pio_write_array(f,ll,offset)
  endif

  deallocate(ll)

  allocate(ii8(1:p%npart))

  ! Write identity
  do i=1,p%npart
     ii8(i)=p%idp(i)
  end do
  call pio_write_array(f,ii8,offset)

  ! Write merging identity
  if(allocated(p%idm))then
     do i=1,p%npart
        ii8(i)=p%idm(i)
     end do
     call pio_write_array(f,ii8,offset)
  endif

  ! Write tracking identity
  if(allocated(p%idt))then
     do i=1,p%npart
        ii8(i)=p%idt(i)
     end do
     call pio_write_array(f,ii8,offset)
  endif

  deallocate(ii8)

  ! Write size
  if(allocated(p%size))then
     do i=1,p%npart
        xdp(i)=p%size(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  ! Write charge
  if(allocated(p%charge))then
     do i=1,p%npart
        xdp(i)=p%charge(i)
     end do
     call pio_write_array(f,xdp,offset)
  endif

  deallocate(xdp)

  call pio_close(f)
  close(ilun)

end subroutine backup_part
!#######################################################
!#######################################################
!#######################################################
!#######################################################
end module output_part_module
