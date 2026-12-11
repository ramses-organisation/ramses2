module ramses_commons
  use amr_commons, only: run_t,global_t,mesh_t,hydro_params_t
  use pm_commons, only: part_t
  use turb_commons, only: turb_t
  use mdl_module, only: mdl_t
  use clfind_commons, only: clump_t
  use cooling_module, only: cooling_t
  use coolrates_module, only: neq_cooling_t
  use SED_module, only: sed_table_t

  type ramses_t

     type(run_t)::r
     type(global_t)::g
     type(mesh_t),pointer::m => null()
     type(mesh_t),pointer::m_mg => null()
     type(part_t)::p
     type(part_t)::star
     type(part_t)::sink
     type(part_t)::core
     type(part_t)::tree
     type(part_t)::trac
     type(part_t)::dust
     type(part_t)::gas
     type(clump_t),pointer::c => null()
     type(turb_t)::turb
     type(cooling_t)::cool
     type(neq_cooling_t)::tables
     type(sed_table_t)::SED
     type(hydro_params_t)::h_params
     type(mdl_t),pointer::mdl => null()

  end type ramses_t

  type pst_t

     type(ramses_t),pointer::s => null()
     type(pst_t),pointer::pLower => null()
     integer::iUpper = -1
     integer::nLower = 0
     integer::nUpper = 0

  end type pst_t

contains
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine open_file(s,filename,nskip,ilun)
  use hydro_parameters, only: nvar
  use rt_parameters, only: nrtvar
  use cr_parameters, only: ncruvar
  use amr_parameters, only: ndim,flen,twotondim
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  character(len=flen),intent(in)::filename
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(out)::nskip
  integer,intent(out)::ilun
#ifndef WITHOUTMPI
  integer::info,reqsend,reqrecv,tag1=100,tag2=200
  integer,dimension(MPI_STATUS_SIZE)::reqstatus
#endif
  character(LEN=flen)::fileloc
  character(LEN=5)::nchar
  integer,dimension(1:s%r%nfile+1)::istart
  integer::i,ifile,ncpufile,nremain,ilevel,ierr
  integer(kind=8)::iskip=0
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax)::noct
  logical::file_exist

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ncpufile=g%ncpu/r%nfile
  nremain=g%ncpu-r%nfile*ncpufile
  istart(1)=1
  do i=1,r%nfile
     if(i.LE.nremain)then
        istart(i+1)=istart(i)+ncpufile+1
     else
        istart(i+1)=istart(i)+ncpufile
     endif
  end do

  ifile=1
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        exit
     end if
  end do

#ifndef WITHOUTMPI
  if(g%myid.EQ.istart(ifile+1)-1)then
     noct=m%noct(s%r%levelmin:s%r%nlevelmax)
     if(g%myid.GT.istart(ifile))then
     call MPI_ISEND(noct,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid-2,tag1,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
     endif
  elseif(g%myid.GT.istart(ifile))then
     call MPI_IRECV(noct,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid,tag1,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
     noct=noct+m%noct(s%r%levelmin:s%r%nlevelmax)
     call MPI_ISEND(noct,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid-2,tag1,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
  elseif(g%myid.EQ.istart(ifile))then
     call MPI_IRECV(noct,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid,tag1,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
     noct=noct+m%noct(s%r%levelmin:s%r%nlevelmax)
  else
     write(*,*)'Problem in open_file'
  endif
#else
  noct=m%noct(s%r%levelmin:s%r%nlevelmax)
#endif

  if(g%myid.EQ.istart(ifile))then

     ilun=10+istart(ifile)
     call title(ifile,nchar)
     fileloc=TRIM(filename)//TRIM(nchar)
     inquire(file=fileloc, exist=file_exist)
     if (file_exist) then
        open(unit=ilun,file=fileloc,iostat=ierr)
        close(ilun,status="delete")
     end if

     if(index(filename,'clump').NE.0)then
        open(unit=ilun,file=fileloc,form='formatted')
        write(ilun,'(240A)')'     index     parent       halo      ncell      npart'//&
             & '    rho_min            rho_max            rho_sad            rho_ave    '//&
             & '        mpatch             mass               r200               rmax               c200   '//&
             & '            pos_x              pos_y              pos_z      '//&
             & '        vel_x              vel_y              vel_z'
     else
        open(unit=ilun,file=fileloc,access="stream",action="write",form='unformatted')
        write(ilun)ndim
#ifdef MHD
        if(index(filename,'hydro').NE.0)write(ilun)nvar+3
#else
        if(index(filename,'hydro').NE.0)write(ilun)nvar
#endif
        if(index(filename,'grav').NE.0)write(ilun)ndim+1
        if(index(filename,'peak').NE.0)write(ilun)3
        if(index(filename,'rt').NE.0)write(ilun)nrtvar
        if(index(filename,'cr').NE.0)write(ilun)ncruvar
        write(ilun)r%levelmin
        write(ilun)r%nlevelmax
        do ilevel=r%levelmin,r%nlevelmax
           if(noct(ilevel)>2147483647_8)then
              write(*,*)'Too many octs at level=',ilevel
              write(*,*)'Increase nfile=',r%nfile
              stop
           endif
           write(ilun)int(noct(ilevel),kind=4)
        end do
     endif

     if(index(filename,'amr').NE.0)iskip=13+(r%nlevelmax-r%levelmin+1)*4
     if(index(filename,'hydro').NE.0)iskip=17+(r%nlevelmax-r%levelmin+1)*4
     if(index(filename,'grav').NE.0)iskip=17+(r%nlevelmax-r%levelmin+1)*4
     if(index(filename,'peak').NE.0)iskip=17+(r%nlevelmax-r%levelmin+1)*4
     if(index(filename,'rt').NE.0)iskip=17+(r%nlevelmax-r%levelmin+1)*4
     if(index(filename,'cr').NE.0)iskip=17+(r%nlevelmax-r%levelmin+1)*4

     do ilevel=r%levelmin,r%nlevelmax
        nskip(ilevel)=iskip
        if(index(filename,'amr').NE.0)iskip=iskip+(4*ndim+4)*noct(ilevel)
#ifdef MHD
        if(index(filename,'hydro').NE.0)iskip=iskip+(4*twotondim*(nvar+3))*noct(ilevel)
#else
        if(index(filename,'hydro').NE.0)iskip=iskip+(4*twotondim*nvar)*noct(ilevel)
#endif
        if(index(filename,'grav').NE.0)iskip=iskip+(4*twotondim*(ndim+1))*noct(ilevel)
        if(index(filename,'peak').NE.0)iskip=iskip+(4*twotondim*3)*noct(ilevel)
        if(index(filename,'rt').NE.0)iskip=iskip+(4*twotondim*nrtvar)*noct(ilevel)
        if(index(filename,'cr').NE.0)iskip=iskip+(4*twotondim*ncruvar)*noct(ilevel)
     end do

  elseif(g%myid.GT.istart(ifile))then

#ifndef WITHOUTMPI
     call MPI_IRECV(nskip,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid-2,tag2,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
#endif
     ilun=10+istart(ifile)
     call title(ifile,nchar)
     fileloc=TRIM(filename)//TRIM(nchar)
     inquire(file=fileloc, exist=file_exist)
     if (.not. file_exist) then
        write(*,*)'Problem in open_file'
        stop
     end if

     if(index(filename,'clump').NE.0)then
        open(unit=ilun,file=fileloc,form='formatted',access='append')
     else
        open(unit=ilun,file=fileloc,access="stream",action="write",form='unformatted')
     endif

  end if

  end associate

end subroutine open_file
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine close_file(s,filename,nskip,ilun)
  use hydro_parameters, only: nvar
  use rt_parameters, only: nrtvar
  use cr_parameters, only: ncruvar
  use amr_parameters, only: ndim,flen,twotondim
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  character(len=flen),intent(in)::filename
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(inout)::nskip
  integer,intent(in)::ilun
#ifndef WITHOUTMPI
  integer::info,reqsend,tag2=200
  integer,dimension(MPI_STATUS_SIZE)::reqstatus
#endif
  integer,dimension(1:s%r%nfile+1)::istart
  integer::ncpufile,nremain
  integer::i,ifile,ilevel
  integer(kind=8)::iskip

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ncpufile=g%ncpu/r%nfile
  nremain=g%ncpu-r%nfile*ncpufile
  istart(1)=1
  do i=1,r%nfile
     if(i.LE.nremain)then
        istart(i+1)=istart(i)+ncpufile+1
     else
        istart(i+1)=istart(i)+ncpufile
     endif
  end do

  ifile=1
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        exit
     end if
  end do

  close(ilun)

  if(g%myid.LT.istart(ifile+1)-1)then

     do ilevel=r%levelmin,r%nlevelmax
        iskip=nskip(ilevel)
        if(index(filename,'amr').NE.0)iskip=iskip+(4*ndim+4)*int(m%noct(ilevel),kind=8)
#ifdef MHD
        if(index(filename,'hydro').NE.0)iskip=iskip+(4*twotondim*(nvar+3))*int(m%noct(ilevel),kind=8)
#else
        if(index(filename,'hydro').NE.0)iskip=iskip+(4*twotondim*nvar)*int(m%noct(ilevel),kind=8)
#endif
        if(index(filename,'grav').NE.0)iskip=iskip+(4*twotondim*(ndim+1))*int(m%noct(ilevel),kind=8)
        if(index(filename,'peak').NE.0)iskip=iskip+(4*twotondim*3)*int(m%noct(ilevel),kind=8)
        if(index(filename,'rt').NE.0)iskip=iskip+(4*twotondim*nrtvar)*int(m%noct(ilevel),kind=8)
        if(index(filename,'cr').NE.0)iskip=iskip+(4*twotondim*ncruvar)*int(m%noct(ilevel),kind=8)
        nskip(ilevel)=iskip
     end do

#ifndef WITHOUTMPI
     call MPI_ISEND(nskip,r%nlevelmax-r%levelmin+1,MPI_INTEGER8,g%myid,tag2,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
#endif
  end if

  end associate

end subroutine close_file
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine open_part_file(s,p,filename,nskip,ilun)
  use amr_parameters, only: ndim,flen,twotondim,i8b
  use pm_commons, only: part_t
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  type(part_t)::p
  character(len=flen),intent(in)::filename
  integer(kind=8), dimension(1:p%nvaralloc+1),intent(out)::nskip
  integer, intent(out)::ilun
#ifndef WITHOUTMPI
  integer::info,reqsend,reqrecv,tag1=100,tag2=200
  integer,dimension(MPI_STATUS_SIZE)::reqstatus
#endif
  character(LEN=flen)::fileloc
  character(LEN=5)::nchar
  integer,dimension(1:s%r%nfile+1)::istart
  integer::i,idim,ivar,ifile,ncpufile,nremain,ierr
  integer(kind=8)::npart
  logical::file_exist

  associate(r=>s%r,g=>s%g,m=>s%m,mdl=>s%mdl)

  ncpufile=g%ncpu/r%nfile
  nremain=g%ncpu-r%nfile*ncpufile
  istart(1)=1
  do i=1,r%nfile
     if(i.LE.nremain)then
        istart(i+1)=istart(i)+ncpufile+1
     else
        istart(i+1)=istart(i)+ncpufile
     endif
  end do

  ifile=1
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        exit
     end if
  end do

#ifndef WITHOUTMPI
  if(g%myid.EQ.istart(ifile+1)-1)then
     npart=p%npart
     if(g%myid.GT.istart(ifile))then
     call MPI_ISEND(npart,1,MPI_INTEGER8,g%myid-2,tag1,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
     endif
  elseif(g%myid.GT.istart(ifile))then
     call MPI_IRECV(npart,1,MPI_INTEGER8,g%myid,tag1,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
     npart=npart+p%npart
     call MPI_ISEND(npart,1,MPI_INTEGER8,g%myid-2,tag1,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
  elseif(g%myid.EQ.istart(ifile))then
     call MPI_IRECV(npart,1,MPI_INTEGER8,g%myid,tag1,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
     npart=npart+p%npart
  else
     write(*,*)'Problem in open_part_file'
  endif
#else
  npart=p%npart
#endif

  if(g%myid.EQ.istart(ifile))then

     ilun=10+istart(ifile)
     call title(ifile,nchar)
     fileloc=TRIM(filename)//TRIM(nchar)
     inquire(file=fileloc, exist=file_exist)
     if (file_exist) then
        open(unit=ilun,file=fileloc,iostat=ierr)
        close(ilun,status="delete")
     end if
     open(unit=ilun,file=fileloc,access="stream",action="write",form='unformatted')

     write(ilun)ndim
     if(npart>2147483647_8)then
        write(*,*)'Too many particles in output_part'
        write(*,*)'Increase nfile=',r%nfile
        stop
     endif
     write(ilun)int(npart,kind=4)
     nskip(1)=9

     ! Positions
     do ivar=1,ndim
        nskip(ivar+1)=nskip(ivar)+4*npart
     end do
     ! Velocities
     do ivar=ndim+1,2*ndim
        nskip(ivar+1)=nskip(ivar)+4*npart
     end do
     ! Masses
     ivar=2*ndim+1
     nskip(ivar+1)=nskip(ivar)+4*npart
     ! Potentials
     if(allocated(p%phip))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Metallicities
     if(allocated(p%zp))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Acceleration
     if(allocated(p%fp))then
        do idim=1,ndim
           ivar=ivar+1
           nskip(ivar+1)=nskip(ivar)+4*npart
        end do
     endif
     ! Angular momentum
     if(allocated(p%jp))then
        do idim=1,ndim
           ivar=ivar+1
           nskip(ivar+1)=nskip(ivar)+4*npart
        end do
     endif
     ! Birth times
     if(allocated(p%tp))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Merging times
     if(allocated(p%tm))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Specific internal energy
     if(allocated(p%up))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Levels
     ivar=ivar+1
     nskip(ivar+1)=nskip(ivar)+4*npart
     ! Last accretion steps
     if(allocated(p%nacc))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     ! Identities
     ivar=ivar+1
     nskip(ivar+1)=nskip(ivar)+i8b*npart
     ! Merging identities
     if(allocated(p%idm))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+i8b*npart
     endif
     ! Tracking identities
     if(allocated(p%idt))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+i8b*npart
     endif
     if(allocated(p%size))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif
     if(allocated(p%charge))then
        ivar=ivar+1
        nskip(ivar+1)=nskip(ivar)+4*npart
     endif

  elseif(g%myid.GT.istart(ifile))then

#ifndef WITHOUTMPI
     call MPI_IRECV(nskip,p%nvaralloc+1,MPI_INTEGER8,g%myid-2,tag2,MPI_COMM_WORLD,reqrecv,info)
     call MPI_WAIT(reqrecv,reqstatus,info)
#endif
     ilun=10+istart(ifile)
     call title(ifile,nchar)
     fileloc=TRIM(filename)//TRIM(nchar)
     inquire(file=fileloc, exist=file_exist)
     if (.not. file_exist) then
        write(*,*)'Problem in open_part_file'
        stop
     end if
     open(unit=ilun,file=fileloc,access="stream",action="write",form='unformatted')

  end if

  end associate

end subroutine open_part_file
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine close_part_file(s,p,filename,nskip,ilun)
  use amr_parameters, only: ndim,flen,twotondim,i8b
  use pm_commons, only: part_t
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  type(part_t)::p
  character(len=flen),intent(in)::filename
  integer(kind=8), dimension(1:p%nvaralloc+1),intent(inout)::nskip
  integer, intent(in)::ilun
#ifndef WITHOUTMPI
  integer::info,reqsend,tag2=200
  integer,dimension(MPI_STATUS_SIZE)::reqstatus
#endif
  integer,dimension(1:s%r%nfile+1)::istart
  integer::ncpufile,nremain
  integer::i,ivar,idim,ifile

  associate(r=>s%r,g=>s%g)

  ncpufile=g%ncpu/r%nfile
  nremain=g%ncpu-r%nfile*ncpufile
  istart(1)=1
  do i=1,r%nfile
     if(i.LE.nremain)then
        istart(i+1)=istart(i)+ncpufile+1
     else
        istart(i+1)=istart(i)+ncpufile
     endif
  end do

  ifile=1
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        exit
     end if
  end do

  close(ilun)

  if(g%myid.LT.istart(ifile+1)-1)then

     ! Positions
     do ivar=1,ndim
        nskip(ivar)=nskip(ivar)+4*p%npart
     end do
     ! Velocities
     do ivar=ndim+1,2*ndim
        nskip(ivar)=nskip(ivar)+4*p%npart
     end do
     ! Masses
     ivar=2*ndim+1
     nskip(ivar)=nskip(ivar)+4*p%npart
     ! Potentials
     if(allocated(p%phip))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Metallicities
     if(allocated(p%zp))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Accelerations
     if(allocated(p%fp))then
        do idim=1,ndim
           ivar=ivar+1
           nskip(ivar)=nskip(ivar)+4*p%npart
        end do
     endif
     ! Angular momenta
     if(allocated(p%jp))then
        do idim=1,ndim
           ivar=ivar+1
           nskip(ivar)=nskip(ivar)+4*p%npart
        end do
     endif
     ! Birth times
     if(allocated(p%tp))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Merging times
     if(allocated(p%tm))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Specific internal energy
     if(allocated(p%up))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Levels
     ivar=ivar+1
     nskip(ivar)=nskip(ivar)+4*p%npart
     ! Last accretion steps
     if(allocated(p%nacc))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     ! Identities
     ivar=ivar+1
     nskip(ivar)=nskip(ivar)+i8b*p%npart
     ! Merging identities
     if(allocated(p%idm))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+i8b*p%npart
     endif
     ! Tracking identities
     if(allocated(p%idt))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+i8b*p%npart
     endif
     if(allocated(p%size))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif
     if(allocated(p%charge))then
        ivar=ivar+1
        nskip(ivar)=nskip(ivar)+4*p%npart
     endif

#ifndef WITHOUTMPI
     call MPI_ISEND(nskip,p%nvaralloc+1,MPI_INTEGER8,g%myid,tag2,MPI_COMM_WORLD,reqsend,info)
     call MPI_WAIT(reqsend,reqstatus,info)
#endif
  end if

  end associate

end subroutine close_part_file
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine write_hilbert_index(s,filename,level_major,nitem,hkey_chunk)
  use amr_parameters, only: ndim,flen,nhilbert
  use mdl_module, only: mdl_abort
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  character(len=flen),intent(in)::filename
  logical,intent(in)::level_major
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(in)::nitem
  integer(kind=8),dimension(1:,1:,1:,s%r%levelmin:),intent(in)::hkey_chunk
  !------------------------------------------------------------------
  ! Write the Hilbert index file of one output family (amr.hilbert,
  ! part.hilbert, star.hilbert...), used by readers to load only the
  ! chunks of items that overlap a sub-box.
  ! Each rank gives its number of items per level, nitem(L), and the
  ! Hilbert keys of its chunks, hkey_chunk(1:nhilbert,1:2,j,L): first (1)
  ! and last (2) key of chunk j of level L, which holds the items
  ! (j-1)*hilbert_chunk+1 to min(j*hilbert_chunk,nitem(L)) of that level.
  ! Only j=1 to (nitem(L)+hilbert_chunk-1)/hilbert_chunk are used.
  ! level_major=.true. : each file is written level by level, with the
  !                      ranks concatenated inside each level (amr, hydro...)
  ! level_major=.false.: each file is written rank by rank, levels in
  !                      order inside each rank (particles)
  ! File format (stream, native byte order, written by rank 1):
  !   int4 ndim,nhilbert,levelmin,nlevelmax,nfile,hilbert_chunk
  !   int8 nchunk(levelmin:nlevelmax,1:nfile)
  !   for ifile=1,nfile, for ilevel=levelmin,nlevelmax:
  !     int8 hkey_first(1:nhilbert,nchunk)  inclusive
  !     int8 hkey_last(1:nhilbert,nchunk)   inclusive
  !     int8 istart(nchunk)  0-based item index in the level block of
  !                          the file (level_major) or in the file
  !     int4 ncount(nchunk)
  !------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer,dimension(1:s%r%nfile+1)::istart
  integer::i,icpu,ifile,ilevel,ncpufile,nremain,ilun,nlev
  integer(kind=8)::nchunk_loc,ntot,n,j,k,ioff,iitem
  integer,dimension(1:s%g%ncpu)::recvcounts,displs
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax,1:s%g%ncpu)::nitem_all,nch,ich
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax,1:s%r%nfile)::nchunk
  integer(kind=8),allocatable,dimension(:,:,:)::hkey_send,hkey_all
  integer(kind=8),allocatable,dimension(:,:)::kfirst,klast
  integer(kind=8),allocatable,dimension(:)::ist
  integer,allocatable,dimension(:)::nc

  associate(r=>s%r,g=>s%g)

  if(r%output_sort=='hilbert')then

  nlev=r%nlevelmax-r%levelmin+1

  ! Pack the used chunk keys of this rank, level by level
  nchunk_loc=sum((nitem+r%hilbert_chunk-1)/r%hilbert_chunk)
  allocate(hkey_send(1:nhilbert,1:2,1:nchunk_loc))
  k=0
  do ilevel=r%levelmin,r%nlevelmax
     do j=1,(nitem(ilevel)+r%hilbert_chunk-1)/r%hilbert_chunk
        k=k+1
        hkey_send(:,:,k)=hkey_chunk(:,:,j,ilevel)
     end do
  end do

  ! Gather the item counts on rank 1
#ifndef WITHOUTMPI
  call MPI_GATHER(nitem,nlev,MPI_INTEGER8,nitem_all,nlev,MPI_INTEGER8,0,MPI_COMM_WORLD,info)
#else
  nitem_all(:,1)=nitem
#endif

  ! Chunks per rank and level, and 0-based global chunk offsets
  if(g%myid==1)then
     nch=(nitem_all+r%hilbert_chunk-1)/r%hilbert_chunk
     ntot=0
     do icpu=1,g%ncpu
        do ilevel=r%levelmin,r%nlevelmax
           ich(ilevel,icpu)=ntot
           ntot=ntot+nch(ilevel,icpu)
        end do
     end do
     if(2*nhilbert*ntot>2147483647_8)then
        write(*,*)'Too many chunks in ',TRIM(filename)
        write(*,*)'Increase hilbert_chunk=',r%hilbert_chunk
        call mdl_abort(s%mdl)
     endif
     do icpu=1,g%ncpu
        recvcounts(icpu)=int(2*nhilbert*sum(nch(:,icpu)))
        displs(icpu)=int(2*nhilbert*ich(r%levelmin,icpu))
     end do
     allocate(hkey_all(1:nhilbert,1:2,1:ntot))
  else
     allocate(hkey_all(1:nhilbert,1:2,1:0))
  endif

  ! Gather the chunk keys on rank 1
#ifndef WITHOUTMPI
  call MPI_GATHERV(hkey_send,int(2*nhilbert*nchunk_loc),MPI_INTEGER8, &
       & hkey_all,recvcounts,displs,MPI_INTEGER8,0,MPI_COMM_WORLD,info)
#else
  hkey_all=hkey_send
#endif

  if(g%myid==1)then

     ! Same rank to file split as open_file
     ncpufile=g%ncpu/r%nfile
     nremain=g%ncpu-r%nfile*ncpufile
     istart(1)=1
     do i=1,r%nfile
        if(i.LE.nremain)then
           istart(i+1)=istart(i)+ncpufile+1
        else
           istart(i+1)=istart(i)+ncpufile
        endif
     end do

     do ifile=1,r%nfile
        do ilevel=r%levelmin,r%nlevelmax
           nchunk(ilevel,ifile)=sum(nch(ilevel,istart(ifile):istart(ifile+1)-1))
        end do
     end do

     open(newunit=ilun,file=TRIM(filename),access="stream",action="write", &
          & form='unformatted',status='replace')
     write(ilun)ndim,nhilbert,r%levelmin,r%nlevelmax,r%nfile,r%hilbert_chunk
     write(ilun)nchunk

     do ifile=1,r%nfile
        do ilevel=r%levelmin,r%nlevelmax
           n=nchunk(ilevel,ifile)
           allocate(kfirst(1:nhilbert,1:n),klast(1:nhilbert,1:n),ist(1:n),nc(1:n))
           k=0
           iitem=0
           do icpu=istart(ifile),istart(ifile+1)-1
              if(level_major)then
                 ! Offset inside the level block of this file
                 ioff=iitem
                 iitem=iitem+nitem_all(ilevel,icpu)
              else
                 ! Offset inside this file: previous ranks, then lower levels
                 ioff=sum(nitem_all(:,istart(ifile):icpu-1)) &
                      & +sum(nitem_all(r%levelmin:ilevel-1,icpu))
              endif
              do j=1,nch(ilevel,icpu)
                 k=k+1
                 kfirst(:,k)=hkey_all(:,1,ich(ilevel,icpu)+j)
                 klast(:,k)=hkey_all(:,2,ich(ilevel,icpu)+j)
                 ist(k)=ioff+(j-1)*r%hilbert_chunk
                 nc(k)=int(min(int(r%hilbert_chunk,kind=8),nitem_all(ilevel,icpu)-(j-1)*r%hilbert_chunk))
              end do
           end do
           write(ilun)kfirst
           write(ilun)klast
           write(ilun)ist
           write(ilun)nc
           deallocate(kfirst,klast,ist,nc)
        end do
     end do

     close(ilun)

  endif

  deallocate(hkey_send,hkey_all)

  endif

  end associate

end subroutine write_hilbert_index
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
end module ramses_commons
!##############################################################
!##############################################################
!##############################################################
!##############################################################
module clean_stop_module
contains
recursive subroutine r_clean_stop(pst)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_CLEAN_STOP,pst%iUpper+1)
     call r_clean_stop(pst%pLower)
     call mdl_get_reply(pst%s%mdl,rID,0)
  endif

end subroutine r_clean_stop
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine m_clean_abort(pst)
  ! Stop all ranks cleanly from the master, while the workers wait in mdl_wait
  use ramses_commons, only: pst_t
#ifndef WITHOUTMPI
  use mpi
#endif
  implicit none
  type(pst_t)::pst
#ifndef WITHOUTMPI
  integer::info
#endif

  call r_clean_stop(pst)
#ifndef WITHOUTMPI
  call MPI_FINALIZE(info)
#endif
  stop 1

end subroutine m_clean_abort
end module clean_stop_module
