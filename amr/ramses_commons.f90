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
  integer::i,ifile,icpu_last,ncpufile,nremain,ilevel,ierr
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
  icpu_last=g%ncpu
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        icpu_last=istart(i+1)-1
        exit
     end if
  end do

#ifndef WITHOUTMPI
  if(g%myid.EQ.icpu_last)then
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
  integer::i,ifile,icpu_last,ilevel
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
  icpu_last=g%ncpu
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        icpu_last=istart(i+1)-1
        exit
     end if
  end do

  close(ilun)

  if(g%myid.LT.icpu_last)then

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
  integer::i,idim,ivar,ifile,icpu_last,ncpufile,nremain,ierr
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
  icpu_last=g%ncpu
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        icpu_last=istart(i+1)-1
        exit
     end if
  end do

#ifndef WITHOUTMPI
  if(g%myid.EQ.icpu_last)then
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
  integer::i,ivar,idim,ifile,icpu_last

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
  icpu_last=g%ncpu
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        icpu_last=istart(i+1)-1
        exit
     end if
  end do

  close(ilun)

  if(g%myid.LT.icpu_last)then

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
subroutine hilbert_index_records(s,nitem,hrec,ishift)
  use amr_parameters, only: nhilbert
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(in)::nitem
  integer(kind=8),allocatable,dimension(:,:),intent(out)::hrec
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax),intent(out),optional::ishift
  !------------------------------------------------------------------
  ! First half of the Hilbert index of one output family (see
  ! write_hilbert_index). In each file, the items of each level form
  ! one block, cut into chunks of hilbert_chunk items at fixed positions
  ! of that block, whatever the number of ranks. Each rank gives its
  ! number of items per level, nitem(L), and gets two records, for the
  ! first and the last item, of each piece of chunk it holds:
  !   hrec(1,k)            level
  !   hrec(2,k)            1-based index of the item in this rank's level
  !   hrec(3,k)            1: first item of a piece, 2: last item
  !   hrec(4,k)            0-based position of the item in the level block
  !   hrec(5:4+nhilbert,k) Hilbert key of the item, filled by the caller
  ! Optionally, for level-major files whose ranks get their start position
  ! in rank-major order (open_part_file), ishift(L) is the position of this
  ! rank's level-L items relative to that start, in items.
  !------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer,dimension(1:s%r%nfile+1)::istart
  integer::i,ifile,icpu_last,ilevel,ncpufile,nremain,nlev,ipass
  integer(kind=8)::nrec,ioff,ic,ifirst,ilast,nprev,nbefore
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax,1:s%g%ncpu)::nitem_all

  associate(r=>s%r,g=>s%g)

  if(r%output_sort=='hilbert')then

  nlev=r%nlevelmax-r%levelmin+1
#ifndef WITHOUTMPI
  call MPI_ALLGATHER(nitem,nlev,MPI_INTEGER8,nitem_all,nlev,MPI_INTEGER8,MPI_COMM_WORLD,info)
#else
  nitem_all(:,1)=nitem
#endif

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
  ifile=1
  icpu_last=g%ncpu
  do i=1,r%nfile
     if(g%myid.GE.istart(i).AND.g%myid.LT.istart(i+1))then
        ifile=i
        icpu_last=istart(i+1)-1
        exit
     end if
  end do

  ! Count the records, then fill them
  do ipass=1,2
     nrec=0
     do ilevel=r%levelmin,r%nlevelmax
        if(nitem(ilevel)==0)cycle
        ioff=sum(nitem_all(ilevel,istart(ifile):g%myid-1))
        do ic=ioff/r%hilbert_chunk,(ioff+nitem(ilevel)-1)/r%hilbert_chunk
           ifirst=max(ic*r%hilbert_chunk,ioff)
           ilast=min((ic+1)*r%hilbert_chunk,ioff+nitem(ilevel))-1
           nrec=nrec+2
           if(ipass==2)then
              hrec(1:4,nrec-1)=(/int(ilevel,kind=8),ifirst-ioff+1,1_8,ifirst/)
              hrec(1:4,nrec)=(/int(ilevel,kind=8),ilast-ioff+1,2_8,ilast/)
           endif
        end do
     end do
     if(ipass==1)allocate(hrec(1:4+nhilbert,1:nrec))
  end do

  if(present(ishift))then
     nprev=sum(nitem_all(:,istart(ifile):g%myid-1))
     nbefore=0
     do ilevel=r%levelmin,r%nlevelmax
        ishift(ilevel)=nbefore+sum(nitem_all(ilevel,istart(ifile):g%myid-1))-nprev
        nbefore=nbefore+sum(nitem_all(ilevel,istart(ifile):icpu_last))
     end do
  endif

  endif

  end associate

end subroutine hilbert_index_records
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
subroutine write_hilbert_index(s,filename,hrec)
  use amr_parameters, only: ndim,flen,nhilbert
  use mdl_module, only: mdl_abort
  use hilbert, only: gt_keys
#ifndef WITHOUTMPI
  use mpi
#endif
  type(ramses_t)::s
  character(len=flen),intent(in)::filename
  integer(kind=8),dimension(:,:),intent(in)::hrec
  !------------------------------------------------------------------
  ! Write the Hilbert index file of one output family (amr.hilbert,
  ! part.hilbert, star.hilbert...), used by readers to load only the
  ! chunks of items that overlap a sub-box. hrec comes from
  ! hilbert_index_records, with the keys filled in by the caller.
  ! Chunk j of a level block holds the items (j-1)*hilbert_chunk to
  ! min(j*hilbert_chunk,ntot)-1 of that block, so only the last chunk
  ! of each block can be shorter than hilbert_chunk.
  ! File format (stream, native byte order, written by rank 1):
  !   int4 ndim,nhilbert,levelmin,nlevelmax,nfile,hilbert_chunk
  !   int8 nchunk(levelmin:nlevelmax,1:nfile)
  !   for ifile=1,nfile, for ilevel=levelmin,nlevelmax:
  !     int8 hkey_first(1:nhilbert,nchunk)  inclusive
  !     int8 hkey_last(1:nhilbert,nchunk)   inclusive
  !     int8 istart(nchunk)  0-based item index in the level block of the file
  !     int4 ncount(nchunk)
  !------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer,dimension(1:s%r%nfile+1)::istart
  integer::i,icpu,ifile,ilevel,ncpufile,nremain,ilun,nw,nrec_loc
  integer(kind=8)::nrec_tot,nchunk_tot,k,ic,ipos
  integer,dimension(1:s%g%ncpu)::nrec_all,recvcounts,displs
  integer(kind=8),dimension(s%r%levelmin:s%r%nlevelmax,1:s%r%nfile)::nchunk,ichunk
  integer(kind=8),allocatable,dimension(:,:)::hrec_all,kfirst,klast
  integer(kind=8),allocatable,dimension(:)::ist
  integer,allocatable,dimension(:)::nc

  associate(r=>s%r,g=>s%g)

  if(r%output_sort=='hilbert')then

  nw=4+nhilbert
  nrec_loc=size(hrec,2)

  ! Gather the records on rank 1
#ifndef WITHOUTMPI
  call MPI_GATHER(nrec_loc,1,MPI_INTEGER,nrec_all,1,MPI_INTEGER,0,MPI_COMM_WORLD,info)
#else
  nrec_all(1)=nrec_loc
#endif
  if(g%myid==1)then
     nrec_tot=sum(int(nrec_all,kind=8))
     if(nw*nrec_tot>2147483647_8)then
        write(*,*)'Too many chunks in ',TRIM(filename)
        write(*,*)'Increase hilbert_chunk=',r%hilbert_chunk
        call mdl_abort(s%mdl)
     endif
     displs(1)=0
     do icpu=1,g%ncpu
        recvcounts(icpu)=nw*nrec_all(icpu)
        if(icpu>1)displs(icpu)=displs(icpu-1)+recvcounts(icpu-1)
     end do
     allocate(hrec_all(1:nw,1:nrec_tot))
  else
     allocate(hrec_all(1:nw,1:0))
  endif
#ifndef WITHOUTMPI
  call MPI_GATHERV(hrec,nw*nrec_loc,MPI_INTEGER8, &
       & hrec_all,recvcounts,displs,MPI_INTEGER8,0,MPI_COMM_WORLD,info)
#else
  hrec_all=hrec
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

     ! Number of chunks per (level, file), from the chunk starts
     nchunk=0
     k=0
     do ifile=1,r%nfile
        do icpu=istart(ifile),istart(ifile+1)-1
           do i=1,nrec_all(icpu)
              k=k+1
              if(hrec_all(3,k)==1)then
                 ilevel=int(hrec_all(1,k))
                 nchunk(ilevel,ifile)=max(nchunk(ilevel,ifile),hrec_all(4,k)/r%hilbert_chunk+1)
              endif
           end do
        end do
     end do

     ! Offset of each (level, file) block in the chunk arrays
     nchunk_tot=0
     do ifile=1,r%nfile
        do ilevel=r%levelmin,r%nlevelmax
           ichunk(ilevel,ifile)=nchunk_tot
           nchunk_tot=nchunk_tot+nchunk(ilevel,ifile)
        end do
     end do
     allocate(kfirst(1:nhilbert,1:nchunk_tot),klast(1:nhilbert,1:nchunk_tot))
     allocate(ist(1:nchunk_tot),nc(1:nchunk_tot))

     ! Place each record in its chunk. The records of a chunk arrive in
     ! rank order, so the piece holding the chunk start comes first.
     ! Items are key-sorted within a rank, but the key ranges of two
     ! ranks may overlap (particles drift between load balances), so
     ! a chunk takes the min of its first keys and the max of its last keys.
     k=0
     do ifile=1,r%nfile
        do icpu=istart(ifile),istart(ifile+1)-1
           do i=1,nrec_all(icpu)
              k=k+1
              ilevel=int(hrec_all(1,k))
              ic=ichunk(ilevel,ifile)+hrec_all(4,k)/r%hilbert_chunk+1
              ipos=mod(hrec_all(4,k),int(r%hilbert_chunk,kind=8))
              if(hrec_all(3,k)==1)then
                 if(ipos==0)then
                    kfirst(:,ic)=hrec_all(5:nw,k)
                    ist(ic)=hrec_all(4,k)
                    nc(ic)=0
                 else if(gt_keys(kfirst(:,ic),hrec_all(5:nw,k)))then
                    kfirst(:,ic)=hrec_all(5:nw,k)
                 endif
              else
                 if(nc(ic)==0)then
                    klast(:,ic)=hrec_all(5:nw,k)
                 else if(gt_keys(hrec_all(5:nw,k),klast(:,ic)))then
                    klast(:,ic)=hrec_all(5:nw,k)
                 endif
                 nc(ic)=max(nc(ic),int(ipos)+1)
              endif
           end do
        end do
     end do

     open(newunit=ilun,file=TRIM(filename),access="stream",action="write", &
          & form='unformatted',status='replace')
     write(ilun)ndim,nhilbert,r%levelmin,r%nlevelmax,r%nfile,r%hilbert_chunk
     write(ilun)nchunk
     do ifile=1,r%nfile
        do ilevel=r%levelmin,r%nlevelmax
           write(ilun)kfirst(:,ichunk(ilevel,ifile)+1:ichunk(ilevel,ifile)+nchunk(ilevel,ifile))
           write(ilun)klast(:,ichunk(ilevel,ifile)+1:ichunk(ilevel,ifile)+nchunk(ilevel,ifile))
           write(ilun)ist(ichunk(ilevel,ifile)+1:ichunk(ilevel,ifile)+nchunk(ilevel,ifile))
           write(ilun)nc(ichunk(ilevel,ifile)+1:ichunk(ilevel,ifile)+nchunk(ilevel,ifile))
        end do
     end do
     close(ilun)

     deallocate(kfirst,klast,ist,nc)

  endif

  deallocate(hrec_all)

  endif

  end associate

end subroutine write_hilbert_index
!#########################################################################
!#########################################################################
!#########################################################################
!#########################################################################
recursive subroutine sort_hilbert(r,g,m,p,head_part, tail_part, ix_coarse, cstate_coarse, ilevel, final_level)
  use amr_parameters, only: ndim, twotondim
  use amr_commons, only: run_t, global_t, mesh_t
  use pm_commons, only: part_t
  use hilbert, only: next_state_diagram_reverse, one_digit_diagram
  implicit none

  type(run_t),intent(in)::r
  type(global_t),intent(in)::g
  type(mesh_t)::m
  type(part_t)::p
  integer, intent(in) :: ilevel, final_level
  integer, intent(in) :: head_part, tail_part
  integer, dimension(1:ndim), intent(in) :: ix_coarse
  integer, intent(in) :: cstate_coarse

  ! Description:
  ! This subroutine sort particles along the Hilbert key at the resolution
  ! set by final_level. It should be called first with ilevel=levelmin.

  ! Iputs:
  ! - Head_part and tail_part are head and tail of particle distribution to work on.
  ! - Array sortp must be initialized with sortp(i)=i between head_part and tail_part.
  ! - Cartesian key of coarse cell in which these particles are contained.
  ! - State of the coarse cell for Hilbert ordering
  ! - Current and final level

  ! Example:
  ! ix=(/0,0,0/)
  ! call sort_hilbert(1, npart, ix, 0, 1, nlevelmax)
  ! will sort all particles according to their Hilbert key at levelmax.
  ! On output, array sortp is modified.

  ! Local variables
  integer :: ip, ind_part, idim, ipart, new_ipart
  integer :: ckey_max, cstate_fine, ind_cart_part, head_fine, tail_fine
  integer, dimension(1:ndim) :: ix_fine, ix_ref, ix_part
  integer, dimension(0:twotondim-1,1:ndim) :: ix, ix_child
  integer, dimension(0:twotondim-1) :: nstate, sdigit, ind, ind_cart, ind_hilbert
  integer, dimension(0:twotondim-1) :: numb_part, offset
  real(kind=8) :: ckey_factor

  ! Compute particle position to cartesian key factor
  ckey_max = 2**ilevel
  ckey_factor = 2.0**ilevel / r%boxlen

  ! Initial Cartesian offset for fine cells
  do idim = 1, ndim
     ix_ref(idim) = ISHFT(ix_coarse(idim),1)
  end do

  ! Compute the Hilbert index for fine cells
  do ip = 0, twotondim-1
     sdigit(ip) = ip
  end do

  ! Compute lookup index in state diagrams
  do ip = 0, twotondim-1
     ind(ip) = cstate_coarse * twotondim + sdigit(ip)
  end do

  ! Save next state
  do ip = 0, twotondim-1
     nstate(ip) = next_state_diagram_reverse(ind(ip))
  end do

  ! Add one integer key digit each
  do idim = 1, ndim
     do ip = 0, twotondim-1
        ix(ip, idim) = one_digit_diagram(ind(ip), idim)
     end do
  end do

  ! Compute Cartesian index for children cells
  ind_cart = 0
  do idim = 1, ndim
     do ip = 0, twotondim-1
        ix_child(ip, idim) = ix_ref(idim) + ix(ip, idim)
        ind_cart(ip) = ind_cart(ip) + ix(ip, idim) * 2**(idim-1)
     end do
  end do

  ! Compute mapping from Cartesian to Hilbert order
  ind_hilbert = 0
  do ip = 0, twotondim-1
     ind_hilbert(ind_cart(ip))=ip
  end do

  ! Count particles per children cell
  numb_part = 0
  do ipart = head_part, tail_part
     ind_part = p%sortp(ipart)
     ind_cart_part = 0
     do idim = 1,ndim
        ix_part(idim) = int((p%xp(ind_part,idim)+m%skip(idim))*ckey_factor) - ix_ref(idim)
        ind_cart_part = ind_cart_part + ix_part(idim) * 2**(idim-1)
     end do
     ip = ind_hilbert(ind_cart_part)
     numb_part(ip) = numb_part(ip) + 1
  end do

  offset = head_part-1
  do ip = 1, twotondim-1
     offset(ip) = offset(ip-1) + numb_part(ip-1)
  end do

  ! Compute new sortp array
  numb_part = 0
  do ipart = head_part, tail_part
     ind_part = p%sortp(ipart)
     ind_cart_part = 0
     do idim = 1,ndim
        ix_part(idim) = int((p%xp(ind_part,idim)+m%skip(idim))*ckey_factor) - ix_ref(idim)
        ind_cart_part = ind_cart_part + ix_part(idim) * 2**(idim-1)
     end do
     ip = ind_hilbert(ind_cart_part)
     numb_part(ip) = numb_part(ip) + 1
     new_ipart = offset(ip) + numb_part(ip)
     p%workp(new_ipart) = ind_part
  end do
  do ipart = head_part,tail_part
     p%sortp(ipart) = p%workp(ipart)
  end do

  ! Recursive call
  if(ilevel < final_level)then
     do ip = 0, twotondim-1
        if(numb_part(ip) > 0)then
           head_fine = offset(ip) + 1
           tail_fine = offset(ip) + numb_part(ip)
           ix_fine(1:ndim) = ix_child(ip,1:ndim)
           cstate_fine = nstate(ip)
           call sort_hilbert(r,g,m,p,head_fine,tail_fine,ix_fine,cstate_fine,ilevel+1,final_level)
        endif
     end do
  endif

end subroutine sort_hilbert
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
