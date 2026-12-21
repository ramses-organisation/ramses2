module update_time_module
  type :: in_broadcast_aexp_t
    real(kind=8)::t,texp,aexp,hexp
    real(kind=8)::aexp_old
    integer::nstep,nstep_coarse
  end type in_broadcast_aexp_t
contains
!################################################################
!################################################################
!################################################################
!################################################################
subroutine m_update_time(pst,ilevel,done)
  use amr_parameters, only: n_frw
  use ramses_commons, only: pst_t
  use mdl_module
  use update_rt_c_module, only: r_rt_neq_updates
  use update_cr_c_module, only: r_cr_updates
  use turb_update_module, only: r_update_turb
  use color_module, only: c_bold, c_dim, c_cyan, c_green, c_yellow, c_mark, c_reset
  implicit none
  type(pst_t)::pst
  integer::ilevel
  logical::done

  ! Local variables
  double precision::ttend
  double precision,save::ttstart=0.0
  real(kind=8)::dt,econs,mcons
  integer::i,itest
  character(len=256)::line
  character(len=16)::astr,estr
  type(in_broadcast_aexp_t)::in_broadcast_aexp
#ifdef _METAL
  real(kind=8), external :: wallclock
#endif

  associate(r=>pst%s%r,g=>pst%s%g,m=>pst%s%m,p=>pst%s%p,mdl=>pst%s%mdl)

  ! Local constants
  dt=g%dtnew(ilevel)
  itest=0

  ! Fields of the step lines printed only when relevant
  astr=''
  if(r%cosmo)write(astr,'(" a=",1pe12.5)')g%aexp
  estr=''
  if(r%poisson)write(estr,'(" epot=",1pe9.2)')g%epot_tot

#ifdef _METAL
  if(ttstart.eq.0.0) ttstart = wallclock()
#else
  if(ttstart.eq.0.0) ttstart = mdl_wtime(mdl)
#endif

  if(g%first_coarse_restart)g%first_coarse_restart = .false.

  !-------------------------------------------------------------
  ! Initial total mass, at the first call when all levels have
  ! been summed once in newdt_fine on the initial grid (t=0).
  !-------------------------------------------------------------
  if(g%nstep_coarse==0.and.g%mass_tot_0==0.0D0)then
     g%mass_tot_0=g%mass_tot+g%mass_star_tot+g%mass_sink_tot
  end if

  !-------------------------------------------------------------
  ! At this point, IF nstep_coarse has JUST changed, all levels
  ! are synchronised, and all new refinements have been done.
  !-------------------------------------------------------------
  if(g%nstep_coarse .ne. g%nstep_coarse_old)then

     !----------------------------------------------
     ! RT, non-equilibrium chemistry and CR updates
     !----------------------------------------------
     call r_rt_neq_updates(pst, pst%s%g%nstep_coarse, 1)
     call r_cr_updates(pst, pst%s%g%nstep_coarse, 1)

     !--------------------------
     ! Check mass conservation
     !--------------------------
     if(g%mass_tot_0==0.0D0)then
        mcons=0.0D0
     else
        mcons=(g%mass_tot+g%mass_star_tot+g%mass_sink_tot-g%mass_tot_0)/g%mass_tot_0
     end if

     !----------------------------
     ! Check energy conservation
     !----------------------------
     if(g%epot_tot_old.ne.0)then
        g%epot_tot_int=g%epot_tot_int+0.5D0*(g%epot_tot_old+g%epot_tot)*log(g%aexp/g%aexp_old)
     end if
     g%epot_tot_old=g%epot_tot
     g%aexp_old=g%aexp
     if(g%const==0.0D0)then
        g%const=g%epot_tot+g%ekin_tot  ! initial total energy
        econs=0.0D0
     else
        econs=(g%ekin_tot+g%epot_tot-g%epot_tot_int-g%const) / &
             &(-(g%epot_tot-g%epot_tot_int-g%const)+g%ekin_tot)
     end if

     if(g%control_due.or.g%output_done)then
        g%control_due=.false.

        !-------------------------------
        ! Output AMR structure to screen
        !-------------------------------
        write(*,'(1x,a)')c_bold()//c_cyan()//'Mesh structure'//c_reset()
        do i=r%levelmin,r%nlevelmax
           if(m%noct_tot(i)>0)write(*,999)c_bold(),i,m%noct_tot(i),c_reset()//c_dim(),&
                & m%noct_min(i),m%noct_max(i),m%noct_tot(i)/g%ncpu,c_reset()
        end do
999     format(' ',A,'Level ',I0,' has ',I0,' grids ',A,'(',I0,',',I0,',',I0,')',A)

        !------------------------
        ! Output timing data
        !------------------------
        if(r%verbose)call m_output_timer(.false.,'dummy')

        !----------------------------------------------
        ! Output mass and energy conservation to screen
        !----------------------------------------------
        if(r%hydro)then
#ifdef MHD
           write(*,779)c_bold()//c_yellow(),g%nstep_coarse,c_reset(),mcons,econs,trim(estr),g%ekin_tot,g%eint_tot,g%emag_tot
779        format(' ',a,'Main step= ',i0,a,' mcons=',1pe9.2,' econs=',1pe9.2,a,' ekin=',1pe9.2,' eint=',1pe9.2,' emag=',1pe9.2)
#else
           write(*,778)c_bold()//c_yellow(),g%nstep_coarse,c_reset(),mcons,econs,trim(estr),g%ekin_tot,g%eint_tot
778        format(' ',a,'Main step= ',i0,a,' mcons=',1pe9.2,' econs=',1pe9.2,a,' ekin=',1pe9.2,' eint=',1pe9.2)
#endif
        else
           write(*,777)c_bold()//c_yellow(),g%nstep_coarse,c_reset(),mcons,econs,trim(estr),g%ekin_tot
        end if
777     format(' ',a,'Main step= ',i0,a,' mcons=',1pe9.2,' econs=',1pe9.2,a,' ekin=',1pe9.2)

        !----------------------------------------------
        ! Output fine step information and used memory
        !----------------------------------------------
        if(r%part)then
#if defined(_CUDA) || defined(_METAL)
           write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                & real(100.0D0*dble(m%ifree_cache)/dble(m%ncachemax)),&
                & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
#else
           if(r%nhalomax>0)then
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(m%halo%known_max)/dble(r%nhalomax)),&
                   & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
           else
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
           endif
#endif
        else
#if defined(_CUDA) || defined(_METAL)
           write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                & real(100.0D0*dble(m%ifree_cache)/dble(m%ncachemax))
#else
           if(r%nhalomax>0)then
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(m%halo%known_max)/dble(r%nhalomax))
           else
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax))
           endif
#endif
        endif
        write(*,'(a)')trim(line)
        if(r%star)write(*,'(" Total mass in stars = ",1PE13.7)')g%mass_star_tot
        if(r%sink.or.r%core)write(*,'(" Total mass in sinks = ",1PE13.7)')g%mass_sink_tot
        if(r%rt.and.r%rt_nsubcycle>1.and.g%rt_nsub_max>0)then
           write(*,'(" RT subcycles min=",I0," max=",I0)')g%rt_nsub_min,g%rt_nsub_max
           g%rt_nsub_min=huge(0)
           g%rt_nsub_max=0
        endif
        itest=1
     end if
     g%output_done=.false.

     !---------------
     ! Exit program
     !---------------
     if(g%t>=r%tout(r%noutput).or.g%aexp>=r%aout(r%noutput).or.g%nstep_coarse>=r%nstepmax)then
        write(*,'(1x,a)')c_bold()//c_green()//c_mark()//'Run completed'//c_reset()
#ifdef _METAL
        ttend = wallclock()
#else
        ttend = mdl_wtime(mdl)
#endif
        print '(A,F0.7)',' Total elapsed time: ',ttend-ttstart
        done=.true.
        return
        !call mdl_abort(mdl)
     end if

  end if
  g%nstep_coarse_old=g%nstep_coarse

  !----------------------------
  ! Output controls to screen
  !----------------------------
  if(mod(g%nstep,r%ncontrol)==0)then
     g%control_due=.true.
     if(itest==0)then
        if(r%part)then
#if defined(_CUDA) || defined(_METAL)
           write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                & real(100.0D0*dble(m%ifree_cache)/dble(m%ncachemax)),&
                & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
#else
           if(r%nhalomax>0)then
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(m%halo%known_max)/dble(r%nhalomax)),&
                   & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
           else
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(p%npart_max)/dble(r%npartmax+1))
           endif
#endif
        else
#if defined(_CUDA) || defined(_METAL)
           write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                & real(100.0D0*dble(m%ifree_cache)/dble(m%ncachemax))
#else
           if(r%nhalomax>0)then
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax)),&
                   & real(100.0D0*dble(m%halo%known_max)/dble(r%nhalomax))
           else
              write(line,888)g%nstep,g%t,dt,trim(astr),real(100.0D0*dble(m%noct_used_max)/dble(m%ngridmax))
           endif
#endif
        endif
        write(*,'(a)')c_dim()//trim(line)//c_reset()
     end if
  end if
888 format(' Fine step= ',i0,' t=',1pe12.5,' dt=',1pe10.3,a,' mem=',0pF0.1,'% ',0pF0.1,'% ',0pF0.1,'%')

  !------------------------
  ! Update time variables
  !------------------------
  g%t=g%t+dt
  g%nstep=g%nstep+1
  if(r%cosmo)then
     ! Find neighboring times
     i=1
     do while(g%tau_frw(i)>g%t.and.i<n_frw)
        i=i+1
     end do
     ! Interpolate expansion factor
     g%aexp = g%aexp_frw(i  )*(g%t-g%tau_frw(i-1))/(g%tau_frw(i  )-g%tau_frw(i-1))+ &
            & g%aexp_frw(i-1)*(g%t-g%tau_frw(i  ))/(g%tau_frw(i-1)-g%tau_frw(i  ))
     g%hexp = g%hexp_frw(i  )*(g%t-g%tau_frw(i-1))/(g%tau_frw(i  )-g%tau_frw(i-1))+ &
            & g%hexp_frw(i-1)*(g%t-g%tau_frw(i  ))/(g%tau_frw(i-1)-g%tau_frw(i  ))
     g%texp =    g%t_frw(i  )*(g%t-g%tau_frw(i-1))/(g%tau_frw(i  )-g%tau_frw(i-1))+ &
            &    g%t_frw(i-1)*(g%t-g%tau_frw(i  ))/(g%tau_frw(i-1)-g%tau_frw(i  ))
  else
     g%aexp = 1.0
     g%hexp = 0.0
     g%texp = g%t
  end if

  ! Broadcast t, aexp, aexp_old, texp and hexp to all CPUs
  in_broadcast_aexp%t=g%t
  in_broadcast_aexp%texp=g%texp
  in_broadcast_aexp%aexp=g%aexp
  in_broadcast_aexp%aexp_old = g%aexp_old
  in_broadcast_aexp%hexp=g%hexp
  in_broadcast_aexp%nstep=g%nstep
  in_broadcast_aexp%nstep_coarse=g%nstep_coarse
  call r_broadcast_aexp(pst,in_broadcast_aexp,storage_size(in_broadcast_aexp)/32)

  ! Update turbulent driving field
  if(r%turb)then
     call m_timer('hydro - turbulence','start')
     call r_update_turb(pst)
  endif

end associate

end subroutine m_update_time
!##############################################################
!##############################################################
!##############################################################
!##############################################################
recursive subroutine r_broadcast_aexp(pst,input,input_size)
  use mdl_module
  use ramses_commons, only: pst_t
  use mdl_parameters
  implicit none
  type(pst_t)::pst
  integer,VALUE::input_size
  type(in_broadcast_aexp_t)::input

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_BROADCAST_AEXP,pst%iUpper+1,input_size,0,input)
     call r_broadcast_aexp(pst%pLower,input,input_size)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     pst%s%g%t   =input%t
     pst%s%g%texp=input%texp
     pst%s%g%aexp=input%aexp
     pst%s%g%aexp_old = input%aexp_old
     pst%s%g%hexp=input%hexp
     pst%s%g%nstep=input%nstep
     pst%s%g%nstep_coarse=input%nstep_coarse
  endif

end subroutine r_broadcast_aexp
!##############################################################
!##############################################################
!##############################################################
!##############################################################
recursive subroutine r_hash_stats(pst)
  use mdl_module
  use ramses_commons, only: pst_t
  use hash, only: hash_stats
  use mdl_parameters
  implicit none
  type(pst_t)::pst

  integer::rID

  if(pst%nLower>0)then
     rID = mdl_send_request(pst%s%mdl,MDL_HASH_STATS,pst%iUpper+1)
     call r_hash_stats(pst%pLower)
     call mdl_get_reply(pst%s%mdl,rID,0)
  else
     call hash_stats(pst%s%m%grid_dict)
  endif

end subroutine r_hash_stats
!##############################################################
!##############################################################
!##############################################################
!##############################################################
subroutine writemem(usedmem)
  use color_module, only: c_dim, c_reset
  real::usedmem

  if(usedmem>1024.**3.)then
     write(*,999)c_dim(),usedmem/1024.**3.,c_reset()
  else if (usedmem>1024.**2.) then
     write(*,998)c_dim(),usedmem/1024.**2,c_reset()
  else if (usedmem>1024.) then
     write(*,997)c_dim(),usedmem/1024.,c_reset()
  endif

997 format(' ',A,'Used memory: ',F0.1,' kb',A)
998 format(' ',A,'Used memory: ',F0.1,' Mb',A)
999 format(' ',A,'Used memory: ',F0.1,' Gb',A)

end subroutine writemem

subroutine getmem(outmem)
  ! Returns the memory used by this process in bytes: the current resident
  ! set size (VmRSS) on Linux, the peak resident set size on macOS.
  use iso_c_binding, only: c_int, c_long
  real::outmem
  character(len=300) :: line, file
  integer::read_status
  integer(kind=8)::nmem
  logical::file_exists
  integer(c_long)::rusage(18) ! struct rusage: 2 timevals + 14 longs
  interface
    function getrusage(who, usage) bind(c, name='getrusage')
      import c_int, c_long
      integer(c_int), value :: who
      integer(c_long) :: usage(18)
      integer(c_int) :: getrusage
    end function getrusage
  end interface

  outmem=0.
  file='/proc/self/status'
  inquire(file=file, exist=file_exists)
  if (file_exists) then
     ! Linux: VmRSS is in kB, independent of the page size
     open(unit=1,file=file,form='formatted',status='old')
     do
        read(1,'(A300)',IOSTAT=read_status)line
        if (read_status/=0) exit
        if (line(1:6)=='VmRSS:') then
           read(line(7:),*,IOSTAT=read_status)nmem
           if (read_status==0) outmem=real(nmem,kind=4)*1024.
           exit
        endif
     end do
     close(1)
  else
     ! macOS: ru_maxrss (5th long, after the 2 timevals) is in bytes
     if (getrusage(0_c_int, rusage)==0) outmem=real(rusage(5),kind=4)
  endif

end subroutine getmem
end module update_time_module
