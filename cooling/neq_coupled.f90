! Coupled update of the neq chemistry and photons (neq_coupled), included in neq_cooling_module

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
LOGICAL FUNCTION neq_coupled_applies(r)
  ! Whether the coupled update can act: photons are transported, with no IR
  ! groups, photoelectric heating, radiation temperature or isotropic
  ! radiation pressure
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  !-------------------------------------------------------------------------
  neq_coupled_applies = r%rt .and. r%rt_advect                             &
       .and. .not. (r%rt_isIR .or. r%is_kIR_T .or. r%rt_T_rad              &
       .or. r%iPEH_group .gt. 0 .or. r%rt_isoPress)
END FUNCTION neq_coupled_applies

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
LOGICAL FUNCTION neq_dark_cell(r, tables, ilevel, nHc, Npc, dNpdtc, dt)
  ! Whether a cell can absorb fewer than neq_dark_eps ionizing photons per H
  ! atom in dt, held and injected, in the groups with a cross section on HI,
  ! HeI or HeII; never without OTSA
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  type(neq_cooling_t):: tables
  integer:: ilevel
  real(kind=8):: nHc, dt
  real(kind=8),dimension(nrtgrp):: Npc, dNpdtc
  !-------------------------------------------------------------------------
  real(kind=8):: ion
  integer:: ig
  logical:: ionizing
  !-------------------------------------------------------------------------
  ion = 0d0
  do ig=1,nrtgrp
     ionizing = tables%signc(ig,r%ixHII,ilevel) .gt. 0d0
     if(r%isHe) ionizing = ionizing                                        &
          .or. tables%signc(ig,r%ixHeII,ilevel) .gt. 0d0                    &
          .or. tables%signc(ig,r%ixHeIII,ilevel) .gt. 0d0
     if(ionizing) ion = ion + Npc(ig) + dt*MAX(dNpdtc(ig),0d0)
  end do
  neq_dark_cell = r%rt_otsa .and. ion .lt. neq_dark_eps*nHc
END FUNCTION neq_dark_cell

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_pack(r, T2c, xionc, Npc, y)
  ! Cell state as the coupled unknowns y = (T2, xH2, xHI, xHII, xHeI, xHeII,
  ! xHeIII, Np); xH2 is zero without isH2, the helium slots without isHe
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  real(kind=8):: T2c
  real(kind=8),dimension(nion):: xionc
  real(kind=8),dimension(nrtgrp):: Npc
  real(kind=8),dimension(neq_nz+nrtgrp):: y
  !-------------------------------------------------------------------------
  y(1) = T2c
  y(4) = xionc(r%ixHII)
  if(r%isH2) then
     y(3) = xionc(r%ixHI)
     y(2) = (1d0-xionc(r%ixHI)-xionc(r%ixHII))/2d0
  else
     y(3) = 1d0-xionc(r%ixHII)
     y(2) = 0d0
  endif
  if(r%isHe) then
     y(6) = xionc(r%ixHeII)
     y(7) = xionc(r%ixHeIII)
     y(5) = 1d0-xionc(r%ixHeII)-xionc(r%ixHeIII)
  else
     y(5:7) = 0d0
  endif
  y(neq_nz+1:neq_nz+nrtgrp) = Npc(1:nrtgrp)
END SUBROUTINE neq_coupled_pack

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_clip(r, y)
  ! Legal state at the end of the coupled step: the floors of
  ! neq_solve_cooling, then each element sum normalized to one
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  real(kind=8),dimension(neq_nz+nrtgrp):: y
  !-------------------------------------------------------------------------
  real(kind=8):: x_tot
  integer:: i
  !-------------------------------------------------------------------------
  y(1) = MAX(y(1), T2_min_fix)
  y(3) = MAX(y(3), x_min)
  y(4) = MAX(y(4), x_min)
  if(r%isH2) y(2) = MAX(y(2), x_min)
  x_tot = 2d0*y(2) + y(3) + y(4)
  y(2) = y(2)/x_tot
  y(3) = y(3)/x_tot
  y(4) = y(4)/x_tot
  if(r%isHe) then
     do i=5,7
        y(i) = MAX(y(i), x_min)
     end do
     x_tot = y(5) + y(6) + y(7)
     y(5) = y(5)/x_tot
     y(6) = y(6)/x_tot
     y(7) = y(7)/x_tot
  endif
  do i=neq_nz+1,neq_nz+nrtgrp
     y(i) = MAX(y(i), smallNp)
  end do
END SUBROUTINE neq_coupled_clip

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_kabs(r, tables, ilevel, y, nHc, Zsolarc, kabs)
  ! Photon absorption rate per group [s-1] at the legal state of y: gas by
  ! species and dust, as phAbs in cool_step
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  type(neq_cooling_t):: tables
  integer:: ilevel
  real(kind=8),dimension(neq_nz+nrtgrp):: y
  real(kind=8):: nHc, Zsolarc
  real(kind=8),dimension(nrtgrp):: kabs
  !-------------------------------------------------------------------------
  real(kind=8),dimension(nion):: nN
  real(kind=8):: nHe, f_dust, rho
  integer:: igroup
  !-------------------------------------------------------------------------
  nHe = 0.25*nHc*r%Y_He/r%X_H
  nN = 0d0
  if(r%isH2) nN(r%ixHI) = nHc * MIN(MAX(y(2),x_min),0.5d0)
  nN(r%ixHII) = nHc * MIN(MAX(y(3),x_min),1d0)
  if(r%isHe) then
     nN(r%ixHeII)  = nHe * MIN(MAX(y(5),x_min),1d0)
     nN(r%ixHeIII) = nHe * MIN(MAX(y(6),x_min),1d0)
  endif
  f_dust = (1.-MIN(MAX(y(4),x_min),1d0))
  rho = nHc / r%X_H * mH
  do igroup=1,nrtgrp
     kabs(igroup) = SUM(nN(:)*tables%signc(igroup,:,ilevel)*r%ssh2(igroup)) &
                  + r%kappaAbs(igroup)*rho*Zsolarc*f_dust*tables%rt_c_cgs(ilevel)
  end do
END SUBROUTINE neq_coupled_kabs

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_rhs(r, tables, ilevel, y, nHc, Zsolarc, dNpdtc, f, kabs, &
     jmode, Jzz, JzN, JNz, JNN)
  ! Right-hand side of the cool_step update at the state y: f = dy/dt, and
  ! kabs, the photon absorption rates per group [s-1].
  ! Each term repeats one of cool_step's, with its derivative for the
  ! Jacobian: a change to a term in cool_step needs the same change here.
  ! jmode 1 adds the exact Jacobian in the blocks neq_coupled_solve uses:
  ! Jzz (T2 and the fractions on themselves), JzN (on the photon densities),
  ! JNz (the photon densities on T2 and the fractions) and the photon
  ! diagonal JNN = -kabs; jmode 0 gives f alone.
  ! The rates are taken at the legal state of y (fractions in [x_min,1], xH2
  ! at most 0.5, T2 >= T2_min_fix, Np >= 0), and change with an unknown only
  ! inside that range; each loss term acts on its unknown as it stands, and
  ! so does the creation term it pairs with.  Without isH2 xH2 stays zero,
  ! without isHe the helium slots do; with neq_isTconst T2 does not move.
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  type(neq_cooling_t):: tables
  integer:: ilevel, jmode
  real(kind=8),dimension(neq_nz+nrtgrp):: y, f
  real(kind=8):: nHc, Zsolarc
  real(kind=8),dimension(nrtgrp):: dNpdtc, kabs
  real(kind=8),dimension(neq_nz,neq_nz):: Jzz
  real(kind=8),dimension(neq_nz,nrtgrp):: JzN
  real(kind=8),dimension(nrtgrp,neq_nz):: JNz
  real(kind=8),dimension(nrtgrp):: JNN
  !-------------------------------------------------------------------------
  real(kind=8),dimension(nion):: xion, nN, nI, alpha, beta
  real(kind=8),dimension(nrtgrp):: Np, recRad
  real(kind=8):: T2, mu, TK, ne, nHe, xHI, xH2, xHeI, f_dust, ss_factor
  real(kind=8):: Hrate, Crate, dCdT2, metal_tot, metal_prime, dmetal, X_nHkb
  real(kind=8):: cdex, ncr, aR, pump, photoRate, deH2, crHI, deHI, gHI
  real(kind=8):: deHeI, gHeI, gHeII, deHeII
  real(kind=8):: bHm, fHm, bcmb, lyr, Cpeebles, Crec, gcmb
  ! Photon columns: whether each Np is above its clip, and the slopes of
  ! Hrate and of the H2 destruction rate deH2 in Np
  real(kind=8),dimension(nrtgrp):: hN, dHdN, ddeH2dN
  ! Slopes of the clipped unknowns (cT, c2..c7); for jmode 1, gradients in
  ! (T2, xH2, xHI, xHII, xHeI, xHeII, xHeIII) of mu, TK, ne, f_dust, Hrate,
  ! alpha(ixHI), deH2, fHm, Cpeebles, alpha(ixHII) and the CMB
  ! photoionization rate; gw is scratch; (vA,dA) and the like are a rate
  ! and its slope in TK
  real(kind=8),dimension(neq_nz):: gmu, gTK, gne, gfd, gH, galHI, gdeH2
  real(kind=8),dimension(neq_nz):: gfHm, gC, galHII, ggcmb, gw
  real(kind=8):: cT, c2, c3, c4, c5, c6, c7, smu, mu0, eTmu
  real(kind=8):: vA, dA, vB, dB, vZ, dZ, vGP, dGP, vH3, dH3, w1, dw1, w2, dw2
  real(kind=8):: ju, jq, cA, cB, dcA, dcB, Cn, Gn, dCn, dGn, den_n, X3, Y3
  real(kind=8):: dbHm, dbcmb, dlyr, dgam, u, den, fC
  real(kind=8):: dC_dT, dC_dne
  real(kind=8),dimension(nion):: dC_dnN, dC_dnI
  logical:: Tsnap
  integer:: igroup, ig
  !-------------------------------------------------------------------------
  associate(ixHI=>r%ixHi,ixHII=>r%ixHII,ixHeII=>r%ixHeII,ixHeIII=>r%ixHeIII)

  f(:) = 0d0
  if(jmode .eq. 1) then
     JzN(:,:) = 0d0
     JNN(:) = 0d0
     dHdN(:) = 0d0 ; ddeH2dN(:) = 0d0
  endif
  ! Legal state
  T2 = MAX(y(1), T2_min_fix)
  xion(ixHII) = MIN(MAX(y(4),x_min),1d0)
  if(r%isH2) xion(ixHI) = MIN(MAX(y(3),x_min),1d0)
  if(r%isHe) then
     xion(ixHeII)  = MIN(MAX(y(6),x_min),1d0)
     xion(ixHeIII) = MIN(MAX(y(7),x_min),1d0)
  endif
  Np(1:nrtgrp) = MAX(y(neq_nz+1:neq_nz+nrtgrp), 0d0)
  nHe = 0.25*nHc*r%Y_He/r%X_H
  xHI = MIN(MAX(y(3),x_min),1d0)
  xH2 = 0d0 ; xHeI = 0d0
  if(r%isH2) xH2 = MIN(MAX(y(2),x_min),0.5d0)
  if(r%isHe) xHeI = MIN(MAX(y(5),x_min),1d0)
  nN = 0d0
  if(r%isH2) nN(ixHI) = nHc * xH2                                    !      nH2
  nN(ixHII) = nHc * xHI                                              !      nHI
  if(r%isHe) nN(ixHeII)  = nHe * xHeI                                !     nHeI
  if(r%isHe) nN(ixHeIII) = nHe * xion(ixHeII)                        !    nHeII
  nI = 0d0
  if(r%isH2) nI(ixHI)  = nN(ixHII)                                   !      nHI
  nI(ixHII) = nHc * xion(ixHII)                                      !     nHII
  if(r%isHe) nI(ixHeII)  = nN(ixHeIII)                               !    nHeII
  if(r%isHe) nI(ixHeIII) = nHe * xion(ixHeIII)                       !   nHeIII
  f_dust = (1.-xion(ixHII))
  mu = getMu(r, xion, T2)
  TK = T2 * mu
  if(r%neq_isTconst) TK = r%neq_Tconst
  ne = nHc*xion(ixHII)
  if(r%isHe) ne = ne + nHe*(xion(ixHeII)+2.*xion(ixHeIII))
  ss_factor = 1d0
  if(r%self_shielding) ss_factor = exp(-nHc/1d-2)
  ! Slope 1 for an unknown inside its range (its edges included), else 0
  cT = 0d0 ; c2 = 0d0 ; c3 = 0d0 ; c4 = 0d0 ; c5 = 0d0 ; c6 = 0d0 ; c7 = 0d0
  if(.not. r%neq_isTconst .and. y(1) .ge. T2_min_fix) cT = 1d0
  if(r%isH2 .and. y(2) .ge. x_min .and. y(2) .le. 0.5d0) c2 = 1d0
  if(y(3) .ge. x_min .and. y(3) .le. 1d0) c3 = 1d0
  if(y(4) .ge. x_min .and. y(4) .le. 1d0) c4 = 1d0
  if(r%isHe) then
     if(y(5) .ge. x_min .and. y(5) .le. 1d0) c5 = 1d0
     if(y(6) .ge. x_min .and. y(6) .le. 1d0) c6 = 1d0
     if(y(7) .ge. x_min .and. y(7) .le. 1d0) c7 = 1d0
  endif
  do igroup=1,nrtgrp
     hN(igroup) = 0d0
     if(y(neq_nz+igroup) .ge. 0d0) hN(igroup) = 1d0
  end do
  Tsnap = log10(TK) .lt. tables%T_lookup(1)     ! Rates held below the tables
  if(jmode .eq. 1) then
     Jzz(:,:) = 0d0 ; JNz(:,:) = 0d0
     gH(:) = 0d0 ; galHI(:) = 0d0 ; gdeH2(:) = 0d0 ; gfHm(:) = 0d0
     ! mu as getMu forms it, and TK = T2 mu
     gw(:) = 0d0                                       ! Gradient of 1/mu
     if(r%isH2) then
        smu = r%X_H*(0.5+0.5*xion(ixHI)+1.5*xion(ixHII))
        gw(3) = r%X_H*0.5*c3
        gw(4) = r%X_H*1.5*c4
     else
        smu = r%X_H*(0.5+0.5*(1.-xion(ixHII))+1.5*xion(ixHII))
        gw(4) = r%X_H*(1.5-0.5)*c4
     endif
     if(r%isHe) then
        smu = smu + 0.25*r%Y_He*(1.+xion(ixHeII)+2.*xion(ixHeIII))
        gw(6) = 0.25*r%Y_He*c6
        gw(7) = 0.25*r%Y_He*2.*c7
     else
        smu = smu + 0.25*r%Y_He
     endif
     mu0 = 1./smu
     gmu(:) = -mu0**2*gw(:)
     if(r%is_mu_H2) then
        eTmu = exp(-1d0*(T2/r%Tmu_dissoc)**2)
        gmu(:) = gmu(:)*(1d0-eTmu)
        gmu(1) = gmu(1) + (2.33-mu0)*eTmu*(-2d0*T2/r%Tmu_dissoc**2)*cT
     endif
     gTK(:) = 0d0
     if(.not. r%neq_isTconst) then
        gTK(:) = T2*gmu(:)
        gTK(1) = gTK(1) + mu*cT
     endif
     gne(:) = 0d0
     gne(4) = nHc*c4
     if(r%isHe) then
        gne(6) = nHe*c6
        gne(7) = nHe*2.*c7
     endif
     gfd(:) = 0d0
     gfd(4) = -c4
  endif

  ! PHOTONS: injection, recombination radiation, absorption ****************
  call neq_coupled_kabs(r, tables, ilevel, y, nHc, Zsolarc, kabs)
  if(r%rt_advect) then
     recRad(:) = 0d0
     if(.not. r%rt_otsa) then         ! H2 emits no recombination radiation
        aR = inp_coolrates_table(tables,tables%tbl_alphaA_HII, TK,.false.) &
           - inp_coolrates_table(tables,tables%tbl_alphaB_HII, TK,.false.)
        if(r%spec2group(ixHII) .gt. 0) recRad(r%spec2group(ixHII)) =       &
             recRad(r%spec2group(ixHII)) + aR * nHc * y(4) * ne
        if(r%isHe) then
           aR = MAX(0d0,inp_coolrates_table(tables,tables%tbl_alphaA_HeII,TK,.false.) &
                       -inp_coolrates_table(tables,tables%tbl_alphaB_HeII, TK,.false.))
           if(r%spec2group(ixHeII) .gt. 0) recRad(r%spec2group(ixHeII)) =  &
                recRad(r%spec2group(ixHeII)) + aR * nHe * y(6) * ne
           aR = inp_coolrates_table(tables,tables%tbl_alphaA_HeIII, TK,.false.) &
              - inp_coolrates_table(tables,tables%tbl_alphaB_HeIII, TK,.false.)
           if(r%spec2group(ixHeIII) .gt. 0) recRad(r%spec2group(ixHeIII)) = &
                recRad(r%spec2group(ixHeIII)) + aR * nHe * y(7) * ne
        endif
     endif
     do igroup=1,nrtgrp
        f(neq_nz+igroup) = dNpdtc(igroup) + recRad(igroup)                  &
                         - kabs(igroup)*y(neq_nz+igroup)
     end do
     if(jmode .eq. 1) then
        JNN(:) = -kabs(:)
        do igroup=1,nrtgrp                             ! Gradient of kabs
           gw(:) = 0d0
           if(r%isH2) gw(2) = tables%signc(igroup,ixHI,ilevel)*r%ssh2(igroup)*nHc*c2
           gw(3) = tables%signc(igroup,ixHII,ilevel)*r%ssh2(igroup)*nHc*c3
           if(r%isHe) then
              gw(5) = tables%signc(igroup,ixHeII,ilevel)*r%ssh2(igroup)*nHe*c5
              gw(6) = tables%signc(igroup,ixHeIII,ilevel)*r%ssh2(igroup)*nHe*c6
           endif
           gw(4) = r%kappaAbs(igroup)*(nHc/r%X_H*mH)*Zsolarc                 &
                 * tables%rt_c_cgs(ilevel)*gfd(4)
           JNz(igroup,:) = -y(neq_nz+igroup)*gw(:)
        end do
        if(.not. r%rt_otsa) then                  ! Recombination radiation
           vA = inp_coolrates_table(tables,tables%tbl_alphaA_HII,TK,.false.,dA)
           vB = inp_coolrates_table(tables,tables%tbl_alphaB_HII,TK,.false.,dB)
           if(Tsnap .or. vA .le. 0d0) dA = 0d0
           if(Tsnap .or. vB .le. 0d0) dB = 0d0
           ig = r%spec2group(ixHII)
           if(ig .gt. 0) then
              JNz(ig,:) = JNz(ig,:) + nHc*y(4)*((dA-dB)*gTK(:)*ne + (vA-vB)*gne(:))
              JNz(ig,4) = JNz(ig,4) + (vA-vB)*nHc*ne
           endif
           if(r%isHe) then
              vA = inp_coolrates_table(tables,tables%tbl_alphaA_HeII,TK,.false.,dA)
              vB = inp_coolrates_table(tables,tables%tbl_alphaB_HeII,TK,.false.,dB)
              if(Tsnap .or. vA .le. 0d0) dA = 0d0
              if(Tsnap .or. vB .le. 0d0) dB = 0d0
              if(vA-vB .le. 0d0) then
                 vA = 0d0 ; vB = 0d0 ; dA = 0d0 ; dB = 0d0
              endif
              ig = r%spec2group(ixHeII)
              if(ig .gt. 0) then
                 JNz(ig,:) = JNz(ig,:) + nHe*y(6)*((dA-dB)*gTK(:)*ne + (vA-vB)*gne(:))
                 JNz(ig,6) = JNz(ig,6) + (vA-vB)*nHe*ne
              endif
              vA = inp_coolrates_table(tables,tables%tbl_alphaA_HeIII,TK,.false.,dA)
              vB = inp_coolrates_table(tables,tables%tbl_alphaB_HeIII,TK,.false.,dB)
              if(Tsnap .or. vA .le. 0d0) dA = 0d0
              if(Tsnap .or. vB .le. 0d0) dB = 0d0
              ig = r%spec2group(ixHeIII)
              if(ig .gt. 0) then
                 JNz(ig,:) = JNz(ig,:) + nHe*y(7)*((dA-dB)*gTK(:)*ne + (vA-vB)*gne(:))
                 JNz(ig,7) = JNz(ig,7) + (vA-vB)*nHe*ne
              endif
           endif
        endif
     endif
  endif

  ! Fraction of H- surviving CMB photodetachment
  fHm = 1d0
  if(r%isH2) then
     bHm = inp_coolrates_table(tables,tables%tbl_beta_cmb_Hm,TK,.false.,dbHm)
     if(bHm > 0d0) then
        fHm = nN(ixHII) / (nN(ixHII) + bHm)
        if(jmode .eq. 1) then
           if(Tsnap) dbHm = 0d0
           gfHm(:) = -nN(ixHII)/(nN(ixHII) + bHm)**2*dbHm*gTK(:)
           gfHm(3) = gfHm(3) + bHm*nHc*c3/(nN(ixHII) + bHm)**2
        endif
     endif
  endif

  ! TEMPERATURE ************************************************************
  if(.not. r%neq_isTconst) then
     Hrate = 0.
     if(r%haardt_madau) Hrate = Hrate + SUM(nN(:)*tables%UVrates(:,2)) * ss_factor
     if(jmode .eq. 1 .and. r%haardt_madau) then
        if(r%isH2) gH(2) = gH(2) + tables%UVrates(ixHI,2)*ss_factor*nHc*c2
        gH(3) = gH(3) + tables%UVrates(ixHII,2)*ss_factor*nHc*c3
        if(r%isHe) then
           gH(5) = gH(5) + tables%UVrates(ixHeII,2)*ss_factor*nHe*c5
           gH(6) = gH(6) + tables%UVrates(ixHeIII,2)*ss_factor*nHe*c6
        endif
     endif
     if(r%rt_advect) then
        do igroup=1,nrtgrp                                     !  Photoheating
           Hrate = Hrate + Np(igroup) * SUM(nN(:)                           &
                 * tables%PHrate(igroup,:,ilevel))
           if(jmode .eq. 1) then
              dHdN(igroup) = hN(igroup)                                     &
                   * SUM(nN(:)*tables%PHrate(igroup,:,ilevel))
              if(r%isH2) gH(2) = gH(2)                                      &
                   + Np(igroup)*tables%PHrate(igroup,ixHI,ilevel)*nHc*c2
              gH(3) = gH(3) + Np(igroup)*tables%PHrate(igroup,ixHII,ilevel)*nHc*c3
              if(r%isHe) then
                 gH(5) = gH(5) + Np(igroup)*tables%PHrate(igroup,ixHeII,ilevel)*nHe*c5
                 gH(6) = gH(6) + Np(igroup)*tables%PHrate(igroup,ixHeIII,ilevel)*nHe*c6
              endif
           endif
        end do
     endif
     if(r%isH2) then
                                              ! UV pumping, Baczynski 2015
        cdex  = 1d-12 * (1.4 * exp(-18100. / (TK + 1200.)) * xH2            &
              + exp(-1000. / TK) * xion(ixHI))                              &
              * sqrt(TK) * nHc                                         ! [s-1]
        pump = 0d0
        do igroup=1,nrtgrp
           pump = pump + Np(igroup) * tables%signc(igroup,ixHI,ilevel)       &
                * r%isLW(igroup)
        end do
        Hrate = Hrate + 6.94 * pump * 2. * eV2erg * cdex / (cdex + 2d-7)     &
              * nHc * xH2
        if(jmode .eq. 1) then
           do igroup=1,nrtgrp
              dHdN(igroup) = dHdN(igroup) + hN(igroup)                      &
                   * tables%signc(igroup,ixHI,ilevel) * r%isLW(igroup)      &
                   * 6.94 * 2. * eV2erg * cdex / (cdex + 2d-7) * nHc * xH2
           end do
        endif
        if(jmode .eq. 1) then
           cA = 1.4 * exp(-18100. / (TK + 1200.))
           cB = exp(-1000. / TK)
           dcA = cA*18100./(TK + 1200.)**2
           dcB = cB*1000./TK**2
           gw(:) = 1d-12*nHc*((dcA*xH2 + dcB*xion(ixHI))*sqrt(TK)             &
                 + (cA*xH2 + cB*xion(ixHI))*0.5/sqrt(TK))*gTK(:) ! Grad. of cdex
           gw(2) = gw(2) + 1d-12*nHc*sqrt(TK)*cA*c2
           gw(3) = gw(3) + 1d-12*nHc*sqrt(TK)*cB*c3
           jq = cdex/(cdex + 2d-7)
           gH(:) = gH(:) + 6.94*pump*2.*eV2erg*nHc*xH2*2d-7/(cdex + 2d-7)**2*gw(:)
           gH(2) = gH(2) + 6.94*pump*2.*eV2erg*nHc*jq*c2
        endif
                                       ! H2 formation heating, Omukai 2000
                           ! and Hollenbach and McKee 1976, [erg cm-3 s-1]
        ncr   = 1d6 * TK**(-0.5)                                            &
              / (1.6 * xion(ixHI) * exp(-(400. / TK)**2)                    &
              + 1.4 * xH2 * exp(-12000. / (TK + 1200.)))               ! [cm-3]
        Hrate = Hrate + eV2erg                                              &
              * ((0.2 + 4.2 / (1. + ncr / nHc))                             &
              * inp_coolrates_table(tables,tables%tbl_AlphaZ_H2,TK,.false.) &
              * Zsolarc * f_dust                                            &
              * nHc**2 * xion(ixHI)                                         &
              + 3.53 / (1. + ncr/nHc)                                       &
              * inp_coolrates_table(tables,tables%tbl_AlphaGP_H2,TK,.false.) &
              * fHm * nHc * xion(ixHI) * ne                                 &
              + 4.48 / (1.+ncr / nHc)                                       &
              * inp_coolrates_table(tables,tables%tbl_Beta_H3B,TK,.false.)  &
              * nHc**3 * xion(ixHI)**2 * (xion(ixHI) + xH2/8.))
        if(jmode .eq. 1) then
           Cn = exp(-(400. / TK)**2)
           Gn = exp(-12000. / (TK + 1200.))
           dCn = Cn*2.*400.**2/TK**3
           dGn = Gn*12000./(TK + 1200.)**2
           den_n = 1.6 * xion(ixHI) * Cn + 1.4 * xH2 * Gn
           gw(:) = -ncr*0.5/TK*gTK(:)                                        &
                 - ncr/den_n*(1.6*xion(ixHI)*dCn + 1.4*xH2*dGn)*gTK(:)
           gw(3) = gw(3) - ncr/den_n*1.6*Cn*c3
           gw(2) = gw(2) - ncr/den_n*1.4*Gn*c2                    ! Grad. of ncr
           ju = 1./(1. + ncr/nHc)
           gw(:) = -ju**2*gw(:)/nHc                                ! Grad. of ju
           vZ = inp_coolrates_table(tables,tables%tbl_AlphaZ_H2,TK,.false.,dZ)
           vGP = inp_coolrates_table(tables,tables%tbl_AlphaGP_H2,TK,.false.,dGP)
           vH3 = inp_coolrates_table(tables,tables%tbl_Beta_H3B,TK,.false.,dH3)
           if(Tsnap .or. vZ .le. 0d0) dZ = 0d0
           if(Tsnap .or. vGP .le. 0d0) dGP = 0d0
           if(Tsnap .or. vH3 .le. 0d0) dH3 = 0d0
           X3 = xion(ixHI)**2*(xion(ixHI) + xH2/8.)
           gH(:) = gH(:) + eV2erg*( 4.2*gw(:)*vZ*Zsolarc*f_dust*nHc**2*xion(ixHI)  &
                 + (0.2 + 4.2*ju)*Zsolarc*nHc**2*xion(ixHI)*(dZ*gTK(:)*f_dust + vZ*gfd(:)) &
                 + 3.53*nHc*xion(ixHI)*( gw(:)*vGP*ne*fHm + ju*dGP*gTK(:)*ne*fHm      &
                 + ju*vGP*gne(:)*fHm + ju*vGP*ne*gfHm(:) )                            &
                 + 4.48*nHc**3*(gw(:)*vH3*X3 + ju*dH3*gTK(:)*X3) )
           gH(3) = gH(3) + eV2erg*( (0.2 + 4.2*ju)*vZ*Zsolarc*f_dust*nHc**2           &
                 + 3.53*ju*vGP*nHc*ne*fHm                                             &
                 + 4.48*nHc**3*ju*vH3*(2.*xion(ixHI)*(xion(ixHI) + xH2/8.)            &
                 + xion(ixHI)**2) )*c3
           gH(2) = gH(2) + eV2erg*4.48*nHc**3*ju*vH3*xion(ixHI)**2/8.*c2
        endif
     endif
     if (r%cosmic_rays) then                 ! CR heating [erg cm-3 s-1]
        Hrate = Hrate + 10. * eV2erg * nHc * xHI * cosray_HI
        if (r%isH2) Hrate = Hrate + 10. * eV2erg * nHc * xH2 * cosray_H2
        if (r%isHe) Hrate = Hrate + 10. * eV2erg * nHe * xHeI * 1.1 * cosray_HI
        if (jmode .eq. 1) then
           gH(3) = gH(3) + 10.*eV2erg*nHc*cosray_HI*c3
           if(r%isH2) gH(2) = gH(2) + 10.*eV2erg*nHc*cosray_H2*c2
           if(r%isHe) gH(5) = gH(5) + 10.*eV2erg*nHe*1.1*cosray_HI*c5
        endif
     endif
     Crate = compCoolrate(r,tables,TK,ne,nN,nI,dCdT2)              ! Cooling
     metal_tot=0d0 ; metal_prime=0d0 ; dmetal=0d0          ! Metal cooling
     if(Zsolarc .gt. 0d0) call neq_cmp_metals(tables, T2, nHc, mu,          &
          metal_tot, metal_prime, dmetal)
     X_nHkb = r%X_H/(1.5 * nHc * kB)
     f(1) = X_nHkb*(Hrate - Crate - Zsolarc*metal_tot)
     if(jmode .eq. 1) then
        JzN(1,:) = X_nHkb*dHdN(:)
        call compCoolrate_d(r, tables, TK, Tsnap, ne, nN, nI,                &
             dC_dT, dC_dne, dC_dnN, dC_dnI)
        gw(:) = dC_dT*gTK(:) + dC_dne*gne(:)               ! Gradient of Crate
        if(r%isH2) gw(2) = gw(2) + dC_dnN(ixHI)*nHc*c2
        gw(3) = gw(3) + dC_dnN(ixHII)*nHc*c3
        gw(4) = gw(4) + dC_dnI(ixHII)*nHc*c4
        if(r%isHe) then
           gw(5) = gw(5) + dC_dnN(ixHeII)*nHe*c5
           gw(6) = gw(6) + (dC_dnN(ixHeIII) + dC_dnI(ixHeII))*nHe*c6
           gw(7) = gw(7) + dC_dnI(ixHeIII)*nHe*c7
        endif
        Jzz(1,:) = X_nHkb*(gH(:) - gw(:) - Zsolarc*dmetal*gTK(:))
     endif
  endif

  ! H2: formation from HI, destruction ************************************
  deH2 = 0d0
  if(r%isH2) then
     alpha(ixHI) = inp_coolrates_table(tables,tables%tbl_AlphaZ_H2, TK,.false.) &
                 * Zsolarc * f_dust * nHc                                &
                 + inp_coolrates_table(tables,tables%tbl_AlphaGP_H2,TK,.false.) &
                 * fHm * ne                                              &
                 + inp_coolrates_table(tables,tables%tbl_Beta_H3B,TK,.false.) &
                 * nHc**2 * xion(ixHI) * (xion(ixHI) + xH2/ 8.)
     beta(ixHI)  = inp_coolrates_table(tables,tables%tbl_Beta_H2HI, TK,.false.) &
                 * xion(ixHI)                                            &
                 + inp_coolrates_table(tables,tables%tbl_Beta_H2H2, TK,.false.) * xH2
     photoRate = 0d0
     do igroup=1,nrtgrp
        photoRate = photoRate + tables%signc(igroup,ixHI,ilevel)*Np(igroup)
        if(jmode .eq. 1) ddeH2dN(igroup) = hN(igroup)*tables%signc(igroup,ixHI,ilevel)
     end do
     if(r%haardt_madau) photoRate = photoRate + tables%UVrates(ixHI,1)*ss_factor
     deH2 = beta(ixHI) * nHc + photoRate
     if(r%cosmic_rays) deH2 = deH2 + cosray_H2
     f(2) = alpha(ixHI)*y(3) - deH2*y(2)
     if(jmode .eq. 1) then
        JzN(2,:) = -ddeH2dN(:)*y(2)
        vZ = inp_coolrates_table(tables,tables%tbl_AlphaZ_H2,TK,.false.,dZ)
        vGP = inp_coolrates_table(tables,tables%tbl_AlphaGP_H2,TK,.false.,dGP)
        vH3 = inp_coolrates_table(tables,tables%tbl_Beta_H3B,TK,.false.,dH3)
        w1 = inp_coolrates_table(tables,tables%tbl_Beta_H2HI,TK,.false.,dw1)
        w2 = inp_coolrates_table(tables,tables%tbl_Beta_H2H2,TK,.false.,dw2)
        if(Tsnap .or. vZ .le. 0d0) dZ = 0d0
        if(Tsnap .or. vGP .le. 0d0) dGP = 0d0
        if(Tsnap .or. vH3 .le. 0d0) dH3 = 0d0
        if(Tsnap .or. w1 .le. 0d0) dw1 = 0d0
        if(Tsnap .or. w2 .le. 0d0) dw2 = 0d0
        Y3 = xion(ixHI)*(xion(ixHI) + xH2/8.)
        galHI(:) = Zsolarc*nHc*(dZ*gTK(:)*f_dust + vZ*gfd(:))               &
                 + (dGP*gTK(:)*fHm + vGP*gfHm(:))*ne + vGP*fHm*gne(:)       &
                 + nHc**2*dH3*gTK(:)*Y3
        galHI(3) = galHI(3) + nHc**2*vH3*(2.*xion(ixHI) + xH2/8.)*c3
        galHI(2) = galHI(2) + nHc**2*vH3*xion(ixHI)/8.*c2
        gdeH2(:) = nHc*(dw1*xion(ixHI) + dw2*xH2)*gTK(:)
        gdeH2(3) = gdeH2(3) + nHc*w1*c3
        gdeH2(2) = gdeH2(2) + nHc*w2*c2
        Jzz(2,:) = galHI(:)*y(3) - gdeH2(:)*y(2)
        Jzz(2,3) = Jzz(2,3) + alpha(ixHI)
        Jzz(2,2) = Jzz(2,2) - deH2
     endif
  endif

  ! HI and HII ************************************************************
  ! Peebles C factor, the fudge on case B recombination where C < 1, and
  ! the CMB photoionization from n=2
  bcmb = inp_coolrates_table(tables,tables%tbl_beta_cmb_HI, TK,.false.)
  lyr  = inp_coolrates_table(tables,tables%tbl_beta_ly_red, TK,.false.)
  Cpeebles = 1d0 / (1d0 + bcmb / (8.2206d0 + 1d0 / (nN(ixHII) * lyr)))
  Crec = Cpeebles
  if(Cpeebles < 1d0) Crec = recfast_fudge * Cpeebles
  if(r%rt_otsa .or. .not. r%rt_advect) then
     alpha(ixHII) = inp_coolrates_table(tables,tables%tbl_AlphaB_HII, TK,.false.) &
                  * Crec
  else
     alpha(ixHII) = inp_coolrates_table(tables,tables%tbl_AlphaA_HII, TK,.false.) &
                  - inp_coolrates_table(tables,tables%tbl_AlphaB_HII, TK,.false.) &
                  * (1d0 - Crec)
  endif
  beta(ixHII) = inp_coolrates_table(tables,tables%tbl_Beta_HI, TK,.false.)
  gHI = 0d0
  do igroup=1,nrtgrp
     gHI = gHI + tables%signc(igroup,ixHII,ilevel)*Np(igroup)
  end do
  gcmb = Cpeebles * inp_coolrates_table(tables,tables%tbl_gamma_cmb_HI, TK,.false.)
  gHI = gHI + gcmb
  if(r%haardt_madau) gHI = gHI + tables%UVrates(ixHII,1)*ss_factor
  crHI = alpha(ixHII) * ne * y(4)
  if(r%isH2) crHI = crHI + 2. * deH2 * y(2)
  deHI = beta(ixHII) * ne + gHI
  if(r%cosmic_rays) deHI = deHI + cosray_HI
  if(r%isH2) deHI = deHI + 2. * alpha(ixHI)
  f(3) = crHI - deHI*y(3)
  f(4) = (beta(ixHII)*ne + gHI)*y(3) - alpha(ixHII)*ne*y(4)
  if(r%cosmic_rays) f(4) = f(4) + cosray_HI*y(3)
  if(jmode .eq. 1) then
     do igroup=1,nrtgrp
        JzN(3,igroup) = -hN(igroup)*tables%signc(igroup,ixHII,ilevel)*y(3)
        JzN(4,igroup) =  hN(igroup)*tables%signc(igroup,ixHII,ilevel)*y(3)
     end do
     if(r%isH2) JzN(3,:) = JzN(3,:) + 2.*ddeH2dN(:)*y(2)
  endif
  if(jmode .eq. 1) then
     ! Gradient of Cpeebles, with u = nHI*beta_ly_red
     bcmb = inp_coolrates_table(tables,tables%tbl_beta_cmb_HI,TK,.false.,dbcmb)
     lyr  = inp_coolrates_table(tables,tables%tbl_beta_ly_red,TK,.false.,dlyr)
     if(Tsnap .or. bcmb .le. 0d0) dbcmb = 0d0
     if(Tsnap .or. lyr .le. 0d0) dlyr = 0d0
     u = nN(ixHII)*lyr
     den = 8.2206d0*u + 1d0
     gC(:) = -Cpeebles**2*(dbcmb*u/den + bcmb*nN(ixHII)*dlyr/den**2)*gTK(:)
     gC(3) = gC(3) - Cpeebles**2*bcmb*lyr*nHc*c3/den**2
     fC = 1d0
     if(Cpeebles < 1d0) fC = recfast_fudge
     vB = inp_coolrates_table(tables,tables%tbl_AlphaB_HII,TK,.false.,dB)
     if(Tsnap .or. vB .le. 0d0) dB = 0d0
     if(r%rt_otsa .or. .not. r%rt_advect) then
        galHII(:) = dB*Crec*gTK(:) + vB*fC*gC(:)
     else
        vA = inp_coolrates_table(tables,tables%tbl_AlphaA_HII,TK,.false.,dA)
        if(Tsnap .or. vA .le. 0d0) dA = 0d0
        galHII(:) = (dA - dB*(1d0 - Crec))*gTK(:) + vB*fC*gC(:)
     endif
     vA = inp_coolrates_table(tables,tables%tbl_gamma_cmb_HI,TK,.false.,dgam)
     if(Tsnap .or. vA .le. 0d0) dgam = 0d0
     ggcmb(:) = vA*gC(:) + Cpeebles*dgam*gTK(:)
     vB = inp_coolrates_table(tables,tables%tbl_Beta_HI,TK,.false.,dB)
     if(Tsnap .or. vB .le. 0d0) dB = 0d0
     gw(:) = dB*gTK(:)*ne + vB*gne(:) + ggcmb(:)   ! Gradient of the HI ionization rate
     Jzz(3,:) = (galHII(:)*ne + alpha(ixHII)*gne(:))*y(4) - gw(:)*y(3)
     Jzz(3,4) = Jzz(3,4) + alpha(ixHII)*ne
     Jzz(3,3) = Jzz(3,3) - deHI
     if(r%isH2) then
        Jzz(3,:) = Jzz(3,:) + 2.*gdeH2(:)*y(2) - 2.*galHI(:)*y(3)
        Jzz(3,2) = Jzz(3,2) + 2.*deH2
     endif
     Jzz(4,:) = gw(:)*y(3) - (galHII(:)*ne + alpha(ixHII)*gne(:))*y(4)
     Jzz(4,3) = Jzz(4,3) + beta(ixHII)*ne + gHI
     if(r%cosmic_rays) Jzz(4,3) = Jzz(4,3) + cosray_HI
     Jzz(4,4) = Jzz(4,4) - alpha(ixHII)*ne
  endif

  ! Helium ****************************************************************
  if(r%isHe) then
     if(r%rt_otsa .or. .not. r%rt_advect) then
        alpha(ixHeII)  = inp_coolrates_table(tables,tables%tbl_alphaB_HeII, TK,.false.)
        alpha(ixHeIII) = inp_coolrates_table(tables,tables%tbl_alphaB_HeIII, TK,.false.)
     else
        alpha(ixHeII)  = inp_coolrates_table(tables,tables%tbl_alphaA_HeII, TK,.false.)
        alpha(ixHeIII) = inp_coolrates_table(tables,tables%tbl_alphaA_HeIII, TK,.false.)
     endif
     beta(ixHeII)  = inp_coolrates_table(tables,tables%tbl_beta_HeI, TK,.false.)
     beta(ixHeIII) = inp_coolrates_table(tables,tables%tbl_beta_HeII, TK,.false.)
     gHeI = 0d0
     gHeII = 0d0
     do igroup=1,nrtgrp
        gHeI  = gHeI  + tables%signc(igroup,ixHeII,ilevel)*Np(igroup)
        gHeII = gHeII + tables%signc(igroup,ixHeIII,ilevel)*Np(igroup)
     end do
     deHeI = beta(ixHeII) * ne
     if(r%cosmic_rays) deHeI = deHeI + 1.1 * cosray_HI
     deHeI = deHeI + gHeI
     if(r%haardt_madau) deHeI = deHeI + tables%UVrates(ixHeII,1) * ss_factor
     if(r%haardt_madau) gHeII = gHeII + tables%UVrates(ixHeIII,1) * ss_factor
     deHeII = (alpha(ixHeII) + beta(ixHeIII)) * ne + gHeII
     f(5) = alpha(ixHeII)*ne*y(6) - deHeI*y(5)
     f(6) = deHeI*y(5) + alpha(ixHeIII)*ne*y(7) - deHeII*y(6)
     f(7) = (beta(ixHeIII)*ne + gHeII)*y(6) - alpha(ixHeIII)*ne*y(7)
     if(jmode .eq. 1) then
        do igroup=1,nrtgrp
           JzN(5,igroup) = -hN(igroup)*tables%signc(igroup,ixHeII,ilevel)*y(5)
           JzN(6,igroup) =  hN(igroup)*(tables%signc(igroup,ixHeII,ilevel)*y(5) &
                           - tables%signc(igroup,ixHeIII,ilevel)*y(6))
           JzN(7,igroup) =  hN(igroup)*tables%signc(igroup,ixHeIII,ilevel)*y(6)
        end do
     endif
     if(jmode .eq. 1) then
        if(r%rt_otsa .or. .not. r%rt_advect) then
           vA = inp_coolrates_table(tables,tables%tbl_alphaB_HeII,TK,.false.,dA)
           vB = inp_coolrates_table(tables,tables%tbl_alphaB_HeIII,TK,.false.,dB)
        else
           vA = inp_coolrates_table(tables,tables%tbl_alphaA_HeII,TK,.false.,dA)
           vB = inp_coolrates_table(tables,tables%tbl_alphaA_HeIII,TK,.false.,dB)
        endif
        w1 = inp_coolrates_table(tables,tables%tbl_beta_HeI,TK,.false.,dw1)
        w2 = inp_coolrates_table(tables,tables%tbl_beta_HeII,TK,.false.,dw2)
        if(Tsnap .or. vA .le. 0d0) dA = 0d0
        if(Tsnap .or. vB .le. 0d0) dB = 0d0
        if(Tsnap .or. w1 .le. 0d0) dw1 = 0d0
        if(Tsnap .or. w2 .le. 0d0) dw2 = 0d0
        gw(:) = dw1*gTK(:)*ne + w1*gne(:)                 ! Gradient of deHeI
        Jzz(5,:) = (dA*gTK(:)*ne + vA*gne(:))*y(6) - gw(:)*y(5)
        Jzz(5,6) = Jzz(5,6) + alpha(ixHeII)*ne
        Jzz(5,5) = Jzz(5,5) - deHeI
        Jzz(6,:) = gw(:)*y(5) + (dB*gTK(:)*ne + vB*gne(:))*y(7)             &
                 - ((dA + dw2)*gTK(:)*ne + (vA + w2)*gne(:))*y(6)
        Jzz(6,5) = Jzz(6,5) + deHeI
        Jzz(6,7) = Jzz(6,7) + alpha(ixHeIII)*ne
        Jzz(6,6) = Jzz(6,6) - deHeII
        Jzz(7,:) = (dw2*gTK(:)*ne + w2*gne(:))*y(6) - (dB*gTK(:)*ne + vB*gne(:))*y(7)
        Jzz(7,6) = Jzz(7,6) + beta(ixHeIII)*ne + gHeII
        Jzz(7,7) = Jzz(7,7) - alpha(ixHeIII)*ne
     endif
  endif

  end associate
END SUBROUTINE neq_coupled_rhs

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE compCoolrate_d(r, tables, T, held, ne, nN, nI, dC_dT, dC_dne, dC_dnN, dC_dnI)
  ! Partial derivatives of compCoolrate in T, ne, nN and nI, from the same
  ! tables and terms; held: T is below the tables, where no rate changes
  !-------------------------------------------------------------------------
  implicit none
  type(run_t)::r
  type(neq_cooling_t)::tables
  real(kind=8)::T, ne, dC_dT, dC_dne
  logical::held
  real(kind=8),dimension(nion)::nN, nI, dC_dnN, dC_dnI
  !-------------------------------------------------------------------------
  real(kind=8)::kci_HI, kce_HI, kr_HII, kci_HeI, kci_HeII, kce_HeI, kce_HeII
  real(kind=8)::kr_HeII, kr_HeIII, kbre, kcom, kdie, kH2HI, kH2H2
  real(kind=8)::dci_HI, dce_HI, dr_HII, dci_HeI, dci_HeII, dce_HeI, dce_HeII
  real(kind=8)::dr_HeII, dr_HeIII, dbre, dcom, ddie, dH2HI, dH2H2, brefac
  !-------------------------------------------------------------------------
  associate(isHe=>r%isHe, isH2=>r%isH2, ixHI=>r%ixHi, ixHII=>r%ixHII, ixHeII=>r%ixHeII, ixHeIII=>r%ixHeIII)
  dC_dnN(:) = 0d0 ; dC_dnI(:) = 0d0
  kci_HI = inp_coolrates_table(tables,tables%tbl_cr_ci_HI, T, .false., dci_HI)
  kce_HI = inp_coolrates_table(tables,tables%tbl_cr_ce_HI, T, .false., dce_HI)
  kr_HII = inp_coolrates_table(tables,tables%tbl_cr_r_HII, T, .false., dr_HII)
  kbre   = inp_coolrates_table(tables,tables%tbl_cr_bre, T, .false., dbre)
  kcom   = inp_coolrates_table(tables,tables%tbl_cr_com, T, .true., dcom)
  if(held .or. kci_HI .le. 0d0) dci_HI = 0d0
  if(held .or. kce_HI .le. 0d0) dce_HI = 0d0
  if(held .or. kr_HII .le. 0d0) dr_HII = 0d0
  if(held .or. kbre .le. 0d0) dbre = 0d0
  if(held) dcom = 0d0
  brefac = nI(ixHII)
  if(isHe) brefac = brefac + nI(ixHeII) + 4.*nI(ixHeIII)
  dC_dT = (dci_HI + dce_HI)*ne*nN(ixHII) + dr_HII*ne*nI(ixHII) + dbre*ne*brefac + dcom*ne
  dC_dne = (kci_HI + kce_HI)*nN(ixHII) + kr_HII*nI(ixHII) + kbre*brefac + kcom
  dC_dnN(ixHII) = (kci_HI + kce_HI)*ne
  dC_dnI(ixHII) = (kr_HII + kbre)*ne
  if(isHe) then
     kci_HeI  = inp_coolrates_table(tables,tables%tbl_cr_ci_HeI, T, .false., dci_HeI)
     kci_HeII = inp_coolrates_table(tables,tables%tbl_cr_ci_HeII, T, .false., dci_HeII)
     kce_HeI  = inp_coolrates_table(tables,tables%tbl_cr_ce_HeI, T, .false., dce_HeI)
     kce_HeII = inp_coolrates_table(tables,tables%tbl_cr_ce_HeII, T, .false., dce_HeII)
     kr_HeII  = inp_coolrates_table(tables,tables%tbl_cr_r_HeII, T, .false., dr_HeII)
     kr_HeIII = inp_coolrates_table(tables,tables%tbl_cr_r_HeIII, T, .false., dr_HeIII)
     kdie     = inp_coolrates_table(tables,tables%tbl_cr_die, T, .false., ddie)
     if(held .or. kci_HeI .le. 0d0) dci_HeI = 0d0
     if(held .or. kci_HeII .le. 0d0) dci_HeII = 0d0
     if(held .or. kce_HeI .le. 0d0) dce_HeI = 0d0
     if(held .or. kce_HeII .le. 0d0) dce_HeII = 0d0
     if(held .or. kr_HeII .le. 0d0) dr_HeII = 0d0
     if(held .or. kr_HeIII .le. 0d0) dr_HeIII = 0d0
     if(held .or. kdie .le. 0d0) ddie = 0d0
     dC_dT = dC_dT + (dci_HeI + dce_HeI)*ne*nN(ixHeII)                      &
           + (dci_HeII + dce_HeII + ddie)*ne*nN(ixHeIII)                     &
           + dr_HeII*ne*nI(ixHeII) + dr_HeIII*ne*nI(ixHeIII)
     dC_dne = dC_dne + (kci_HeI + kce_HeI)*nN(ixHeII)                       &
            + (kci_HeII + kce_HeII + kdie)*nN(ixHeIII)                       &
            + kr_HeII*nI(ixHeII) + kr_HeIII*nI(ixHeIII)
     dC_dnN(ixHeII) = (kci_HeI + kce_HeI)*ne
     dC_dnN(ixHeIII) = (kci_HeII + kce_HeII + kdie)*ne
     dC_dnI(ixHeII) = (kr_HeII + kbre)*ne
     dC_dnI(ixHeIII) = (kr_HeIII + 4.*kbre)*ne
  endif
  if(isH2) then
     kH2HI = inp_coolrates_table(tables,tables%tbl_cr_H2HI, T, .false., dH2HI)
     kH2H2 = inp_coolrates_table(tables,tables%tbl_cr_H2H2, T, .false., dH2H2)
     if(held .or. kH2HI .le. 0d0) dH2HI = 0d0
     if(held .or. kH2H2 .le. 0d0) dH2H2 = 0d0
     dC_dT = dC_dT + dH2HI*nN(ixHI)*nN(ixHII) + dH2H2*nN(ixHI)**2
     dC_dnN(ixHI) = kH2HI*nN(ixHII) + 2d0*kH2H2*nN(ixHI)
     dC_dnN(ixHII) = dC_dnN(ixHII) + kH2HI*nN(ixHI)
  endif
  end associate
END SUBROUTINE compCoolrate_d

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_lu(a, piv, rpv, sing)
  ! LU factorization in place, with partial pivoting by whole-row swaps;
  ! rpv holds the reciprocals of the pivots; sing if a pivot is zero or not
  ! a number
  !-------------------------------------------------------------------------
  implicit none
  real(kind=8),dimension(neq_nz,neq_nz):: a
  integer,dimension(neq_nz):: piv
  real(kind=8),dimension(neq_nz):: rpv
  logical:: sing
  !-------------------------------------------------------------------------
  integer:: i, j, k, p
  real(kind=8):: amax, tmp
  !-------------------------------------------------------------------------
  sing = .false.
  do k=1,neq_nz
     p = k
     amax = ABS(a(k,k))
     do i=k+1,neq_nz
        if(ABS(a(i,k)) .gt. amax) then
           amax = ABS(a(i,k))
           p = i
        endif
     end do
     piv(k) = p
     if(.not. (amax .gt. 0d0)) then
        sing = .true.
        RETURN
     endif
     if(p .ne. k) then
        do j=1,neq_nz
           tmp = a(k,j)
           a(k,j) = a(p,j)
           a(p,j) = tmp
        end do
     endif
     rpv(k) = 1d0/a(k,k)
     do i=k+1,neq_nz
        a(i,k) = a(i,k)*rpv(k)
        do j=k+1,neq_nz
           a(i,j) = a(i,j) - a(i,k)*a(k,j)
        end do
     end do
  end do
END SUBROUTINE neq_coupled_lu

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_solve(a, piv, rpv, sc, rsc, JzN, JNz, rdd, b)
  ! b <- (I/(h g1) - J)^-1 b with the photon block eliminated.  rdd holds
  ! 1/dd, dd being the photon diagonal 1/(h g1) - JNN, and a and rpv the LU
  ! factors of the Schur complement I/(h g1) - Jzz - JzN dd^-1 JNz in
  ! variables scaled by sc (rsc = 1/sc):
  !   T2 and fractions:  a (x_z/sc) = (b_z + JzN (b_N/dd))/sc
  !   photons:           x_N = (b_N + JNz x_z)/dd
  !-------------------------------------------------------------------------
  implicit none
  real(kind=8),dimension(neq_nz,neq_nz):: a
  integer,dimension(neq_nz):: piv
  real(kind=8),dimension(neq_nz):: rpv, sc, rsc
  real(kind=8),dimension(neq_nz,nrtgrp):: JzN
  real(kind=8),dimension(nrtgrp,neq_nz):: JNz
  real(kind=8),dimension(nrtgrp):: rdd
  real(kind=8),dimension(neq_nz+nrtgrp):: b
  !-------------------------------------------------------------------------
  real(kind=8),dimension(neq_nz):: w
  real(kind=8),dimension(nrtgrp):: bN
  real(kind=8):: s
  integer:: i, j, g
  !-------------------------------------------------------------------------
  do g=1,nrtgrp
     bN(g) = b(neq_nz+g)*rdd(g)
  end do
  do i=1,neq_nz
     s = b(i)
     do g=1,nrtgrp
        s = s + JzN(i,g)*bN(g)
     end do
     w(i) = s*rsc(i)
  end do
  do i=1,neq_nz                         ! Row swaps of the factorization
     if(piv(i) .ne. i) then
        s = w(i)
        w(i) = w(piv(i))
        w(piv(i)) = s
     endif
  end do
  do i=2,neq_nz                         ! L, unit diagonal
     do j=1,i-1
        w(i) = w(i) - a(i,j)*w(j)
     end do
  end do
  do i=neq_nz,1,-1                      ! U
     do j=i+1,neq_nz
        w(i) = w(i) - a(i,j)*w(j)
     end do
     w(i) = w(i)*rpv(i)
  end do
  do i=1,neq_nz
     b(i) = w(i)*sc(i)
  end do
  do g=1,nrtgrp
     s = b(neq_nz+g)
     do i=1,neq_nz
        s = s + JNz(g,i)*b(i)
     end do
     b(neq_nz+g) = s*rdd(g)
  end do
END SUBROUTINE neq_coupled_solve

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE neq_coupled_cell(r, tables, ilevel, T2c, xionc, nHc, Zsolarc,     &
     Npc, Fpc, p_gasc, dNpdtc, dFpdtc, group_egy_erg, dt, ok)
  ! Integrate one cell over dt with ROS3 on neq_coupled_rhs.  Stage i solves
  !   (I/(h g1) - J) K_i = f(y + sum_j a_ij K_j) + sum_j (c_ij/h) K_j,
  ! and y_new = y + sum m_i K_i; the error sum e_i K_i is measured by its RMS
  ! over atol + neq_ros_rtol max(|y|,|y_new|), atol being T_MIN, x_FM and
  ! Np_MIN, taken over the unknowns that evolve (T2 unless neq_isTconst,
  ! xH2 with isH2, the helium fractions with isHe, xHI, xHII and Np).
  ! The step factor is min(ros_facmax, max(ros_facmin, ros_facsafe
  ! err^(-1/ros_elo))), with no increase right after a rejection,
  ! ros_facrej after two in a row and ros_facsing after a singular matrix;
  ! the first step is the whole dt.  J is exact (neq_coupled_rhs, jmode 1),
  ! formed once per step at its start, with the photon block eliminated
  ! (neq_coupled_solve).
  ! After each accepted step of length h the photon fluxes relax with the
  ! mean kb of the absorption rates at its two ends,
  ! F <- F exp(-kb h) + dFpdt (1 - exp(-kb h))/kb, and F is then capped at
  ! c max(N,smallNp); the gas momentum takes the flux absorbed,
  ! F_start + h dFpdt - F, times egy rt_pressBoost/(c c_red) and times
  ! |F capped|/|F| when the cap acts, as in the split update.
  ! ok is false, and the cell unchanged, after neq_ros_maxstep attempts or
  ! when a step no longer advances the time.
  !-------------------------------------------------------------------------
  implicit none
  type(run_t):: r
  type(neq_cooling_t):: tables
  integer:: ilevel
  logical:: ok
  real(kind=8):: T2c, nHc, Zsolarc, dt
  real(kind=8),dimension(nion):: xionc
  real(kind=8),dimension(nrtgrp):: Npc, dNpdtc, group_egy_erg
  real(kind=8),dimension(1:ndim,1:nrtgrp):: Fpc, dFpdtc
  real(kind=8),dimension(1:ndim):: p_gasc
  !-------------------------------------------------------------------------
  real(kind=8),dimension(neq_nz+nrtgrp):: y, yn, f0, fs
  real(kind=8),dimension(neq_nz+nrtgrp,3):: K
  real(kind=8),dimension(neq_nz,neq_nz):: Jzz, a
  real(kind=8),dimension(neq_nz,nrtgrp):: JzN
  real(kind=8),dimension(nrtgrp,neq_nz):: JNz
  real(kind=8),dimension(nrtgrp):: JNN, rdd, q, k0, k1
  real(kind=8),dimension(neq_nz):: sc, rsc, rpv
  integer,dimension(neq_nz):: piv
  real(kind=8),dimension(1:ndim,1:nrtgrp):: Fp
  real(kind=8),dimension(1:ndim):: pg, Fstart, Fabs, dmom
  real(kind=8):: t, h, hnew, err, e, atol_i, kb, th, s, mom_fact, fmag
  real(kind=8):: rh, rhg
  logical,dimension(neq_nz+nrtgrp):: active
  logical:: rejlast, rejmore, sing, last, accepted, failed
  integer:: i, j, g, natt, nactive
  !-------------------------------------------------------------------------
  ok = .false.
  natt = 0
  active(:) = .true.                                ! Unknowns that evolve
  active(1) = .not. r%neq_isTconst
  active(2) = r%isH2
  active(5:7) = r%isHe
  nactive = COUNT(active)
  call neq_coupled_pack(r, T2c, xionc, Npc, y)
  Fp(:,:) = Fpc(:,:)
  pg(:) = p_gasc(:)
  call neq_coupled_rhs(r, tables, ilevel, y, nHc, Zsolarc, dNpdtc,         &
       f0, k0, 1, Jzz, JzN, JNz, JNN)
  t = 0d0
  h = dt
  hnew = dt
  rejlast = .false.
  rejmore = .false.
  last = .false.
  failed = .false.
  do while (t .lt. dt .and. .not. failed)                ! Accepted steps
     sc(1) = MAX(ABS(y(1)), T_MIN)
     do i=2,neq_nz
        sc(i) = MAX(ABS(y(i)), x_FM)
     end do
     do i=1,neq_nz
        rsc(i) = 1d0/sc(i)
     end do
     accepted = .false.
     do while (.not. accepted .and. .not. failed)              ! Attempts
        natt = natt + 1
        last = (h .ge. dt - t)
        if(last) h = dt - t
        if(natt .gt. neq_ros_maxstep .or. .not. (t + h .gt. t)) then
           failed = .true.
           cycle
        endif
        rh = 1d0/h
        rhg = 1d0/(h*ros_g1)
        do g=1,nrtgrp
           rdd(g) = 1d0/(rhg - JNN(g))
        end do
        do j=1,neq_nz
           do g=1,nrtgrp
              q(g) = JNz(g,j)*rdd(g)
           end do
           do i=1,neq_nz
              s = -Jzz(i,j)
              do g=1,nrtgrp
                 s = s - JzN(i,g)*q(g)
              end do
              a(i,j) = s*(sc(j)*rsc(i))
           end do
           a(j,j) = a(j,j) + rhg
        end do
        call neq_coupled_lu(a, piv, rpv, sing)
        if(sing) then
           h = ros_facsing*h
           rejlast = .true.
           cycle
        endif
        K(:,1) = f0(:)
        call neq_coupled_solve(a, piv, rpv, sc, rsc, JzN, JNz, rdd, K(:,1))
        yn(:) = y(:) + K(:,1)
        call neq_coupled_rhs(r, tables, ilevel, yn, nHc, Zsolarc, dNpdtc,   &
             fs, k1, 0, Jzz, JzN, JNz, JNN)
        K(:,2) = fs(:) + (ros_c21*rh)*K(:,1)
        call neq_coupled_solve(a, piv, rpv, sc, rsc, JzN, JNz, rdd, K(:,2))
        K(:,3) = fs(:) + (ros_c31*rh)*K(:,1) + (ros_c32*rh)*K(:,2)
        call neq_coupled_solve(a, piv, rpv, sc, rsc, JzN, JNz, rdd, K(:,3))
        err = 0d0
        do i=1,neq_nz+nrtgrp
           yn(i) = y(i) + ros_m1*K(i,1) + ros_m2*K(i,2) + ros_m3*K(i,3)
           if(active(i)) then
              e = ros_e1*K(i,1) + ros_e2*K(i,2) + ros_e3*K(i,3)
              atol_i = x_FM
              if(i .eq. 1) atol_i = T_MIN
              if(i .gt. neq_nz) atol_i = Np_MIN
              err = err + (e/(atol_i + neq_ros_rtol*MAX(ABS(y(i)),ABS(yn(i)))))**2
           endif
        end do
        err = SQRT(err/dble(nactive))
        if(err .le. 1d0) then
           accepted = .true.
           hnew = ros_facmax*h
           if(ros_facsafe .lt. ros_facmax*err**(1d0/ros_elo))               &
                hnew = h*(ros_facsafe/err**(1d0/ros_elo))
        else                              ! Rejected, also if err is not a number
           hnew = ros_facmin*h
           if(ros_facsafe .gt. ros_facmin*err**(1d0/ros_elo))               &
                hnew = h*(ros_facsafe/err**(1d0/ros_elo))
           if(rejmore) hnew = ros_facrej*h
           rejmore = rejlast
           rejlast = .true.
           h = hnew
        endif
     end do
     if(failed) cycle
     y(:) = yn(:)
     if(last) then
        t = dt
     else
        t = t + h
     endif
     if(rejlast) hnew = MIN(hnew, h)
     rejlast = .false.
     rejmore = .false.
     if(r%rt_advect) then
        call neq_coupled_kabs(r, tables, ilevel, y, nHc, Zsolarc, k1)
        dmom(:) = 0d0
        do g=1,nrtgrp
           kb = 0.5d0*(k0(g)+k1(g))
           Fstart(:) = Fp(:,g)
           if(h*kb .gt. 0d0) then
              ! exp(-kb h) = (1-th)/(1+th) and 1-exp(-kb h) = 2 th/(1+th)
              th = tanh(0.5d0*h*kb)
              Fp(:,g) = Fp(:,g)*((1d0-th)/(1d0+th))                         &
                      + dFpdtc(:,g)*(2d0*th/((1d0+th)*kb))
           else
              Fp(:,g) = Fp(:,g) + h*dFpdtc(:,g)
           endif
           ! Momentum transfer from photons to gas: the flux absorbed, times
           ! |F capped|/|F| when the cap acts
           mom_fact = group_egy_erg(g) * one_over_clight                    &
                    * (1d0 / tables%rt_c_cgs(ilevel))
           Fabs(:) = Fstart(:) + h*dFpdtc(:,g) - Fp(:,g)
           fmag = SQRT(SUM(Fp(:,g)**2))
           call reduce_flux(Fp(:,g), MAX(y(neq_nz+g),smallNp)*tables%rt_c_cgs(ilevel))
           if(fmag .gt. 0d0) mom_fact = mom_fact * (SQRT(SUM(Fp(:,g)**2)) / fmag)
           dmom(:) = dmom(:) + Fabs(:) * mom_fact
        end do
        pg(:) = pg(:) + dmom(:) * r%rt_pressBoost
        k0(:) = k1(:)
     endif
     h = hnew
     if(t .lt. dt) call neq_coupled_rhs(r, tables, ilevel, y, nHc, Zsolarc, &
          dNpdtc, f0, k1, 1, Jzz, JzN, JNz, JNN)
  end do
  if(failed) RETURN

  call neq_coupled_clip(r, y)
  T2c = y(1)
  xionc(r%ixHII) = y(4)
  if(r%isH2) xionc(r%ixHI) = y(3)
  if(r%isHe) then
     xionc(r%ixHeII)  = y(6)
     xionc(r%ixHeIII) = y(7)
  endif
  Npc(1:nrtgrp) = y(neq_nz+1:neq_nz+nrtgrp)
  if(r%neq_isTconst) T2c = r%neq_Tconst/getMu(r, xionc, T2c)
  Fpc(:,:) = Fp(:,:)
  p_gasc(:) = pg(:)
  ok = .true.
END SUBROUTINE neq_coupled_cell
