SUBROUTINE ADD_DUST(pset,csp1,csp2,specdust,mdust,ncsp1,ncsp2,nebdust)

  ! Inputs
  ! ---------
  !
  ! pset:
  !   A `PARAMS` structure containing the dust parameters
  !
  !  csp1:
  !   The spectrum of the young stars (including frac_obrun scaling of the ionizing continuum)
  !
  !  csp2:
  !   The spectrum of the old stars
  !
  !  ncsp1:
  !   The nebular fluxes for the young stars (including frac_obrun scaling)
  !
  !  ncsp2:
  !   The nebular fluxes for the old stars
  !
  ! Outputs
  ! ---------
  !
  ! specdust:
  !  The combined spectrum including dust attenuation and dust emission
  !
  ! nebdust:
  !   The combined nebular emission line fluxes including dust absorption
  !
  ! mdust:
  !  The dust mass required to produce the absorbed luminosity for the given dust emission parameters


  USE sps_vars
  USE sps_utils, ONLY : tsum, locate, attn_curve, linterparr
  IMPLICIT NONE

  REAL(SP), DIMENSION(nspec), INTENT(in) :: csp1,csp2
  TYPE(PARAMS), INTENT(in) :: pset
  REAL(SP), DIMENSION(nspec), INTENT(out) :: specdust
  REAL(SP), INTENT(out) :: mdust
  REAL(SP), DIMENSION(nemline), INTENT(in) :: ncsp1,ncsp2
  REAL(SP), DIMENSION(nemline), INTENT(out) :: nebdust
  INTEGER :: qlo,ulo,iself=0
  REAL(SP), DIMENSION(nspec)  :: diff_dust,tau_diff,cspi,cspy
  REAL(SP), DIMENSION(nemline)  :: tau_diff_neb,diff_dust_neb,ncspi
  REAL(SP), DIMENSION(nspec)  :: nu,dumin,dumax
  REAL(SP), DIMENSION(nspec)  :: mduste,duste,oduste,sduste,tduste
  REAL(SP) :: lboln,lbold,labs,gamma,norm,dq,du

  !---------------------------------------------------------------!
  !----------------------Test input params------------------------!
  !---------------------------------------------------------------!

  IF (dust_type.LT.0.OR.dust_type.GT.7) THEN
     WRITE(*,*) 'ADD_DUST ERROR: unknown dust_type: ', dust_type
     STOP
  ENDIF

  IF (pset%uvb.LT.0) THEN
     WRITE(*,*) 'ADD_DUST ERROR: pset%uvb<0!'
     STOP
  ENDIF

  IF ((dust_type.EQ.4).AND.(pset%dust_index.GT.0.5_SP)) THEN
     ! Note the actual limit is 0.85/1.9 but we use 0.5 to allow slight inverted bump in legacy fits.
     WRITE(*,*) 'ADD_DUST ERROR: pset%dust_index>0.5 for dust_type=4, leading to inverted UV bump'
     STOP
  ENDIF

  IF ((dust_type.EQ.7).AND.(pset%dust_index.GT.0.988_SP).AND.(pset%uvb.GT.0.0)) THEN
     WRITE(*,*) 'ADD_DUST ERROR: pset%dust_index>0.988 for dust_type=7, leading to inverted UV bump'
     STOP
  ENDIF

  IF (pset%wgp1.LT.1.OR.pset%wgp2.LT.1) THEN
     WRITE(*,*) 'ADD_DUST ERROR: pset%wgp1 and/or pset%wgp2 '//&
          'out of bounds: ',pset%wgp1,pset%wgp2
     STOP
  ENDIF

  IF (pset%dust_clumps.GT.tiny_number) THEN
     WRITE(*,*) 'ADD_DUST ERROR: dust_clumps feature no longer supported'
     STOP
  ENDIF

   IF (pset%frac_obrun.LT.0.0.OR.pset%frac_obrun.GT.1.0.OR.&
       pset%frac_nodust.LT.0.0.OR.pset%frac_nodust.GT.1.0) THEN
     WRITE(*,*) 'ADD_DUST ERROR: frac_obrun and/or frac_nodust out of bounds'
     STOP
   ENDIF

   ! Guard against cases where the frac_obrun math does not work out
   IF (pset%frac_obrun.GT.tiny_number.AND.pset%frac_obrun.LT.1.0) THEN
      IF (pset%dust1.GT.tiny_number.OR.pset%dust2.GT.tiny_number.OR.pset%dust3.GT.tiny_number.OR.dust_type.EQ.3) THEN
         IF (nebemlineinspec.EQ.1.AND.add_neb_emission.EQ.1) THEN
           WRITE(*,*) 'ADD_DUST ERROR: dust attenuation is not implemented for 0 < frac_obrun < 1 ' // &
                        'if the emission lines are added to the spectra directly.'
           STOP
         ENDIF
      ENDIF
   ENDIF


  !---------------------------------------------------------------!
  !----------------------Add dust absorption----------------------!
  !---------------------------------------------------------------!

  !compute attenuation curve for diffuse dust
  tau_diff = attn_curve(spec_lambda, dust_type, pset)

  ! Get the young star spectrum including *all* of the ionizing continuum, including runaways.
  ! note this assumes that all the spectra composing csp1 had the same fraction
  ! of the ionizing spectrum removed (i.e. that they are all < 20Myr old)
  cspy = csp1
  if (pset%frac_obrun.GT.tiny_number) THEN
     cspy(1:whlylim) = csp1(1:whlylim) / pset%frac_obrun
  ENDIF

  ! --- Attenuate the stars ---
  !combine old and young stars, attenuating the young
  !with a fixed power-law attn curve, and allowing a fraction
  !of the young stars to be dust-free ("OB runaways")
  !and an extra attenuation towards old stars (patchy dust)

  ! Start with the embedded young stars
  cspi = cspy * (1-pset%frac_obrun)
  cspi(1:whlylim) = tiny_number  ! they lost their ionizing spectrum
  cspi = cspi * EXP(-pset%dust1*(spec_lambda/5500.)**(pset%dust1_index))
  ! Add the young stars that aren't embedded
  ! Note this is incorrect if the young spectrum has emission lines (nebemlineinspec=1)
  cspi = cspi + cspy * pset%frac_obrun
  ! Add the old stars with any extra attenuation
  cspi = cspi + csp2 * EXP(-pset%dust3*tau_diff)
  ! Now apply diffuse dust
  !normalize diffuse dust curve unless Witt & Gordon
  IF (dust_type.EQ.3) THEN
    diff_dust = EXP(-tau_diff)
  ELSE
    diff_dust = EXP(-pset%dust2 * tau_diff)
  ENDIF
  !allow a fraction of the diffuse dust spectrum to be dust-free
  specdust  = (1-pset%frac_nodust) * cspi * diff_dust + &
               pset%frac_nodust * cspi

  ! --- As above, for nebular line luminosities ---
  ! Note here we don't have to account for the line emission from the runaways
  ! Set up the diffuse dust attenuation at the wavelength of the lines
  tau_diff_neb = linterparr(spec_lambda,tau_diff,nebem_line_pos)
  ! Add the embedded young stars. The line luminosities have already been scaled by (1-frac_obrun) in add_nebular
  ncspi = ncsp1 * EXP(-pset%dust1*(nebem_line_pos/5500.)**(pset%dust1_index))
  ! the runaways don't produce nebular emission
  ! ncspi = ncspi + 0
  ! Add the lines from the older stars, with the extra attenuation of those stars
  ncspi = ncspi + ncsp2 * EXP(-pset%dust3*tau_diff_neb)
  ! Now apply the diffuse dust attenuation to the nebular lines
  ! normalize diffuse dust curve unless Witt & Gordon (as for the continuum)
  IF (dust_type.EQ.3) THEN
    diff_dust_neb = EXP(-tau_diff_neb)
  ELSE
    diff_dust_neb = EXP(-pset%dust2 * tau_diff_neb)
  ENDIF
  nebdust = (1-pset%frac_nodust) * ncspi * diff_dust_neb + &
            pset%frac_nodust * ncspi

  !---------------------------------------------------------------!
  !----------------------Add dust emission------------------------!
  !---------------------------------------------------------------!

  ! The dust spectrum is computed according to Draine & Li 2007.
  ! We are computing the integral of the dust spectrum over P(U)dU
  ! by considering two components, a delta function at Umin and
  ! a power-law distribution from Umin to Umax=1E6 and alpha=2
  ! the relative weights of the two components are given by gamma

  IF (add_dust_emission.EQ.1) THEN

     !only add dust emission if there is absorption
     IF (pset%dust2.GT.tiny_number.OR.pset%dust1.GT.tiny_number.OR.&
         pset%dust3.GT.tiny_number.OR.dust_type.EQ.3) THEN

        iself=0
        !compute Lbol both before and after dust attenuation
        !this will determine the normalization of the dust emission
        nu    = clight/spec_lambda
        lbold = TSUM(nu,specdust)
        lboln = TSUM(nu,csp1+csp2)
        IF (nebemlineinspec.EQ.0) THEN
           lboln = lboln + SUM(ncsp1) + SUM(ncsp2) - SUM(nebdust)
        ENDIF

        !set up qpah interpolation
        qlo = MAX(MIN(locate(qpaharr,pset%duste_qpah),nqpah_dustem-1),1)
        dq  = (pset%duste_qpah-qpaharr(qlo))/(qpaharr(qlo+1)-qpaharr(qlo))
        dq  = MIN(MAX(dq,0.0),1.0)  !no extrapolation

        !set up Umin interpolation
        !set limits on Umin: 0.1<Umin<25.0
        ulo = MAX(MIN(locate(uminarr,pset%duste_umin),numin_dustem),1)
        du  = (pset%duste_umin-uminarr(ulo))/(uminarr(ulo+1)-uminarr(ulo))
        du  = MIN(MAX(du,0.0),1.0)  !no extrapolation

        !set limits to gamma (gamma is a fraction)
        gamma = MAX(MIN(pset%duste_gamma,1.0),0.0)

        !bi-linear interpolation over qpah and Umin
        dumin = (1-dq)*(1-du)*dustem2_dustem(:,qlo,2*ulo-1) + &
             dq*(1-du)*dustem2_dustem(:,qlo+1,2*ulo-1) + &
             dq*du*dustem2_dustem(:,qlo+1,2*(ulo+1)-1) + &
             (1-dq)*du*dustem2_dustem(:,qlo,2*(ulo+1)-1)
        dumax = (1-dq)*(1-du)*dustem2_dustem(:,qlo,2*ulo) + &
             dq*(1-du)*dustem2_dustem(:,qlo+1,2*ulo) + &
             dq*du*dustem2_dustem(:,qlo+1,2*(ulo+1)) + &
             (1-dq)*du*dustem2_dustem(:,qlo,2*(ulo+1))

        !combine both parts of P(U)dU
        mduste = (1-gamma)*dumin + gamma*dumax
        mduste = MAX(mduste,tiny_number)

        !normalize the dust emission to the luminosity absorbed by
        !the dust, i.e., demand that Lbol remains the same
        labs = (lboln-lbold)
        norm   = TSUM(nu,mduste)
        duste  = mduste/norm * labs
        duste  = MAX(duste,tiny_number)

        !include dust self-absorption
        !we need to iterate because the dust
        !will re-emit and be re-absorbed, etc.
        tduste = 0.0
        DO WHILE (((lboln-lbold).GT.1E-2).OR.iself.EQ.0)

           oduste = duste
           duste  = duste * diff_dust
           tduste = tduste + duste

           lbold = TSUM(nu,duste)  !after  self-abs
           lboln = TSUM(nu,oduste) !before self-abs

           duste = MAX(mduste/norm*(lboln-lbold),tiny_number)

           iself=1

        ENDDO

        !this factor assumes Md/Mh=0.01 (appropriate for the
        !MW3.1 models), and includes conversion factors from
        !Jy -> Lsun and the hydrogen mass in solar units
        mdust = 3.21E-3 / 4/mypi * labs/norm

        !add the dust emission to the stellar spectrum
        specdust = specdust + tduste

     ELSE
        mdust = tiny_number
     ENDIF

  ENDIF

END SUBROUTINE ADD_DUST
