SUBROUTINE ADD_REMNANTS(mass,maxmass)

  !add remnant (WD, NS, BH) masses back into the total mass
  !of the SSP.  These initial-mass-dependent remnant
  !formulae are taken from Renzini & Ciotti 1993.

  USE sps_vars
  USE sps_utils, ONLY : imf, funcint
  IMPLICIT NONE

  REAL(SP), INTENT(inout) :: mass
  !maximum mass still alive
  REAL(SP), INTENT(in) :: maxmass
  REAL(SP) :: minmass, maxm, imfnorm

  !---------------------------------------------------------------!
  !---------------------------------------------------------------!

  !All integration limits below are clipped to
  ![imf_lower_limit, imf_upper_limit].  If the progenitor mass range
  !of a remnant type lies outside the IMF limits, then mlo=mhi and
  !no mass is added for that type.

  !normalize the weights
  imf_type = imf_type+10
  imfnorm  = funcint(imf,imf_lower_limit,imf_upper_limit)
  imf_type = imf_type-10

  !BH remnants if any
  !40<M_max<imf_up leave behind a 0.5*M BH
  !if imf_upper_limit < 40 or < maxmass, add no mass since no stars could make BH and mlo=mhi=imf_upper_limit
  minmass = MIN(MAXVAL((/mlim_bh,maxmass,imf_lower_limit/)), imf_upper_limit)
  imf_type = imf_type+10
  mass = mass + 0.5*funcint(imf,minmass,imf_upper_limit)/imfnorm
  imf_type = imf_type-10

  !Add NS remnants
  !8.5<M_max<40 also eave behind 1.4 Msun NS
  !if imf_upper_limit < 8.5 , add no mass since no stars could make NS, and mlo=mhi=imf_upper_limit
  !if imf_lower_limit > 40, add no mass since no stars could make NS, and mlo=mhi=imf_lower_limit
  IF (maxmass.LE.mlim_bh) THEN
     minmass = MIN(MAXVAL((/mlim_ns,maxmass,imf_lower_limit/)), imf_upper_limit)
     maxm    = MIN(MAX(mlim_bh,imf_lower_limit), imf_upper_limit)
     mass = mass + 1.4*funcint(imf,minmass,maxm)/imfnorm
  ENDIF

  !Add WD remnants
  !M_max<8.5 also leave behind 0.077*M+0.48 WD
  !if imf_upper_limit < 8.5, only add mass if maxmass < imf_upper_limit since otherwise no stars have evolved and mlo=mhi=imf_upper_limit
  !if imf_lower_limit > 8.5, add no mass since no stars could make WD, and mlo=mhi=imf_lower_limit
  IF (maxmass.LE.8.5) THEN
     minmass = MIN(MAX(maxmass,imf_lower_limit), imf_upper_limit)
     maxm    = MIN(MAX(mlim_ns,imf_lower_limit), imf_upper_limit)
     mass = mass + 0.48*funcint(imf,minmass,maxm)/imfnorm
     imf_type = imf_type+10
     mass = mass + 0.077*funcint(imf,minmass,maxm)/imfnorm
     imf_type = imf_type-10

  ENDIF

  RETURN

END SUBROUTINE ADD_REMNANTS
