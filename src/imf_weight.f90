SUBROUTINE IMF_WEIGHT(mini,wght,nmass,mass_low)

  !weight each star by the initial mass function (IMF)
  !such that the total initial population consists of
  !one solar mass of stars between imf_lower_limit and imf_upper_limit.

  !This weighting scheme assumes that the luminosity, mass, etc.
  !does not vary within the mass bin.  The point is that we
  !want each element to represent the whole bin, from
  !mass+/-0.5dm, rather than just the values at point i.
  !Then every intergral over mass is just a sum.

  !The bins only cover the masses spanned by the isochrone, so the
  !first bin starts at the lowest isochrone mass, not at
  !imf_lower_limit.  Stars between imf_lower_limit and the lowest
  !isochrone mass (e.g. low-mass pre-main sequence stars missing
  !from young isochrones, or all stars below 1 Msun for the Geneva
  !models) get no weight and so contribute no light.  They are assumed
  !to be alive and to have lost no mass: their mass per Msun formed is
  !returned in the optional argument mass_low, to be added to the
  !mass of the SSP.  Stars above the most massive isochrone point are
  !dead, and their remnants are added by ADD_REMNANTS.  The bins are
  !also clipped to [imf_lower_limit, imf_upper_limit], so that
  !mass_low and the bins together cover the IMF range up to the most
  !massive isochrone point exactly.

  USE sps_vars
  USE sps_utils, ONLY : imf, funcint
  IMPLICIT NONE

  REAL(SP), INTENT(inout), DIMENSION(nm) :: wght
  REAL(SP), INTENT(in), DIMENSION(nm)    :: mini
  INTEGER, INTENT(in) :: nmass
  REAL(SP), INTENT(out), OPTIONAL :: mass_low
  INTEGER  :: i
  REAL(SP) :: m1,m2,mlo,imfnorm

  !--------------------------------------------------------!
  !--------------------------------------------------------!

  wght = 0.0

  DO i=1,nmass

     IF (mini(i).LT.imf_lower_limit.OR.&
          mini(i).GT.imf_upper_limit) CYCLE

     IF (i.EQ.1) THEN
        !the lowest isochrone mass; stars below it are not
        !represented by the isochrone (see mass_low)
        m1 = mini(i)
     ELSE IF (mini(i-1).LT.imf_lower_limit) THEN
        !the isochrone extends below imf_lower_limit, so the
        !first bin used starts at the limit
        m1 = imf_lower_limit
     ELSE
        m1 = mini(i) - 0.5*(mini(i)-mini(i-1))
     ENDIF
     IF (i.EQ.nmass) THEN
        !the highest isochrone mass; stars above it are dead
        !(see ADD_REMNANTS)
        m2 = mini(i)
     ELSE IF (mini(i+1).GT.imf_upper_limit) THEN
        !the isochrone extends above imf_upper_limit, so the
        !last bin used ends at the limit
        m2 = imf_upper_limit
     ELSE
        m2 = mini(i) + 0.5*(mini(i+1)-mini(i))
     ENDIF

     IF (m2.LT.m1) THEN
        WRITE(*,*) 'IMF_WEIGHT WARNING: non-monotonic mass!',m1,m2,m2-m1
        CYCLE
     ENDIF

     IF (m2.EQ.m1) CYCLE

     wght(i) = funcint(imf,m1,m2)

  ENDDO

  !normalize the weights as an integral from lower to upper limits
  imf_type = imf_type + 10
  imfnorm  = funcint(imf,imf_lower_limit,imf_upper_limit)
  wght     = wght / imfnorm

  !mass in stars between imf_lower_limit and the lowest isochrone
  !mass.  mlo is clipped to the IMF limits: it is imf_lower_limit if
  !the isochrone extends below the limit (no stars are missing), and
  !imf_upper_limit if the whole isochrone is above the IMF range
  !(all stars are missing)
  IF (PRESENT(mass_low)) THEN
     mlo = MIN(MAX(mini(1),imf_lower_limit),imf_upper_limit)
     IF (mlo.GT.imf_lower_limit) THEN
        mass_low = funcint(imf,imf_lower_limit,mlo) / imfnorm
     ELSE
        mass_low = 0.0
     ENDIF
  ENDIF
  imf_type = imf_type - 10

  RETURN

END SUBROUTINE IMF_WEIGHT

