MODULE find_degenerate_groups_mod

USE precision_mod, ONLY: sp, dp

IMPLICIT NONE

PRIVATE
PUBLIC :: find_degenerate_groups, average_group_occupations


CONTAINS

SUBROUTINE find_degenerate_groups( &
        wien2k, nstot, nktot, nb, nbcder, nbk, ene, occup, &
        energy_tolerance, occupation_tolerance, &
        dg_groupk, ngroupsk, nbcderk)

! Calculation type and eigenvalue metadata
LOGICAL, INTENT(IN) :: wien2k
INTEGER, INTENT(IN) :: nstot, nktot, nb

! VASP derivative-band limit read from WAVEDER
! This value is ignored for WIEN2k.
INTEGER, INTENT(IN) :: nbcder

! Number of available eigenvalues at each k-point and spin
INTEGER, INTENT(IN) :: nbk(:,:)

! Band-, k-point-, and spin-dependent eigenvalues [Ha]
REAL(KIND=sp), INTENT(IN) :: ene(:,:,:)

! Band-, k-point-, and spin-dependent occupations
REAL(KIND=sp), INTENT(IN) :: occup(:,:,:)

! Numerical tolerances for degeneracies [Ha] and nonzero occupations
REAL(KIND=sp), INTENT(IN) :: &
    energy_tolerance, occupation_tolerance

! Degenerate-group assignment for each band
! A value of zero marks a band that is absent at a given k-point and spin.
INTEGER, ALLOCATABLE, INTENT(OUT) :: dg_groupk(:,:,:)

! Number of degenerate groups at each k-point and spin
INTEGER, ALLOCATABLE, INTENT(OUT) :: ngroupsk(:,:)

! Derivative-band limit after k-point-dependent degeneracy adjustment
INTEGER, ALLOCATABLE, INTENT(OUT) :: nbcderk(:,:)

! Last occupied band at each k-point and spin
INTEGER :: nbocck(nktot,nstot)

! Common derivative-band limit and largest occupied-band index
INTEGER :: nbcder_common, nbocc_max

! Band, k-point, spin, and group counters
INTEGER :: &
    iband, ikpt, ispin, igroup, &
    candidate, first_band, cut_group

! Adjacent-band energy difference [Ha]
REAL(KIND=sp) :: energy_gap

IF (nstot <= 0 .OR. nktot <= 0 .OR. nb <= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Invalid eigenvalue metadata were supplied'
    WRITE(*,'(3(A,I0))') &
        ' Number of spin channels = ', nstot, &
        ', number of k-points = ', nktot, &
        ', maximum number of bands = ', nb
    ERROR STOP 1
END IF

IF (energy_tolerance <= 0.0_sp) THEN
    WRITE(*,'(/,A)') ' ERROR: Degeneracy tolerance must be positive'
    WRITE(*,'(A,ES14.6E3)') &
        ' Degeneracy tolerance [Ha] = ', energy_tolerance
    ERROR STOP 1
END IF

IF (occupation_tolerance < 0.0_sp) THEN
    WRITE(*,'(/,A)') ' ERROR: Occupation tolerance must not be negative'
    WRITE(*,'(A,ES14.6E3)') &
        ' Occupation tolerance = ', occupation_tolerance
    ERROR STOP 1
END IF

IF (ANY(SHAPE(nbk) /= [nktot,nstot])) THEN
    WRITE(*,'(/,A)') ' ERROR: Inconsistent dimensions of nbk'
    WRITE(*,'(A,2(I0,1X))') ' Actual shape = ', SHAPE(nbk)
    WRITE(*,'(A,2(I0,1X))') ' Expected shape = ', nktot, nstot
    ERROR STOP 1
END IF

IF (ANY(SHAPE(ene) /= [nb,nktot,nstot])) THEN
    WRITE(*,'(/,A)') ' ERROR: Inconsistent dimensions of ene'
    WRITE(*,'(A,3(I0,1X))') ' Actual shape = ', SHAPE(ene)
    WRITE(*,'(A,3(I0,1X))') ' Expected shape = ', nb, nktot, nstot
    ERROR STOP 1
END IF

IF (ANY(SHAPE(occup) /= [nb,nktot,nstot])) THEN
    WRITE(*,'(/,A)') ' ERROR: Inconsistent dimensions of occup'
    WRITE(*,'(A,3(I0,1X))') ' Actual shape = ', SHAPE(occup)
    WRITE(*,'(A,3(I0,1X))') ' Expected shape = ', nb, nktot, nstot
    ERROR STOP 1
END IF

IF (ANY(nbk < 1) .OR. ANY(nbk > nb)) THEN
    WRITE(*,'(/,A)') ' ERROR: Invalid number of bands at a k-point and spin'
    WRITE(*,'(A,I0)') ' Minimum value in nbk = ', MINVAL(nbk)
    WRITE(*,'(A,I0)') ' Maximum value in nbk = ', MAXVAL(nbk)
    WRITE(*,'(A,I0)') ' Allowed maximum = ', nb
    ERROR STOP 1
END IF

ALLOCATE(dg_groupk(nb,nktot,nstot))
ALLOCATE(ngroupsk(nktot,nstot))
ALLOCATE(nbcderk(nktot,nstot))

dg_groupk = 0
ngroupsk = 0
nbocck = 0
nbcderk = 0

! Form chain-connected groups from adjacent ordered eigenvalues and
! determine the last band with a nonzero occupation at each k-point.
DO ispin = 1, nstot
    DO ikpt = 1, nktot
        igroup = 1
        dg_groupk(1,ikpt,ispin) = igroup

        IF (occup(1,ikpt,ispin) > occupation_tolerance) THEN
            nbocck(ikpt,ispin) = 1
        END IF

        DO iband = 2, nbk(ikpt,ispin)
            energy_gap = ene(iband,ikpt,ispin) - &
                ene(iband-1,ikpt,ispin)

            IF (energy_gap < -energy_tolerance) THEN
                WRITE(*,'(/,A)') &
                    ' ERROR: Eigenvalues are not ordered by band index'
                WRITE(*,'(A,I0)') ' Spin channel = ', ispin
                WRITE(*,'(A,I0)') ' K-point = ', ikpt
                WRITE(*,'(A,I0)') ' Lower band index = ', iband-1
                WRITE(*,'(A,ES14.6E3)') &
                    ' Lower-band energy [Ha] = ', &
                    ene(iband-1,ikpt,ispin)
                WRITE(*,'(A,I0)') ' Upper band index = ', iband
                WRITE(*,'(A,ES14.6E3)') &
                    ' Upper-band energy [Ha] = ', &
                    ene(iband,ikpt,ispin)
                ERROR STOP 1
            END IF

            IF (energy_gap > energy_tolerance) THEN
                igroup = igroup + 1
            END IF

            dg_groupk(iband,ikpt,ispin) = igroup

            IF (occup(iband,ikpt,ispin) > occupation_tolerance) THEN
                nbocck(ikpt,ispin) = iband
            END IF
        END DO

        ngroupsk(ikpt,ispin) = igroup

        IF (nbocck(ikpt,ispin) == 0) THEN
            WRITE(*,'(/,A)') ' ERROR: No occupied band was identified'
            WRITE(*,'(A,I0)') ' Spin channel = ', ispin
            WRITE(*,'(A,I0)') ' K-point = ', ikpt
            WRITE(*,'(A,ES14.6E3)') &
                ' Occupation tolerance = ', occupation_tolerance
            ERROR STOP 1
        END IF
    END DO
END DO

! Use one global occupied-band reference for WIEN2k so that the common
! derivative-band limit does not vary because of k-dependent occupations.
nbocc_max = MAXVAL(nbocck)

IF (wien2k) THEN
    nbcder_common = MIN(2 * nbocc_max, nb)
ELSE
    IF (nbcder <= 0 .OR. nbcder > nb) THEN
        WRITE(*,'(/,A)') &
            ' ERROR: Invalid NBANDS_CDER value was read from WAVEDER'
        WRITE(*,'(A,I0)') ' NBANDS_CDER = ', nbcder
        WRITE(*,'(A,I0)') ' Total number of bands = ', nb
        ERROR STOP 1
    END IF

    nbcder_common = nbcder
END IF

IF (nbocc_max > nbcder_common) THEN
    WRITE(*,'(/,A)') &
        ' ERROR: Derivative matrix elements do not include all occupied bands'
    WRITE(*,'(A,I0)') ' Highest occupied-band index = ', nbocc_max
    WRITE(*,'(A,I0)') &
        ' Common derivative-band limit = ', nbcder_common
    ERROR STOP 1
END IF

! Start every k-point and spin from the same common limit. Restrict it only
! by the number of available eigenvalues. If the boundary cuts a degenerate
! group, stop at the end of the preceding group.
DO ispin = 1, nstot
    DO ikpt = 1, nktot
        candidate = MIN(nbcder_common, nbk(ikpt,ispin))
        nbcderk(ikpt,ispin) = candidate

        IF (candidate < nbk(ikpt,ispin)) THEN
            IF (dg_groupk(candidate,ikpt,ispin) == &
                    dg_groupk(candidate+1,ikpt,ispin)) THEN

                cut_group = dg_groupk(candidate,ikpt,ispin)
                first_band = candidate

                DO WHILE (first_band > 1)
                    IF (dg_groupk(first_band-1,ikpt,ispin) /= &
                            cut_group) EXIT
                    first_band = first_band - 1
                END DO

                nbcderk(ikpt,ispin) = first_band - 1
            END IF
        END IF

        IF (nbcderk(ikpt,ispin) < nbocck(ikpt,ispin)) THEN
            WRITE(*,'(/,A)') &
                ' ERROR: Degeneracy adjustment excludes an occupied band'
            WRITE(*,'(A,I0)') ' Spin channel = ', ispin
            WRITE(*,'(A,I0)') ' K-point = ', ikpt
            WRITE(*,'(A,I0)') &
                ' Last occupied band = ', nbocck(ikpt,ispin)
            WRITE(*,'(A,I0)') &
                ' Common derivative-band limit = ', candidate
            WRITE(*,'(A,I0)') &
                ' Adjusted derivative-band limit = ', &
                nbcderk(ikpt,ispin)
            ERROR STOP 1
        END IF
    END DO
END DO

END SUBROUTINE find_degenerate_groups


SUBROUTINE average_group_occupations( &
    nstot, nktot, nbk, ene, dg_groupk, & ! in
    occupation_tolerance, &              ! in
    occup)                               ! in/out

! Distribute the electrons (or holes) of every degenerate group equally over
! all bands of the group. A warning with explicit values is printed for each
! group in which the occupations differ by more than occupation_tolerance.
!
! Why equal occupations are required
! ----------------------------------
! The occupation-weighted total Berry curvature is SUM_n f_n Omega_n. A pair
! of bands n and m contributes (f_n - f_m) omega_nm to this sum, where omega_nm
! is the contribution of band m to the Berry curvature of band n, and
! omega_mn = -omega_nm. For a degenerate group D, degenbc leaves out the pairs
! within D and returns the eigenvalues of the effective matrix M in ascending
! order. Hence:
!
! (1) Leaving out the pairs within D is exact only if all members of D have
!     the same occupation.
! (2) An eigenvalue of M does not belong to a particular DFT band. With unequal
!     occupations, f_n Omega_n would combine the occupation of a DFT band with
!     an unrelated eigenvalue.
!
! With one common occupation f_D the group contributes f_D * Tr(M), which does
! not depend on the choice of the DFT eigenvectors within the group. The total
! quantum metric requires equal occupations for the same reason (see
! calculate_qmetric_kpoint_mod.f90).
!
! How unequal occupations arise
! -----------------------------
! - The DFT code distributes the electrons unevenly over a partially occupied
!   group (observed in case.weight of WIEN2k).
! - Smearing assigns slightly different occupations to bands that differ in
!   energy by less than the degeneracy tolerance (observed in EIGENVAL of VASP).
! - The Fermi energy given on the command line falls within the energy spread
!   of a group, so that the step function cuts the group.
!
! The average conserves the number of electrons at each k-point. Differences
! up to occupation_tolerance are averaged without a warning. Groups with
! identical occupations are not modified. Band-resolved quantities do not
! depend on occupations and are not affected.

! Eigenvalue-array dimensions
INTEGER, INTENT(IN) :: &
    nstot, &         ! total number of spin channels
    nktot            ! total number of k-points

! Band counts and degenerate-group labels
INTEGER, INTENT(IN) :: &
    nbk(:,:), &      ! available bands (k-point, spin)
    dg_groupk(:,:,:) ! degenerate-group label (band, k-point, spin)

! Eigenvalues and the largest difference of occupations accepted silently
REAL(KIND=sp), INTENT(IN) :: &
    ene(:,:,:), &        ! eigenvalues (band, k-point, spin) [Ha]
    occupation_tolerance

! Occupations
REAL(KIND=sp), INTENT(INOUT) :: &
    occup(:,:,:)     ! occupation (band, k-point, spin)

! Loop indices and bounds of the current group
INTEGER :: &
    ispin, &
    ikpt, &
    iband, &
    idg1, &          ! first band in the current degenerate group
    idg2, &          ! last band in the current degenerate group
    nwarnings        ! number of groups reported in a warning

! Occupations of the current group
REAL(KIND=dp) :: &
    group_electrons  ! number of electrons in the group
REAL(KIND=sp) :: &
    group_occupation, & ! common occupation after the average
    difference, &       ! largest difference of occupations in the group
    difference_max      ! largest difference among all reported groups

nwarnings = 0
difference_max = 0.0_sp

DO ispin = 1, nstot
    DO ikpt = 1, nktot

        idg1 = 1
        DO WHILE (idg1 <= nbk(ikpt,ispin))

            idg2 = idg1
            DO WHILE (idg2 < nbk(ikpt,ispin))
                IF (dg_groupk(idg2+1,ikpt,ispin) /= &
                    dg_groupk(idg1,ikpt,ispin)) EXIT
                idg2 = idg2 + 1
            END DO

            difference = MAXVAL(occup(idg1:idg2,ikpt,ispin)) - &
                MINVAL(occup(idg1:idg2,ikpt,ispin))

            IF (difference > 0.0_sp) THEN

                group_electrons = 0.0_dp
                DO iband = idg1, idg2
                    group_electrons = group_electrons + &
                        REAL(occup(iband,ikpt,ispin),KIND=dp)
                END DO
                group_occupation = REAL( &
                    group_electrons / REAL(idg2-idg1+1,KIND=dp), KIND=sp)

                IF (difference > occupation_tolerance) THEN
                    nwarnings = nwarnings + 1
                    difference_max = MAX(difference_max, difference)

                    WRITE(*,'(/,A)') &
                        ' WARNING: Unequal occupations within a degenerate group'
                    WRITE(*,'(4(A,I0))') &
                        ' Spin channel = ', ispin, &
                        ', k-point = ', ikpt, &
                        ', degenerate block = ', dg_groupk(idg1,ikpt,ispin), &
                        ', number of bands = ', idg2 - idg1 + 1
                    WRITE(*,'(A,F10.6)') &
                        ' Number of electrons in the group = ', group_electrons
                    WRITE(*,'(A)') &
                        '    Band      Energy [Ha]    Occup. before     Occup. after'
                    DO iband = idg1, idg2
                        WRITE(*,'(1X,I7,3(1X,F16.8))') &
                            iband, ene(iband,ikpt,ispin), &
                            occup(iband,ikpt,ispin), group_occupation
                    END DO
                END IF

                occup(idg1:idg2,ikpt,ispin) = group_occupation

            END IF

            idg1 = idg2 + 1
        END DO

    END DO
END DO

IF (nwarnings > 0) THEN
    WRITE(*,'(/,A,I0)') &
        ' WARNING: Number of degenerate groups with unequal occupations = ', &
        nwarnings
    WRITE(*,'(A,F10.6)') &
        ' Largest difference of occupations within a group = ', difference_max
    WRITE(*,'(A)') &
        ' The electrons of each group listed above were distributed equally over'
    WRITE(*,'(A)') &
        ' all of its bands. This affects only the totals of the Berry curvature'
    WRITE(*,'(A)') &
        ' and of the quantum metric. Check the Fermi energy or the DFT occupations'
    WRITE(*,'(A,/)') &
        ' if partially occupied degenerate bands are not expected.'
END IF

END SUBROUTINE average_group_occupations

END MODULE find_degenerate_groups_mod
