MODULE calculate_qmetric_kpoint_mod

USE precision_mod, ONLY: sp, dp

IMPLICIT NONE
PRIVATE

PUBLIC :: calculate_qmetric_kpoint

CONTAINS

SUBROUTINE calculate_qmetric_kpoint( &
    nbki, nbcderki, dg_group, & ! in
    vij, dEij, &                ! in
    occup, full_occupation, &   ! in
    qmetric, qmetric_total)     ! out

! Calculate the six components of the quantum metric for every target band and
! for the occupied bands as a whole at one k-point and one spin channel.
!
! Array and energy-difference conventions
! ---------------------------------------
! vij(alpha,i,j) = <i|v_alpha|j> in atomic units
! dEij(i,j)      = E_j - E_i in Hartree
!
! The operator array uses rectangular storage:
!     (Cartesian component, target band, all bands)
! where the target-band index runs only through nbcderki and the transition
! band index runs through nbki. The reverse matrix elements are reconstructed
! using the Hermiticity of the velocity operator:
!     <l|v_beta|n> = CONJG(<n|v_beta|l>).
!
! Component convention (Voigt indices 1 to 6)
! -------------------------------------------
! qmetric(:,1) = g_xx      qmetric(:,4) = g_yz
! qmetric(:,2) = g_yy      qmetric(:,5) = g_zx
! qmetric(:,3) = g_zz      qmetric(:,6) = g_xy
!
! Relation to the Berry curvature
! -------------------------------
! Both quantities follow from the quantum geometric tensor of band n,
!
!   T_n(alpha,beta) = hbar^2 SUM_{n' /= n}
!       v_alpha(n,n') v_beta(n',n) / (E_n - E_n')^2,
!
! where T_n(beta,alpha) = CONJG(T_n(alpha,beta)):
!
!   g_n(alpha,beta)     = [T_n(alpha,beta) + T_n(beta,alpha)]/2 =    Re T_n,
!   Omega_n(alpha,beta) = i [T_n(alpha,beta) - T_n(beta,alpha)] = -2 Im T_n.
!
! The metric averages the two terms, therefore it has no factor of 2.
!
! Exact non-degenerate expression used
! ------------------------------------
! In SI form,
!
!   g_n(alpha,beta)
!       = hbar^2 Re SUM_{n' /= n}
!           v_alpha(n,n') v_beta(n',n) / (E_n - E_n')^2,
!
! with wave vectors that include the factor 2*pi. In atomic units (hbar = 1)
! the result is in bohr^2. Since dEij(n,l) = E_l - E_n, the squared denominator
! is exactly dEij(n,l)^2.
!
! Exact degenerate expression used
! --------------------------------
! For a contiguous degenerate block D of N_D bands, every band of the block is
! assigned the block average
!
!   g_D(alpha,beta)
!       = (hbar^2/N_D) Re SUM_{n in D} SUM_{n' not in D}
!           v_alpha(n,n') v_beta(n',n) / (E_n - E_n')^2.
!
! The sum over n in D is the trace of the non-Abelian quantum metric of the
! block. It does not depend on the choice of the DFT eigenvectors within the
! block [Phys. Rev. B 106, 165133 (2022), Eqs. 8 and 16]. The individual terms
! of the sum over n do depend on this choice and are not returned.
!
! This differs from the Berry curvature, where the eigenvalues of the
! effective matrix are reported. The matrices of different components do not
! commute in general, so their eigenvalues belong to different states. Six
! eigenvalues in one record could then violate g_xx g_yy >= g_xy^2, which holds
! for every state. The block average satisfies this condition. For a Kramers
! pair (a twofold block due to time reversal combined with inversion, or due to
! time reversal at a time-reversal-invariant k-point) the effective matrices are
! proportional to the unit matrix, so nothing is lost by taking the average.
!
! Total over the occupied bands
! -----------------------------
! Unlike the Berry curvature, the quantum metric is not additive over bands.
! The coupling between two bands enters the metric of both bands with the same
! sign, whereas it cancels in the sum of the Berry curvatures. The metric of the
! occupied bands is therefore not SUM_n f_n g_n. It contains only couplings
! between occupied and empty states and is calculated directly as
!
!   g(alpha,beta)
!       = F hbar^2 Re SUM_{n,n'} f_n (1 - f_n')
!           v_alpha(n,n') v_beta(n',n) / (E_n - E_n')^2,
!
! where F is the occupation of a full band (full_occupation) and f_n = occup/F
! is limited to the range from 0 to 1. Pairs of bands within one degenerate block
! are left out. All bands of a block must have the same occupation
! (average_group_occupations in find_degenerate_groups_mod.f90), otherwise the
! result would depend on the choice of the DFT eigenvectors within the block.
!
! For fully occupied and empty bands, the sum runs over occupied n and empty n'
! only and gives the metric of the occupied manifold [SciPost Phys. 20, 093
! (2026), Eq. 3c with p = 0]. The weight f_n (1 - f_n') is that of the interband
! part in Phys. Rev. B 114, 365111 (2026), Eq. 20, derived at zero temperature.
! Its use for fractional occupations is a choice made here. In metals, the
! metric of the ground state also has an intraband part, which diverges at the
! Fermi surface and is not included.
!
! Precision and summation
! -----------------------
! The input velocity matrices and energy differences are sp, matching the
! matrix-element readers. They are promoted to dp before any product is formed,
! so that the diagonal components are sums of non-negative terms. All sums are
! accumulated in dp using Kahan compensated summation.

! Current k-point dimensions and degenerate-group assignment
INTEGER, INTENT(IN) :: &
    nbki, &      ! number of bands at the current k-point and spin
    nbcderki     ! number of target bands at the current k-point and spin
INTEGER, INTENT(IN) :: &
    dg_group(:)  ! contiguous degenerate-group label for each band

! Rectangular velocity matrix and energy differences
COMPLEX(KIND=sp), INTENT(IN) :: &
    vij(:,:,:)     ! velocity matrix elements [a.u.]
REAL(KIND=sp), INTENT(IN) :: &
    dEij(:,:)      ! E_j-E_i for target band i and transition band j [Ha]

! Occupations
REAL(KIND=sp), INTENT(IN) :: &
    occup(:), &    ! occupation of every band, equal within a degenerate group
    full_occupation ! occupation of a fully occupied band (1 or 2)

! Quantum-metric components
REAL(KIND=dp), ALLOCATABLE, INTENT(OUT) :: &
    qmetric(:,:)   ! (target band, xx/yy/zz/yz/zx/xy) [bohr^2]
REAL(KIND=dp), INTENT(OUT) :: &
    qmetric_total(6) ! occupied bands, xx/yy/zz/yz/zx/xy [bohr^2]

! Occupations relative to a full band, limited to the range from 0 to 1
REAL(KIND=dp) :: &
    f(nbki)

! Compensation of the Kahan summation
REAL(KIND=dp), ALLOCATABLE :: &
    correction(:,:) ! (target band, component) [bohr^2]
REAL(KIND=dp) :: &
    correction_total(6)

! Intermediates of one band pair
COMPLEX(KIND=dp) :: &
    v(3)         ! <n|v|l> for the three Cartesian directions [a.u.]
REAL(KIND=dp) :: &
    dE, &        ! E_l-E_n [Ha]
    weight, &    ! f_n (1 - f_l)
    term, &      ! contribution to one component [bohr^2]
    corrected, & ! contribution after applying the compensation
    updated      ! updated running sum

! Loop indices and current-group bounds
INTEGER :: &
    icomp, & ! component: 1=xx, 2=yy, 3=zz, 4=yz, 5=zx, 6=xy
    n, &     ! target band
    l, &     ! transition band
    idg1, &  ! first band in the current degenerate group
    idg2, &  ! last band in the current degenerate group
    ierr     ! allocation status

! Allocation diagnostic
CHARACTER(LEN=512) :: &
    iomsg

! Cartesian pairs corresponding to {g_xx, g_yy, g_zz, g_yz, g_zx, g_xy}
INTEGER, PARAMETER :: &
    alpha_component(6) = [1, 2, 3, 2, 3, 1], &
    beta_component(6)  = [1, 2, 3, 3, 1, 2]

CALL validate_qmetric_inputs( &
    nbki, nbcderki, dg_group, &   ! in
    vij, dEij, &                  ! in
    occup, full_occupation)       ! in

f = MIN(MAX( &
    REAL(occup, KIND=dp) / REAL(full_occupation, KIND=dp), &
    0.0_dp), 1.0_dp)

ALLOCATE( &
    qmetric(nbcderki,6), &
    correction(nbcderki,6), &
    STAT=ierr, ERRMSG=iomsg)
IF (ierr /= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Unable to allocate quantum-metric arrays'
    WRITE(*,'(A)') ' '//TRIM(iomsg)
    ERROR STOP 1
END IF
qmetric = 0.0_dp
correction = 0.0_dp
qmetric_total = 0.0_dp
correction_total = 0.0_dp

! Sum over transition bands l outside the degenerate group of target band n.
! The transition band is the outer loop, following the storage order of vij.
! Target bands include all occupied bands (find_degenerate_groups), so the total
! is complete.
DO l = 1, nbki
    DO n = 1, nbcderki
        IF (dg_group(l) == dg_group(n)) CYCLE

        dE = REAL(dEij(n,l), KIND=dp)
        IF (.NOT. ABS(dE) > 0.0_dp) THEN
            WRITE(*,'(/,A)') &
                ' ERROR: Zero energy difference between bands of different groups'
            WRITE(*,'(A,I0,A,I0)') ' Bands = ', n, ' and ', l
            WRITE(*,'(A,ES14.6E3)') ' Energy difference [Ha] = ', dE
            ERROR STOP 1
        END IF
        v = CMPLX(vij(:,n,l), KIND=dp)
        weight = f(n) * (1.0_dp - f(l))

        DO icomp = 1, 6
            ! Re[<n|v_alpha|l> <l|v_beta|n>] / (E_n-E_l)^2
            term = REAL( &
                v(alpha_component(icomp)) * &
                CONJG(v(beta_component(icomp))), KIND=dp) / (dE*dE)

            corrected = term - correction(n,icomp)
            updated = qmetric(n,icomp) + corrected
            correction(n,icomp) = (updated - qmetric(n,icomp)) - corrected
            qmetric(n,icomp) = updated

            IF (weight > 0.0_dp) THEN
                corrected = weight*term - correction_total(icomp)
                updated = qmetric_total(icomp) + corrected
                correction_total(icomp) = &
                    (updated - qmetric_total(icomp)) - corrected
                qmetric_total(icomp) = updated
            END IF
        END DO
    END DO
END DO

qmetric_total = REAL(full_occupation, KIND=dp) * qmetric_total

IF (.NOT. ALL(ABS(qmetric) <= HUGE(1.0_dp)) .OR. &
    .NOT. ALL(ABS(qmetric_total) <= HUGE(1.0_dp))) THEN
    WRITE(*,'(/,A)') ' ERROR: The quantum metric is not finite'
    ERROR STOP 1
END IF

! Replace the values of each degenerate group by the group average. Groups are
! contiguous, and nbcderki is required to lie at a group boundary, so every
! group encountered here is complete.
idg1 = 1
DO WHILE (idg1 <= nbcderki)

    idg2 = idg1
    DO WHILE (idg2 < nbcderki)
        IF (dg_group(idg2+1) /= dg_group(idg1)) EXIT
        idg2 = idg2 + 1
    END DO

    IF (idg2 > idg1) THEN
        DO icomp = 1, 6
            qmetric(idg1:idg2,icomp) = &
                SUM(qmetric(idg1:idg2,icomp)) / REAL(idg2-idg1+1, KIND=dp)
        END DO
    END IF

    idg1 = idg2 + 1
END DO

DEALLOCATE(correction)

END SUBROUTINE calculate_qmetric_kpoint


SUBROUTINE validate_qmetric_inputs( &
    nbki, nbcderki, dg_group, & ! in
    vij, dEij, &                ! in
    occup, full_occupation)     ! in

! Validate only the interface invariants required by this module.

! Current k-point dimensions and group labels
INTEGER, INTENT(IN) :: &
    nbki, &
    nbcderki
INTEGER, INTENT(IN) :: &
    dg_group(:)

! Rectangular velocity matrix and energy differences
COMPLEX(KIND=sp), INTENT(IN) :: &
    vij(:,:,:)
REAL(KIND=sp), INTENT(IN) :: &
    dEij(:,:)

! Occupations and occupation of a full band
REAL(KIND=sp), INTENT(IN) :: &
    occup(:), &
    full_occupation

! Validation loop index
INTEGER :: &
    iband

IF (nbki < 1) THEN
    WRITE(*,'(/,A)') ' ERROR: nbki must be positive'
    ERROR STOP 1
END IF

IF (nbcderki < 1 .OR. nbcderki > nbki) THEN
    WRITE(*,'(/,A)') ' ERROR: Invalid current derivative-band limit'
    WRITE(*,'(A,I0)') ' nbcderki = ', nbcderki
    WRITE(*,'(A,I0)') ' nbki = ', nbki
    ERROR STOP 1
END IF

IF (SIZE(dg_group) /= nbki) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected dg_group size'
    WRITE(*,'(A,I0)') ' Actual size = ', SIZE(dg_group)
    WRITE(*,'(A,I0)') ' Expected size = ', nbki
    ERROR STOP 1
END IF

IF (ANY(SHAPE(vij) /= [3,nbcderki,nbki])) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected shape of vij'
    WRITE(*,'(A,3(I0,1X))') ' Actual shape = ', SHAPE(vij)
    WRITE(*,'(A,3(I0,1X))') &
        ' Expected shape = ', 3, nbcderki, nbki
    ERROR STOP 1
END IF

IF (ANY(SHAPE(dEij) /= [nbcderki,nbki])) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected shape of dEij'
    WRITE(*,'(A,2(I0,1X))') ' Actual shape = ', SHAPE(dEij)
    WRITE(*,'(A,2(I0,1X))') &
        ' Expected shape = ', nbcderki, nbki
    ERROR STOP 1
END IF

IF (SIZE(occup) /= nbki) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected occupation array size'
    WRITE(*,'(A,I0)') ' Actual size = ', SIZE(occup)
    WRITE(*,'(A,I0)') ' Expected size = ', nbki
    ERROR STOP 1
END IF

IF (.NOT. full_occupation > 0.0_sp) THEN
    WRITE(*,'(/,A)') ' ERROR: The occupation of a full band must be positive'
    WRITE(*,'(A,ES14.6E3)') ' Full occupation = ', full_occupation
    ERROR STOP 1
END IF

IF (ANY(dg_group < 1)) THEN
    WRITE(*,'(/,A)') ' ERROR: Degenerate-group labels must be positive'
    ERROR STOP 1
END IF

DO iband = 2, nbki
    IF (dg_group(iband) < dg_group(iband-1) .OR. &
            dg_group(iband) > dg_group(iband-1)+1) THEN
        WRITE(*,'(/,A)') &
            ' ERROR: Degenerate-group labels are not contiguous'
        WRITE(*,'(A,I0)') ' Band index = ', iband
        WRITE(*,'(A,I0)') &
            ' Previous group = ', dg_group(iband-1)
        WRITE(*,'(A,I0)') ' Current group = ', dg_group(iband)
        ERROR STOP 1
    END IF
    IF (dg_group(iband) == dg_group(iband-1) .AND. &
            ABS(occup(iband) - occup(iband-1)) > 0.0_sp) THEN
        WRITE(*,'(/,A)') &
            ' ERROR: Unequal occupations within a degenerate group'
        WRITE(*,'(A,I0,A,I0)') ' Bands = ', iband-1, ' and ', iband
        WRITE(*,'(A,2F12.8)') ' Occupations = ', occup(iband-1), occup(iband)
        ERROR STOP 1
    END IF
END DO

IF (nbcderki < nbki) THEN
    IF (dg_group(nbcderki) == dg_group(nbcderki+1)) THEN
        WRITE(*,'(/,A)') &
            ' ERROR: nbcderki splits a degenerate group'
        WRITE(*,'(A,I0)') ' nbcderki = ', nbcderki
        WRITE(*,'(A,I0)') &
            ' Split group = ', dg_group(nbcderki)
        ERROR STOP 1
    END IF
END IF

END SUBROUTINE validate_qmetric_inputs

END MODULE calculate_qmetric_kpoint_mod
