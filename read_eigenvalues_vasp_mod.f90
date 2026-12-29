MODULE read_eigenvalues_vasp_mod

USE precision_mod, ONLY: sp, dp

IMPLICIT NONE

PRIVATE
PUBLIC :: read_eigenvalues_vasp


CONTAINS

SUBROUTINE read_eigenvalues_vasp( &
        fnameene, &
        nstot, nktot, nb, &
        nbk, ene, occup)

! Name of the VASP EIGENVAL file
CHARACTER(LEN=*), INTENT(IN) :: fnameene

! Metadata obtained from the WAVEDER header
INTEGER, INTENT(IN) :: nstot, nktot, nb

! Number of eigenvalues at each k-point and spin
INTEGER, ALLOCATABLE, INTENT(OUT) :: nbk(:,:)

! Band-, k-point-, and spin-dependent eigenvalues [Ha]
REAL(KIND=sp), ALLOCATABLE, INTENT(OUT) :: ene(:,:,:)

! Band-, k-point-, and spin-dependent occupations. A full band has occupation 2
! when it holds both spins (ISPIN = 1 without spin-orbit coupling) and 1
! otherwise, as for WIEN2k (see apply_spin_factor).
REAL(KIND=sp), ALLOCATABLE, INTENT(OUT) :: occup(:,:,:)

! Text from the current record and the band-index field
CHARACTER(LEN=1024) :: cline
CHARACTER(LEN=256) :: iband_token

! Input unit, metadata, counters, and I/O status
INTEGER :: &
    unitene, &
    nions1, nions2, nions3, nstot_file, &
    nktot_file, nb_file, &
    ikpt, iband, iband_file, i, &
    ierr, ierr_token

! Electron count and k-point metadata
REAL(KIND=sp) :: &
    nelect, &
    kvec(3), kweight

! I/O error message
CHARACTER(LEN=256) :: iomsg

IF (nstot < 1 .OR. nstot > 2 .OR. nktot <= 0 .OR. nb <= 0) THEN
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Invalid VASP metadata were supplied') ! in
END IF

CALL open_energy_file( &
    fnameene, & ! in
    unitene)    ! out

! The first EIGENVAL record contains ISPIN
READ(unitene,'(A)',IOSTAT=ierr,IOMSG=iomsg) cline
IF (ierr /= 0) THEN
    CLOSE(unitene)
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to read the first EIGENVAL record: '//TRIM(iomsg)) ! in
END IF

READ(cline,*,IOSTAT=ierr) nions1, nions2, nions3, nstot_file
IF (ierr /= 0) THEN
    CLOSE(unitene)
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to interpret the first EIGENVAL record') ! in
END IF

IF (nstot_file /= nstot) THEN
    CLOSE(unitene)
    WRITE(*,'(/,A)') ' ERROR: Inconsistent WAVEDER and EIGENVAL metadata'
    WRITE(*,'(A,I0,A,I0)') &
        ' Number of spin channels: WAVEDER = ', nstot, &
        ', EIGENVAL = ', nstot_file
    ERROR STOP 1
END IF

! Skip EIGENVAL records two through five
DO i = 2, 5
    READ(unitene,'(A)',IOSTAT=ierr,IOMSG=iomsg) cline
    IF (ierr /= 0) THEN
        CLOSE(unitene)
        CALL eigenvalue_file_error( &
            fnameene, & ! in
            'Unable to read the EIGENVAL header: '//TRIM(iomsg)) ! in
    END IF
END DO

! The sixth EIGENVAL record contains NELECT, NKPTS, and NBANDS
READ(unitene,'(A)',IOSTAT=ierr,IOMSG=iomsg) cline
IF (ierr /= 0) THEN
    CLOSE(unitene)
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to read the EIGENVAL metadata: '//TRIM(iomsg)) ! in
END IF

READ(cline,*,IOSTAT=ierr) nelect, nktot_file, nb_file
IF (ierr /= 0) THEN
    CLOSE(unitene)
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to interpret the sixth EIGENVAL record') ! in
END IF

IF (nktot_file /= nktot .OR. nb_file /= nb) THEN
    CLOSE(unitene)
    WRITE(*,'(/,A)') ' ERROR: Inconsistent WAVEDER and EIGENVAL metadata'
    WRITE(*,'(A,I0,A,I0)') &
        ' Number of k-points: WAVEDER = ', nktot, &
        ', EIGENVAL = ', nktot_file
    WRITE(*,'(A,I0,A,I0)') &
        ' Number of bands: WAVEDER = ', nb, &
        ', EIGENVAL = ', nb_file
    ERROR STOP 1
END IF

ALLOCATE(nbk(nktot,nstot))
ALLOCATE(ene(nb,nktot,nstot))
ALLOCATE(occup(nb,nktot,nstot))

nbk = nb
ene = 0.0_sp
occup = 0.0_sp

DO ikpt = 1, nktot
    CALL read_next_nonempty_line( &
        unitene, fnameene, & ! in
        cline)               ! out

    READ(cline,*,IOSTAT=ierr) kvec, kweight
    IF (ierr /= 0) THEN
        CLOSE(unitene)
        CALL eigenvalue_file_error( &
            fnameene, & ! in
            'Unable to interpret a VASP k-point record') ! in
    END IF

    DO iband = 1, nb
        READ(unitene,'(A)',IOSTAT=ierr,IOMSG=iomsg) cline
        IF (ierr /= 0) THEN
            CLOSE(unitene)
            CALL eigenvalue_file_error( &
                fnameene, & ! in
                'Unable to read a VASP eigenvalue record: '//TRIM(iomsg)) ! in
        END IF

        IF (nstot == 1) THEN
            READ(cline,*,IOSTAT=ierr) &
                iband_token, ene(iband,ikpt,1), occup(iband,ikpt,1)
        ELSE
            READ(cline,*,IOSTAT=ierr) &
                iband_token, ene(iband,ikpt,1), ene(iband,ikpt,2), &
                occup(iband,ikpt,1), occup(iband,ikpt,2)
        END IF

        IF (ierr /= 0) THEN
            CLOSE(unitene)
            WRITE(*,'(/,A)') &
                ' ERROR: Unable to interpret a VASP eigenvalue record'
            WRITE(*,'(A)') ' '//TRIM(cline)
            ERROR STOP 1
        END IF

        ! A numeric band index must agree with the record position.
        ! A field containing only asterisks is accepted for large band indices.
        READ(iband_token,*,IOSTAT=ierr_token) iband_file

        IF (ierr_token == 0) THEN
            IF (iband_file /= iband) THEN
                CLOSE(unitene)
                WRITE(*,'(/,A)') ' ERROR: Inconsistent VASP band index'
                WRITE(*,'(A,I0,A,A)') &
                    ' Expected band ', iband, ', found ', TRIM(iband_token)
                ERROR STOP 1
            END IF
        ELSE IF (LEN_TRIM(iband_token) == 0 .OR. &
                    VERIFY(TRIM(iband_token),'*') /= 0) THEN
            CLOSE(unitene)
            WRITE(*,'(/,A)') ' ERROR: Invalid VASP band-index field'
            WRITE(*,'(A)') ' '//TRIM(cline)
            ERROR STOP 1
        END IF
    END DO
END DO

! Let the occupation of a full band include both spins where this applies
CALL apply_spin_factor( &
    nstot, nktot, nb, nelect, & ! in
    occup)                      ! in/out

! Convert VASP eigenvalues from eV to Hartree
ene = ene / 27.21139_sp

CLOSE(unitene,IOSTAT=ierr,IOMSG=iomsg)

IF (ierr /= 0) THEN
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to close the energy file: '//TRIM(iomsg)) ! in
END IF

WRITE(*,'(A)') ' VASP eigenvalues and occupations were read successfully.'
WRITE(*,'(A,I0)') ' Number of spin channels = ', nstot
WRITE(*,'(A,I0)') ' Number of k-points = ', nktot
WRITE(*,'(A,I0)') ' Number of bands = ', nb

END SUBROUTINE read_eigenvalues_vasp


SUBROUTINE apply_spin_factor( &
        nstot, nktot, nb, nelect, &
        occup)

! Multiply the occupations by the number of electrons that one band can hold.
!
! VASP writes occupations between 0 and 1 to EIGENVAL, also when a band holds
! two electrons (ISPIN = 1 without spin-orbit coupling, where OUTCAR gives 2).
! EIGENVAL does not state whether spin-orbit coupling is included, but it
! contains the number of electrons NELECT. The spin factor s follows from
!
!   NELECT = s SUM_n f_n(k),
!
! which holds at every k-point of an insulator, and approximately in a metal,
! where the number of occupied bands varies with k. Since s can only be 1 or 2,
! an approximate relation is sufficient. The sum on the right is averaged over
! all k-points, and the value of s for which s times the average is closer to
! NELECT is used.
!
! The k-point weights are not used on purpose. They have no meaning in
! non-self-consistent calculations along a path, and they are zero for k-points
! that are added to a self-consistent calculation for plotting bands.
!
! With ISPIN = 2, each spin channel has its own bands, and s = 1.

! Number of spin channels, k-points, and bands
INTEGER, INTENT(IN) :: nstot, nktot, nb

! Number of electrons in the unit cell read from EIGENVAL
REAL(KIND=sp), INTENT(IN) :: nelect

! Occupations (band, k-point, spin)
REAL(KIND=sp), INTENT(INOUT) :: occup(:,:,:)

! Sum of occupations at each k-point and its average
REAL(KIND=dp) :: &
    occup_sum(nktot), &
    occup_average

! Counters, spin factor, and number of k-points that suggest the other factor
INTEGER :: &
    ikpt, iband, &
    spin_factor, &
    ndisagree

IF (nstot /= 1) RETURN

occup_sum = 0.0_dp
DO ikpt = 1, nktot
    DO iband = 1, nb
        occup_sum(ikpt) = occup_sum(ikpt) + &
            REAL(occup(iband,ikpt,1), KIND=dp)
    END DO
END DO
occup_average = SUM(occup_sum) / REAL(nktot, KIND=dp)

spin_factor = closest_spin_factor(occup_average)

ndisagree = 0
DO ikpt = 1, nktot
    IF (closest_spin_factor(occup_sum(ikpt)) /= spin_factor) &
        ndisagree = ndisagree + 1
END DO

WRITE(*,'(A,F0.1)') ' Number of electrons in EIGENVAL = ', nelect
WRITE(*,'(3(A,F0.3))') &
    ' Sum of occupations over bands = ', MINVAL(occup_sum), ' to ', &
    MAXVAL(occup_sum), ', average over k-points = ', occup_average
IF (spin_factor == 2) THEN
    WRITE(*,'(A)') &
        ' Spin factor = 2, a band holds two electrons (no spin-orbit coupling).'
    WRITE(*,'(A)') &
        ' The occupations read from EIGENVAL are multiplied by 2.'
ELSE
    WRITE(*,'(A)') &
        ' Spin factor = 1, a band holds one electron.'
END IF

IF (ndisagree > 0) THEN
    WRITE(*,'(/,A)') &
        ' WARNING: The spin factor could not be determined with certainty'
    WRITE(*,'(A,I0,A,I0,A,I0)') &
        ' Number of k-points that suggest a factor of ', 3-spin_factor, &
        ' = ', ndisagree, ' of ', nktot
    WRITE(*,'(A)') &
        ' This can happen in metals with only a few electrons. The factor above'
    WRITE(*,'(A)') &
        ' follows from the average over k-points. It affects only totals over'
    WRITE(*,'(A,/)') &
        ' the occupied bands. Compare it with the occupations in OUTCAR.'
END IF

occup = REAL(spin_factor, KIND=sp) * occup

CONTAINS

    PURE INTEGER FUNCTION closest_spin_factor(occupied)

    ! Sum of occupations over bands
    REAL(KIND=dp), INTENT(IN) :: occupied

    IF (ABS(REAL(nelect,KIND=dp) - 2.0_dp*occupied) < &
        ABS(REAL(nelect,KIND=dp) - occupied)) THEN
        closest_spin_factor = 2
    ELSE
        closest_spin_factor = 1
    END IF

    END FUNCTION closest_spin_factor

END SUBROUTINE apply_spin_factor


SUBROUTINE read_next_nonempty_line( &
        unitene, fnameene, &
        cline)

! Input unit and file name
INTEGER, INTENT(IN) :: unitene
CHARACTER(LEN=*), INTENT(IN) :: fnameene

! First nonempty record
CHARACTER(LEN=*), INTENT(OUT) :: cline

! I/O status and message
INTEGER :: ierr
CHARACTER(LEN=256) :: iomsg

DO
    READ(unitene,'(A)',IOSTAT=ierr,IOMSG=iomsg) cline

    IF (ierr /= 0) THEN
        CALL eigenvalue_file_error( &
            fnameene, & ! in
            'Unable to read the next record: '//TRIM(iomsg)) ! in
    END IF

    IF (LEN_TRIM(cline) > 0) EXIT
END DO

END SUBROUTINE read_next_nonempty_line


SUBROUTINE open_energy_file( &
        fnameene, &
        unitene)

! Name of the energy file
CHARACTER(LEN=*), INTENT(IN) :: fnameene

! Input unit
INTEGER, INTENT(OUT) :: unitene

! I/O status and message
INTEGER :: ierr
CHARACTER(LEN=256) :: iomsg

OPEN(NEWUNIT=unitene,FILE=TRIM(fnameene),FORM='FORMATTED', &
    STATUS='OLD',ACTION='READ',IOSTAT=ierr,IOMSG=iomsg)

IF (ierr /= 0) THEN
    CALL eigenvalue_file_error( &
        fnameene, & ! in
        'Unable to open the energy file: '//TRIM(iomsg)) ! in
END IF

END SUBROUTINE open_energy_file


SUBROUTINE eigenvalue_file_error( &
        fnameene, message)

! Name of the energy file and description of the error
CHARACTER(LEN=*), INTENT(IN) :: fnameene, message

WRITE(*,'(/,A)') ' ERROR: '//TRIM(message)
WRITE(*,'(A)') ' Energy file: '//TRIM(fnameene)
ERROR STOP 1

END SUBROUTINE eigenvalue_file_error

END MODULE read_eigenvalues_vasp_mod