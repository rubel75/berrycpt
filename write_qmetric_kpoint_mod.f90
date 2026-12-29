MODULE write_qmetric_kpoint_mod

USE precision_mod, ONLY: dp

IMPLICIT NONE

PRIVATE
PUBLIC :: write_qmetric_kpoint

CONTAINS

SUBROUTINE write_qmetric_kpoint( &
    unit, ikpt, nbki, nbcderki, &      ! in
    dg_group, qmetric, qmetric_total)  ! in

! Write the band-resolved quantum metric and the metric of the occupied bands
! for one k-point.
!
! Output structure
! ----------------
! The k-point record is
!
!   # KP: <ikpt> NBANDS_OUT: <nbcderki> NBANDS_TRANS: <nbki>
!
! Each band record is
!
!   <band> <degenerate_block> <g_xx> <g_yy> <g_zz> <g_yz> <g_zx> <g_xy>
!
! The final record for the k-point is
!
!   0 0 <total_xx> <total_yy> <total_zz> <total_yz> <total_zx> <total_xy>
!
! where the two zero indices identify the metric of the occupied bands rather
! than a physical band or degenerate block. The layout is that of the
! Berry-curvature files (write_bcurv_kpoint_mod.f90) with six components
! instead of three. The widths of the band and degenerate-block integer fields
! are determined for every k-point from the largest value in each column.
!
! Degenerate-block labels are local to the current k-point and spin channel.
! Bands carrying the same label have the same record, which is the average over
! the block. In the Berry-curvature files, these bands have the eigenvalues of
! the effective matrix instead (see calculate_qmetric_kpoint_mod.f90).
!
! Metric of the occupied bands
! ----------------------------
! Unlike the total Berry curvature, it is not the occupation-weighted sum of the
! band records, because couplings between two occupied bands do not cancel in
! such a sum. It can therefore not be formed here, and it is supplied by
! calculate_qmetric_kpoint.
!
! Component convention (Voigt indices 1 to 6)
! -------------------------------------------
! qmetric(:,1) = g_xx      qmetric(:,4) = g_yz
! qmetric(:,2) = g_yy      qmetric(:,5) = g_zx
! qmetric(:,3) = g_zz      qmetric(:,6) = g_xy

! Connected formatted output unit and current k-point metadata
INTEGER, INTENT(IN) :: &
    unit, &      ! connected output-file unit
    ikpt, &      ! current k-point index
    nbki, &      ! number of transition-space bands at this k-point
    nbcderki     ! number of target bands written to the output

! Degenerate-group labels
INTEGER, INTENT(IN) :: &
    dg_group(:)  ! degenerate-block label for every transition-space band

! Quantum-metric components
REAL(KIND=dp), INTENT(IN) :: &
    qmetric(:,:), &   ! (target band, xx/yy/zz/yz/zx/xy) [bohr^2]
    qmetric_total(:)  ! occupied bands, xx/yy/zz/yz/zx/xy [bohr^2]

! Loop indices
INTEGER :: &
    iband, & ! target-band index
    icomp    ! component index

! Dynamically determined integer-field widths
INTEGER :: &
    band_width, & ! number of digits required for the largest band index
    block_width   ! number of digits required for the largest block index

! Dynamically constructed output format
CHARACTER(LEN=128) :: &
    output_format
CHARACTER(LEN=32) :: &
    integer_text

! Input/output status information
INTEGER :: &
    ierr
CHARACTER(LEN=512) :: &
    iomsg

CALL validate_qmetric_output_inputs( &
    unit, ikpt, nbki, nbcderki, &      ! in
    dg_group, qmetric, qmetric_total)  ! in

! Fixed width of each integer column at the current k-point
WRITE(integer_text,'(I0)') nbcderki
band_width = LEN_TRIM(integer_text)

WRITE(integer_text,'(I0)') MAXVAL(dg_group(1:nbcderki))
block_width = LEN_TRIM(integer_text)

WRITE( &
    output_format, &
    '("(I",I0,",1X,I",I0,",6(1X,ES16.8E3))")') &
    band_width, block_width

WRITE( &
    unit, '(A,I0,1X,A,I0,1X,A,I0)', &
    IOSTAT=ierr, IOMSG=iomsg) &
    '# KP: ', ikpt, &
    'NBANDS_OUT: ', nbcderki, &
    'NBANDS_TRANS: ', nbki
IF (ierr /= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Unable to write quantum-metric k-point header'
    WRITE(*,'(A,I0)') ' K-point = ', ikpt
    WRITE(*,'(A)') ' Reason: '//TRIM(iomsg)
    ERROR STOP 1
END IF

! The components are written as scalar items, because a row slice of qmetric is
! not contiguous in memory
DO iband = 1, nbcderki
    WRITE( &
        unit, TRIM(output_format), &
        IOSTAT=ierr, IOMSG=iomsg) &
        iband, dg_group(iband), &
        (qmetric(iband,icomp), icomp = 1, 6)
    IF (ierr /= 0) THEN
        WRITE(*,'(/,A)') ' ERROR: Unable to write band quantum metric'
        WRITE(*,'(A,I0)') ' K-point = ', ikpt
        WRITE(*,'(A,I0)') ' Band = ', iband
        WRITE(*,'(A)') ' Reason: '//TRIM(iomsg)
        ERROR STOP 1
    END IF
END DO

WRITE( &
    unit, TRIM(output_format), &
    IOSTAT=ierr, IOMSG=iomsg) &
    0, 0, &
    (qmetric_total(icomp), icomp = 1, 6)
IF (ierr /= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Unable to write total quantum metric'
    WRITE(*,'(A,I0)') ' K-point = ', ikpt
    WRITE(*,'(A)') ' Reason: '//TRIM(iomsg)
    ERROR STOP 1
END IF

FLUSH(unit, IOSTAT=ierr, IOMSG=iomsg)
IF (ierr /= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Unable to flush quantum-metric output'
    WRITE(*,'(A,I0)') ' K-point = ', ikpt
    WRITE(*,'(A)') ' Reason: '//TRIM(iomsg)
    ERROR STOP 1
END IF

END SUBROUTINE write_qmetric_kpoint


SUBROUTINE validate_qmetric_output_inputs( &
    unit, ikpt, nbki, nbcderki, &      ! in
    dg_group, qmetric, qmetric_total)  ! in

! Validate the dimensions and metadata required to write one k-point. The
! degenerate-group labels are validated by calculate_qmetric_kpoint.

! Connected formatted output unit and current k-point metadata
INTEGER, INTENT(IN) :: &
    unit, &
    ikpt, &
    nbki, &
    nbcderki

! Degenerate-group labels
INTEGER, INTENT(IN) :: &
    dg_group(:)

! Quantum-metric components
REAL(KIND=dp), INTENT(IN) :: &
    qmetric(:,:), &
    qmetric_total(:)

! Input/output status
INTEGER :: &
    ierr
LOGICAL :: &
    opened
CHARACTER(LEN=512) :: &
    iomsg

INQUIRE( &
    UNIT=unit, &
    OPENED=opened, &
    IOSTAT=ierr, &
    IOMSG=iomsg)
IF (ierr /= 0) THEN
    WRITE(*,'(/,A)') ' ERROR: Unable to inquire about quantum-metric output unit'
    WRITE(*,'(A)') ' Reason: '//TRIM(iomsg)
    ERROR STOP 1
END IF

IF (.NOT. opened) THEN
    WRITE(*,'(/,A)') ' ERROR: Quantum-metric output unit is not open'
    WRITE(*,'(A,I0)') ' Unit = ', unit
    ERROR STOP 1
END IF

IF (ikpt < 1) THEN
    WRITE(*,'(/,A)') ' ERROR: K-point index must be positive'
    WRITE(*,'(A,I0)') ' K-point = ', ikpt
    ERROR STOP 1
END IF

IF (nbcderki < 1 .OR. nbcderki > nbki) THEN
    WRITE(*,'(/,A)') ' ERROR: Invalid number of quantum-metric output bands'
    WRITE(*,'(A,I0)') ' nbcderki = ', nbcderki
    WRITE(*,'(A,I0)') ' nbki = ', nbki
    ERROR STOP 1
END IF

IF (SIZE(dg_group) /= nbki) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected degenerate-group array size'
    WRITE(*,'(A,I0)') ' Actual size = ', SIZE(dg_group)
    WRITE(*,'(A,I0)') ' Expected size = ', nbki
    ERROR STOP 1
END IF

IF (ANY(SHAPE(qmetric) /= [nbcderki,6])) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected quantum-metric array shape'
    WRITE(*,'(A,2(I0,1X))') ' Actual shape = ', SHAPE(qmetric)
    WRITE(*,'(A,2(I0,1X))') ' Expected shape = ', nbcderki, 6
    ERROR STOP 1
END IF

IF (SIZE(qmetric_total) /= 6) THEN
    WRITE(*,'(/,A)') ' ERROR: Unexpected total quantum-metric array size'
    WRITE(*,'(A,I0)') ' Actual size = ', SIZE(qmetric_total)
    WRITE(*,'(A,I0)') ' Expected size = ', 6
    ERROR STOP 1
END IF

END SUBROUTINE validate_qmetric_output_inputs

END MODULE write_qmetric_kpoint_mod
