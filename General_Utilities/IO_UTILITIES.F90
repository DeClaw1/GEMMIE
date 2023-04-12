MODULE  IO_UTILITIES
    USE PRECISION_CONTROL_MODULE
    USE  ISO_FORTRAN_ENV, ONLY: ERROR_UNIT
   
    IMPLICIT NONE
    INTERFACE ERROR_STOP
        MODULE PROCEDURE ERROR_STOP_UNIT
        MODULE PROCEDURE ERROR_STOP_FILE
    ENDINTERFACE

    INTERFACE OPEN_FOR_READ
        MODULE PROCEDURE OPEN_FOR_READ1
        MODULE PROCEDURE OPEN_FOR_READ2
    ENDINTERFACE
    
    INTERFACE OPEN_FOR_WRITE
        MODULE PROCEDURE OPEN_FOR_WRITE1
        MODULE PROCEDURE OPEN_FOR_WRITE2
    ENDINTERFACE

    INTERFACE OPEN_FOR_APPEND
        MODULE PROCEDURE OPEN_FOR_APPEND1
    ENDINTERFACE

    INTERFACE DUMP_ARRAY_CHARACTER
        MODULE PROCEDURE DUMP_ARRAY_CHARACTER_COMPLEX
        MODULE PROCEDURE DUMP_ARRAY_CHARACTER_REAL
    ENDINTERFACE

CONTAINS
    FUNCTION GET_FREE_UNIT() RESULT(U)
        INTEGER::U
        LOGICAL::UNIT_EXIST, UNIT_OPENED
        U=10
        DO 
            INQUIRE(UNIT = U, EXIST = UNIT_EXIST, OPENED=UNIT_OPENED )
            IF (UNIT_EXIST .AND. (.NOT. UNIT_OPENED)) RETURN
            IF (U==HUGE(U)) THEN
                CALL ERROR_STOP("THERE ARE NO FREE UNITS IN THE SYSTEM")
            ENDIF
            U=U+1
        END DO

    ENDFUNCTION

    FUNCTION OPEN_FOR_READ1(fname) RESULT(U)
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=fname
        U=GET_FREE_UNIT()
        OPEN (UNIT = U, FILE = trim(fullpath), STATUS = "OLD",&
                & ACTION = "READ", FORM = "FORMATTED",ACCESS='STREAM',IOSTAT=ERR,IOMSG=ERR_MSG)
        IF (ERR/=0) CALL ERROR_STOP("In file "//trim(fullpath)//NEW_LINE('F')//trim(ERR_MSG))
    ENDFUNCTION

    FUNCTION OPEN_FOR_WRITE1(fname) RESULT(U)
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=fname
        U=GET_FREE_UNIT()
        OPEN (UNIT = U, FILE = trim(fullpath), STATUS = "REPLACE",&
                & ACTION = "WRITE", FORM = "FORMATTED",ACCESS='STREAM',IOSTAT=ERR,IOMSG=ERR_MSG)
        IF (ERR/=0) CALL ERROR_STOP("In file "//trim(fullpath)//NEW_LINE('F')//trim(ERR_MSG))
    ENDFUNCTION

    FUNCTION OPEN_FOR_APPEND1(fname) RESULT(U)
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=fname
        U=GET_FREE_UNIT()
        OPEN (UNIT = U, FILE = trim(fullpath), STATUS = "UNKNOWN", POSITION="APPEND", &
                & ACTION = "WRITE", FORM = "FORMATTED",ACCESS='STREAM',IOSTAT=ERR,IOMSG=ERR_MSG)
        IF (ERR/=0) CALL ERROR_STOP("In file "//trim(fullpath)//NEW_LINE('F')//trim(ERR_MSG))
    ENDFUNCTION

    FUNCTION OPEN_FOR_READ2(path,fname) RESULT(U)
        CHARACTER(len=*),INTENT(IN)::path
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=trim(path)//'/'//trim(fname)
        U=OPEN_FOR_READ(fullpath)
    ENDFUNCTION

    FUNCTION OPEN_FOR_WRITE2(path,fname) RESULT(U)
        CHARACTER(len=*),INTENT(IN)::path
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=trim(path)//'/'//trim(fname)
        U=OPEN_FOR_WRITE(fullpath)
    ENDFUNCTION


    SUBROUTINE READ_DUMPED_ARRAY_COMPLEX(fname, Ndims, A) 
        CHARACTER(len=*), INTENT(IN)::fname
        INTEGER, ALLOCATABLE, INTENT(OUT)::Ndims(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(OUT)::A(:)
        INTEGER::U
        INTEGER(C_INT32_T)::N
        INTEGER(C_INT32_T), ALLOCATABLE::M(:)
        U=OPEN_FOR_BINARY_WRITE(".",fname)
        READ (UNIT=U) N
        ALLOCATE(Ndims(N), M(N))
        READ(UNIT=U) M
        Ndims=M
        ALLOCATE(A(PRODUCT(M)))
        READ(UNIT=U) A
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE READ_WHOLE_FILE_TO_STRING(filename, str)
        CHARACTER(LEN=*),INTENT(IN) :: FILENAME
        CHARACTER(LEN=:),ALLOCATABLE,INTENT(OUT) :: STR
        INTEGER :: U,ISTAT,F_SIZE
        CHARACTER(LEN=1) :: C
        CHARACTER(len=2048)::ERR_MSG

        U=GET_FREE_UNIT()
        OPEN(UNIT=U, FILE=filename, STATUS='OLD',&
            FORM='UNFORMATTED', ACCESS='STREAM',IOSTAT= ISTAT, IOMSG=ERR_MSG)

        IF (ISTAT==0) THEN
            INQUIRE(UNIT=U, SIZE=F_SIZE,IOMSG=ERR_MSG )
            IF (F_SIZE>0) THEN
                ALLOCATE( CHARACTER(LEN=F_SIZE) :: STR )
                READ(U, POS=1, IOSTAT=ISTAT) STR

                if (ISTAT==0) then
                    READ(U, POS=F_SIZE+1, IOSTAT=ISTAT, IOMSG=ERR_MSG) C
                    IF (.NOT. IS_IOSTAT_END(ISTAT)) &
                        CALL ERROR_STOP("In file "//trim(filename)//NEW_LINE('F')//&
                         &"File was not completely read")
                ELSE
                    CALL ERROR_STOP("In file "//trim(filename)//NEW_LINE('F')&
                         &//TRIM(ERR_MSG))
                END IF

                CLOSE(U)

            ELSE
                CALL ERROR_STOP("In file "//trim(filename)//NEW_LINE('F')&
                     &// 'ERROR GETTING FILE SIZE. '//TRIM(ERR_MSG))
            END IF
        ELSE
            CALL ERROR_STOP("In file "//trim(filename)//NEW_LINE('F')&
                &//TRIM(ERR_MSG))
        END IF

    ENDSUBROUTINE 


    SUBROUTINE DUMP_ARRAY_CHARACTER_COMPLEX(A, fname) 
        COMPLEX(DP),INTENT(IN)::A(:)
        CHARACTER(len=*), INTENT(IN)::fname
        INTEGER::U
        INTEGER :: I
        U=OPEN_FOR_WRITE(".",fname)
        DO I=1, SIZE(A)
            WRITE(U,FMT='(2ES20.10E3)') A(I)
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE
    SUBROUTINE DUMP_ARRAY_CHARACTER_REAL(A, fname) 
        REAL(DP),INTENT(IN)::A(:)
        CHARACTER(len=*), INTENT(IN)::fname
        INTEGER::U
        INTEGER :: I
        U=OPEN_FOR_WRITE(".",fname)
        DO I=1, SIZE(A)
            WRITE(U,FMT='(ES20.10E3)') A(I)
        ENDDO
        CLOSE(U)
    ENDSUBROUTINE

    FUNCTION OPEN_FOR_BINARY_READ(path,fname) RESULT(U)
        CHARACTER(len=*),OPTIONAL,INTENT(IN)::path
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=fname
        IF (PRESENT(path)) fullpath=trim(path)//'/'//trim(fname)
        U=GET_FREE_UNIT()
        OPEN (UNIT = U, FILE = trim(fullpath), STATUS = "OLD",&
                & ACTION = "READ", FORM = "UNFORMATTED",ACCESS='STREAM',IOSTAT=ERR,IOMSG=ERR_MSG)
        IF (ERR/=0) CALL ERROR_STOP("In file "//trim(fullpath)//NEW_LINE('F')//trim(ERR_MSG))
    ENDFUNCTION

    FUNCTION OPEN_FOR_BINARY_WRITE(path,fname) RESULT(U)
        CHARACTER(len=*),OPTIONAL,INTENT(IN)::path
        CHARACTER(len=*),INTENT(IN)::fname
        INTEGER::U
        CHARACTER(len=2048)::ERR_MSG
        CHARACTER(len=2048)::fullpath
        INTEGER::ERR
        fullpath=fname
        IF (PRESENT(path)) fullpath=trim(path)//'/'//trim(fname)
        U=GET_FREE_UNIT()
        OPEN (UNIT = U, FILE = trim(fullpath), STATUS = "REPLACE",&
                & ACTION = "WRITE", FORM = "UNFORMATTED",ACCESS='STREAM',IOSTAT=ERR,IOMSG=ERR_MSG)
        IF (ERR/=0) CALL ERROR_STOP("In file "//trim(fullpath)//NEW_LINE('F')//trim(ERR_MSG))
    ENDFUNCTION

#ifdef use_c_mkdir
    SUBROUTINE MK_DIR(dirname) 
        CHARACTER(len=*,KIND=C_CHAR),INTENT(IN)::dirname
        INTERFACE
            FUNCTION MKDIR(PATH,MODE) BIND(C,NAME="mkdir")
                USE ISO_C_BINDING
                INTEGER(C_INT) :: MKDIR
                CHARACTER(KIND=C_CHAR,LEN=1) :: PATH(*)
                INTEGER(C_INT16_T), VALUE :: MODE
            END FUNCTION MKDIR
        END INTERFACE
        INTEGER(C_INT)::ERR
        CHARACTER(len=LEN_TRIM(dirname)+1, KIND=C_CHAR) ::c_dirname
        c_dirname=dirname//c_null_char
        ERR = MKDIR(c_dirname, int(o'760',c_int16_t))
    ENDSUBROUTINE
#else
    SUBROUTINE MK_DIR(dirname) 
        CHARACTER(len=*,KIND=C_CHAR),INTENT(IN)::dirname
        CALL SYSTEM("mkdir -p "//trim(dirname))
    ENDSUBROUTINE
#endif
    SUBROUTINE ERROR_STOP_UNIT(MSG,U)
        CHARACTER(LEN=*),INTENT(IN)::MSG
        INTEGER,OPTIONAL,INTENT(IN)::U
        CHARACTER(LEN=4096)::FNAME
        INTEGER::ERR

        FNAME="DEFAULT" 
        IF (PRESENT(U)) THEN
            IF (U>0) THEN
                INQUIRE(UNIT=U, NAME=FNAME,IOSTAT=ERR)
                IF (ERR==0) THEN
                    WRITE(ERROR_UNIT,*) "ERROR IN FILE : "&
                            &//TRIM(FNAME)//"  "
                    WRITE(ERROR_UNIT,*)  MSG
                    CLOSE(U)
                ELSE
                    WRITE(ERROR_UNIT,*)  MSG
                    WRITE(ERROR_UNIT,*) "UNKNOWN UNIT "
                    CLOSE(U)
                ENDIF
            ELSE
                WRITE(ERROR_UNIT,*) "ERROR : ", MSG
            ENDIF
        ELSE 
            WRITE(ERROR_UNIT,*) "ERROR : ", MSG
        ENDIF
        

        STOP 2 
    END SUBROUTINE

    SUBROUTINE ERROR_STOP_FILE(MSG,FNAME)
        CHARACTER(LEN=*),INTENT(IN)::MSG
        CHARACTER(LEN=*),INTENT(IN)::FNAME

        WRITE(ERROR_UNIT,*) "ERROR IN FILE "//TRIM(FNAME)//" : "
        WRITE(ERROR_UNIT,*)  MSG
        
        STOP 2 
    END SUBROUTINE
END MODULE  IO_UTILITIES
