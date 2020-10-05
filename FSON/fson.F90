! Permission is hereby granted, free of charge, to any person obtaining a copy of this
! software and associated documentation files (the "Software"), to deal in the Software
! without restriction, including without limitation the rights to use, copy, modify, merge,
! publish, distribute, sublicense, and/or sell copies of the Software, and to permit 
! persons to whom the Software is furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all copies or 
! substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, 
! INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR
! PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE 
! LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT
! OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
! DEALINGS IN THE SOFTWARE.


! FSON MODULE 
!
! File:   fson.f95
! Author: Joseph A. Levin
!
! Created on March 6, 2012, 7:48 PM
!
! Current modification was done by Mikhail Kruglyakov (m.kruglyakov@gmail.com) for the sake of
! 1)Strict compatibilty with  Fortan 2003 standard
! 2)Independency of compiler
! 3)Building without any warnings in case of -Wall -Wextra -Wpedantic
! Modified on August 15, 2019


module fson
    use iso_c_binding
    use  iso_fortran_env, only: IOSTAT_END, IOSTAT_EOR
    use fson_value_m, fson_print => fson_value_print, fson_destroy => fson_value_destroy,fson_write=>fson_value_write
    use fson_string_m
    use fson_path_m, fson_get => fson_path_get

    implicit none

    private

    public :: fson_parse, fson_value, fson_get, fson_print, fson_destroy, fson_write
#ifdef __PGI
#define NO_QP
#endif

    ! FILE IOSTAT CODES
    integer, parameter :: end_of_file = IOSTAT_END
    integer, parameter :: end_of_record = IOSTAT_EOR

    ! PARSING STATES
    integer, parameter :: STATE_LOOKING_FOR_VALUE = 1
    integer, parameter :: STATE_IN_OBJECT = 2
    integer, parameter :: STATE_IN_PAIR_NAME = 3
    integer, parameter :: STATE_IN_PAIR_VALUE = 4

    ! POP/PUSH CHARACTER
    integer :: pushed_index = 0
    character (len = 10) :: pushed_char
#ifndef NO_QP
    real(qp), parameter ::LOG_HUGE=LOG(HUGE(1.0_QP))
#else
    real(dp), parameter ::LOG_HUGE=LOG(HUGE(1.0_DP))
#endif
contains

    !
    ! FSON PARSE
    !
    function fson_parse(file_name, opened_unit, str) result(p)
        integer, optional, intent(inout) :: opened_unit
        character(len = *), optional, intent(in) :: file_name
        character(len = *), optional, intent(in) :: str
        type(fson_value), pointer :: p

        character(len=:),allocatable :: strBuffer
        integer :: u,err
        character ::c
        logical ::end_of_data
        ! init the pointer to null
        nullify(p)
        allocate(character(len=1)::strBuffer)
        if (.not. associated (error_stop)) error_stop=>fson_error_stop
        ! select the file unit to use
        if (present(opened_unit)) then
                if (present(file_name)) call error_stop("What should I processed unit or file:"&
                                &//trim(file_name)//"?")
                if (present(str))       call error_stop("What should I processed unit or string?")
                u=opened_unit
        elseif (present(file_name)) then
            if (present(str)) call error_stop("What should I processed file "//trim(file_name)//" or string?")
            ! find the first available unit
            u=get_free_unit()
            open (unit = u, file = file_name, status = "old",&
                            & action = "read", form = "formatted", position = "rewind",iostat=err)
            if (err/=0) call error_stop("file "//trim(file_name)//" can not be opened")
            call set_current_file(file_name)
        elseif (present(str)) then
            IF (ALLOCATED(strBuffer)) DEALLOCATE(strBuffer)
            ALLOCATE(CHARACTER(len=LEN(str))::strBuffer)
            strBuffer = str
            u = - 1
        else
            call error_stop("ERROR: Need a file or a string or unit")
        end if

        ! open the file
        if (present(file_name)) then
        end if

        ! create the value and associate the pointer        
        p => fson_value_create()
        ! parse as a value
        call parse_value(u = u, value = p, str = strBuffer)
        if (.not. associated(p)) call error_stop("No data at all",u)
        if (p % value_type == TYPE_UNKNOWN ) call error_stop("No data at all",u)
        c = pop_char(u, strBuffer, eof = end_of_data, skip_ws = .true., allow_eol=.true.)
        if (.not. end_of_data) then
                call error_stop("Character '"//c//"' instead of end input",u)
        endif

        ! close the file
        if( .not. present(opened_unit) .and. u>0) then
            close (u)
        end if

        if(allocated(strBuffer)) deallocate(strBuffer)
    end function fson_parse

    !
    ! PARSE_VALUE
    !
    recursive subroutine parse_value(u, str, value)
        integer, intent(in) :: u
        character(len=*), intent(inout) :: str
        type(fson_value), pointer :: value
        logical :: eof
        character :: c

        ! pop the next non whitespace character off the file
        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.true.)
        if (eof) then
            return
        else
            select case (c)
            case ("{")
                ! start object                
                value % value_type = TYPE_OBJECT
                call parse_object(u, str, value)
            case ("[")
                ! start array
                value % value_type = TYPE_ARRAY
                call parse_array(u, str, value)
            case ("]")
                ! end an empty array
               call push_char(c)
               nullify(value)
            case ('"')
                ! string                                      
                value % value_type = TYPE_STRING
                value % value_string = parse_string(u, str)
            case ("t")
                !true
                value % value_type = TYPE_LOGICAL
                call parse_for_chars(u, str, "rue")
                value % value_logical = .true.
            case ("f")
                !false
                value % value_type = TYPE_LOGICAL
                value % value_logical = .false.
                call parse_for_chars(u, str, "alse")
            case ("n")
                value % value_type = TYPE_NULL
                call parse_for_chars(u, str, "ull")
            case("-", "0": "9")
                call push_char(c)
                call parse_number(u, str, value)
            case default
                 call error_stop("Unexpected character while parsing value.",u)
            end select
        end if

        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.true.)
        if (eof) return
        if (scan(c,",}]")==0) call error_stop("Wrong character '"//c//"' instead of delimeter" ,u)
        call push_char(c)
    end subroutine parse_value

    !
    ! PARSE OBJECT
    !    
    recursive subroutine parse_object(u, str, parent)
        integer, intent(in) :: u
        character(len=*), intent(inout) :: str
        type(fson_value), pointer,intent(in) :: parent
        type(fson_value), pointer ::  pair


        logical :: eof
        character :: c
        integer :: n
        ! pair name
        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.true.)
        if (eof) then
            call error_stop("Unexpected end of file while parsing start of object.",u)
        else if ("}" == c) then
            ! end of an empty object
            return
        else if ('"' == c) then
            pair => fson_value_create()
            pair % name = parse_string(u, str)
        else
            call error_stop("Expecting string: '"//c//"'",u)
        end if

        ! pair value
        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.false.)
        if (eof) then
            call error_stop("Unexpected end of file while parsing object member")
        else if (":" == c) then
            ! parse the value                       
            call parse_value(u, str, pair)
            if (pair % value_type == TYPE_UNKNOWN )&
                     & call error_stop("No value for "//trim(convert2string(pair%name)))
            call fson_value_add(parent, pair)

        else
            call error_stop("Expecting : and then a value. "//c,u)
        end if

        ! another possible pair
        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.true.)
        if (eof) then
                 call error_stop("End of file inside object",u)
            return
        else if ("," == c) then
            ! read the next member            
            n =fson_value_count( parent )
            call parse_object(u = u, str=str, parent = parent)
            if (fson_value_count(parent) == n)  call error_stop("Wrong comma inside  object",u)
        else if ("}" == c) then
            return
        else
            call error_stop("Expecting end of object, but "//c//" is found",u)
        end if

    end subroutine parse_object

    !
    ! PARSE ARRAY
    !    
    recursive subroutine parse_array(u, str, array)

      implicit none
      integer, intent(in) :: u
      character(*), intent(inout) :: str
      type(fson_value), pointer,intent(inout) :: array
      type(fson_value), pointer ::  element

      logical :: eof
      character :: c
      c="]"  
      do 

         ! try to parse an element value
         element => fson_value_create()
         
         call parse_value(u, str, element)

         ! parse value will disassociate an empty array value
         if (associated(element)) then
            call fson_value_add(array, element)
         elseif (c==",") then
                 call error_stop("Wrong format of list element",u)
         end if
         ! pop the next character
         c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.true.)
         if (eof) then
                 call error_stop("End of file inside array",u)
         else if (c == "]") then
            ! end of array
            exit
         else if (c /= ",") then
                 call error_stop("Wrong list format",u)
         end if

      end do

    end subroutine parse_array

    !
    ! PARSE STRING
    !
    function parse_string(u, str) result(string)
        integer, intent(in) :: u
        character(*), intent(inout) :: str
        type(fson_string) :: string

        logical :: eof, escape
        character :: c

        string = fson_string_create()
        escape = .false.

        do
            c = pop_char(u, str, eof = eof, skip_ws = .false., allow_eol=.false.)
            if (eof) then
                call error_stop("Expecting end of string",u)
            else if (escape) then
#if !(defined(IBM_Bluegene) || defined(__PGI))
                if (c == '"' .or. c== '\') then
#else
                if (c == '"' .or. c== '\\') then
#endif
                    call fson_string_append(string,c)
                elseif ( c=='u' .or. c=='U') then
                    call error_stop("Explicit unicode codes are not supported",u)
                else
#if !(defined(IBM_Bluegene) || defined(__PGI))
                    call error_stop('Unsupported escape combination: \'//c&
                        &//'. Only \\ and \" are supported ',u)
#else
                    call error_stop('Unsupported escape combination: '//c&
                        &,u)
#endif
                endif
                escape = .false.
            elseif (iachar(c)<31) then
                call error_stop('Invalid string: control characters from&
                    & U+0000 through U+001F must be escaped')
            else

#if !(defined(IBM_Bluegene) || defined(__PGI))
                if (c == '\') then
                    escape = .true.
                else if (c == '"') then
                    exit
                else
                    call fson_string_append(string,c)
                end if
#else
                if (c == '"') then
                    exit
                else
                    call fson_string_append(string,c)
                end if
#endif
            end if
        end do
    end function parse_string

    !
    ! PARSE FOR CHARACTERS
    !
    subroutine parse_for_chars(u, str, chars)
        integer, intent(in) :: u
        character(*), intent(inout) :: str
        character(len = *), intent(in) :: chars
        integer :: i, length
        logical :: eof
        character :: c

        length = len_trim(chars)

        do i = 1, length
            c = pop_char(u, str, eof = eof, skip_ws = .false., allow_eol=.false.)
            if (eof) then
               call error_stop("Unexpected end of file while parsing array.",u)
            else if (c .ne. chars(i:i)) then
                call error_stop("Unexpected character. '"//c//"' "//chars(i:i),u)
            end if
        end do

    end subroutine parse_for_chars

    !
    ! PARSE NUMBER
    !
    subroutine parse_number(u, str, value)
        integer, intent(in) :: u
        character(*), intent(inout) :: str
        type(fson_value), pointer :: value
        logical :: eof, negative, decimal, scientific
        character :: c
        integer :: exp_v, digit_count
        integer(c_intmax_t) :: integral
        real(qp) :: frac

        negative=.false.
        ! first character is either - or a digit        
        c = pop_char(u, str, eof = eof, skip_ws = .true., allow_eol=.false.)
        if (eof) then
            call error_stop("Unexpected end of file while parsing number.",u)
        else if ("-" == c) then
            negative = .true.
        else
            negative = .false.
            call push_char(c)
        end if


        ! parse the integral
        integral = parse_integer(u, str)
        decimal = .false.
        scientific = .false.
        exp_v = 0
        frac = 0

        do
            ! first character is either - or a digit        
            c = pop_char(u, str, eof = eof, skip_ws = .false., allow_eol=.true.)
            if (eof) then
                call error_stop("Unexpected end of file while parsing number.",u)
            else
                select case (c)
                case (".")
                    ! this is already fractional number
                    if (decimal) then
                        ! already found a decimal place
                        call error_stop("Unexpected second decimal place while parsing number.",u)
                    end if
                    decimal = .true.
                    frac = parse_integer(u, str, digit_count, allow_truncate = .true.)
                    frac = frac / (10.0_qp ** digit_count)
                case ("e", "E")
                    ! this is already an exponent number
                    if (scientific) then
                        ! already found a e place
                        call error_stop("Unexpected second exponent while parsing number.",u)
                    end if
                    scientific = .true.
                    decimal = .true.
                    ! this number has an exponent
                    exp_v = int(parse_integer(u, str), kind = kind(exp_v))
                case (" ", ",", ACHAR(9), "]", "}")
                    if (decimal) then
                        ! add the integral
                        frac = frac + integral
                        if (scientific) then
                            ! apply exponent
                            if (LOG_HUGE/log(10.0_qp)-log(frac)/log(10.0_qp) > exp_v) then
                                    frac = frac * (10.0_qp ** exp_v)
                            else
                                call error_stop("Too large value for quadruple precision at",u)
                            endif
                        end if
                        ! apply negative
                        if (negative) then
                            frac = -frac
                        end if
                        value % value_type = TYPE_REAL
                        value % value_real = frac
                    else
                       if (negative) then
                          ! apply negative
                          integral = -integral
                       end if
                       value % value_type = TYPE_INTEGER
                       value % value_integer = integral
                    end if
                    call push_char(c)
                    exit
                 case default 
                        call error_stop("Wrong character during parsing number",u)
                end select
            end if
        end do

    end subroutine

    !
    ! PARSE INTEGER    
    !
    function parse_integer(u, str, digit_count, allow_truncate) result(integral)
        integer, intent(in) :: u
        character(*), intent(inout) :: str
        integer, optional, intent(out) :: digit_count
        logical, optional, intent(in) :: allow_truncate

        integer(c_int64_t)::integral

        logical :: eof, found_sign, found_digit
        character :: c
        integer :: tmp, i_count, i_sign
        logical :: do_truncate, truncating
        integer, parameter :: max_integer_length = ceiling(log(real(huge(integral),qp))/log(10.0_qp))

        if (present(allow_truncate)) then
           do_truncate = allow_truncate
        else
           do_truncate = .false.
        end if
        i_count = 0
        integral = 0
        i_sign = 1
        found_sign = .false.
        found_digit = .false.
        truncating = .false.
        do
            c = pop_char(u, str, eof = eof, skip_ws = .false., allow_eol=.true.)

            if (eof) then
                call error_stop("Unexpected end of file while parsing digit.",u)
            else
                select case(c)
                case ("+")
                    if (found_sign.or.found_digit) then
                        call error_stop("Misformatted number.",u)
                    end if
                    found_sign = .true.
                case ("-")
                    if (found_sign.or.found_digit) then
                        call error_stop("Misformatted number.",u)
                    end if
                    found_sign = .true.
                    i_sign = -1
                case ("0":"9")
                    found_sign = .true.
                    found_digit = .true.
                    if ((i_count > max_integer_length) .and. (.not. truncating)) then
                       if (do_truncate) then
                          truncating = .true.
                       else
                          call error_stop("Too many digits for an integer.",u)
                       end if
                    end if
                    ! digit        
                    read (c, '(i1)') tmp
                    ! shift
                    if (.not. truncating) then
                       if (i_count > 0) then
                           if (integral<real((huge(integral)-tmp),kind=dp)/10.0_dp) then
                                integral = integral * 10
                           else
                                call error_stop("Value is too large for integer",u)
                           endif
                       end if
                       ! add
                       integral = integral + tmp
                       ! increase the icount
                       i_count = i_count + 1
                    end if
                
                case ("e","E","."," ",",",ACHAR(9),"]","}")
                        if (found_digit .or. (c==".")) then
                            if (present(digit_count)) then
                                digit_count = i_count
                            end if
                            call push_char(c)
                            integral = i_sign * integral
                            return
                    else
                            call error_stop("Empty value for number",u)
                    endif
                case default
                        call error_stop("Wrong character during parsing number",u)
                end select
            end if
        end do

    end function parse_integer

    !
    ! POP CHAR
    !
    !recursive character function pop_char(u, str, eof, skip_ws,allow_eol) result(popped)
    character function pop_char(u, str, eof, skip_ws,allow_eol) result(popped)
        integer, intent(in) :: u
        character(*), intent(inout) :: str
        logical, intent(out) :: eof
        logical, intent(in), optional :: skip_ws
        logical, intent(in) ::allow_eol
        integer :: ios
        character :: c
        logical :: ignore

        eof = .false.
        if (.not.present(skip_ws)) then
            ignore = .false.
        else
            ignore = skip_ws
        end if

        do
            if (pushed_index > 0) then
                ! there is a character pushed back on, most likely from the number parsing                
                c = pushed_char(pushed_index:pushed_index)
                pushed_index = pushed_index - 1
                ios = 0
            else
                if (u .gt. 0) then
                    read (unit = u, fmt = "(a)", advance = "no", iostat = ios) c
                else
                    read (str, fmt = "(a)", iostat = ios) c
                    str = str(2:)
                    IF (LEN_TRIM(str)==0) ios=IOSTAT_END
                endif
            end if
            if (ios == IOSTAT_EOR) then
                    if (allow_eol) then
                            if (ignore) cycle
                            popped = " "
                            exit
                    else
                        call error_stop("Incorrect format. End of line inside value.",u)
                    endif
            else if (ios == IOSTAT_END .or. ios > 0 ) then
                eof = .true.
                popped = ""
                exit
            else if ( (c == " " .or. iachar(c) == 9) .and. .not. ignore) then
                    popped =  c
                    exit
            else if (iachar(c) <= 31) then
                ! non printing ascii characters
                cycle
            else if (ignore .and. c == " ") then
                cycle
            else
                popped = c
                exit
            end if
        end do

    end function pop_char

    !
    ! PUSH CHAR
    !
    subroutine push_char(c)
        character, intent(inout) :: c
        pushed_index = pushed_index + 1
        pushed_char(pushed_index:pushed_index) = c

    end subroutine push_char

        function get_free_unit() result(u)
                integer::u
                logical::unit_exist, unit_opened
                u=10
                do 
                    inquire(unit = u, exist = unit_exist, opened=unit_opened )
                    if (unit_exist .and. (.not. unit_opened)) return
                    if (u==huge(u)) then
                            call error_stop("There are no free units in the system")
                    endif
                    u=u+1
                end do

        endfunction

end module fson
