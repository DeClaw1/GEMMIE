! Copyright (c) 2012 Joseph A. Levin
!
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

! Original:
!     
! File:   value_m.f95
! Author: josephalevin
!
! Created on March 7, 2012, 10:14 PM
!
! Current modification was done by Mikhail Kruglyakov (m.kruglyakov@gmail.com) for the sake of
! 1)Strict compatibilty with  Fortan 2003 standard
! 2)Independency of compiler
! 3)Building without any warnings in case of -Wall -Wextra -Wpedantic
! Modified on August 15, 2019

module fson_value_m

    use fson_string_m
    use iso_c_binding
    use  iso_fortran_env, only:error_unit, output_unit
     
    implicit none

    private

    public :: fson_value, fson_value_create, fson_value_destroy, fson_value_add, fson_value_get, fson_value_count
    public:: fson_value_print, fson_value_write

    !constants for the value types
    integer, public, parameter :: TYPE_UNKNOWN = -1
    integer, public, parameter :: TYPE_NULL = 0
    integer, public, parameter :: TYPE_OBJECT = 1
    integer, public, parameter :: TYPE_ARRAY = 2
    integer, public, parameter :: TYPE_STRING = 3
    integer, public, parameter :: TYPE_INTEGER = 4
    integer, public, parameter :: TYPE_REAL = 5
    integer, public, parameter :: TYPE_LOGICAL = 6
#ifdef __PGI
#define NO_QP
#endif


    integer, public, parameter ::sp = selected_real_kind(5)
    integer, public, parameter ::dp = selected_real_kind(15)
#ifndef NO_QP
    integer, public, parameter ::qp = selected_real_kind(30)
#else
    integer, public, parameter ::qp = selected_real_kind(15)
#endif


    !
    ! FSON VALUE
    !
    type fson_value
        type(fson_string) :: name 
        integer :: value_type = TYPE_UNKNOWN
        logical :: value_logical
        integer(c_intmax_t) :: value_integer
        real(qp) :: value_real
        integer, private :: count = 0
        type(fson_string) :: value_string 
        type(fson_value), pointer :: next => null()
        type(fson_value), pointer :: parent => null()
        type(fson_value), pointer :: children => null()
        type(fson_value), pointer :: tail => null()
    end type fson_value

    !
    ! FSON VALUE GET
    !
    ! Use either a 1 based index or member name to get the value.
    interface fson_value_get
        module procedure get_by_index
        module procedure get_by_name_chars
        module procedure get_by_name_string
    end interface fson_value_get

    abstract interface

        subroutine call_error_stop(msg,u)
            character(len=*), intent(in)  :: msg
            integer, optional, intent(in) :: u
        endsubroutine
    endinterface
        

    character(len=:),allocatable :: current_file
    procedure(call_error_stop),  pointer :: error_stop=>null()
    public :: error_stop, fson_error_stop, call_error_stop
    public :: set_current_file, set_error_stop_func
contains

    !
    ! FSON VALUE CREATE
    !
    function fson_value_create() result(new)
        type(fson_value), pointer :: new

        nullify(new)
        allocate(new)

    end function fson_value_create

    !
    ! FSON VALUE DESTROY
    !
    recursive subroutine fson_value_destroy(this, destroy_next)

      implicit none
      type(fson_value), pointer :: this
      logical, intent(in), optional :: destroy_next

      type(fson_value), pointer :: p
      logical :: donext

      if (present(destroy_next)) then
         donext = destroy_next
      else
         donext = .true.
      end if

      if (associated(this)) then

          call fson_string_destroy(this % name)

          call fson_string_destroy(this % value_string)

         if(associated(this % children)) then
            do while (this % count > 0)
               p => this % children
               this % children => this % children % next
               this % count = this % count - 1
               call fson_value_destroy(p, .false.)
            end do
            nullify(this % children)
         end if

         if ((associated(this % next)) .and. (donext)) then
            call fson_value_destroy(this % next)
            nullify (this % next)
         end if

         if(associated(this % tail)) then
            nullify (this % tail)
         end if

         deallocate(this)
         nullify(this)

      end if

    end subroutine fson_value_destroy

    !
    ! FSON VALUE ADD
    !
    ! Adds the member to the linked list

    subroutine fson_value_add(this, member)

      implicit none
      type(fson_value), pointer, intent(in) :: this
      type(fson_value), pointer, intent(in) :: member

      ! associate the parent
      member % parent => this

      ! add to linked list
      if (associated(this % children)) then
         this % tail % next => member
      else
         this % children => member
      end if

      this % tail => member
      this % count = this % count + 1

    end subroutine fson_value_add

    !
    ! FSON_VALUE_COUNT
    !
    integer function fson_value_count(this) result(count)
        type(fson_value), pointer :: this
        count = this % count

    end function

    !
    ! GET BY INDEX
    !
    function get_by_index(this, index) result(p)
        type(fson_value), pointer :: this, p
        integer, intent(in) :: index
        integer :: i

        p => this % children

        do i = 1, index - 1
            p => p % next
        end do

    end function get_by_index

    !
    ! GET BY NAME CHARS
    !
    function get_by_name_chars(this, name) result(p)
        type(fson_value), pointer,intent(in) :: this
        character(len=*), intent(in) :: name
        
        type(fson_value), pointer ::  p

        type(fson_string) :: string
        
        ! convert the char array into a string
        string = fson_string_create(name)
        
        p => get_by_name_string(this, string)

        call fson_string_destroy(string)
        
    end function get_by_name_chars
    
    !
    ! GET BY NAME STRING
    !
    function get_by_name_string(this, name) result(p)
        type(fson_value), pointer,  intent(in) :: this
        type(fson_string),  intent(in) :: name

        type(fson_value), pointer ::  p, p_tmp

        integer :: i, count
        integer :: n
        character(len=:),allocatable ::tmp_chars
        
        if(this % value_type .ne. TYPE_OBJECT) then
            nullify(p)
            return 
        end if

        count = fson_value_count(this)
        p => this%children
        p_tmp=>NULL()
        n=0
        do i = 1, count
           if (fson_string_equals(p%name, name)) then
              n=n+1
              p_tmp=>p
           end if
           p => p%next
        end do
        if (n==1) then
                p=>p_tmp
                return
        endif
        if (n>1) then
                 call fson_string_copy(name, tmp_chars)
                 write(error_unit,*) "ERROR in FSON: the key ", trim(tmp_chars) ," appear", n, "times"
                 stop 1
        endif
        ! didn't find anything
        nullify(p)
        
    end function get_by_name_string
    
    !
    ! FSON VALUE PRINT
    !
    subroutine fson_value_print(this, indent)
        type(fson_value), pointer :: this
        integer, optional, intent(in) :: indent
        if (present(indent)) then
                call fson_value_write(output_unit,this,indent)
        else
                call fson_value_write(output_unit,this)
        endif
    end subroutine fson_value_print
   

    recursive subroutine fson_value_write(u,this, indent,write_comma,write_tabs)
        integer,intent(in)::u !unit
        type(fson_value), pointer,intent(in) :: this
        integer, optional, intent(in) :: indent
        logical,optional,intent(in)::write_comma
        logical,optional,intent(in)::write_tabs
        logical,parameter::COMMA=.TRUE.
        logical,parameter::NO_COMMA=.FALSE.

        logical,parameter::TABS=.TRUE.
        logical,parameter::NO_TABS=.FALSE.
        
        integer,parameter::tab_size=4

        type(fson_value), pointer :: element
        character (len = :),allocatable :: tmp_chars
        integer :: tab, i, count, spaces
        character (len=1)::last_char
        if (present(indent)) then
            tab = indent
        else
            tab = 0
        end if
        last_char=""
        if (present(write_comma)) then
                if (write_comma) last_char=","
        endif
        spaces=0
        if (present(write_tabs)) then
                  if (write_tabs) spaces = tab * tab_size
        endif

        select case (this % value_type)
                case(TYPE_OBJECT)
                    !write(u, *)  repeat(" ", spaces), "{"
                    write(u, *) repeat(" ", spaces), "{"
                    count = fson_value_count(this)
                    element => this%children
                    do i = 1, count
                       ! get the name
                       call fson_string_copy(element % name, tmp_chars)
                       ! write(u, the name
                       write(u,'(A)' ,advance="no") repeat(" ", (tab+1)*tab_size)//'"'//trim(tmp_chars)//'" :'
                       if (i < count) then
                           call fson_value_write(u, element, tab+1,COMMA,NO_TABS)
                        else
                           call fson_value_write(u, element, tab+1,NO_COMMA,NO_TABS)
                       end if
                       element => element%next
                    end do

                    write(u, *) repeat(" ", tab*tab_size), "}",last_char
                case (TYPE_ARRAY)
                    write(u, *)  repeat(" ", spaces), "["
                    count = fson_value_count(this)
                    element => this%children
                    do i = 1, count
                       if (i < count) then
                           call fson_value_write(u, element, tab + 1,COMMA,TABS)
                        else
                           call fson_value_write(u, element, tab + 1,NO_COMMA,TABS)
                       end if
                       element => element%next
                    end do
                    write(u, *) repeat(" ", tab*tab_size), "]", last_char
                case (TYPE_NULL)
                        write(u, *) repeat(" ", spaces),  "null", last_char 
                case (TYPE_STRING)
                        !write(u, *) repeat(" ", spaces),  '"',  convert4output(this %value_string), '"',last_char 
                case (TYPE_LOGICAL)
                    if (this % value_logical) then
                        write(u, *) repeat(" ", spaces),  "true", last_char 
                    else
                        write(u, *) repeat(" ", spaces),  "false", last_char 
                    end if
                case (TYPE_INTEGER)
                    write(u, *)  repeat(" ", spaces), this % value_integer, last_char  
                case (TYPE_REAL)
                    write(u, *)  repeat(" ", spaces), real(this % value_real,dp), last_char  
        end select
    end subroutine fson_value_write

    subroutine fson_error_stop(msg,u)
        use  iso_fortran_env, only: error_unit
        character(len=*),intent(in)::msg
        integer,optional,intent(in)::u
        integer::err
        character(len=1024)::fname
        if (present(u)) then
            if (u>0) then
                inquire(unit=u, name=fname,iostat=err)
                if (err==0) then
                    write(error_unit,*) "ERROR in FSON in file "&
                        &//trim(fname)//" : "
                    write(error_unit,*)  msg
                    close(u)
                else
                    write(error_unit,*) "ERROR in FSON"
                    write(error_unit,*)  msg
                    write(error_unit,*)  "FILE NAME AND UNIT ARE UNKNOWN"
                endif
            else
                write(error_unit,*) "ERROR in FSON: ", msg
            endif
        elseif (allocated(current_file)) then
            write(error_unit,*) "ERROR in FSON in file "//trim(current_file)//" : "
            write(error_unit,*)  msg
        else 
            write(error_unit,*) "ERROR in FSON: ", msg
        endif

        stop 1 
    end subroutine

    subroutine set_current_file(fname)
        character(len=*),intent(in)::fname
        if (allocated(current_file)) deallocate(current_file)
        current_file=trim(fname)
    end subroutine set_current_file

    subroutine set_error_stop_func(stop_func)
        procedure(call_error_stop), pointer, intent(in) :: stop_func
        error_stop=>stop_func
    endsubroutine
end module fson_value_m
