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

!     
! File:   string.f95
! Author: josephalevin
!
! Created on March 7, 2012, 7:40 PM
!
! Current modification was done by Mikhail Kruglyakov (m.kruglyakov@gmail.com) for the sake of
! 1)Strict compatibilty with  Fortan 2003 standard
! 2)Independency of compiler
! 3)Building without any warnings in case of -Wall -Wextra -Wpedantic
! Modified on August 15, 2019


module fson_string_m
    implicit none
    private

    public :: fson_string, fson_string_create, fson_string_destroy, fson_string_length, fson_string_append !, fson_string_clear 
    public :: fson_string_equals, fson_string_copy
    public :: convert2string, convert4output

    integer, parameter :: BLOCK_SIZE = 32

    type :: fson_string
        integer :: buff_len=-1, str_len=-1
        character(len=:), allocatable :: string
    end type fson_string

    interface fson_string_append
        module procedure append_chars, append_string
    end interface fson_string_append

    interface fson_string_copy
        module procedure copy_chars
    end interface fson_string_copy

    interface fson_string_equals
        module procedure equals_string
    end interface fson_string_equals
    
    interface fson_string_length
        module procedure string_length
    end interface fson_string_length

contains

    !
    ! FSON STRING CREATE
    !
    function fson_string_create(chars) result(new)
        character(len=*), optional, intent(in) :: chars
        type(fson_string), pointer :: new

        allocate(new)
        allocate(character(len=BLOCK_SIZE)::new%string)
        new%buff_len=BLOCK_SIZE
        new%str_len=0      
        new%string=""  
        ! append chars if available
        if(present(chars)) then
            call append_chars(new, chars)
        end if

    end function fson_string_create
    
    !
    ! FSON STRING DESTROY
    !
    subroutine fson_string_destroy(this)

      type(fson_string), pointer, intent(inout) :: this

      if (associated(this)) then

         if (allocated(this%string)) deallocate(this%string)   
         deallocate(this)
         nullify (this)

      end if

    end subroutine fson_string_destroy



    !
    ! APPEND_STRING
    !
    subroutine append_string(str1, str2)
        type(fson_string), pointer, intent(in) :: str1, str2

        if (associated(str2)) then
            if (allocated(str2%string)) call append_chars(str1,&
                str2%string(1:str2%str_len))
        endif


    end subroutine append_string

    !
    ! APPEND_CHARS
    !
    subroutine append_chars(str, c)
        type(fson_string), pointer, intent(in) :: str
        character (len = *), intent(in) :: c
        character (len=:) , allocatable ::tmp
        integer :: length
        length = len(c)

        if (str%str_len+length <str%buff_len) then
            str%string(str%str_len+1:str%str_len+length)=c
            str%str_len=str%str_len+length
        else
            ALLOCATE(character(len=str%str_len+length) :: tmp)
            tmp(1:str%str_len)=str%string(1:str%str_len)
            tmp(str%str_len+1:str%str_len+length)=c
            DEALLOCATE(str%string)
            str%buff_len=MAX(2*str%buff_len, str%buff_len+length+BLOCK_SIZE)

            ALLOCATE(character(len=str%buff_len) ::str%string)
            str%str_len=str%str_len+length
            str%string(1:str%str_len)=tmp
            
        endif
    end subroutine append_chars

    !

    !
    ! COPY CHARS
    !
    subroutine copy_chars(this, to)
        type(fson_string), pointer :: this
        character(len = :), allocatable, intent(inout) :: to
        
        if (allocated(to)) deallocate(to)
        allocate(character(len=this%str_len)::to)

        to=this%string(1:this%str_len)

    end subroutine copy_chars

    function convert2string(this) result(to)
        type(fson_string), pointer,intent(in) :: this
        character(len = :), allocatable  :: to
        integer :: length
        
        length = string_length(this)
        allocate(character(len=length)::to)

        allocate(character(len=this%str_len)::to)


        to=this%string(1:this%str_len)
      end function convert2string

    function convert4output(this) result(to)
        type(fson_string), pointer,intent(in) :: this
        character(len = :), allocatable  :: to
        character(len = :), allocatable  :: tmp
        integer :: length,j, i
        character::c
        
        length = string_length(this)
        allocate(character(len=2*length)::tmp)
        j=1
        do i = 1, length
            c=get_char_at(this, i)
            select case (c)
                case ('"')
                        tmp(j:j+1)='\"'
                        j=j+2
                case ('\')
                        tmp(j:j+1)="\\"
                        j=j+2
               case default 
                        tmp(j:j)=c
                        j=j+1
                endselect
        end do
        allocate(character(len=j-1)::to)
        to=tmp(1:j-1)

        deallocate(tmp)
      end function convert4output

    !
    ! CLEAR
    !
    subroutine string_clear(this)
        type(fson_string), pointer, intent(in) :: this
        this%buff_len=-1
        this%str_len=-1
        deallocate(this%string)

    end subroutine string_clear

    !
    ! SIZE    
    !
    integer function string_length(str) result(res)
        type(fson_string), pointer, intent(in) :: str
        if ( .not. associated (str) ) then
                res=0
                return
        endif
        res = str%str_len

!        end if

    end function string_length


    !
    ! GET CHAR AT
    !
    character function get_char_at(this, i) result(c)
        type(fson_string), pointer, intent(in) :: this
        integer, intent(in) :: i

        c = this % string(i:i)

    end function get_char_at

    !
    ! EQUALS STRING
    !
    logical function equals_string(this, other) result(equals)
        type(fson_string), pointer, intent(in) :: this, other
        equals = .false.

        if (associated(this) .and. associated(other)) then
            equals= this%string(1:this%str_len) == other%string(1:other%str_len)
        endif
        
        
    end function equals_string

end module fson_string_m
