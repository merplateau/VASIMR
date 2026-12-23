! POSIX environment adapter; no numerical operations.
module hypic_platform
    use iso_c_binding
    implicit none
    logical, parameter :: posix_host=.true.
contains
    logical function setenvqq(assignment)
        character(len=*),intent(in) :: assignment
        integer :: equals
        integer(c_int) :: status
        interface
            integer(c_int) function c_setenv(name,value,overwrite) bind(C,name='setenv')
                import c_char,c_int
                character(kind=c_char),intent(in) :: name(*),value(*)
                integer(c_int),value :: overwrite
            end function
        end interface
        equals=index(assignment,'=')
        setenvqq=.false.
        if(equals<=1)return
        status=c_setenv(assignment(:equals-1)//c_null_char, &
            trim(assignment(equals+1:))//c_null_char,1_c_int)
        setenvqq=status==0_c_int
    end function
end module hypic_platform
