module mod_utils
    use mod_constants
    implicit none

    contains

    function symb_from_z(z) result (symb)
        ! use SYMBOLS array from mod_constants to get symb (ex: Li) from z (ex: 3)
        ! stop program if z has no symbol
        integer, intent(in) :: z
        character(len=2) :: symb

        if (z>0 .and. z<119) then
            write(symb, "(A)") SYMBOLS(z)
        else
            print *, "Z = [", z, "] has no symbol"
            stop
        end if
    end function symb_from_z

    function z_from_symb(symb) result (z)
        ! parse SYMBOLS array from mod_constants to get z (ex: 3) from symb (ex: Li)
        ! stop program if symb has no associated z
        integer:: z, i
        character(len=*), intent(in) :: symb

        z = 0
        do i=1, 119
            if (trim(SYMBOLS(i)) == trim(symb)) then
                z = i
                exit
            end if
        end do

        if (z == 0) then
            print *, "symbol [", symb, "] has no associated z"
            stop
        end if
    end function z_from_symb

    subroutine verify_zai(z, a, i, error_code)
        ! check 0 < z < 120, 1 < a < 300, 0 <= i < 10
        ! set error_code from 0 (correct) to 111(all incorrect)
        ! ex: 101 means z and i are incorrect, 11 means a and i are incorrect etc
        integer, intent(in) :: z, a, i
        integer :: error_code

        error_code = 0
        if (z>119 .or. z<0) then
            print *, "isotope must have z between 0 and 119, ", z, " is invalid"
            error_code = error_code + 100
        end if

        if (a>300 .or. a<1) then
            print *, "isotope must have a between 0 and 300, ", a, " is invalid"
            error_code = error_code + 10
        end if

        if (i>9 .or. i<0) then
            print *, "isotope must have a between 0 and 300, ", i, " is invalid"
            error_code = error_code + 1
        end if
    end subroutine verify_zai

    subroutine name_from_zai(z, a, i, name)
        ! set name from z,a,i, openmc equivalent
        ! ex: 95,242,1 -> "Am242_m1"
        ! stop program if z,a or i are incorrect
        integer, intent(in) :: z, a, i
        integer :: error_code
        character(len=*), intent(out) :: name
        character(len=2) :: symb

        call verify_zai(z, a, i, error_code)
        if (error_code .ne. 0) then
            stop
        end if

        symb = symb_from_z(z)
        if (i==0) then
            write(name, "(A,I0)") symb, a
        else
            write(name, "(A,I0,A,I0)") symb, a, "_m", i
        end if
    end subroutine name_from_zai

    subroutine zai_from_name(name, z, a, i)
        ! extract z,a,i from name, openmc equivalent
        ! ex: "Am242_m1" -> 95,242,1
        ! stop program if fails
        character(len=*), intent(in) :: name
        integer, intent(out) :: z, a, i

        integer :: presence_of_underscore, position_of_underscore
        integer :: presence_of_m, position_of_m
        integer :: cursor_pos

        integer :: mult_i, buffer_i, mult_a, buffer_a

        presence_of_underscore = 0
        position_of_underscore = 0
        presence_of_m = 0
        position_of_m = 0
        cursor_pos = 1
        z = 0
        a = 0
        i = 0

        if (len_trim(name) > 10) then
            print *, name, " exceeds 10 characters and is invalid"
            stop
        end if

        do while (cursor_pos < len_trim(name))
            if (name(cursor_pos:cursor_pos) == '_') then
                presence_of_underscore = presence_of_underscore + 1
                position_of_underscore = cursor_pos
            end if

            if (name(cursor_pos:cursor_pos) == 'm') then
                presence_of_m = presence_of_m + 1
                position_of_m = cursor_pos
            end if

            cursor_pos = cursor_pos+1
        end do

        if (presence_of_underscore > 1) then
            print *, "invalid name"
            stop
        end if

        ! presence of metastable
        if (presence_of_underscore == 1 .and. presence_of_m>0 .and. position_of_m == position_of_underscore+1) then
            mult_i = 1
            do while(name(cursor_pos:cursor_pos) .ne. 'm')
                if (mult_i > 10) then
                    print *, name, " - metastable cannot exceed 99"
                    stop
                end if

                read(name(cursor_pos:cursor_pos), "(I1)") buffer_i
                i = mult_i * buffer_i + i
                mult_i = mult_i * 10
                cursor_pos = cursor_pos - 1
            end do
            cursor_pos = cursor_pos - 2
        end if

        mult_a = 1
        do while(cursor_pos > 1 .and. mult_a < 1000)
            buffer_a = ichar(name(cursor_pos:cursor_pos)) - ichar('0')
            if (buffer_a >=0 .and. buffer_a < 10) then
                a = mult_a*buffer_a + a
                mult_a = mult_a * 10
                cursor_pos = cursor_pos - 1
            else
                exit
            end if
        end do
        if (a == 0) then
            print *, "error reading A for ", name
            stop
        end if

        if (cursor_pos == 1 .or. cursor_pos == 2) then
            z = z_from_symb(name(1:cursor_pos))
        else
            print *, "error reading Z for ", name
            stop
        end if
    end subroutine zai_from_name

    function factorial(n) result (res)
        integer, intent(in) :: n
        integer :: res
        
        integer :: i
        res = 1
        do i=1, n
            res = res * i
        end do
    end function factorial

end module