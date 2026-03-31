module mod_composition
    use mod_isotope
    implicit none

    type :: composition
        integer :: isotope_nb = 0
        integer :: isotope_allocated_nb = 0
        character(len=10), dimension(:), allocatable :: isotopes
        real(wp), dimension(:), allocatable :: quantities
    end type

    contains 

    subroutine add_component(composition_, iso_name, quantity)
        ! add a component in form of isotope name and associated quantity (atoms)
        type(composition), intent(inout) :: composition_
        character(len=*), intent(in) :: iso_name
        real(wp), intent(in) :: quantity
        integer :: iso_nb

        if (composition_%isotope_nb == composition_%isotope_allocated_nb) then
            call reallocate_composition(composition_)
        end if

        composition_%isotope_nb = composition_%isotope_nb + 1
        iso_nb = composition_%isotope_nb
        write(composition_%isotopes(iso_nb), "(A)") iso_name
        composition_%quantities(iso_nb) = quantity

    end subroutine add_component

    subroutine reallocate_composition(composition_)
        ! increase allocated size by 5 for composition
        type(composition), intent(inout) :: composition_
        character(len=10), dimension(:), allocatable :: n_isotopes
        real(wp), dimension(:), allocatable :: n_quantities
        
        integer :: new_size

        new_size = composition_%isotope_allocated_nb + 5
        if (composition_%isotope_nb == 0) then
            allocate(composition_%isotopes(new_size))
            allocate(composition_%quantities(new_size))
        else
            allocate(n_isotopes(new_size))
            allocate(n_quantities(new_size))
            n_isotopes(:composition_%isotope_allocated_nb) = composition_%isotopes
            n_quantities(:composition_%isotope_allocated_nb) = composition_%quantities
            call move_alloc(n_isotopes, composition_%isotopes)
            call move_alloc(n_quantities, composition_%quantities)
        end if
        composition_%isotope_allocated_nb = new_size
    end subroutine reallocate_composition

    subroutine print_composition(composition_)
        type(composition), intent(in) :: composition_
        integer :: i

        print *, "Composition:"
        if (composition_%isotope_nb > 0) then
            do i=1, composition_%isotope_nb
                print "(A,A10,A,ES11.5)", char(9), trim(composition_%isotopes(i)), ": ", composition_%quantities(i)
            end do
        end if
    end subroutine print_composition

    subroutine export_composition(compo, file_path)
        type(composition), intent(in) :: compo
        character(len=*), intent(in) :: file_path

        integer :: opened_file, ios, i
        opened_file = 12

        open(unit=opened_file, file=file_path, iostat=ios, status="replace", action="write")
        if (ios .ne. 0) then 
            stop "Error opening composition file"
        else
            print *, "file [", trim(file_path), "] opened"
        end if

        do i=1, compo%isotope_nb
            write(opened_file, "(A,A,ES15.9)") trim(compo%isotopes(i)), " ", compo%quantities(i)
        end do

        close(opened_file)
        print *, "file [", trim(file_path), "] closed"
    end subroutine export_composition

    subroutine load_composition(compo, file_path)
        type(composition), intent(inout) :: compo
        character(len=*), intent(in) :: file_path

        integer :: opened_file, ios, i, line_nb, z_, a_, i_, error_code
        character(50) :: line
        character(10) :: iso_name
        real(wp) :: q
        opened_file = 12

        open(unit=opened_file, file=file_path, iostat=ios, status="old", action="read")
        if (ios .ne. 0) then 
            stop "Error opening composition file"
        else
            print *, "file [", trim(file_path), "] opened"
        end if

        do line_nb=0, 500
            read(opened_file, "(A)", iostat=ios) line
            if (ios .ne. 0) exit
        end do
        if (line_nb == 500) then
            print *, "matrix cannot exceed 500 lines"
            stop
        end if
        rewind(opened_file)

        do i=1, line_nb
            read(opened_file, *) iso_name, q
            call zai_from_name(iso_name, z_, a_, i_)
            call verify_zai(z_, a_, i_, error_code)

            if (error_code == 0 .and. q > 0.0) then
                call add_component(compo, iso_name, q)
            else
                print *, "trying to add quantity [", q, "] of ", iso_name, " but failed"
                stop
            end if
        end do

        close(opened_file)
        print *, "file [", trim(file_path), "] closed"
    end subroutine

end module mod_composition