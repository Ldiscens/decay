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

end module mod_composition