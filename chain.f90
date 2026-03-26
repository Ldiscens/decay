module mod_chain
    use mod_isotope
    use mod_constants
    use mod_composition
    implicit none

    type :: chain
        integer :: isotope_nb = 0
        integer :: isotope_allocated_nb = 0
        type(isotope), dimension(:), allocatable :: isotopes
    end type

    contains

    subroutine print_chain(chain_)
        type(chain), intent(in) :: chain_
        integer :: m
        print *, "isotopes in chain: ", chain_%isotope_nb
        do m=1, chain_%isotope_nb
            call print_isotope(chain_%isotopes(m))
        end do
    end subroutine print_chain

    subroutine reallocate_chain(chain_)
        ! increase allocated isotopes array size by 5
        type(chain), intent(inout) :: chain_
        type(isotope), dimension(:), allocatable :: n_isotopes
        integer :: new_size

        new_size = chain_%isotope_allocated_nb + 5
        if (chain_%isotope_nb == 0) then
            allocate(chain_%isotopes(new_size))
        else
            allocate(n_isotopes(new_size))
            n_isotopes(:chain_%isotope_allocated_nb) = chain_%isotopes
            call move_alloc(n_isotopes, chain_%isotopes)
        end if    
        chain_%isotope_allocated_nb = new_size
    end subroutine reallocate_chain

    function iso_is_in_chain(iso, chain_) result (in_chain)
        ! check for presence of iso in chain, return logical
        type(isotope), intent(in) :: iso
        type(chain), intent(in) :: chain_
        logical :: in_chain
        integer :: l

        in_chain = .false.
        if (chain_%isotope_nb == 0) then
            return
        end if
        do l=1, chain_%isotope_nb
            if (trim(chain_%isotopes(l)%name) == trim(iso%name)) then
                in_chain = .true.
                exit
            end if
        end do
    end function iso_is_in_chain

    subroutine add_isotope_to_chain(iso, chain_)
        ! add isotope to chain
        ! increase allocated memory for isotopes array if necessary
        type(isotope), intent(in) :: iso
        type(chain), intent(inout) :: chain_

        if (chain_%isotope_nb == chain_%isotope_allocated_nb) then
            call reallocate_chain(chain_)
        end if

        chain_%isotope_nb = chain_%isotope_nb+1
        chain_%isotopes(chain_%isotope_nb) = iso
    end subroutine add_isotope_to_chain

    subroutine sort_chain_by_zai(chain_)
        ! sort isotopes array by zai
        ! in the process, isotope_allocated_nb become equals to isotope_nb
        ! as it uses a realloc of isotopes
        type(chain), intent(inout) :: chain_

        type(isotope) :: iso
        type(isotope), dimension(:), allocatable :: n_isotopes
        integer :: j, k

        allocate(n_isotopes(chain_%isotope_nb))
        n_isotopes(1) = chain_%isotopes(chain_%isotope_nb)

        do j=1, chain_%isotope_nb-1
            k = 1
            iso = chain_%isotopes(j)
            do while(iso%z > n_isotopes(k)%z .and. k<j+1)
                k = k+1
            end do
            do while(iso%z == n_isotopes(k)%z .and. iso%a > n_isotopes(k)%a .and. k<j+1)
                k = k+1
            end do
            do while(iso%z == n_isotopes(k)%z .and. iso%a == n_isotopes(k)%a .and. iso%i > n_isotopes(k)%i .and. k<j+1)
                k = k+1
            end do
            if (k .ne. j+1) then
                n_isotopes(k+1:j+1) = n_isotopes(k:j)
            end if
            n_isotopes(k) = iso
        end do

        call move_alloc(n_isotopes, chain_%isotopes)
        chain_%isotope_allocated_nb = chain_%isotope_nb
    end subroutine

end module