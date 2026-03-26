module mod_chain
    use mod_isotope
    use mod_constants
    use mod_composition
    use mod_chain_file_handler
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
        print *, "========================================================"
        print *, chain_%isotope_nb, " isotopes in chain"
        do m=1, chain_%isotope_nb
            call print_isotope(chain_%isotopes(m))
        end do
        print *, "========================================================"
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

    recursive subroutine recursive_addition_isotope(iso, chain_, opened_chain_file)
        ! if iso not in chain, add it
        ! if iso has decay mode and products, try to add then too with recursive call
        ! assume chain file is already opened to opened_chain_file
        type(isotope) :: iso, iso2
        type(chain), intent(inout) :: chain_
        integer, intent(in) :: opened_chain_file

        integer :: l2

        if (.not. iso_is_in_chain(iso, chain_)) then
            call add_isotope_to_chain(iso, chain_)
            if (iso%decay_mode_nb>0) then
                do l2=1, iso%decay_mode_nb
                    iso2 = build_isotope_from_chain_file(iso%decay_products(l2), opened_chain_file)
                    call recursive_addition_isotope(iso2, chain_, opened_chain_file)
                end do
            end if
        end if
    end subroutine recursive_addition_isotope

    subroutine build_chain(chain_, composition_, chain_file_path)
        ! build decay chain from a composition and a chain file
        type(chain), intent(inout) :: chain_
        type(composition), intent(in) :: composition_
        character(len=*), intent(in) :: chain_file_path
        
        integer :: opened_chain_file = 10
        type(isotope) :: iso
        integer :: k, ios

        open(unit=opened_chain_file, file=chain_file_path, iostat=ios, status="old", action="read")
        if (ios .ne. 0) then 
            stop "Error opening chain file"
        else
            print *, "file [", trim(chain_file_path), "] opened"
        end if

        do k=1, composition_%isotope_nb
            iso = build_isotope_from_chain_file(composition_%isotopes(k), opened_chain_file)
            call recursive_addition_isotope(iso, chain_, opened_chain_file)
        end do
        close(opened_chain_file)
        print *, "file [", trim(chain_file_path), "] closed"
    end subroutine build_chain

end module