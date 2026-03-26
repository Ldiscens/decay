module mod_isotope
    use mod_constants, wp=>dp
    use mod_utils
    implicit none
    
    type :: isotope
        character(10) :: name
        integer :: z, a, i
        real(wp) :: half_life = 0.0
        real(wp) :: lambda = 0.0
        integer :: decay_mode_nb = 0
        character(10), dimension(5) :: decay_modes
        character(10), dimension(5) :: decay_products
        real(wp), dimension(5) :: branching_ratios
    end type

    contains

    subroutine print_isotope(iso)
        type(isotope), intent(in) :: iso
        integer :: i

        ! print *, trim(iso%name), " (", iso%z, ", ", iso%a, ", ", iso%i, ")"
        print "(A,A,I3,A,I3,A,I1,A)", trim(iso%name), " (", iso%z, ", ", iso%a, ", ", iso%i, ")"
        print "(A,ES11.5,A,ES11.5)", "Half-time [s] = ", iso%half_life, " - Lambda [/s] = ", iso%lambda
        if (iso%decay_mode_nb > 0) then
            print "(A,I1,A)", "Decay (", iso%decay_mode_nb," options):"
            do i=1, iso%decay_mode_nb
                print "(A,A10,A,A10,A,ES11.5,A)", char(9), trim(iso%decay_modes(i)), " -> ", trim(iso%decay_products(i)), " (BR: ", iso%branching_ratios(i), ")"
            end do
        end if
    end subroutine print_isotope

    subroutine init_isotope_from_zai(iso, z_, a_, i_)
        ! verify z,a,i and set name from z,a,i
        type(isotope), intent(inout) :: iso
        integer, intent(in) :: z_, a_, i_
        integer :: error_code

        call verify_zai(z_, a_, i_, error_code)
        if (error_code == 0) then
            iso%z = z_
            iso%a = a_
            iso%i = i_
            call name_from_zai(z_, a_, i_, iso%name)
        else
            stop
        end if
    end subroutine init_isotope_from_zai

    subroutine init_isotope_from_name(iso, name)
        ! get z,a,i from name, verify and set them
        type(isotope), intent(inout) :: iso
        character(len=*), intent(in) :: name
        integer :: z_, a_, i_
        integer :: error_code

        call zai_from_name(name, z_, a_, i_)
        call verify_zai(z_, a_, i_, error_code)
        iso%name = name
        if (error_code == 0) then
            iso%z = z_
            iso%a = a_
            iso%i = i_
        else
            stop
        end if
    end subroutine init_isotope_from_name

    subroutine set_lambda(iso)
        ! set lambda assuming half_life was defined
        ! if stable: enforce half_life = lambda = 0.0
        type(isotope), intent(inout) :: iso

        if (iso%half_life .ne. 0.0) then
            iso%lambda = log(2.0) / iso%half_life
        else
            iso%lambda = 0.0
        end if
    end subroutine set_lambda

    subroutine add_decay_mode(iso, decay_mode, decay_product, branching_ratio)
        ! add a decay mode to isotope with mode, product and br
        ! ex: pu238, "alpha", "U234", 1.0
        type(isotope), intent(inout) :: iso
        character(len=*), intent(in) :: decay_mode, decay_product
        real(wp), intent(in) :: branching_ratio

        if (iso%decay_mode_nb == 5) then
            print *, "cannot add another decay mode for ", iso%name, ": 5 already"
            call print_isotope(iso)
            return
        end if

        iso%decay_mode_nb = iso%decay_mode_nb + 1
        iso%decay_modes(iso%decay_mode_nb) = decay_mode
        iso%decay_products(iso%decay_mode_nb) = decay_product
        iso%branching_ratios(iso%decay_mode_nb) = branching_ratio
    end subroutine add_decay_mode

end module