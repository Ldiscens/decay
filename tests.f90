module mod_tests
    use mod_isotope
    use mod_composition
    use mod_chain
    implicit none

    contains

    subroutine test_isotope
        ! test init from zai and from name
        ! test set_lambda after declaring half_life
        ! test add decay mode
        type(isotope) :: pu238, u234

        call init_isotope_from_zai(pu238, 94, 238, 0)
        pu238%half_life = 87.0*365.0*24.0*3600.0
        call set_lambda(pu238)

        call init_isotope_from_name(u234, "U234")

        call add_decay_mode(pu238, "alpha", "U234", 1.0_wp)
        call add_decay_mode(u234, "alpha", "Th230", 1.0_wp)

        call print_isotope(pu238)
        call print_isotope(u234)
    end subroutine test_isotope

    subroutine test_composition
        ! test composition declaration
        ! test reallocation of memory with 6th component
        type(composition) :: compo

        call add_component(compo, "U238", 1.0e24_wp)
        call add_component(compo, "Pu239", 1.0e23_wp)
        call add_component(compo, "H1", 1.0e12_wp)
        call add_component(compo, "H2", 1.0e10_wp)
        call add_component(compo, "H3", 1.0e11_wp)
        call add_component(compo, "He4", 1.0e15_wp)

        call print_composition(compo)

    end subroutine test_composition

    subroutine test_chain_construction_from_file
        character(len=100) :: chain_file_path
        type(composition) :: compo
        type(chain) :: chain_

        call add_component(compo, "U238", 1.0_wp)
        chain_file_path = "chain.xml"

        call build_chain(chain_, compo, chain_file_path)
        call sort_chain_by_zai(chain_)
        call print_chain(chain_)
    end subroutine test_chain_construction_from_file

    subroutine test_read_write_compo_file
        type(composition) :: compo_in, compo_out
        character(len=20) :: file_in = "compo_in_test.txt"
        character(len=20) :: file_out = "compo_out_test.txt"
        integer :: i

        call load_composition(compo_in, file_in)
        call print_composition(compo_in)

        do i=1, compo_in%isotope_nb
            call add_component(compo_out, compo_in%isotopes(i), compo_in%quantities(i))
        end do
        call add_component(compo_out, "Pu239", 1.0e19_wp)
        call print_composition(compo_out)

        call export_composition(compo_out, file_out)
    end subroutine test_read_write_compo_file

end module