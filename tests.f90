module mod_tests
    use mod_isotope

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

        call add_decay_mode(pu238, "alpha", "U234", 1.0)
        call add_decay_mode(u234, "alpha", "Th230", 1.0)

        call print_isotope(pu238)
        call print_isotope(u234)
    end subroutine test_isotope

end module