module mod_tests
    use mod_isotope

    contains

    subroutine test_isotope
        ! test init from zai and from name
        type(isotope) :: pu238, u234
        
        call init_isotope_from_zai(pu238, 94, 238, 0)
        call init_isotope_from_name(u234, "U234")
        
        call print_isotope(pu238)
        call print_isotope(u234)
    end subroutine test_isotope

end module