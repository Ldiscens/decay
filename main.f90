program decay
    ! use mod_tests
    use mod_chain
    use mod_decay_matrix
    implicit none

    ! call test_isotope
    ! call test_composition
    ! call test_chain_construction_from_file

    character(len=100) :: chain_file_path
    type(composition) :: compo_in, compo_out
    real(wp) :: time, threshold

    chain_file_path = "chain.xml"
    time = 3600.0*24*365*10
    threshold = 0.0_wp
    call add_component(compo_in, "Cs137", 1.0e23_wp)

    print *, "compo initiale:"
    call print_composition(compo_in)

    call perform_decay_calculation(compo_in, time, chain_file_path, compo_out, threshold)

    print *, "compo finale:"
    call print_composition(compo_out)

end program decay