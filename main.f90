program decay
    ! use mod_tests
    use mod_chain
    use mod_decay_matrix
    implicit none

    ! call test_isotope
    ! call test_composition
    ! call test_chain_construction_from_file
    ! call test_read_write_compo_file

    character(len=100) :: chain_file_path
    type(composition) :: compo_in, compo_out
    character(len=20) :: file_in = "compo_in.txt"
    character(len=20) :: file_out = "compo_out.txt"
    real(wp) :: time, threshold

    chain_file_path = "chain.xml"
    time = 3600.0*24*365*10
    threshold = 0.0_wp

    call load_composition(compo_in, file_in)
    print *, "compo initiale:"
    call print_composition(compo_in)

    call perform_decay_calculation(compo_in, time, chain_file_path, compo_out, threshold)

    print *, "compo finale:"
    call print_composition(compo_out)
    call export_composition(compo_out, file_out)

end program decay