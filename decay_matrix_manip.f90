module mod_decay_matrix
    use mod_chain
    use mod_utils, only: factorial
    implicit none

    contains

    subroutine create_decay_matrix(chain_, matrix)
        ! create decay matrix from chain
        type(chain), intent(in) :: chain_
        real(wp), dimension(chain_%isotope_nb, chain_%isotope_nb) :: matrix

        integer :: i, j, dmn
        type(isotope) :: iso

        matrix(:,:) = 0.0
        do i=1, chain_%isotope_nb
            iso = chain_%isotopes(i)
            if (iso%half_life .ne. 0.0) then
                matrix(i,i) = matrix(i,i) - iso%lambda
                ! print *, "set diagonal ", i, " to ", matrix(i,i)
            end if
            if (iso%decay_mode_nb > 0) then
                do dmn=1, iso%decay_mode_nb
                    do j=1, chain_%isotope_nb
                        if (trim(iso%decay_products(dmn)) == trim(chain_%isotopes(j)%name)) then
                            matrix(j,i) = matrix(j,i) + iso%branching_ratios(dmn)*iso%lambda
                            ! print *, "set (", j, ",", i, ") to", matrix(j,i)
                        end if
                    end do
                end do
            end if
        end do
    end subroutine create_decay_matrix

    subroutine export_matrix(matrix, mat_file_name)
        real(wp), dimension(:,:) :: matrix
        character(len=*), intent(in) :: mat_file_name
        integer :: mat_file = 11, ios
        integer :: mat_dim, i
        mat_dim = size(matrix(:,1))

        open(unit=mat_file, file=mat_file_name, iostat=ios, status="replace", action="write")
        if (ios .ne. 0) then 
            stop "Error opening matrix file"
        else
            print *, "file [", mat_file_name, "] opened"
        end if

        do i=1, mat_dim
            ! print *, matrix(i, :)
            write(mat_file, *) matrix(i, :)
        end do
        close(mat_file)
        print *, "file [", mat_file_name, "] closed"
    end subroutine export_matrix

    subroutine load_decay_matrix(file_path, mat, line_nb)
        ! load matrix from file
        ! assume matrix dimension = line nb
        character(len=*), intent(in) :: file_path
        real(wp), dimension(:,:), allocatable :: mat

        integer :: mat_file, ios, line_nb, i
        character(500) :: line

        mat_file = 11
        open(unit=mat_file, file=file_path, iostat=ios, status="old", action="read")
        if (ios .ne. 0) then 
            stop "Error opening matrix file"
        else
            print *, "file [", file_path, "] opened"
        end if

        do line_nb=0, 500
            read(mat_file, "(A)", iostat=ios) line
            if (ios .ne. 0) exit
        end do
        if (line_nb == 500) then
            print *, "matrix cannot exceed 500 lines"
            stop
        end if
        rewind(mat_file)

        allocate(mat(line_nb, line_nb))
        do i=1, line_nb
            read(mat_file, *) mat(i,:)
        end do
        close(mat_file)
        print *, "file [", file_path, "] closed"
    end subroutine load_decay_matrix

    subroutine create_compo_vector(compo, chain_, compo_vector)
        ! create a vector from a composition and an ordered chain to match decay matrix coeffs
        ! if long chain and small composition, most of the vector will be 0.0
        type(composition), intent(in) :: compo
        type(chain), intent(in) :: chain_
        real(wp), dimension(:), allocatable :: compo_vector

        integer :: i, j

        allocate(compo_vector(chain_%isotope_nb))
        do i=1, chain_%isotope_nb
            compo_vector(i) = 0.0
            do j=1, compo%isotope_nb
                if (trim(chain_%isotopes(i)%name) == trim(compo%isotopes(j))) then
                    compo_vector(i) = compo%quantities(j)
                    exit
                end if
            end do
        end do
    end subroutine create_compo_vector

    subroutine get_compo_from_vector(compo_vector, chain_, threshold, compo)
        ! from ordered composition vector and chain, recreate composition
        ! only components having value exceeding threshold will be considered
        real(wp), dimension(:) :: compo_vector
        type(chain), intent(in) :: chain_
        real(wp), intent(in) :: threshold
        type(composition), intent(out) :: compo

        integer :: i
        do i=1, chain_%isotope_nb
            if (compo_vector(i) > threshold) then
                call add_component(compo, chain_%isotopes(i)%name, compo_vector(i))
            end if
        end do
    end subroutine get_compo_from_vector

    subroutine compute_composition_evolution(mat, time, rank, initial_compo_vector, final_compo_vector)
        ! solve bateman equations to get final_compo_vector from initial_compo_vector
        ! matrix exponent is approximated by series
        ! rank indicates the approximation used for matrix exponent
        real(wp), dimension(:,:) :: mat
        real(wp), dimension(:) :: initial_compo_vector
        real(wp), intent(in) :: time
        integer, intent(in) :: rank

        real(wp), dimension(:,:), allocatable :: mat_t, buffer_mat_t
        real(wp), dimension(:), allocatable :: final_compo_vector
        integer :: i

        allocate(mat_t(size(initial_compo_vector), size(initial_compo_vector)))
        allocate(buffer_mat_t(size(initial_compo_vector), size(initial_compo_vector)))
        allocate(final_compo_vector(size(initial_compo_vector)))

        final_compo_vector = initial_compo_vector
        mat_t = mat * time
        buffer_mat_t = mat_t
        do i=1, rank
            if (i>1) then
                buffer_mat_t = matmul(buffer_mat_t, mat)
            end if
            final_compo_vector = final_compo_vector + (1.0/real(factorial(i))) * matmul(buffer_mat_t, initial_compo_vector)
        end do
    end subroutine

    subroutine perform_decay_calculation(compo_in, time, chain_file_path, compo_out, threshold)
        ! create chain for compo_in
        ! create adequate decay matrix
        ! export the matrix
        ! perform decay calculation
        ! reform compo_out from computed compo vector and threshold 
        type(composition), intent(in) :: compo_in
        real(wp), intent(in) :: time
        character(len=100), intent(in) :: chain_file_path
        type(composition), intent(out) :: compo_out
        real(wp), intent(in) :: threshold

        type(chain) :: chain_
        character(10) :: mat_file_name = "matrix.txt"
        real(wp), dimension(:,:), allocatable :: mat
        real(wp), dimension(:), allocatable :: initial_vector, final_vector

        call build_chain(chain_, compo_in, chain_file_path)
        call sort_chain_by_zai(chain_)

        allocate(mat(chain_%isotope_nb, chain_%isotope_nb))
        call create_decay_matrix(chain_, mat)
        call export_matrix(mat, mat_file_name)

        call create_compo_vector(compo_in, chain_, initial_vector)
        call compute_composition_evolution(mat, time, 3, initial_vector, final_vector)
        call get_compo_from_vector(final_vector, chain_, threshold, compo_out)
    end subroutine perform_decay_calculation

end module