module mod_chain_file_handler
    use mod_isotope
    implicit none

    contains
    ! all these subroutines assume chain file with openmc xml formatting

    subroutine find_isotope_line(iso_name, opened_chain_file, line, line_number)
        ! find line containing nuclide name="iso_name"
        ! assume already opened chain file in integer opened_chain_file
        ! store this line in line argument and the line number to line_number
        ! stop program if iso_name has no entry in the file
        character(len=*), intent(in) :: iso_name
        integer, intent(in) :: opened_chain_file
        character(200), intent(inout) :: line
        integer, intent(out) :: line_number
        logical :: correct_line
        character(50) :: target_content
        integer :: ios

        target_content = "nuclide name="//achar(34)//trim(iso_name)//achar(34)
        !print *, "target_content for iso ", trim(iso_name), " is [", trim(target_content), "]"

        rewind(opened_chain_file)
        correct_line = .false.
        line_number = 0

        do while (.not. correct_line)
            read(opened_chain_file, "(A)", iostat=ios) line
            line_number = line_number + 1
            
            if (ios .ne. 0) then
                print *, "reached end of file at line", line_number
                exit
            end if

            if (index(line, trim(target_content)) .ne. 0) then
                correct_line = .true.
                exit
            end if
        end do

        if (.not. correct_line) then ! isotope not in chain file
            print *, iso_name, " was not found in chain file or detection process failed"
            stop
        end if
    end subroutine find_isotope_line

    subroutine find_quote_positions(line, quote_indices)
        ! find all positions of symbol " in line
        ! used to extract quoted content in other subroutine
        character(len=*), intent(in) :: line
        integer, dimension(*), intent(out) :: quote_indices
        integer :: i, quote_nb

        quote_nb = 0
        do i=1, len_trim(line)-1
            if (line(i:i) == '"') then
                quote_nb = quote_nb + 1
                quote_indices(quote_nb) = i
            end if
        end do
    end subroutine find_quote_positions

    function find_content_in_quotes(line, target_content, quote_indices) result (substring)
        ! look for target_content in line, and extract the content inside " symbol that follows as string
        ! if target_content does not exist, return empty string
        character(len=*), intent(in) :: line
        character(len=*), intent(in) :: target_content
        integer, dimension(*), intent(out) :: quote_indices
        character(len=20) :: substring
        integer :: indx, i

        substring = ""
        indx = index(line, trim(target_content))
        if (indx == 0) then
            !print *, target_content, " not find in quotes for ", line
            return
        end if

        do i=1, 12
            if (quote_indices(i) > indx) then
                read(line(quote_indices(i)+1:quote_indices(i+1)-1), *) substring
                exit
            end if
        end do
    end function find_content_in_quotes

    function build_isotope_from_chain_file(iso_name, opened_chain_file) result (iso)
        ! create isotope from content found in chain file related to iso_name
        ! assume chain file is already opened to opened_chain_file
        ! if no half_life found, assume stable
        ! if half_life is found, look for decay modes and products and add them
        character(len=*), intent(in) :: iso_name
        integer, intent(in) :: opened_chain_file
        type(isotope) :: iso

        character(200) :: line
        character(20) :: substring
        integer :: line_number
        integer, dimension(12) :: quote_indices = 0
        integer :: decay_mode_nb, j, ios2
        real(wp) :: branching_ratio
        character(20) :: decay_mode, decay_product, branching_ratio_str

        call find_isotope_line(iso_name, opened_chain_file, line, line_number)
        call find_quote_positions(line, quote_indices)

        call init_isotope_from_name(iso, iso_name)

        substring = find_content_in_quotes(line, "half_life", quote_indices)
        if (len_trim(substring) > 1) then 
            read(substring, *) iso%half_life
        else
            iso%half_life = 0.0
        end if
        call set_lambda(iso)

        if (iso%half_life > 0.0) then
            substring = find_content_in_quotes(line, "decay_modes", quote_indices)
            read(substring, *) decay_mode_nb

            do j=1, decay_mode_nb
                read(opened_chain_file, "(A)", iostat=ios2) line
                quote_indices = 0
                call find_quote_positions(line, quote_indices)
                decay_mode = find_content_in_quotes(line, "decay type", quote_indices)
                decay_product = find_content_in_quotes(line, "target", quote_indices)
                branching_ratio_str = find_content_in_quotes(line, "branching_ratio", quote_indices)
                read(branching_ratio_str, *) branching_ratio
                call add_decay_mode(iso, trim(decay_mode), trim(decay_product), branching_ratio)
            end do
        end if
    end function build_isotope_from_chain_file

end module