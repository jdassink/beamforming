  ! Cross-correlation Trace Stacking (CCTS) analysis
  ! based on "The European Arctic.. A Lab for Seismoacoustic Studies"
  ! by Gibbons et al., SRL. 2015

  ! Author     : Jelle D. Assink
  ! Date       : November 2010
 
  module mod_ccts
  use string_utility
  use sa_array
  implicit none

  contains 

  subroutine get_cmd_parameters(n_instr,tbinsize,overlap,oversampling,s_grid,r,file_format,timeseries, &
  &                            write_beam,sponge_factor,sponge_n)
    integer i, n_instr, overlap, iargc, oversampling, n_args, sponge_n
    logical write_beam
    double precision sponge_factor
    double precision tbinsize
    character(40), allocatable, dimension (:) :: timeseries
    character(40) coordinates, file_format, dummy
    double precision, allocatable, dimension(:,:) :: r

    type(Slowness) :: s_grid

    call getarg(1, dummy)
    coordinates = dummy
    if (len_trim(coordinates) == 0) then
      call printUsage()
    endif
    call get_coordinates(coordinates,n_instr,r)

    ! Optional last arguments
    n_args        = iargc()
    write_beam    = .true.
    sponge_factor = 0.
    sponge_n      = sponge_n_default
    do while (n_args > 13)
      call getarg(n_args, dummy)
      if (dummy == '--no-bestbeam') then
        write_beam = .false.
      elseif (.not. sponge_option(dummy,sponge_factor,sponge_n)) then
        exit
      endif
      n_args = n_args - 1
    end do

    if (n_args .ne. 13 + n_instr) then
      deallocate(r)
      deallocate(timeseries)
      call printUsage()
    endif            
    call getarg(2, dummy)
    read(dummy,*) tbinsize
    call getarg(3, dummy)
    read(dummy,*) overlap
    call getarg(4, dummy)
    read(dummy,*) oversampling
    call getarg(5, dummy)
    read(dummy,*) s_grid%bearing_min
    call getarg(6, dummy)
    read(dummy,*) s_grid%bearing_max
    call getarg(7, dummy)
    read(dummy,*) s_grid%dth
    call getarg(8, dummy)
    read(dummy,*) s_grid%trcvel_min
    call getarg(9, dummy)
    read(dummy,*) s_grid%trcvel_max
    call getarg(10, dummy)
    read(dummy,*) s_grid%dc
    call getarg(11, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%tele_local
    call getarg(12, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%max_all
    call getarg(13, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) file_format
    i = 1
    do while ( i < n_instr+1 )
      call getarg(i+13, timeseries(i) )
      i = i+1
    end do

    if (overlap > 99) then
      write(6,*)  ' '
      write(6,*)  'ERROR: Overlap size cannot exceed 99%'
      write(6,*)  ' - Exiting ...'
      write(6,*)  ' '
      call exit(0)
    endif
  end subroutine


  subroutine printUsage()
    write(6,*) ' '
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    write(6,*) 'Cross-correlation Trace Stacking (CCTS) for ASCII/SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'ccts <coordinate file> <binsize> <overlap> <oversampling>'
    write(6,*) '                  <th_min> <th_max> <dth> <c_min> <c_max> <dc>'
    write(6,*) '                  <tele|local|square> <max|all> <ascii|sac> <files>'
    write(6,*) '                  [--no-bestbeam] [--sponge=<X>] [--sponge-n=<N>]'
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - Sample rate must be provided in the input file'
    write(6,*) ' - max  | all   : toggle between printing full grid or just correlation maximum'
    write(6,*) ' - tele | local : toggle between far or near-field grid'
    write(6,*) ' - square       : regular grid in horizontal slowness. The grid parameters are then'
    write(6,*) '                  <px_min> <px_max> <dpx> <py_min> <py_max> <dpy> in s/m. --sponge is not used.'
    write(6,*) ' - Options, after the input files:'
    write(6,*) '     --no-bestbeam  : do not write bestbeam.sac'
    write(6,*) '     --sponge=<X>   : add beams around the grid, up to X times its largest slowness'
    write(6,*) '                      (X > 1; only used with max).'
    write(6,*) '                      A maximum on the edge of the grid is then valid, unless one of'
    write(6,*) '                      these beams has a higher maximum. Without sponge, windows with'
    write(6,*) '                      the maximum on the edge of the grid are not written.'
    write(6,'(a,i0,a)') '      --sponge-n=<N> : number of these beams along px and py (default ', sponge_n_default, ')'
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'ccts stationtable 10.0 50 2'
    write(6,*) '           0.0 360.0 2.0 300.0 450.0 5.0'
    write(6,*) '           tele max sac DBN*.sac'
    write(6,*) ' '
    write(6,*) ' - CCTS processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 10.0 s, with 50% overlap = 5.0 s'
    write(6,*) ' - Factor 2 frequency domain oversampling'
    write(6,*) ' - The beamforming resolution is 5 m/s and 2 deg.'
    write(6,*) ' - Trace velocity range: 300-450 m/s; bearing range: 0-360 deg.'
    write(6,*) ' - Only one maximum correlation maximum per timebin is printed.'
    write(6,*) ' - Binary SAC input is expected, files DBN*.sac'
    write(6,*) ''
    write(6,*) 'The output file <ccts.dat> format is:'
    write(6,*) ' '    
    write(6,*) '   1. Timebin'
    write(6,*) '   2. Maximum of cross-correlation (CC traces)'
    write(6,*) '   3. Back azimuth   [deg]'
    write(6,*) '   4. Trace velocity [m/s]'
    write(6,*) '   5. Slowness X     [s/m]'
    write(6,*) '   6. Slowness Y     [s/m]'
    write(6,*) '   7. RMS amplitude'
    write(6,*) '   8. Peak-to-peak amplitude'
    write(6,*) '   9. # of instruments used in analysis'
    write(6,*) '  10. Center frequency     [Hz]'
    write(6,*) '  11. Frequency bandwidth  [Hz]'
    write(6,*) '  12. RMS frequency        [Hz]'
    write(6,*) '  13. Fisher-ratio (waveform data)'
    write(6,*) ' '
    write(6,*) ' Bestbeam output is written out as SAC file <bestbeam.sac> (max only)'
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  end module mod_ccts

!--------------------------------------------------------------------------------------
!-------------------------------START OF MAIN PROGRAM----------------------------------
!--------------------------------------------------------------------------------------
  program ccts
    use mod_ccts
    implicit none

    integer   k, n_instr, alloc_samples, alloc_instr
    integer   bin, n_bins, overlap, start_sample, end_sample
    integer   binsize, fbinsize, i, n_pairs, oversampling, zpd
    integer   hop, beam_bin, lag_min, lag_max, sponge_n
    logical   write_beam, valid
    double precision sponge_factor
    double precision tbinsize, fisher, mccm, px, py, bearing, trcvel, prms, p2p, time, fsrate

    type(Slowness) :: s_grid, sponge
    type(Frequency) :: freq
    type(WFHeader) :: header

    double precision, allocatable, dimension(:) :: results
    double precision, allocatable, dimension(:,:) :: r, counts, counts_bin, bestbeam, segment
    double precision, allocatable, dimension(:,:) :: coarray, cc_traces
    character(40), allocatable, dimension (:) :: timeseries
    double precision, allocatable, dimension(:,:) :: cc_cum_sq, grid_results, sponge_results
    real(bk), allocatable, dimension(:,:) :: cc_padded
    character(40) file_format, fid_beam

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(timeseries(alloc_instr))
    allocate(r(alloc_instr,5))

    call get_cmd_parameters(n_instr,tbinsize,overlap,oversampling,s_grid,r,file_format,timeseries, &
  &                         write_beam,sponge_factor,sponge_n)
    if (s_grid%max_all /= 'max') sponge_factor = 0.
    call span_grids(s_grid,sponge_factor,sponge_n,sponge)

    allocate(counts(alloc_samples,n_instr))
    allocate(bestbeam(alloc_samples,1))
    allocate(results(s_grid%n_beams), grid_results(s_grid%n_beams,1))
    if (sponge%n_beams > 0) allocate(sponge_results(sponge%n_beams,1))

    write(6,*) ' '
    write(6,*) ' '
    write(6,*) 'Reading files ...'
    write(6,*) '----------------------------------'
    call get_timeseries(n_instr,file_format,timeseries,alloc_samples,header,counts)

    call get_windows(tbinsize,overlap,header,binsize,hop,n_bins)
    !fbinsize = 2**(nint(log10(1.0*oversampling*binsize)/log10(2.)))
    fbinsize = oversampling*binsize

    if (fbinsize .lt. binsize) then
     fbinsize = binsize
    endif
    fsrate = (1.0*fbinsize/binsize)*header%srate

    n_pairs = 0
    do i=n_instr-1,1,-1
     n_pairs = n_pairs + i
    end do

    allocate(coarray(n_pairs,2))
    call get_co_array(r,n_instr,coarray)

    ! Zeropadding to accomodate beamforming of the cross-correlation traces, for
    ! the largest delay between two sensors
    call sample_lag_range(s_grid,n_pairs,coarray,fsrate,lag_min,lag_max)
    zpd = max(lag_max,-lag_min)


    write(6,*) ''
    write(6,*) ''
    write(6,*) 'Cross-correlation Trace Stacking (CCTS) analysis ...'
    write(6,*) '----------------------------------------------------'
    write(6,*) ''

    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Interpolation factor : ', 1.0*fbinsize/binsize, ' x'
    write(6,'(a32,f8.2,a4)') ' Processing sampling  : ', fsrate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Largest pair delay   : ', zpd/fsrate, ' s'
    if (zpd > fbinsize/2) then
      write(6,*) ''
      write(6,*) 'WARNING: The time bin is shorter than twice the largest delay between two sensors.'
      write(6,*) '         Use longer time bins to find arrivals with that delay.'
    endif

    write(6,*) ''
    call print_grid(s_grid)
    write(6,'(a32,a3)') ' Output type : ', s_grid%max_all

    if (sponge%n_beams > 0) then
      write(6,'(a32,i8,a,f8.5,a)') ' Sponge beams : ', sponge%n_beams, ' up to ', maxval(sponge%px), ' s/m'
      call sample_lag_range(sponge,n_pairs,coarray,fsrate,lag_min,lag_max)
      zpd = max(zpd,lag_max,-lag_min)
    endif

    allocate(counts_bin(binsize,n_instr))
    allocate(cc_traces(fbinsize,n_pairs))

    open (unit=30, file='ccts.dat', status='replace')
    fid_beam = 'bestbeam.sac'

    do bin = 1, n_bins
      start_sample = (bin-1)*hop+1
      end_sample   = start_sample + (binsize-1)
      time         = header%tzero + ((start_sample + end_sample-1) / 2.d0 ) / header%srate

      counts_bin(1:binsize,1:n_instr) = counts(start_sample:end_sample,1:n_instr)
      call window_data(n_instr,binsize,counts_bin)
      call get_cc_traces(counts_bin,binsize,fbinsize,n_instr,cc_traces)

      ! The correlation functions are different for every window, so they are
      ! stacked as a record that consists of one window
      call pad_timeseries(cc_traces,fbinsize,n_pairs,zpd,cc_padded,cc_cum_sq)
      call beamgrid_windows(1,1,fbinsize,fbinsize,fsrate,s_grid,n_pairs,coarray, &
  &                         cc_padded,cc_cum_sq,grid_results)
      results = grid_results(:,1)

      if (s_grid%max_all == 'max') then
        call beamgrid_maximum(results,k)
        px = s_grid%px(k)
        py = s_grid%py(k)

        call beam_segment(counts,header%n_samples,start_sample,binsize,n_instr,header%srate,r,px,py, &
  &                    segment)
        call compute_f_ratio(start_sample,binsize,n_instr,header%srate,segment,r,px,py,fisher)
        ! get_bestbeam stores every (binsize/hop)-th window; also store the first
        ! and last one, so that the best beam covers all windows
        beam_bin = bin
        if (bin == 1 .or. bin == n_bins) beam_bin = 0
        call get_bestbeam(beam_bin,start_sample,header,segment,binsize,n_instr,hop,r,px,py,bestbeam,prms,p2p,freq)

        ! Without sponge, a maximum on the edge of the grid can be the flank of one
        ! outside it. The sponge beams tell if that is the case.
        if (sponge%n_beams > 0) then
         call beamgrid_windows(1,1,fbinsize,fbinsize,fsrate,sponge,n_pairs,coarray, &
  &                            cc_padded,cc_cum_sq,sponge_results)
         valid = results(k) >= maxval(sponge_results)
        else
         valid = .not. on_grid_edge(s_grid,k)
        endif

        call beam_direction(s_grid,k,bearing,trcvel)
        if (valid) write (30,98) time, results(k), bearing, trcvel, px, py,  &
  &                        prms, p2p, n_instr, freq%center, freq%bandwith, freq%rms, fisher
        98 format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f8.2, 1x, e15.8, 1x, e15.8, 1x,   &
  &                        e15.8, 1x, e15.8, 1x, i2, 1x, f8.3, 1x, f8.3, 1x, f8.3, 1x, f10.2)

      elseif (s_grid%max_all == 'all') then
        do k=1,s_grid%n_beams
          call beam_direction(s_grid,k,bearing,trcvel)
          if (is_square(s_grid)) then
            write (30,97) time, results(k), bearing, trcvel, s_grid%px(k), s_grid%py(k), n_instr
            97 format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f8.2, 1x, e15.8, 1x, e15.8, 1x, i2)
          else
            write (30,99) time, results(k), bearing, trcvel, n_instr
            99 format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f8.2, 1x, i2)
          endif
        end do
        write (30,*) ''
      endif
    end do

    if (s_grid%max_all == 'max' .and. write_beam) then
     call write_sac(fid_beam,header,bestbeam)
    endif

    close(30)

    deallocate(r)
    deallocate(timeseries)
    deallocate(counts)
    deallocate(coarray)
    if (.not. is_square(s_grid)) deallocate(s_grid%bearing, s_grid%trcvel)
    deallocate(s_grid%bi)
    deallocate(s_grid%ci)
    deallocate(cc_traces,cc_padded,cc_cum_sq)
    deallocate(counts_bin)
    deallocate(bestbeam)
    deallocate(results,grid_results)

  end program ccts
