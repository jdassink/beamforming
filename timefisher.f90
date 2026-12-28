  ! Time-Domain Fisher Detector with command line parameters
  ! based on "Multiple Signal Correlators", by Melton & Bailey, Geophysics 1957

  ! Author     : Jelle D. Assink (assink@knmi.nl)
  ! Date       : November 2010
 
  module td_fisher
  use string_utility
  use sa_array
  implicit none

  contains 

  subroutine get_cmd_parameters(n_instr,tbinsize,overlap,s_grid,r,file_format,timeseries,write_beam)
    integer i, n_instr, overlap, iargc, n_args
    logical write_beam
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

    ! Optional last argument
    n_args     = iargc()
    write_beam = .true.
    call getarg(n_args, dummy)
    if (dummy == '--no-bestbeam') then
      write_beam = .false.
      n_args     = n_args - 1
    endif

    if (n_args .ne. 12 + n_instr) then
      deallocate(r)
      deallocate(timeseries)
      call printUsage()
    endif             
    call getarg(2, dummy)
    read(dummy,*) tbinsize
    call getarg(3, dummy)
    read(dummy,*) overlap
    call getarg(4, dummy)
    read(dummy,*) s_grid%bearing_min
    call getarg(5, dummy)
    read(dummy,*) s_grid%bearing_max
    call getarg(6, dummy)
    read(dummy,*) s_grid%dth
    call getarg(7, dummy)
    read(dummy,*) s_grid%trcvel_min
    call getarg(8, dummy)
    read(dummy,*) s_grid%trcvel_max
    call getarg(9, dummy)
    read(dummy,*) s_grid%dc
    call getarg(10, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%tele_local
    call getarg(11, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%max_all
    call getarg(12, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) file_format
    i = 1
    do while ( i < n_instr+1 )
      call getarg(i+12, timeseries(i) )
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
    write(6,*) 'Time-domain Fisher detector and beamformer for ASCII/SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'timefisher <coordinate file> <binsize> <overlap>'
    write(6,*) '                  <th_min> <th_max> <dth> <c_min> <c_max> <dc>'
    write(6,*) '                  <tele|local> <max|all> <ascii|sac> <input ASCII/SAC>'
    write(6,*) '                  [--no-bestbeam]'
    write(6,*) ' '
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - Sample rate must be provided in the input file'
    write(6,*) ' - max  | all   : toggle between printing full grid or just Fisher maximum'
    write(6,*) ' - tele | local : toggle between far or near-field grid'
    write(6,*) ' - --no-bestbeam: do not write bestbeam.sac (last argument, optional)'
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'timefisher stations 10.0 50 0.0 360.0 2.0 300.0 450.0 5.0 tele max sac DBN*.sac'
    write(6,*) ' '
    write(6,*) ' - Time-domain Fisher processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 10.0 s, with 50% overlap = 5.0 s'
    write(6,*) ' - The beamforming resolution is 5 m/s and 2 deg.'
    write(6,*) ' - Trace velocity range: 300-450 m/s; bearing range: 0-360 deg.'
    write(6,*) ' - Only one maximum Fisher per timebin is printed.'
    write(6,*) ' - Binary SAC input is expected, files DBN*.sac'
    write(6,*) ''
    write(6,*) ' The output file <timefisher.dat> format is:'
    write(6,*) ' '
    write(6,*) '   1. Timebin'
    write(6,*) '   2. Fisher-ratio'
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
    write(6,*) ' '
    write(6,*) ' Bestbeam output is written out as SAC file <bestbeam.sac> (max only)'
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  end module

!--------------------------------------------------------------------------------------

  program timefisher
    use td_fisher
    implicit none

    integer   k, n_instr, alloc_samples, alloc_instr, ci, bi
    integer   bin, n_bins, binsize, overlap, start_sample, end_sample
    double precision fisher, px, py, bearing, trcvel, prms, p2p, time, tbinsize

    type(Slowness) :: s_grid
    type(Frequency) :: freq
    type(WFHeader) :: header

    integer   bin_1, n_win, max_win, lag_min, lag_max, pad, w, first_bin, last_bin, beam_bin
    double precision, allocatable, dimension(:) :: results
    double precision, allocatable, dimension(:,:) :: r, counts, bestbeam, cum_sq, results_win, segment
    real(bk), allocatable, dimension(:,:) :: x
    character(40), allocatable, dimension (:) :: timeseries
    character(40) file_format, fid_beam
    logical write_beam

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(timeseries(alloc_instr))
    allocate(r(alloc_instr,5))

    call get_cmd_parameters(n_instr,tbinsize,overlap,s_grid,r,file_format,timeseries,write_beam)
    call span_slowness_grid(s_grid)

    allocate(counts(alloc_samples,n_instr))
    allocate(bestbeam(alloc_samples,1))
    allocate(results(s_grid%n_beams))

    write(6,*) ' '
    write(6,*) ' '
    write(6,*) 'Reading files ...'
    write(6,*) '-----------------'
    call get_timeseries(n_instr,file_format,timeseries,alloc_samples,header,counts)

    write(6,*) ''
    write(6,*) ''
    write(6,*) 'Time-domain Fisher beamforming ...'
    write(6,*) '----------------------------------'
    write(6,*) ''

    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,*) ''
    write(6,'(a32,f5.1,a4)') ' Trace velocity resolution : ', s_grid%dc, ' m/s'
    write(6,'(a32,f5.1,a4)') ' Bearing resolution : ', s_grid%dth, ' deg'
    write(6,*) ''

    write(6,'(a32,f8.2,a3,f8.2,a6)') ' Trace velocity domain : [ ', s_grid%trcvel_min, ' - ', s_grid%trcvel_max, ' ] m/s'
    write(6,'(a32,f8.2,a3,f8.2,a6)') ' Bearing domain : [ ', s_grid%bearing_min, ' - ', s_grid%bearing_max, ' ] deg'
    write(6,*) ''
    write(6,'(a32,a3)') ' Output type : ', s_grid%max_all

    open (unit=30, file='timefisher.dat')
    fid_beam = 'bestbeam.sac'
    
    binsize = nint(tbinsize*header%srate)
    overlap = max(1, int(binsize - binsize*overlap/100.))

    ! Use all windows that are within the record. In the first and last ones, the
    ! delayed segments of some sensors can extend beyond it; zeros are used there.
    first_bin = 1
    last_bin  = 0
    if (header%n_samples >= binsize) last_bin = (header%n_samples - binsize)/overlap + 1
    n_bins = last_bin

    if (n_bins < 1) then
      write(6,*) ''
      write(6,*) 'ERROR: Record is shorter than the time bin. Exiting ...'
      write(6,*) ''
      call exit(1)
    endif

    call sample_lag_range(s_grid,n_instr,r,header%srate,lag_min,lag_max)
    pad = max(lag_max,-lag_min)
    write(6,*) ''
    write(6,'(a32,f8.2,a)') ' Largest sensor delay : ', pad/header%srate, &
  &   ' s (windows this close to either end of the record can use zeros)'

    call pad_timeseries(counts,header%n_samples,n_instr,pad,x,cum_sq)

    ! Windows handled per call; caps results_win at roughly 256 MB
    max_win = max(1, min(n_bins, 32000000/s_grid%n_beams))
    allocate(results_win(s_grid%n_beams,max_win))

    do bin_1 = first_bin, last_bin, max_win
     n_win = min(max_win, last_bin - bin_1 + 1)
     call beamgrid_windows(bin_1,n_win,binsize,overlap,header%srate,s_grid,n_instr,r,x,cum_sq,results_win)

     do w = 1, n_win
      bin           = bin_1 + w - 1
      start_sample  = (bin-1)*overlap+1
      end_sample    = start_sample + (binsize-1)
      time          = header%tzero + ((start_sample + end_sample-1) / 2.d0 ) / header%srate

      results       = results_win(:,w)

      if (s_grid%max_all .eq. 'max') then
       call beamgrid_maximum(results,k)
       px = s_grid%px(k)
       py = s_grid%py(k)

       ! get_bestbeam stores every (binsize/overlap)-th window; also store the
       ! first and last one, so that the best beam covers all windows
       beam_bin = bin
       if (bin == first_bin .or. bin == last_bin) beam_bin = 0
       call padded_segment(x,start_sample,binsize,n_instr,pad,segment)
       call get_bestbeam(beam_bin,start_sample,header,segment,binsize,n_instr,overlap,r,px,py,bestbeam,prms,p2p,freq)

       if (.not. on_grid_edge(s_grid,k)) then
        write (30,98) time, results(k), s_grid%bearing(s_grid%bi(k)), &
  &                  s_grid%trcvel(s_grid%ci(k)), px, py, prms, p2p, &
  &                  n_instr, freq%center, freq%bandwith, freq%rms
        98 format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f8.2, 1x, e15.8, 1x, e15.8, 1x, &
    &               e15.8, 1x, e15.8, 1x, i2, 1x, f8.3, 1x, f8.3, 1x, f8.3)
       endif

      elseif (s_grid%max_all .eq. 'all') then
       do k=1,s_grid%n_beams
        write (30,99) time, results(k), s_grid%bearing(s_grid%bi(k)), s_grid%trcvel(s_grid%ci(k)), n_instr
        99 format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f8.2, 1x, i2)
       end do
       write (30,*) ''
      endif

     end do
    end do

    if (s_grid%max_all .eq. 'max' .and. write_beam) then
     call write_sac(fid_beam,header,bestbeam)
    endif

    close(30)

    deallocate(s_grid%bearing)
    deallocate(s_grid%trcvel)
    deallocate(s_grid%bi)
    deallocate(s_grid%ci)
    deallocate(s_grid%px)
    deallocate(s_grid%py)
    
    deallocate(r)
    deallocate(counts)
    deallocate(bestbeam)
    deallocate(results)
    deallocate(results_win)
    deallocate(x)
    deallocate(cum_sq)
    deallocate(timeseries)

  end program timefisher
