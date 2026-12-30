  ! Time-Domain Fisher Detector with command line parameters
  ! based on "Multiple Signal Correlators", by Melton & Bailey, Geophysics 1957

  ! Author     : Jelle D. Assink (assink@knmi.nl)
  ! Date       : November 2010
 
  module td_fisherCDF
  use string_utility
  use sa_array
  use sa_netcdf
  implicit none

  contains 

  subroutine get_cmd_parameters(n_instr,tbinsize,overlap,s_grid,r,timeseries,write_beam,write_pxpy, &
  &                            sponge_factor,sponge_n,band)
    integer i, n_instr, overlap, iargc, n_args, sponge_n, slash, eof
    logical write_beam, write_pxpy
    double precision sponge_factor, band(2)
    double precision tbinsize
    character(40), allocatable, dimension (:) :: timeseries
    character(40) coordinates, dummy
    double precision, allocatable, dimension(:,:) :: r

    type(Slowness) :: s_grid

    call getarg(1, dummy)
    coordinates = dummy
    if (len_trim(coordinates) == 0) then
      call printUsage()
    endif
    call get_coordinates(coordinates,n_instr,r)

    ! Optional last arguments
    n_args     = iargc()
    write_beam = .true.
    write_pxpy = .false.
    sponge_factor = 0.
    band = 0.
    sponge_n      = sponge_n_default
    do while (n_args > 11)
      call getarg(n_args, dummy)
      if (dummy == '--no-bestbeam') then
        write_beam = .false.
      elseif (dummy == '--pxpy') then
        write_pxpy = .true.
      elseif (index(dummy,'--band=') == 1) then
        slash = index(dummy,'/')
        eof   = 1
        if (slash > 8) then
          read(dummy(8:slash-1),*,iostat=eof) band(1)
          if (eof == 0) read(dummy(slash+1:),*,iostat=eof) band(2)
        endif
        if (eof /= 0 .or. band(1) < 0. .or. band(2) <= band(1)) then
          write(6,*) 'ERROR: --band needs <f_min>/<f_max>, in Hz. Exiting ...'
          call exit(1)
        endif
      elseif (.not. sponge_option(dummy,sponge_factor,sponge_n)) then
        exit
      endif
      n_args = n_args - 1
    end do

    if (n_args .ne. 11 + n_instr) then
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
    i = 1
    do while ( i < n_instr+1 )
      call getarg(i+11, timeseries(i) )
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
    write(6,*) 'Time-domain Fisher detector and beamformer for SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'timefisherCDF <coordinate file> <binsize> <overlap>'
    write(6,*) '                  <th_min> <th_max> <dth> <c_min> <c_max> <dc>'
    write(6,*) '                  <tele|local|square> <max|all> <input SAC>'
    write(6,*) '                  [--no-bestbeam] [--band=<f_min>/<f_max>] [--pxpy] [--sponge=<X>] [--sponge-n=<N>]'
    write(6,*) ' '
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - The start time and sample rate are read from the SAC files'
    write(6,*) ' - max  | all   : all also writes the Fisher ratio of all beams'
    write(6,*) ' - tele | local : toggle between far or near-field grid'
    write(6,*) ' - square       : regular grid in horizontal slowness. The grid parameters are then'
    write(6,*) '                  <px_min> <px_max> <dpx> <py_min> <py_max> <dpy> in s/m. --sponge is not used.'
    write(6,*) ' - Options, after the input files:'
    write(6,*) '     --no-bestbeam : do not write bestbeam.sac'
    write(6,*) '     --band=<f_min>/<f_max> : frequency band of the data [Hz], to also write the theoretical'
    write(6,*) '                     array response. The data themselves are not filtered.'
    write(6,*) '     --pxpy        : also write the Fisher ratio on a regular (px,py) grid'
    write(6,*) '     --sponge=<X>  : add beams around the grid, up to X times its largest slowness'
    write(6,*) '                     (X > 1), and write their maximum per window. If that is higher'
    write(6,*) '                     than the maximum of the grid, the source is outside the grid.'
    write(6,'(a,i0,a)') '      --sponge-n=<N>: number of these beams along px and py (default ', sponge_n_default, ')'
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'timefisherCDF stations 10.0 50 0.0 360.0 2.0 300.0 450.0 5.0 tele max DBN*.sac'
    write(6,*) ' '
    write(6,*) ' - Time-domain Fisher processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 10.0 s, with 50% overlap = 5.0 s'
    write(6,*) ' - The beamforming resolution is 5 m/s and 2 deg.'
    write(6,*) ' - Trace velocity range: 300-450 m/s; bearing range: 0-360 deg.'
    write(6,*) ' - Binary SAC input is expected, files DBN*.sac'
    write(6,*) ''
    write(6,*) ' The output file is <timefisher.nc> (NetCDF-4, CF conventions), with'
    write(6,*) ' '
    write(6,*) '   Fisher_ratio_back_azimuth   (time, back_azimuth)   maximum over trace velocity'
    write(6,*) '   Fisher_ratio_trace_velocity (time, trace_velocity) maximum over back azimuth'
    write(6,*) '   Fisher_ratio (time, trace_velocity, back_azimuth)  only with all'
    write(6,*) '   Fisher_ratio_pxpy (time, py_grid, px_grid)         only with --pxpy'
    write(6,*) '   With square: Fisher_ratio_px (time, px), Fisher_ratio_py (time, py) and'
    write(6,*) '   Fisher_ratio (time, py, px)'
    write(6,*) '   array_response (trace_velocity, back_azimuth) or (py, px)   only with --band'
    write(6,*) '      Response to a plane wave with the slowness of the beam in the middle of the grid'
    write(6,*) '   Fisher_ratio_sponge (time)                         only with --sponge'
    write(6,*) ' '
    write(6,*) ' Bestbeam output is written out as SAC file <bestbeam.sac> (max only)'
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  end module

!--------------------------------------------------------------------------------------

  program timefisherCDF
    use td_fisherCDF
    implicit none

    integer   k, n_instr, alloc_samples, alloc_instr
    integer   bin, n_bins, binsize, overlap, start_sample, end_sample, t0_epoch
    double precision px, py, prms, p2p, tbinsize, offset

    type(Slowness) :: s_grid, sponge
    type(Frequency) :: freq
    type(WFHeader) :: header

    integer   bin_1, n_win, max_win, pad, w, hop, beam_bin
    double precision, allocatable, dimension(:) :: time
    double precision, allocatable, dimension(:,:) :: r, counts, bestbeam, cum_sq, segment, sponge_win
    double precision, allocatable, target, dimension(:,:) :: results_win
    double precision, pointer, contiguous, dimension(:,:,:) :: resultsCDF
    real(bk), allocatable, dimension(:,:) :: x
    character(40), allocatable, dimension (:) :: timeseries
    character(40) file_format, fid_beam
    character*600 x_m, y_m, z_m

    logical write_beam, write_pxpy
    double precision sponge_factor, band(2)
    integer sponge_n, k_ref, n_freq

    ! NetCDF stuff
    character (len = *), parameter :: nc_file = 'timefisher.nc'
    ! When we create netCDF files, variables and dimensions, we get back an ID for each one.
    integer :: ncid, t_dimid, n_chunk
    integer :: t_varid, f_varid, fb_varid, fc_varid, fp_varid, fs_varid, pxg_varid, pyg_varid, r_varid
    type(GridAxes) :: axes
    double precision, allocatable, dimension(:) :: px_grid, py_grid
    integer, allocatable, dimension(:,:) :: beam
    real, allocatable, dimension(:,:) :: f_pxpy

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(timeseries(alloc_instr))
    allocate(r(alloc_instr,5))

    call get_cmd_parameters(n_instr,tbinsize,overlap,s_grid,r,timeseries,write_beam,write_pxpy, &
  &                         sponge_factor,sponge_n,band)
    call span_grids(s_grid,sponge_factor,sponge_n,sponge)
    if (is_square(s_grid)) write_pxpy = .false.    ! is what the square grid already has

    allocate(counts(alloc_samples,n_instr))
    allocate(bestbeam(alloc_samples,1))

    write(6,*) ' '
    write(6,*) ' '
    write(6,*) 'Reading files ...'
    write(6,*) '-----------------'
    file_format = 'sac'
    call get_timeseries(n_instr,file_format,timeseries,alloc_samples,header,counts)
    call get_start_time(header,t0_epoch,offset)

    write(6,*) ''
    write(6,*) ''
    write(6,*) 'Time-domain Fisher beamforming ...'
    write(6,*) '----------------------------------'
    write(6,*) ''

    write(6,'(a32,a)')       ' Start time           : ', epoch_to_string(t0_epoch)
    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,*) ''
    call print_grid(s_grid)
    write(6,'(a32,a3)') ' Output type : ', s_grid%max_all
    if (band(2) > 0.) then
      write(6,'(a32,f8.3,a3,f8.3,a)') ' Array response for : ', band(1), ' - ', band(2), ' Hz'
    else
      write(6,'(a32,a)') ' Array response for : ', 'none, use --band=<f_min>/<f_max> to write it'
    endif

    fid_beam = 'bestbeam.sac'
    
    if (sponge%n_beams > 0) then
      write(6,'(a32,i8,a,f8.5,a)') ' Sponge beams : ', sponge%n_beams, ' up to ', maxval(sponge%px), ' s/m'
      call prepare_windows(tbinsize,overlap,header,s_grid,n_instr,r,counts, &
  &                        binsize,hop,n_bins,max_win,pad,x,cum_sq,sponge)
      allocate(sponge_win(sponge%n_beams,max_win))
    else
      call prepare_windows(tbinsize,overlap,header,s_grid,n_instr,r,counts, &
  &                        binsize,hop,n_bins,max_win,pad,x,cum_sq)
    endif

    ! Create the NetCDF file
    call create_file(nc_file, "timefisherCDF", "Time-domain Fisher beamforming", &
  &                  (/ "Melton & Bailey, 1957 - https://doi.org/10.1190/1.1438390", &
  &                     "Evers, 2008 - https://tinyurl.com/yaxgeoet               " /), &
  &                  r,n_instr,header,tbinsize,binsize,hop,s_grid,ncid)
    call def_time(ncid,n_bins,t0_epoch,t_dimid,t_varid)
    call def_slowness_grid(ncid,s_grid,axes)
    call def_grid_maxima(ncid,s_grid,axes,(/ t_dimid /),fb_varid,fc_varid)

    ! Chunks of about 1 MB
    if (s_grid%max_all .eq. 'all') then
      n_chunk = max(1, min(n_bins, 250000/s_grid%n_beams))
      call def_variable(ncid, "Fisher_ratio", NF90_FLOAT, (/ axes%b_dimid, axes%c_dimid, t_dimid /), f_varid, &
  &                     "1", "Fisher ratio", (/ s_grid%n_b, s_grid%n_c, n_chunk /))
      call check( nf90_put_att(ncid, f_varid, "coordinates", trim(axes%coordinates)) )
    endif

    if (sponge%n_beams > 0) then
      call def_variable(ncid, "Fisher_ratio_sponge", NF90_FLOAT, (/ t_dimid /), fs_varid, &
  &                     "1", "maximum Fisher ratio of the sponge beams, outside the slowness grid")
      call check( nf90_put_att(ncid, NF90_GLOBAL, "sponge_maximum_slowness_s_per_m", maxval(sponge%px)) )
      call check( nf90_put_att(ncid, NF90_GLOBAL, "sponge_number_of_beams", sponge%n_beams) )
    endif

    if (write_pxpy) then
      call make_pxpy_grid(s_grid,px_grid,py_grid,beam)
      allocate(f_pxpy(size(px_grid),size(py_grid)))
      n_chunk = max(1, min(n_bins, 250000/size(beam)))
      call def_pxpy_grid(ncid,px_grid,py_grid,(/ t_dimid /),(/ n_chunk /),pxg_varid,pyg_varid,fp_varid)
    endif

    if (band(2) > 0.) then
      k_ref = centre_beam(s_grid)
      call def_array_response(ncid,s_grid,axes,k_ref,(/ integer :: /),(/ integer :: /),r_varid)
      call check( nf90_put_att(ncid, r_varid, "frequency_minimum_Hz", band(1)) )
      call check( nf90_put_att(ncid, r_varid, "frequency_maximum_Hz", band(2)) )
    endif

    call check( nf90_enddef(ncid) )

    call put_slowness_grid(ncid,s_grid,axes)
    if (write_pxpy) then
      call check( nf90_put_var(ncid, pxg_varid, px_grid) )
      call check( nf90_put_var(ncid, pyg_varid, py_grid) )
    endif

    allocate(results_win(s_grid%n_beams,max_win))
    ! the same memory as (bearing, trace velocity, time) for NetCDF
    resultsCDF(1:s_grid%n_b,1:s_grid%n_c,1:max_win) => results_win
    allocate(time(n_bins))

    if (band(2) > 0.) then
      ! average over the band, in steps of at most 0.02 Hz
      n_freq = max(50, ceiling((band(2) - band(1))/0.02d0))
      call array_response(n_instr,r,s_grid,k_ref,band(1) + 0.5d0*(band(2)-band(1))/n_freq, &
  &                       (band(2)-band(1))/n_freq,n_freq,results_win(:,1))
      call check( nf90_put_var(ncid, r_varid, resultsCDF(:,:,1)) )
    endif

    do bin_1 = 1, n_bins, max_win
     n_win = min(max_win, n_bins - bin_1 + 1)
     call beamgrid_windows(bin_1,n_win,binsize,hop,header%srate,s_grid,n_instr,r,x,cum_sq,results_win)

     call check( nf90_put_var(ncid, fb_varid, maxval(resultsCDF(:,:,1:n_win), dim=2), start=(/ 1, bin_1 /)) )
     call check( nf90_put_var(ncid, fc_varid, maxval(resultsCDF(:,:,1:n_win), dim=1), start=(/ 1, bin_1 /)) )

     if (sponge%n_beams > 0) then
       call beamgrid_windows(bin_1,n_win,binsize,hop,header%srate,sponge,n_instr,r,x,cum_sq,sponge_win)
       call check( nf90_put_var(ncid, fs_varid, maxval(sponge_win(:,1:n_win), dim=1), start=(/ bin_1 /)) )
     endif

     if (s_grid%max_all .eq. 'all') then
       call check( nf90_put_var(ncid, f_varid, resultsCDF(:,:,1:n_win), start=(/ 1, 1, bin_1 /)) )
     endif

     do w = 1, n_win
      bin           = bin_1 + w - 1
      start_sample  = (bin-1)*hop+1
      end_sample    = start_sample + (binsize-1)
      time(bin)     = offset + ((start_sample + end_sample-1) / 2.d0 ) / header%srate

      if (write_pxpy) then
       call to_pxpy_grid(beam,results_win(:,w),f_pxpy)
       call check( nf90_put_var(ncid, fp_varid, f_pxpy, start=(/ 1, 1, bin /)) )
      endif

      if (s_grid%max_all .eq. 'max') then
       k  = maxloc(results_win(:,w), dim=1)
       px = s_grid%px(k)
       py = s_grid%py(k)

       ! get_bestbeam stores every (binsize/hop)-th window; also store the
       ! first and last one, so that the best beam covers all windows
       beam_bin = bin
       if (bin == 1 .or. bin == n_bins) beam_bin = 0
       call padded_segment(x,start_sample,binsize,n_instr,pad,segment)
       call get_bestbeam(beam_bin,start_sample,header,segment,binsize,n_instr,hop,r,px,py,bestbeam,prms,p2p,freq)
      endif

     end do
    end do

    if (s_grid%max_all .eq. 'max' .and. write_beam) then
      call write_sac(fid_beam,header,bestbeam)
    endif

    call check( nf90_put_var(ncid, t_varid, time) )
    call check( nf90_close(ncid) )

    if (.not. is_square(s_grid)) deallocate(s_grid%bearing, s_grid%trcvel)
    deallocate(s_grid%bi)
    deallocate(s_grid%ci)
    deallocate(s_grid%px)
    deallocate(s_grid%py)
    
    deallocate(r)
    deallocate(counts)
    deallocate(bestbeam)
    deallocate(results_win)
    deallocate(x)
    deallocate(cum_sq)
    deallocate(time)
    deallocate(timeseries)

  end program timefisherCDF
