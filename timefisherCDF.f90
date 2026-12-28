  ! Time-Domain Fisher Detector with command line parameters
  ! based on "Multiple Signal Correlators", by Melton & Bailey, Geophysics 1957

  ! Author     : Jelle D. Assink (assink@knmi.nl)
  ! Date       : November 2010
 
  module td_fisherCDF
  use string_utility
  use sa_array
  use netcdf
  implicit none

  contains 

  subroutine check(status)
    integer, intent ( in) :: status
    
    if(status /= nf90_noerr) then 
      print *, trim(nf90_strerror(status))
      call exit(1)
    end if
  end subroutine check

  subroutine get_cmd_parameters(n_instr,tbinsize,overlap,t0_epoch,s_grid,r,file_format,timeseries,write_beam,write_pxpy, &
  &                            sponge_factor,sponge_n)
    integer i, n_instr, overlap, iargc, n_args, t0_epoch, sponge_n
    logical write_beam, write_pxpy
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
    n_args     = iargc()
    write_beam = .true.
    write_pxpy = .false.
    sponge_factor = 0.
    sponge_n      = sponge_n_default
    do while (n_args > 13)
      call getarg(n_args, dummy)
      if (dummy == '--no-bestbeam') then
        write_beam = .false.
      elseif (dummy == '--pxpy') then
        write_pxpy = .true.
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
    read(dummy,*) t0_epoch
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
    write(6,*) 'Time-domain Fisher detector and beamformer for ASCII/SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'timefisherCDF <coordinate file> <binsize> <overlap> <t0_epoch>'
    write(6,*) '                  <th_min> <th_max> <dth> <c_min> <c_max> <dc>'
    write(6,*) '                  <tele|local|square> <max|all> <ascii|sac> <input ASCII/SAC>'
    write(6,*) '                  [--no-bestbeam] [--pxpy] [--sponge=<X>] [--sponge-n=<N>]'
    write(6,*) ' '
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - Sample rate must be provided in the input file'
    write(6,*) ' - max  | all   : all also writes the Fisher ratio of all beams'
    write(6,*) ' - tele | local : toggle between far or near-field grid'
    write(6,*) ' - square       : regular grid in horizontal slowness. The grid parameters are then'
    write(6,*) '                  <px_min> <px_max> <dpx> <py_min> <py_max> <dpy> in s/m. --sponge is not used.'
    write(6,*) ' - Options, after the input files:'
    write(6,*) '     --no-bestbeam : do not write bestbeam.sac'
    write(6,*) '     --pxpy        : also write the Fisher ratio on a regular (px,py) grid'
    write(6,*) '     --sponge=<X>  : add beams around the grid, up to X times its largest slowness'
    write(6,*) '                     (X > 1), and write their maximum per window. If that is higher'
    write(6,*) '                     than the maximum of the grid, the source is outside the grid.'
    write(6,'(a,i0,a)') '      --sponge-n=<N>: number of these beams along px and py (default ', sponge_n_default, ')'
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'timefisherCDF stations 10.0 50 0 0.0 360.0 2.0 300.0 450.0 5.0 tele max sac DBN*.sac'
    write(6,*) ' '
    write(6,*) ' - Time-domain Fisher processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 10.0 s, with 50% overlap = 5.0 s'
    write(6,*) ' - Reference time is 0 seconds since 1970-01-01 00:00:00'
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
    write(6,*) '   Fisher_ratio_sponge (time)                         only with --sponge'
    write(6,*) ' '
    write(6,*) ' Bestbeam output is written out as SAC file <bestbeam.sac> (max only)'
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  function epoch_to_string(epoch) result(string)
    ! Date and time (UTC) of an epoch, as YYYY-MM-DD hh:mm:ss
    integer, intent(in) :: epoch
    character(19) string
    integer days, secs, era, doe, yoe, doy, mp, year, month, day

    secs  = modulo(epoch,86400)
    days  = (epoch - secs)/86400 + 719468       ! days since 0000-03-01
    era   = days/146097
    doe   = days - era*146097
    yoe   = (doe - doe/1460 + doe/36524 - doe/146096)/365
    doy   = doe - (365*yoe + yoe/4 - yoe/100)
    mp    = (5*doy + 2)/153
    day   = doy - (153*mp + 2)/5 + 1
    month = merge(mp+3, mp-9, mp < 10)
    year  = yoe + era*400 + merge(1, 0, month <= 2)
    write(string,'(i4.4,"-",i2.2,"-",i2.2," ",i2.2,":",i2.2,":",i2.2)') &
  &   year, month, day, secs/3600, mod(secs,3600)/60, mod(secs,60)
  end function

  subroutine def_variable(ncid,name,xtype,dimids,varid,units,long_name,chunks)
    ! Define a variable with its units and description; compressed if chunks are given
    integer, intent(in)  :: ncid, xtype, dimids(:)
    character(len=*), intent(in) :: name, units, long_name
    integer, intent(out) :: varid
    integer, intent(in), optional :: chunks(:)

    if (present(chunks)) then
      call check( nf90_def_var(ncid, name, xtype, dimids, varid, chunksizes=chunks, &
  &                            shuffle=.true., deflate_level=1) )
    else
      call check( nf90_def_var(ncid, name, xtype, dimids, varid) )
    endif
    call check( nf90_put_att(ncid, varid, "units", units) )
    call check( nf90_put_att(ncid, varid, "long_name", long_name) )
  end subroutine

  subroutine make_pxpy_grid(s_grid,px_grid,py_grid,beam)
    ! Regular (px,py) grid that covers the beams, with about their spacing in
    ! bearing. beam holds the nearest beam of each point, or 0 outside the beams.
    type(Slowness), intent(in) :: s_grid
    double precision, allocatable, intent(out) :: px_grid(:), py_grid(:)
    integer, allocatable, intent(out) :: beam(:,:)
    double precision dp, bearing, trcvel, dist(s_grid%n_b), half_c
    integer i, j, ib, ic, nx, ny

    dp = s_grid%dth*(pi/180.d0) / maxval(s_grid%trcvel)
    dp = max(dp, 2.d0/minval(s_grid%trcvel)/400.d0)
    nx = nint((maxval(s_grid%px) - minval(s_grid%px))/dp) + 1
    ny = nint((maxval(s_grid%py) - minval(s_grid%py))/dp) + 1
    allocate(px_grid(nx), py_grid(ny), beam(nx,ny))
    call linspace(minval(s_grid%px), maxval(s_grid%px), px_grid)
    call linspace(minval(s_grid%py), maxval(s_grid%py), py_grid)

    beam = 0
    do j=1,ny
      do i=1,nx
        if (px_grid(i)**2 + py_grid(j)**2 < 1.d-20) cycle
        call convert_slowness(px_grid(i),py_grid(j),bearing,trcvel)
        dist = abs(modulo(s_grid%bearing - bearing + 180.d0, 360.d0) - 180.d0)
        ib   = minloc(dist, dim=1)
        ic   = minloc(abs(s_grid%trcvel - trcvel), dim=1)
        ! half the distance to the neighbouring trace velocity
        half_c = 0.5d0*s_grid%dc
        if (trcvel > s_grid%trcvel(ic) .and. ic < s_grid%n_c) half_c = 0.5d0*(s_grid%trcvel(ic+1)-s_grid%trcvel(ic))
        if (trcvel < s_grid%trcvel(ic) .and. ic > 1)          half_c = 0.5d0*(s_grid%trcvel(ic)-s_grid%trcvel(ic-1))
        if (dist(ib) <= 0.501d0*s_grid%dth .and. abs(s_grid%trcvel(ic)-trcvel) <= 1.001d0*half_c) then
          beam(i,j) = (ic-1)*s_grid%n_b + ib
        endif
      end do
    end do
  end subroutine

  end module

!--------------------------------------------------------------------------------------

  program timefisherCDF
    use td_fisherCDF
    implicit none

    integer   k, n_instr, alloc_samples, alloc_instr
    integer   bin, n_bins, binsize, overlap, start_sample, end_sample, t0_epoch
    double precision px, py, prms, p2p, tbinsize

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
    double precision sponge_factor
    integer sponge_n

    ! NetCDF stuff
    character (len = *), parameter :: nc_file = 'timefisher.nc'
    character (len = *), parameter :: towards = ' component of horizontal slowness, pointing towards the source'
    ! When we create netCDF files, variables and dimensions, we get back an ID for each one.
    integer :: ncid, b_dimid, c_dimid, t_dimid, px_dimid, py_dimid
    integer :: t_varid, b_varid, c_varid, s_varid, px_varid, py_varid
    integer :: f_varid, fb_varid, fc_varid, fp_varid, fs_varid, pxg_varid, pyg_varid
    integer :: n_chunk, i, j, now(8)
    character(1000) command
    character(19) now_string
    character(40) f_coordinates
    double precision, allocatable, dimension(:,:) :: bearing, trcvel
    double precision, allocatable, dimension(:) :: px_grid, py_grid
    integer, allocatable, dimension(:,:) :: beam
    real, allocatable, dimension(:,:) :: f_pxpy

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(timeseries(alloc_instr))
    allocate(r(alloc_instr,5))

    call get_cmd_parameters(n_instr,tbinsize,overlap,t0_epoch,s_grid,r,file_format,timeseries,write_beam,write_pxpy, &
  &                         sponge_factor,sponge_n)
    if (is_square(s_grid)) then
      call span_square_grid(s_grid)
    else
      call span_slowness_grid(s_grid)
    endif
    if (is_square(s_grid)) write_pxpy = .false.    ! is what the square grid already has
    sponge%n_beams = 0
    if (is_square(s_grid) .and. sponge_factor > 0.) then
      write(6,*) 'NOTE: --sponge is not used with the square grid'
      sponge_factor = 0.
    endif
    if (sponge_factor > 0.) call span_sponge_grid(s_grid,sponge_factor,sponge_n,sponge)

    allocate(counts(alloc_samples,n_instr))
    allocate(bestbeam(alloc_samples,1))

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

    write(6,'(a32,i12,a4)')  ' Reference epoch      : ', t0_epoch, ' s'
    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,*) ''
    if (is_square(s_grid)) then
      write(6,'(a32,2(f9.6,a))') ' Slowness resolution : ', s_grid%dth, ' (px)  ', s_grid%dc, ' (py) s/m'
      write(6,'(a32,2(a,f9.6,a,f9.6),a)') ' Slowness domain : ', '[ ', s_grid%bearing_min, ' - ', &
  &     s_grid%bearing_max, ' ] x [ ', s_grid%trcvel_min, ' - ', s_grid%trcvel_max, ' ] s/m'
      write(6,*) ''
    else
      write(6,'(a32,f5.1,a4)') ' Trace velocity resolution : ', s_grid%dc, ' m/s'
      write(6,'(a32,f5.1,a4)') ' Bearing resolution : ', s_grid%dth, ' deg'
      write(6,*) ''

      write(6,'(a32,f8.2,a3,f8.2,a6)') ' Trace velocity domain : [ ', s_grid%trcvel_min, ' - ', s_grid%trcvel_max, ' ] m/s'
      write(6,'(a32,f8.2,a3,f8.2,a6)') ' Bearing domain : [ ', s_grid%bearing_min, ' - ', s_grid%bearing_max, ' ] deg'
      write(6,*) ''
    endif
    write(6,'(a32,a3)') ' Output type : ', s_grid%max_all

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

    ! Create the NetCDF file. Remove an existing one first, as it cannot be
    ! overwritten while another program (such as Python) has it open
    open (unit=31, file=nc_file, iostat=i)
    if (i == 0) close(31, status='delete')
    call check( nf90_create(nc_file, NF90_NETCDF4, ncid) )
    call check(nf90_put_att(ncid, NF90_GLOBAL, "Conventions", "CF-1.8"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "title", "Array beamforming results: Fisher ratio per time window and beam"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "source", "timefisherCDF"))
    call get_command(command)
    call date_and_time(values=now)
    write(now_string,'(i4.4,"-",i2.2,"-",i2.2,"T",i2.2,":",i2.2,":",i2.2)') now(1:3), now(5:7)
    call check(nf90_put_att(ncid, NF90_GLOBAL, "history", now_string//" "//trim(command)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "algorithm", "Time-domain Fisher beamforming"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "reference_1", "Melton & Bailey, 1957 - https://doi.org/10.1190/1.1438390"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "reference_2", "Evers, 2008 - https://tinyurl.com/yaxgeoet"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "author", "assink@knmi.nl"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_latitude_deg", r(1,4)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_longitude_deg", r(1,5)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_number_of_elements", n_instr))
    write (x_m,'(*(f10.2,A))') (r(k,1), ", ",k=1,n_instr)
    write (y_m,'(*(f10.2,A))') (r(k,2), ", ",k=1,n_instr)
    write (z_m,'(*(f10.2,A))') (r(k,3), ", ",k=1,n_instr)
    call check(nf90_put_att(ncid, NF90_GLOBAL, "x_m", trim(x_m)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "y_m", trim(y_m)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "z_m", trim(z_m)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "sampling_rate_Hz", nint(header%srate)))

    call check(nf90_put_att(ncid, NF90_GLOBAL, "start_time_epoch_s", t0_epoch))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "binsize_s", tbinsize))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "overlap_percentage", 100-nint(100.0*hop/binsize)))
    if (is_square(s_grid)) then
      call check(nf90_put_att(ncid, NF90_GLOBAL, "slowness_grid", "square: regular in px and py"))
    else
      call check(nf90_put_att(ncid, NF90_GLOBAL, "slowness_grid", "cylindrical: back azimuth and trace velocity"))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "trace_velocity_minimum_mps", s_grid%trcvel_min))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "trace_velocity_maximum_mps", s_grid%trcvel_max))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "trace_velocity_resolution_mps", s_grid%dc))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "back_azimuth_minimum_deg", s_grid%bearing_min))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "back_azimuth_maximum_deg", s_grid%bearing_max))
      call check(nf90_put_att(ncid, NF90_GLOBAL, "back_azimuth_resolution_deg", s_grid%dth))
    endif

    ! Dimensions have the name of their coordinate variable, as CF requires
    call check( nf90_def_dim(ncid, "time",           n_bins,     t_dimid) )
    call def_variable(ncid, "time", NF90_DOUBLE, (/ t_dimid /), t_varid, &
  &                   "seconds since "//epoch_to_string(t0_epoch), "centre of the time window")
    call check( nf90_put_att(ncid, t_varid, "standard_name", "time") )
    call check( nf90_put_att(ncid, t_varid, "calendar", "standard") )
    call check( nf90_put_att(ncid, t_varid, "axis", "T") )
    ! The slowness grid: b is the axis of bearing or px, c that of trace velocity or py
    if (is_square(s_grid)) then
      call check( nf90_def_dim(ncid, "px", s_grid%n_b, b_dimid) )
      call check( nf90_def_dim(ncid, "py", s_grid%n_c, c_dimid) )

      call def_variable(ncid, "px", NF90_DOUBLE, (/ b_dimid /), b_varid, "s m-1", "east"//towards)
      call def_variable(ncid, "py", NF90_DOUBLE, (/ c_dimid /), c_varid, "s m-1", "north"//towards)
      call def_variable(ncid, "back_azimuth", NF90_DOUBLE, (/ b_dimid, c_dimid /), px_varid, &
  &                     "degree", "back azimuth, clockwise from north")
      call def_variable(ncid, "trace_velocity", NF90_DOUBLE, (/ b_dimid, c_dimid /), py_varid, &
  &                     "m s-1", "trace velocity")

      call def_variable(ncid, "Fisher_ratio_px", NF90_FLOAT, (/ b_dimid, t_dimid /), fb_varid, &
  &                     "1", "maximum Fisher ratio over py")
      call def_variable(ncid, "Fisher_ratio_py", NF90_FLOAT, (/ c_dimid, t_dimid /), fc_varid, &
  &                     "1", "maximum Fisher ratio over px")
      f_coordinates = "back_azimuth trace_velocity"
    else
      call check( nf90_def_dim(ncid, "back_azimuth",   s_grid%n_b, b_dimid) )
      call check( nf90_def_dim(ncid, "trace_velocity", s_grid%n_c, c_dimid) )

      call def_variable(ncid, "back_azimuth", NF90_DOUBLE, (/ b_dimid /), b_varid, &
    &                   "degree", "back azimuth, clockwise from north")
      call def_variable(ncid, "trace_velocity", NF90_DOUBLE, (/ c_dimid /), c_varid, &
    &                   "m s-1", "trace velocity")
      call def_variable(ncid, "slowness", NF90_DOUBLE, (/ c_dimid /), s_varid, &
    &                   "s m-1", "horizontal slowness")
      call def_variable(ncid, "px", NF90_DOUBLE, (/ b_dimid, c_dimid /), px_varid, "s m-1", "east"//towards)
      call def_variable(ncid, "py", NF90_DOUBLE, (/ b_dimid, c_dimid /), py_varid, "s m-1", "north"//towards)

      call def_variable(ncid, "Fisher_ratio_back_azimuth", NF90_FLOAT, (/ b_dimid, t_dimid /), fb_varid, &
    &                   "1", "maximum Fisher ratio over trace velocity")
      call def_variable(ncid, "Fisher_ratio_trace_velocity", NF90_FLOAT, (/ c_dimid, t_dimid /), fc_varid, &
    &                   "1", "maximum Fisher ratio over back azimuth")
      call check( nf90_put_att(ncid, fc_varid, "coordinates", "slowness") )
      f_coordinates = "slowness px py"
    endif

    ! Chunks of about 1 MB
    if (s_grid%max_all .eq. 'all') then
      n_chunk = max(1, min(n_bins, 250000/s_grid%n_beams))
      call def_variable(ncid, "Fisher_ratio", NF90_FLOAT, (/ b_dimid, c_dimid, t_dimid /), f_varid, &
  &                     "1", "Fisher ratio", (/ s_grid%n_b, s_grid%n_c, n_chunk /))
      call check( nf90_put_att(ncid, f_varid, "coordinates", trim(f_coordinates)) )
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
      call check( nf90_def_dim(ncid, "px_grid", size(px_grid), px_dimid) )
      call check( nf90_def_dim(ncid, "py_grid", size(py_grid), py_dimid) )
      call def_variable(ncid, "px_grid", NF90_DOUBLE, (/ px_dimid /), pxg_varid, "s m-1", "east"//towards)
      call def_variable(ncid, "py_grid", NF90_DOUBLE, (/ py_dimid /), pyg_varid, "s m-1", "north"//towards)
      n_chunk = max(1, min(n_bins, 250000/size(beam)))
      call def_variable(ncid, "Fisher_ratio_pxpy", NF90_FLOAT, (/ px_dimid, py_dimid, t_dimid /), fp_varid, &
  &                     "1", "Fisher ratio of the nearest beam", (/ size(px_grid), size(py_grid), n_chunk /))
      call check( nf90_put_att(ncid, fp_varid, "_FillValue", NF90_FILL_FLOAT) )
    endif

    call check( nf90_enddef(ncid) )

    if (is_square(s_grid)) then
      allocate(bearing(s_grid%n_b,s_grid%n_c), trcvel(s_grid%n_b,s_grid%n_c))
      do k=1,s_grid%n_beams
        call beam_direction(s_grid,k,bearing(s_grid%bi(k),s_grid%ci(k)),trcvel(s_grid%bi(k),s_grid%ci(k)))
      end do
      call check( nf90_put_var(ncid, b_varid,  s_grid%px_axis) )
      call check( nf90_put_var(ncid, c_varid,  s_grid%py_axis) )
      call check( nf90_put_var(ncid, px_varid, bearing) )
      call check( nf90_put_var(ncid, py_varid, trcvel) )
    else
      call check( nf90_put_var(ncid, b_varid,  s_grid%bearing) )
      call check( nf90_put_var(ncid, c_varid,  s_grid%trcvel) )
      call check( nf90_put_var(ncid, s_varid,  1.d0/s_grid%trcvel) )
      call check( nf90_put_var(ncid, px_varid, reshape(s_grid%px, (/ s_grid%n_b, s_grid%n_c /))) )
      call check( nf90_put_var(ncid, py_varid, reshape(s_grid%py, (/ s_grid%n_b, s_grid%n_c /))) )
    endif
    if (write_pxpy) then
      call check( nf90_put_var(ncid, pxg_varid, px_grid) )
      call check( nf90_put_var(ncid, pyg_varid, py_grid) )
    endif

    allocate(results_win(s_grid%n_beams,max_win))
    ! the same memory as (bearing, trace velocity, time) for NetCDF
    resultsCDF(1:s_grid%n_b,1:s_grid%n_c,1:max_win) => results_win
    allocate(time(n_bins))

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
      time(bin)     = header%tzero + ((start_sample + end_sample-1) / 2.d0 ) / header%srate

      if (write_pxpy) then
       f_pxpy = NF90_FILL_FLOAT
       do j=1,size(py_grid)
        do i=1,size(px_grid)
         if (beam(i,j) > 0) f_pxpy(i,j) = real(results_win(beam(i,j),w))
        end do
       end do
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
