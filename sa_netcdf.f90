  ! NetCDF output that the beamforming programs have in common. The files follow the
  ! CF conventions (https://cfconventions.org).

  module sa_netcdf
  use netcdf
  use sa_array
  implicit none

  character(len=*), parameter :: slowness_direction = &
  &   ' component of horizontal slowness, pointing towards the source'

  ! Dimensions and variables of the slowness grid. b is the axis of bearing or px,
  ! c that of trace velocity or py.
  type :: GridAxes
    integer b_dimid, c_dimid
    integer b_varid, c_varid, s_varid, px_varid, py_varid
    character(40) coordinates                 ! for the attribute of the same name
  end type

  contains

  subroutine check(status)
    integer, intent ( in) :: status
    
    if(status /= nf90_noerr) then 
      print *, trim(nf90_strerror(status))
      call exit(1)
    end if
  end subroutine check

  subroutine get_start_time(header,epoch,offset)
    ! Start time of the data according to the SAC header: seconds since 1970-01-01
    ! (UTC), and the time of the first sample relative to that
    type(WFHeader), intent(in) :: header
    integer, intent(out) :: epoch
    double precision, intent(out) :: offset
    integer y, days

    if (header%nzyear <= 0 .or. header%nzjday <= 0 .or. header%nzhour < 0 .or. &
  &     header%nzmin < 0 .or. header%nzsec < 0) then
      write(6,*) ' '
      write(6,*) 'ERROR: No date and time in the SAC files (NZYEAR, NZJDAY, NZHOUR, NZMIN, NZSEC)'
      write(6,*) ' - Exiting ...'
      write(6,*) ' '
      call exit(1)
    endif

    y      = header%nzyear - 1
    days   = 365*(header%nzyear-1970) + (y/4 - y/100 + y/400) - 477 + header%nzjday - 1
    epoch  = ((days*24 + header%nzhour)*60 + header%nzmin)*60 + header%nzsec
    offset = header%tzero + max(0,header%nzmsec)/1000.d0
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

  subroutine create_file(nc_file,source,algorithm,references,r,n_instr,header,tbinsize,binsize,hop,s_grid,ncid)
    ! Create a file with the attributes that describe the array and the processing
    character(len=*), intent(in) :: nc_file, source, algorithm, references(:)
    double precision, allocatable, dimension(:,:), intent(in) :: r
    integer, intent(in) :: n_instr, binsize, hop
    type(WFHeader), intent(in) :: header
    double precision, intent(in) :: tbinsize
    type(Slowness), intent(in) :: s_grid
    integer, intent(out) :: ncid
    integer i, k, now(8)
    character(1000) command
    character(600) text
    character(19) now_string
    character(3), parameter :: xyz(3) = (/ 'x_m', 'y_m', 'z_m' /)
    character(1) number

    ! Remove an existing file first, as it cannot be overwritten while another
    ! program (such as Python) has it open
    open (unit=31, file=nc_file, iostat=i)
    if (i == 0) close(31, status='delete')
    call check( nf90_create(nc_file, NF90_NETCDF4, ncid) )

    call get_command(command)
    call date_and_time(values=now)
    write(now_string,'(i4.4,"-",i2.2,"-",i2.2,"T",i2.2,":",i2.2,":",i2.2)') now(1:3), now(5:7)
    call check(nf90_put_att(ncid, NF90_GLOBAL, "Conventions", "CF-1.8"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "title", "Array beamforming results: Fisher ratio per time window and beam"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "source", source))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "history", now_string//" "//trim(command)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "algorithm", algorithm))
    do i=1,size(references)
      write(number,'(i1)') i
      call check(nf90_put_att(ncid, NF90_GLOBAL, "reference_"//number, trim(references(i))))
    end do
    call check(nf90_put_att(ncid, NF90_GLOBAL, "author", "assink@knmi.nl"))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_latitude_deg", r(1,4)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_longitude_deg", r(1,5)))
    call check(nf90_put_att(ncid, NF90_GLOBAL, "array_number_of_elements", n_instr))
    do i=1,3
      write (text,'(*(f10.2,A))') (r(k,i), ", ",k=1,n_instr)
      call check(nf90_put_att(ncid, NF90_GLOBAL, xyz(i), trim(text)))
    end do
    call check(nf90_put_att(ncid, NF90_GLOBAL, "sampling_rate_Hz", nint(header%srate)))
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
  end subroutine

  subroutine def_variable(ncid,name,xtype,dimids,varid,units,long_name,chunks)
    ! Define a variable with its units and description, unless these are empty;
    ! compressed if chunks are given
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
    if (len_trim(units) > 0) call check( nf90_put_att(ncid, varid, "units", units) )
    if (len_trim(long_name) > 0) call check( nf90_put_att(ncid, varid, "long_name", long_name) )
  end subroutine

  subroutine def_time(ncid,n_bins,epoch,t_dimid,t_varid)
    integer, intent(in)  :: ncid, n_bins, epoch
    integer, intent(out) :: t_dimid, t_varid

    call check( nf90_put_att(ncid, NF90_GLOBAL, "start_time_epoch_s", epoch) )
    call check( nf90_def_dim(ncid, "time", n_bins, t_dimid) )
    call def_variable(ncid, "time", NF90_DOUBLE, (/ t_dimid /), t_varid, &
  &                   "seconds since "//epoch_to_string(epoch), "centre of the time window")
    call check( nf90_put_att(ncid, t_varid, "standard_name", "time") )
    call check( nf90_put_att(ncid, t_varid, "calendar", "standard") )
    call check( nf90_put_att(ncid, t_varid, "axis", "T") )
  end subroutine

  subroutine def_slowness_grid(ncid,s_grid,axes)
    ! Dimensions have the name of their coordinate variable, as CF requires
    integer, intent(in) :: ncid
    type(Slowness), intent(in)  :: s_grid
    type(GridAxes), intent(out) :: axes
    integer dims(2)

    if (is_square(s_grid)) then
      call check( nf90_def_dim(ncid, "px", s_grid%n_b, axes%b_dimid) )
      call check( nf90_def_dim(ncid, "py", s_grid%n_c, axes%c_dimid) )
      dims = (/ axes%b_dimid, axes%c_dimid /)

      call def_variable(ncid, "px", NF90_DOUBLE, dims(1:1), axes%b_varid, "s m-1", "east"//slowness_direction)
      call def_variable(ncid, "py", NF90_DOUBLE, dims(2:2), axes%c_varid, "s m-1", "north"//slowness_direction)
      call def_variable(ncid, "back_azimuth", NF90_DOUBLE, dims, axes%px_varid, &
  &                     "degree", "back azimuth, clockwise from north")
      call def_variable(ncid, "trace_velocity", NF90_DOUBLE, dims, axes%py_varid, &
  &                     "m s-1", "trace velocity")
      axes%coordinates = "back_azimuth trace_velocity"
    else
      call check( nf90_def_dim(ncid, "back_azimuth",   s_grid%n_b, axes%b_dimid) )
      call check( nf90_def_dim(ncid, "trace_velocity", s_grid%n_c, axes%c_dimid) )
      dims = (/ axes%b_dimid, axes%c_dimid /)

      call def_variable(ncid, "back_azimuth", NF90_DOUBLE, dims(1:1), axes%b_varid, &
  &                     "degree", "back azimuth, clockwise from north")
      call def_variable(ncid, "trace_velocity", NF90_DOUBLE, dims(2:2), axes%c_varid, &
  &                     "m s-1", "trace velocity")
      call def_variable(ncid, "slowness", NF90_DOUBLE, dims(2:2), axes%s_varid, &
  &                     "s m-1", "horizontal slowness")
      call def_variable(ncid, "px", NF90_DOUBLE, dims, axes%px_varid, "s m-1", "east"//slowness_direction)
      call def_variable(ncid, "py", NF90_DOUBLE, dims, axes%py_varid, "s m-1", "north"//slowness_direction)
      axes%coordinates = "slowness px py"
    endif
  end subroutine

  subroutine def_grid_maxima(ncid,s_grid,axes,dimids,b_varid,c_varid,chunk)
    ! Maximum Fisher ratio along each axis of the slowness grid, for the other
    ! dimensions in dimids
    integer, intent(in) :: ncid, dimids(:)
    type(Slowness), intent(in) :: s_grid
    type(GridAxes), intent(in) :: axes
    integer, intent(out) :: b_varid, c_varid
    integer, intent(in), optional :: chunk(:)      ! chunk sizes along dimids

    if (is_square(s_grid)) then
      call def_one("Fisher_ratio_px", axes%b_dimid, s_grid%n_b, b_varid, "maximum Fisher ratio over py")
      call def_one("Fisher_ratio_py", axes%c_dimid, s_grid%n_c, c_varid, "maximum Fisher ratio over px")
    else
      call def_one("Fisher_ratio_back_azimuth",   axes%b_dimid, s_grid%n_b, b_varid, &
  &                "maximum Fisher ratio over trace velocity")
      call def_one("Fisher_ratio_trace_velocity", axes%c_dimid, s_grid%n_c, c_varid, &
  &                "maximum Fisher ratio over back azimuth")
      call check( nf90_put_att(ncid, c_varid, "coordinates", "slowness") )
    endif

  contains
    subroutine def_one(name,dimid,n,varid,long_name)
      character(len=*), intent(in) :: name, long_name
      integer, intent(in)  :: dimid, n
      integer, intent(out) :: varid

      if (present(chunk)) then
        call def_variable(ncid, name, NF90_FLOAT, (/ dimid, dimids /), varid, "1", long_name, (/ n, chunk /))
      else
        call def_variable(ncid, name, NF90_FLOAT, (/ dimid, dimids /), varid, "1", long_name)
      endif
    end subroutine
  end subroutine

  subroutine put_slowness_grid(ncid,s_grid,axes)
    integer, intent(in) :: ncid
    type(Slowness), intent(in) :: s_grid
    type(GridAxes), intent(in) :: axes
    double precision, allocatable, dimension(:,:) :: bearing, trcvel
    integer k

    if (is_square(s_grid)) then
      allocate(bearing(s_grid%n_b,s_grid%n_c), trcvel(s_grid%n_b,s_grid%n_c))
      do k=1,s_grid%n_beams
        call beam_direction(s_grid,k,bearing(s_grid%bi(k),s_grid%ci(k)),trcvel(s_grid%bi(k),s_grid%ci(k)))
      end do
      call check( nf90_put_var(ncid, axes%b_varid,  s_grid%px_axis) )
      call check( nf90_put_var(ncid, axes%c_varid,  s_grid%py_axis) )
      call check( nf90_put_var(ncid, axes%px_varid, bearing) )
      call check( nf90_put_var(ncid, axes%py_varid, trcvel) )
    else
      call check( nf90_put_var(ncid, axes%b_varid,  s_grid%bearing) )
      call check( nf90_put_var(ncid, axes%c_varid,  s_grid%trcvel) )
      call check( nf90_put_var(ncid, axes%s_varid,  1.d0/s_grid%trcvel) )
      call check( nf90_put_var(ncid, axes%px_varid, reshape(s_grid%px, (/ s_grid%n_b, s_grid%n_c /))) )
      call check( nf90_put_var(ncid, axes%py_varid, reshape(s_grid%py, (/ s_grid%n_b, s_grid%n_c /))) )
    endif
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

  subroutine def_array_response(ncid,s_grid,axes,k_ref,dimids,chunk,varid)
    ! Response to a plane wave with the slowness of beam k_ref, on the slowness
    ! grid and for the other dimensions in dimids
    integer, intent(in) :: ncid, k_ref, dimids(:), chunk(:)     ! chunk sizes along dimids
    type(Slowness), intent(in) :: s_grid
    type(GridAxes), intent(in) :: axes
    integer, intent(out) :: varid
    double precision bearing, trcvel

    call def_variable(ncid, "array_response", NF90_FLOAT, (/ axes%b_dimid, axes%c_dimid, dimids /), varid, "1", &
  &                   "theoretical array response: beam power for a plane wave, relative to its maximum", &
  &                   (/ s_grid%n_b, s_grid%n_c, chunk /))
    call check( nf90_put_att(ncid, varid, "coordinates", trim(axes%coordinates)) )
    call check( nf90_put_att(ncid, varid, "plane_wave_px_s_per_m", s_grid%px(k_ref)) )
    call check( nf90_put_att(ncid, varid, "plane_wave_py_s_per_m", s_grid%py(k_ref)) )
    if (s_grid%px(k_ref)**2 + s_grid%py(k_ref)**2 > 1.d-20) then
      call beam_direction(s_grid,k_ref,bearing,trcvel)
      call check( nf90_put_att(ncid, varid, "plane_wave_back_azimuth_deg", bearing) )
      call check( nf90_put_att(ncid, varid, "plane_wave_trace_velocity_mps", trcvel) )
    endif
  end subroutine

  subroutine def_pxpy_grid(ncid,px_grid,py_grid,dimids,chunk,px_varid,py_varid,f_varid)
    ! Regular (px,py) grid of make_pxpy_grid, and the Fisher ratio on it for the
    ! other dimensions in dimids
    integer, intent(in) :: ncid, dimids(:), chunk(:)     ! chunk sizes along dimids
    double precision, intent(in) :: px_grid(:), py_grid(:)
    integer, intent(out) :: px_varid, py_varid, f_varid
    integer x_dimid, y_dimid

    call check( nf90_def_dim(ncid, "px_grid", size(px_grid), x_dimid) )
    call check( nf90_def_dim(ncid, "py_grid", size(py_grid), y_dimid) )
    call def_variable(ncid, "px_grid", NF90_DOUBLE, (/ x_dimid /), px_varid, "s m-1", "east"//slowness_direction)
    call def_variable(ncid, "py_grid", NF90_DOUBLE, (/ y_dimid /), py_varid, "s m-1", "north"//slowness_direction)
    call def_variable(ncid, "Fisher_ratio_pxpy", NF90_FLOAT, (/ x_dimid, y_dimid, dimids /), f_varid, &
  &                   "1", "Fisher ratio of the nearest beam", (/ size(px_grid), size(py_grid), chunk /))
    call check( nf90_put_att(ncid, f_varid, "_FillValue", NF90_FILL_FLOAT) )
  end subroutine

  subroutine to_pxpy_grid(beam,fisher,f_pxpy)
    ! Fisher ratio on the (px,py) grid of make_pxpy_grid
    integer, intent(in) :: beam(:,:)
    double precision, intent(in) :: fisher(:)
    real, intent(out) :: f_pxpy(:,:)
    integer i, j

    f_pxpy = NF90_FILL_FLOAT
    do j=1,size(beam,2)
      do i=1,size(beam,1)
        if (beam(i,j) > 0) f_pxpy(i,j) = real(fisher(beam(i,j)))
      end do
    end do
  end subroutine

  end module
