!! Basic beamforming routines, shared by timefisher and freqfisher
 
  module sa_array
  use sa_io
  use sa_fourier
  implicit none
  
  type :: Slowness
   double precision dc, dth
   double precision bearing_min, bearing_max, trcvel_min, trcvel_max
   double precision, allocatable, dimension (:) :: bearing, trcvel, px, py
   ! axes of the square grid, instead of bearing and trcvel
   double precision, allocatable, dimension (:) :: px_axis, py_axis
   integer, allocatable, dimension (:) :: bi, ci
   integer n_beams, n_c, n_b
   character(40) grid_type, tele_local, max_all
  end type

  double precision, parameter :: linear_max = 550.0
  ! default number of sponge beams along px and py
  integer, parameter :: sponge_n_default = 101
  ! precision of the stacked samples: kind(1.d0), or kind(1.0) for speed
  integer, parameter :: bk = kind(1.d0)

  contains

  subroutine get_coordinates(fid,n_instr,r)
    character(40) fid, dummy
    integer n_instr
    double precision, allocatable, dimension(:,:) :: r
    double precision elev, edepth
    LOGICAL :: file_exists

    inquire(file=fid, EXIST=file_exists)

    if (file_exists) then
      open (unit=11, file=fid)
      n_instr = 0
      do while (.true.)
        n_instr = n_instr + 1
        read (11,*, end=991) dummy, r(n_instr,1), r(n_instr,2), elev, edepth, r(n_instr,4), r(n_instr,5)
        r(n_instr,3) = elev + edepth
      end do
      991 continue
      n_instr = n_instr - 1
      close(unit=11)
    else
      write(6,*) 'ERROR: station coordinate file not found. Exiting ...'
      write(6,*) ''
      call exit(1)
    endif
    ! Take first element of array as beam reference
    r(1:n_instr,1) = r(1:n_instr,1) - r(1,1)
    r(1:n_instr,2) = r(1:n_instr,2) - r(1,2)    
    ! Take middle point of array as beam reference
    !r(1:n_instr,1) = r(1:n_instr,1) - sum(r(1:n_instr,1))/n_instr
    !r(1:n_instr,2) = r(1:n_instr,2) - sum(r(1:n_instr,2))/n_instr
  end subroutine


  subroutine get_co_array(r,n_instr,coarray)
   integer i, j, n_pairs, n_instr
   double precision, allocatable, dimension(:,:) :: r, coarray

   n_pairs = 0
   do i=1,n_instr
    do j=i+1,n_instr
     n_pairs = n_pairs + 1 
     coarray(n_pairs,1) = r(i,1)-r(j,1)
     coarray(n_pairs,2) = r(i,2)-r(j,2)
    end do
   end do
  end subroutine


  subroutine convert_slowness(px,py,bearing,trcvel)
    double precision px, py, bearing, trcvel

    bearing = modulo((180./pi)*Atan2(px, py),360.)
    trcvel  = 1./sqrt(px**2+py**2)
  end subroutine


  subroutine convert_to_slowness(bearing,trcvel,px,py)
    double precision px, py, bearing, trcvel

    px = sin((pi/180.0)*bearing) / trcvel
    py = cos((pi/180.0)*bearing) / trcvel
  end subroutine


  subroutine span_slowness_grid(s_grid)
    integer i, k, trcvel_grid, linear_grid, local_grid
    double precision px, py, range
    double precision, allocatable :: dummy(:)
    type(Slowness) :: s_grid

    if (s_grid%tele_local == 'tele') then
      trcvel_grid = nint((s_grid%trcvel_max  - s_grid%trcvel_min  ) / s_grid%dc ) + 1
    
    elseif (s_grid%tele_local == 'local') then
      linear_grid = nint((linear_max  - s_grid%trcvel_min  ) / s_grid%dc ) + 1
      local_grid = linear_grid
      trcvel_grid = linear_grid + local_grid

    else
        write (6,'(a43,a10)') 'ERROR: No support for trace velocity grid: ', s_grid%tele_local
        call exit(-1)
    endif

    ! generate bearing grid
    s_grid%n_b = nint((s_grid%bearing_max - s_grid%bearing_min) / s_grid%dth) + 1
    allocate(s_grid%bearing(s_grid%n_b))
    call linspace(from=s_grid%bearing_min, to=s_grid%bearing_max, array=s_grid%bearing)

    ! generate trace velocity grids
    s_grid%n_c = trcvel_grid
    allocate(s_grid%trcvel(s_grid%n_c))

    if (s_grid%tele_local == 'local') then
      ! Linear part
      allocate(dummy(linear_grid))
      call linspace(from=s_grid%trcvel_min, to=linear_max, array=dummy)
      s_grid%trcvel(1:linear_grid) = dummy
      deallocate(dummy)

      ! Log-spaced part (for higher trace velocities that do not fit in waveguide)
      allocate(dummy(local_grid))
      call logspace(from=linear_max+s_grid%dc, to=s_grid%trcvel_max, array=dummy)
      s_grid%trcvel(linear_grid+1:s_grid%n_c) = dummy
      deallocate(dummy)

    else
      call linspace(from=s_grid%trcvel_min, to=s_grid%trcvel_max, array=s_grid%trcvel)
    endif

    s_grid%n_beams = s_grid%n_b * s_grid%n_c

    allocate(s_grid%px( s_grid%n_beams ))
    allocate(s_grid%py( s_grid%n_beams ))
    ! generate indices to find the bearing and trace velocity from the beam number
    allocate(s_grid%bi( s_grid%n_beams ))
    allocate(s_grid%ci( s_grid%n_beams ))
    
    ! generate slowness values just once
    do i=1,s_grid%n_beams
      call s_grid_1d_to_2d_index(i,s_grid%n_b,s_grid%bi(i),s_grid%ci(i))
      call convert_to_slowness( s_grid%bearing(s_grid%bi(i)),   &
&                               s_grid%trcvel( s_grid%ci(i)),   &
&                               s_grid%px(i),  s_grid%py(i) )
    end do

  end subroutine

  subroutine span_square_grid(s_grid)
    ! Regular grid in (px,py), as alternative for span_slowness_grid
    !
    ! The six grid parameters are px_min, px_max, dpx, py_min, py_max, dpy [s/m]
    ! instead of those of bearing and trace velocity. bi and ci are the indices
    ! along px and py.
    type(Slowness) :: s_grid
    double precision px_min, px_max, dpx, py_min, py_max, dpy
    integer k

    px_min = s_grid%bearing_min
    px_max = s_grid%bearing_max
    dpx    = s_grid%dth
    py_min = s_grid%trcvel_min
    py_max = s_grid%trcvel_max
    dpy    = s_grid%dc

    if (px_max < px_min .or. py_max < py_min .or. .not. dpx > 0. .or. .not. dpy > 0.) then
      write(6,*) 'ERROR: square grid needs <px_min> <px_max> <dpx> <py_min> <py_max> <dpy>. Exiting ...'
      call exit(1)
    endif
    if (max(abs(px_min),abs(px_max),abs(py_min),abs(py_max)) > 0.1) then
      write(6,*) 'ERROR: slowness larger than 0.1 s/m; the square grid must be given in s/m. Exiting ...'
      call exit(1)
    endif

    s_grid%n_b = nint((px_max - px_min)/dpx) + 1
    s_grid%n_c = nint((py_max - py_min)/dpy) + 1
    allocate(s_grid%px_axis(s_grid%n_b), s_grid%py_axis(s_grid%n_c))
    call linspace(from=px_min, to=px_max, array=s_grid%px_axis)
    call linspace(from=py_min, to=py_max, array=s_grid%py_axis)
    ! exactly zero at the origin
    where (abs(s_grid%px_axis) < 1.d-6*dpx) s_grid%px_axis = 0.
    where (abs(s_grid%py_axis) < 1.d-6*dpy) s_grid%py_axis = 0.

    s_grid%n_beams = s_grid%n_b * s_grid%n_c
    allocate(s_grid%px(s_grid%n_beams), s_grid%py(s_grid%n_beams))
    allocate(s_grid%bi(s_grid%n_beams), s_grid%ci(s_grid%n_beams))
    do k=1,s_grid%n_beams
      call s_grid_1d_to_2d_index(k,s_grid%n_b,s_grid%bi(k),s_grid%ci(k))
      s_grid%px(k) = s_grid%px_axis(s_grid%bi(k))
      s_grid%py(k) = s_grid%py_axis(s_grid%ci(k))
    end do
  end subroutine


  logical function is_square(s_grid)
    type(Slowness), intent(in) :: s_grid
    is_square = s_grid%tele_local == 'square'
  end function


  subroutine beam_direction(s_grid,k,bearing,trcvel)
    ! Bearing and trace velocity of beam k. The latter is infinite at the origin.
    type(Slowness), intent(in) :: s_grid
    integer, intent(in) :: k
    double precision, intent(out) :: bearing, trcvel
    double precision px, py

    if (is_square(s_grid)) then
      px = s_grid%px(k)
      py = s_grid%py(k)
      call convert_slowness(px,py,bearing,trcvel)
    else
      bearing = s_grid%bearing(s_grid%bi(k))
      trcvel  = s_grid%trcvel(s_grid%ci(k))
    endif
  end subroutine

  subroutine span_grids(s_grid,sponge_factor,sponge_n,sponge)
    ! The slowness grid of interest and, if sponge_factor > 0, the sponge around it
    type(Slowness), intent(inout) :: s_grid
    double precision, intent(in)  :: sponge_factor
    integer, intent(in) :: sponge_n
    type(Slowness), intent(out) :: sponge

    if (is_square(s_grid)) then
      call span_square_grid(s_grid)
    else
      call span_slowness_grid(s_grid)
    endif

    sponge%n_beams = 0
    if (sponge_factor > 0.) then
      if (is_square(s_grid)) then
        write(6,*) 'NOTE: --sponge is not used with the square grid'
      else
        call span_sponge_grid(s_grid,sponge_factor,sponge_n,sponge)
      endif
    endif
  end subroutine


  subroutine print_grid(s_grid)
    type(Slowness), intent(in) :: s_grid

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
  end subroutine

  subroutine s_grid_1d_to_2d_index(k,width_grid,bi,ci)
   integer k, bi, ci, width_grid

   bi = modulo((k-1),width_grid) + 1
   ci = (k-1) / width_grid + 1
  end subroutine

  subroutine beamgrid_maximum(results,k_max)
   integer k_max, tmp(1)
   double precision, allocatable, dimension (:) :: results
   
   tmp      = maxloc(results(:))
   k_max    = tmp(1)
  end subroutine


  subroutine beamgrid(statistic,start_sample,srate,binsize,s_grid,n_instr,r,counts,results)
    integer start_sample, binsize, k, n_instr
    double precision  det_stat, srate, px, py
    double precision, allocatable, dimension(:) :: results
    double precision, allocatable, dimension(:,:) :: r, counts
    character(40) statistic
    type(Slowness) :: s_grid
   
    !$omp parallel &
    !$omp& default (private) &
    !$omp& shared  (statistic,results,s_grid,start_sample,binsize,n_instr,srate,counts,r)
    !$omp do
    do k=1,s_grid%n_beams
      px = s_grid%px(k)
      py = s_grid%py(k)
      
      if (statistic .eq. 'fisher') then
        call compute_f_ratio(start_sample,binsize,n_instr,srate,counts,r,px,py,det_stat)
      
      else if (statistic .eq. 'correlation') then
        call compute_mccm(start_sample,binsize,n_instr,srate,counts,r,px,py,det_stat)
      endif

      results(k) = det_stat
    end do
    !$omp end do
    !$omp end parallel
  end subroutine


  subroutine sample_lag_range(s_grid,n_instr,r,srate,lag_min,lag_max)
    ! Smallest and largest sample delay over all beams and sensors
    integer n_instr, lag_min, lag_max, lag, k, c
    double precision srate
    double precision, allocatable, dimension(:,:) :: r
    type(Slowness) :: s_grid

    lag_min = 0
    lag_max = 0
    do c=1,n_instr
      do k=1,s_grid%n_beams
        lag = nint(srate*(s_grid%px(k)*r(c,1) + s_grid%py(k)*r(c,2)))
        lag_min = min(lag_min, lag)
        lag_max = max(lag_max, lag)
      end do
    end do
  end subroutine


  logical function sponge_option(arg,factor,n_axis)
    ! Read --sponge=X or --sponge-n=N; false if arg is something else
    character(*), intent(in) :: arg
    double precision, intent(inout) :: factor
    integer, intent(inout) :: n_axis
    integer eof

    sponge_option = .true.
    if (index(arg,'--sponge=') == 1) then
      read(arg(10:),*,iostat=eof) factor
      if (eof /= 0 .or. .not. factor > 1.) then
        write(6,*) 'ERROR: --sponge needs a number larger than 1. Exiting ...'
        call exit(1)
      endif
    elseif (index(arg,'--sponge-n=') == 1) then
      read(arg(12:),*,iostat=eof) n_axis
      if (eof /= 0 .or. n_axis < 3) then
        write(6,*) 'ERROR: --sponge-n needs a whole number of at least 3. Exiting ...'
        call exit(1)
      endif
    else
      sponge_option = .false.
    endif
  end function


  subroutine span_sponge_grid(s_grid,factor,n_axis,sponge)
    ! Square (px,py) grid of beams around the slowness grid of interest
    !
    ! It runs from -factor*p_max to factor*p_max in both directions, with p_max the
    ! largest horizontal slowness of s_grid, and includes the origin. Beams that
    ! are within s_grid are left out. The sponge beams are only used to find out
    ! if the maximum of s_grid is a real maximum, or the flank of one outside it.
    ! Not for the square grid, which covers the area around the origin itself.
    type(Slowness), intent(in)  :: s_grid
    double precision, intent(in) :: factor
    integer, intent(in) :: n_axis                  ! beams per axis
    type(Slowness), intent(out) :: sponge
    double precision p_max, dp, px, py, bearing, trcvel, c_low, c_high, b_mid, b_half
    integer i, j, pass, n, n_half, n_c

    n_half = max(1, n_axis/2)                      ! -n_half .. n_half has the origin
    p_max  = 1.d0/minval(s_grid%trcvel)
    dp     = factor*p_max/n_half

    ! limits of s_grid, half a grid step beyond its outer beams
    n_c    = s_grid%n_c
    c_low  = s_grid%trcvel(1)   - 0.5d0*s_grid%dc
    c_high = s_grid%trcvel(n_c) + 0.5d0*s_grid%dc
    if (n_c > 1) c_high = s_grid%trcvel(n_c) + 0.5d0*(s_grid%trcvel(n_c) - s_grid%trcvel(n_c-1))
    b_mid  = 0.5d0*(s_grid%bearing_min + s_grid%bearing_max)
    b_half = 0.5d0*(s_grid%bearing_max - s_grid%bearing_min + s_grid%dth)

    do pass=1,2                                    ! count, then store
      n = 0
      do j=-n_half,n_half
        do i=-n_half,n_half
          px = i*dp
          py = j*dp
          if (i /= 0 .or. j /= 0) then
            call convert_slowness(px,py,bearing,trcvel)
            if (trcvel > c_low .and. trcvel < c_high .and. &
  &             abs(modulo(bearing - b_mid + 180.d0, 360.d0) - 180.d0) <= b_half) cycle
          endif
          n = n + 1
          if (pass == 2) then
            sponge%px(n) = px
            sponge%py(n) = py
          endif
        end do
      end do
      if (pass == 1) allocate(sponge%px(n), sponge%py(n))
    end do
    sponge%n_beams = n
  end subroutine


  logical function on_grid_edge(s_grid,k)
    ! True if the grid ends at beam k, so that a maximum there is not resolved.
    ! A bearing grid that covers the full circle has no edge, nor does an axis
    ! with a single value (fixed bearing and/or trace velocity).
    integer k
    logical full_circle
    type(Slowness) :: s_grid

    full_circle = .not. is_square(s_grid) .and. &
  &               s_grid%bearing_max - s_grid%bearing_min + s_grid%dth > 360.d0 - 1.d-6

    on_grid_edge = .false.
    if (s_grid%n_b > 1 .and. .not. full_circle) then
      on_grid_edge = s_grid%bi(k) == 1 .or. s_grid%bi(k) == s_grid%n_b
    endif
    if (s_grid%n_c > 1) then
      on_grid_edge = on_grid_edge .or. s_grid%ci(k) == 1 .or. s_grid%ci(k) == s_grid%n_c
    endif
  end function


  subroutine get_windows(tbinsize,overlap,header,binsize,hop,n_bins)
    ! Window length and step in samples, and the number of windows
    !
    ! All windows that are within the record are used: window bin starts at
    ! sample (bin-1)*hop+1, for bin = 1 .. n_bins.
    double precision, intent(in) :: tbinsize       ! window length [s]
    integer, intent(in)  :: overlap                ! overlap [%]
    type(WFHeader), intent(in) :: header
    integer, intent(out) :: binsize, hop, n_bins

    binsize = nint(tbinsize*header%srate)
    hop     = max(1, int(binsize - binsize*overlap/100.))
    n_bins  = 0
    if (header%n_samples >= binsize) n_bins = (header%n_samples - binsize)/hop + 1

    if (n_bins < 1) then
      write(6,*) ''
      write(6,*) 'ERROR: Record is shorter than the time bin. Exiting ...'
      write(6,*) ''
      call exit(1)
    endif
  end subroutine


  subroutine prepare_windows(tbinsize,overlap,header,s_grid,n_instr,r,counts, &
  &                          binsize,hop,n_bins,max_win,pad,x,cum_sq,sponge)
    ! Windowing and padded data for beamgrid_windows
    !
    ! In the first and last windows, the delayed segments of some sensors can
    ! extend beyond the record; zeros are used there.
    double precision, intent(in) :: tbinsize       ! window length [s]
    integer, intent(in)  :: overlap                ! overlap [%]
    integer, intent(in)  :: n_instr
    type(WFHeader) :: header
    type(Slowness) :: s_grid
    double precision, allocatable, dimension(:,:) :: r, counts
    integer, intent(out) :: binsize, hop           ! window length and step [samples]
    integer, intent(out) :: n_bins                 ! number of windows
    integer, intent(out) :: max_win                ! windows per call of beamgrid_windows
    integer, intent(out) :: pad                    ! zeros before and after the record
    real(bk), allocatable, dimension(:,:) :: x
    double precision, allocatable, dimension(:,:) :: cum_sq
    type(Slowness), optional :: sponge             ! has larger delays than s_grid
    integer lag_min, lag_max

    call get_windows(tbinsize,overlap,header,binsize,hop,n_bins)

    ! Caps the array with results at roughly 256 MB
    max_win = max(1, min(n_bins, 32000000/s_grid%n_beams))

    call sample_lag_range(s_grid,n_instr,r,header%srate,lag_min,lag_max)
    pad = max(lag_max,-lag_min)
    write(6,*) ''
    write(6,'(a32,f8.2,a)') ' Largest sensor delay : ', pad/header%srate, &
  &   ' s (windows this close to either end of the record can use zeros)'

    if (present(sponge)) then
      call sample_lag_range(sponge,n_instr,r,header%srate,lag_min,lag_max)
      pad = max(pad,lag_max,-lag_min)
    endif

    call pad_timeseries(counts,header%n_samples,n_instr,pad,x,cum_sq)
  end subroutine


  subroutine pad_timeseries(counts,n_samples,n_instr,pad,x,cum_sq)
    ! Compact, zero-padded copy of the data, plus the running energy per sensor.
    ! Energy of samples a..b is cum_sq(b,c) - cum_sq(a-1,c)
    ! Arrays that are already allocated are used again, with the same sizes
    integer n_samples, n_instr, pad, c, i
    double precision, allocatable, dimension(:,:) :: counts, cum_sq
    real(bk), allocatable, dimension(:,:) :: x

    if (.not. allocated(x)) then
      allocate(x(1-pad:n_samples+pad,n_instr))
      allocate(cum_sq(-pad:n_samples+pad,n_instr))
    endif
    !$omp parallel do private(i)
    do c=1,n_instr
      x(:,c) = 0.
      x(1:n_samples,c) = real(counts(1:n_samples,c),bk)
      cum_sq(-pad,c) = 0.
      do i=1-pad,n_samples+pad
        cum_sq(i,c) = cum_sq(i-1,c) + dble(x(i,c))**2
      end do
    end do
    !$omp end parallel do
  end subroutine


  subroutine padded_segment(x,start_sample,binsize,n_instr,pad,segment)
    ! Copy of one window with pad samples on either side, with the sample
    ! numbers of the record as index, for use in get_bestbeam
    integer start_sample, binsize, n_instr, pad, first, last
    real(bk), allocatable, dimension(:,:) :: x
    double precision, allocatable, dimension(:,:) :: segment

    first = start_sample - pad
    last  = start_sample + binsize - 1 + pad
    if (allocated(segment)) deallocate(segment)
    allocate(segment(first:last,n_instr))
    segment(first:last,:) = x(first:last,1:n_instr)
  end subroutine


  subroutine beamgrid_windows(bin_1,n_win,binsize,hop,srate,s_grid,n_instr,r,x,cum_sq,results)
    ! Fisher ratio for all beams and for windows bin_1 .. bin_1+n_win-1
    !
    ! The delays of a beam do not depend on time, so each beam is stacked once
    ! over a stretch of windows. Its sums are kept per hop and combined into
    ! windows, so overlapping windows do not stack the same samples again.
    integer, parameter :: strip = 8192, beam_block = 64
    integer bin_1, n_win, binsize, hop, n_instr
    double precision srate
    double precision, allocatable, dimension(:,:) :: r, cum_sq, results
    real(bk), allocatable, dimension(:,:) :: x
    type(Slowness) :: s_grid

    integer q, rem, w_strip, n_strips, n_blocks, is, ib, k, c, w, h, w_1, nw, n, s0, i0, i, a
    integer lag(n_instr)
    double precision f_dof, term_1, term_2, term_3, s_b, energy
    real(bk), allocatable :: beam(:)
    double precision, allocatable :: b_full(:), b_head(:), bb_full(:), bb_head(:)

    f_dof = (1.*binsize*(n_instr-1))/(1.*n_instr*(binsize-1))

    ! a window is q whole hops plus the first rem samples of the next one
    q   = binsize / hop
    rem = mod(binsize,hop)

    w_strip  = min(n_win, max(strip/hop - q, 4*q))
    n_strips = (n_win + w_strip - 1) / w_strip
    n_blocks = (s_grid%n_beams + beam_block - 1) / beam_block

    !$omp parallel default(shared) &
    !$omp& private(is,ib,k,c,w,h,w_1,nw,n,s0,i0,i,a,lag,term_1,term_2,term_3,s_b,energy) &
    !$omp& private(beam,b_full,b_head,bb_full,bb_head)
    allocate(beam((w_strip+q)*hop))
    allocate(b_full(w_strip+q), b_head(w_strip+q), bb_full(w_strip+q), bb_head(w_strip+q))

    !$omp do collapse(2) schedule(dynamic)
    do is=1,n_strips
      do ib=1,n_blocks
        w_1 = (is-1)*w_strip                  ! windows before this strip
        nw  = min(w_strip, n_win - w_1)
        s0  = (bin_1 - 1 + w_1)*hop           ! samples before this strip
        n   = (nw-1)*hop + binsize

        do k=(ib-1)*beam_block+1, min(ib*beam_block, s_grid%n_beams)
          do c=1,n_instr
            lag(c) = nint(srate*(s_grid%px(k)*r(c,1) + s_grid%py(k)*r(c,2)))
          end do

          call stack_beam(n,n_instr,lbound(x,1),ubound(x,1),x,s0,lag,beam)

          do h=1,nw-1+q
            i0 = (h-1)*hop
            call segment_sums(rem,    beam(i0+1),    b_head(h),bb_head(h))
            call segment_sums(hop-rem,beam(i0+rem+1),b_full(h),bb_full(h))
            b_full(h)  = b_full(h)  + b_head(h)
            bb_full(h) = bb_full(h) + bb_head(h)
          end do
          h = nw+q
          b_head(h)  = 0.
          bb_head(h) = 0.
          if (rem > 0) call segment_sums(rem,beam((h-1)*hop+1),b_head(h),bb_head(h))

          do w=1,nw
            s_b    = sum(b_full(w:w+q-1))  + b_head(w+q)
            term_1 = sum(bb_full(w:w+q-1)) + bb_head(w+q)
            energy = 0.
            do c=1,n_instr
              a = s0 + (w-1)*hop - lag(c)
              energy = energy + (cum_sq(a+binsize,c) - cum_sq(a,c))
            end do
            term_2 = s_b**2 / binsize
            term_3 = energy
            results(k,w_1+w) = f_dof*(term_1 - term_2)/(term_3 - term_1/n_instr)
          end do
        end do
      end do
    end do
    !$omp end do
    deallocate(beam,b_full,b_head,bb_full,bb_head)
    !$omp end parallel
  end subroutine


  subroutine stack_beam(n,n_instr,lo,hi,x,s0,lag,beam)
    ! Delay-and-sum, four sensors per pass to limit loads and stores of the beam
    integer, intent(in) :: n, n_instr, lo, hi, s0, lag(n_instr)
    real(bk), intent(in)  :: x(lo:hi,n_instr)
    real(bk), intent(out) :: beam(n)
    integer c, i, a1, a2, a3, a4

    beam = 0.
    do c=1,n_instr-3,4
      a1 = s0 - lag(c)
      a2 = s0 - lag(c+1)
      a3 = s0 - lag(c+2)
      a4 = s0 - lag(c+3)
      do i=1,n
        beam(i) = beam(i) + x(a1+i,c) + x(a2+i,c+1) + x(a3+i,c+2) + x(a4+i,c+3)
      end do
    end do
    do c=4*(n_instr/4)+1,n_instr
      a1 = s0 - lag(c)
      do i=1,n
        beam(i) = beam(i) + x(a1+i,c)
      end do
    end do
  end subroutine


  subroutine segment_sums(n,b,s,ss)
    integer, intent(in) :: n
    real(bk), intent(in) :: b(n)
    double precision, intent(out) :: s, ss
    real(bk) t, tt
    integer i

    t  = 0.
    tt = 0.
    !$omp simd reduction(+:t,tt)
    do i=1,n
      t  = t  + b(i)
      tt = tt + b(i)*b(i)
    end do
    s  = t
    ss = tt
  end subroutine


  subroutine beam_segment(counts,n_samples,start_sample,binsize,n_instr,srate,r,px,py,segment)
    ! Copy of the samples that one beam needs for one window, with the sample
    ! numbers of the record as index. Samples outside the record are zero. For use
    ! in compute_f_ratio and get_bestbeam, if px and py can have any value.
    integer, intent(in) :: n_samples, start_sample, binsize, n_instr
    double precision, intent(in) :: srate, px, py
    double precision, allocatable, dimension(:,:) :: counts, r, segment
    integer c, pad, first, last

    pad = 0
    do c=1,n_instr
      pad = max(pad, abs(nint(srate*(px*r(c,1) + py*r(c,2)))))
    end do
    first = start_sample - pad
    last  = start_sample + binsize - 1 + pad
    if (allocated(segment)) deallocate(segment)
    allocate(segment(first:last,n_instr))
    segment = 0.
    first = max(first,1)
    last  = min(last,n_samples)
    segment(first:last,:) = counts(first:last,1:n_instr)
  end subroutine


  subroutine steering_vectors(n,px,py,n_instr,r,omega,wr,wi)
    ! Real and imaginary part of exp(-i*omega*dt), for n beams and all sensors
    integer, intent(in) :: n, n_instr
    double precision, intent(in)  :: px(n), py(n), omega
    double precision, allocatable, dimension(:,:), intent(in) :: r
    double precision, intent(out) :: wr(n,n_instr), wi(n,n_instr)
    integer c, k

    do c=1,n_instr
      do k=1,n
        wr(k,c) =  cos(omega*(px(k)*r(c,1) + py(k)*r(c,2)))
        wi(k,c) = -sin(omega*(px(k)*r(c,1) + py(k)*r(c,2)))
      end do
    end do
  end subroutine


  subroutine steered_power(n,n_instr,wr,wi,spectrum,power)
    ! Power of the sum of the aligned sensors at one frequency, for n beams
    integer, intent(in) :: n, n_instr
    double precision, intent(in)  :: wr(n,n_instr), wi(n,n_instr)
    double complex, intent(in)    :: spectrum(n_instr)
    double precision, intent(out) :: power(n)
    double precision er(n), ei(n), a, b
    integer c, k

    er = 0.
    ei = 0.
    do c=1,n_instr
      a = dble(spectrum(c))
      b = dimag(spectrum(c))
      do k=1,n
        er(k) = er(k) + a*wr(k,c) - b*wi(k,c)
        ei(k) = ei(k) + a*wi(k,c) + b*wr(k,c)
      end do
    end do
    do k=1,n
      power(k) = er(k)**2 + ei(k)**2
    end do
  end subroutine


  integer function centre_beam(s_grid)
    ! Beam in the middle of the slowness grid; the origin if a square grid is
    ! symmetric with an odd number of points
    type(Slowness), intent(in) :: s_grid
    integer k

    centre_beam = 1
    do k=1,s_grid%n_beams
      if (s_grid%bi(k) == s_grid%n_b/2 + 1 .and. s_grid%ci(k) == s_grid%n_c/2 + 1) centre_beam = k
    end do
  end function


  subroutine array_response(n_instr,r,s_grid,k_ref,f_1,df,n_freq,response)
    ! Theoretical response of the array to a plane wave with the slowness of beam
    ! k_ref: the power of all beams, relative to that of beam k_ref
    !
    !   | 1/N sum_c exp(-i*omega*(p - p_ref).r_c) |**2
    !
    ! averaged over n_freq frequencies, from f_1 in steps of df [Hz]. All
    ! frequencies have the same weight, as for a signal with a flat spectrum.
    integer, parameter :: beam_block = 128
    integer, intent(in) :: n_instr, k_ref, n_freq
    double precision, allocatable, dimension(:,:), intent(in) :: r
    type(Slowness), intent(in) :: s_grid
    double precision, intent(in)  :: f_1, df
    double precision, intent(out) :: response(:)
    double precision wr(beam_block*n_instr), wi(beam_block*n_instr), p(beam_block)
    double complex wave(n_instr)
    integer i, f, k_1, k_2, n

    wave = (1.d0, 0.d0)                       ! aligned for slowness p - p_ref = 0

    !$omp parallel do schedule(dynamic) private(f,k_1,k_2,n,wr,wi,p)
    do i=1,(s_grid%n_beams + beam_block - 1)/beam_block
      k_1 = (i-1)*beam_block + 1
      k_2 = min(i*beam_block, s_grid%n_beams)
      n   = k_2 - k_1 + 1
      response(k_1:k_2) = 0.
      do f=1,n_freq
        call steering_vectors(n,s_grid%px(k_1:k_2)-s_grid%px(k_ref),s_grid%py(k_1:k_2)-s_grid%py(k_ref), &
  &                           n_instr,r,2*pi*(f_1 + (f-1)*df),wr,wi)
        call steered_power(n,n_instr,wr,wi,wave,p)
        response(k_1:k_2) = response(k_1:k_2) + p(1:n)
      end do
      response(k_1:k_2) = response(k_1:k_2)/dble(n_instr)**2/n_freq
    end do
    !$omp end parallel do
  end subroutine


  subroutine compute_f_ratio(start_sample,binsize,n_instr,srate,counts,r,px,py,f_ratio)
    integer start_sample, binsize, c, ss_c, es_c, n_instr
    double precision f_dof, term_1, term_2, term_3, term_4, f_ratio, srate, px, py

    double precision, allocatable, dimension(:,:) :: r, counts
    double precision :: sum_c(binsize), sum_c_sq(binsize)

    f_dof = (1.*binsize*(n_instr-1))/(1.*n_instr*(binsize-1))
    sum_c(:) = 0.
    sum_c_sq(:) = 0.

    do c=1,n_instr
      ss_c     = start_sample - nint(srate*(px*r(c,1) + py*r(c,2)))
      es_c     = ss_c + (binsize-1)
      sum_c    = sum_c    + counts(ss_c:es_c,c)
      sum_c_sq = sum_c_sq + counts(ss_c:es_c,c)**2
    end do

    term_1 = sum(sum_c**2)
    term_2 = sum(sum_c)**2 / binsize
    term_3 = sum(sum_c_sq)
    term_4 = term_1 / n_instr
    f_ratio = f_dof*(term_1 - term_2)/(term_3 - term_4)

  end subroutine


  subroutine compute_mccm(start_sample,binsize,n_instr,srate,counts,r,px,py,mccm)
    integer start_sample, binsize, c, ss_c, es_c, n_instr
    double precision px, py, srate, mccm

    double precision, allocatable, dimension(:,:) :: r, counts
    double precision :: sum_c(binsize)

    sum_c(:) = 0.

    do c=1,n_instr
      ss_c     = start_sample - nint(srate*(px*r(c,1) + py*r(c,2)))
      es_c     = ss_c + (binsize-1)
      sum_c    = sum_c + counts(ss_c:es_c,c)
    end do
    sum_c = sum_c / n_instr

    mccm = maxval( sum_c )

  end subroutine


  subroutine get_bestbeam(bin,start_sample,header,counts,binsize,n_instr,overlap,r,px,py,bestbeam,prms,p2p,freq)
    integer binsize, n_instr, bin, start_sample, end_sample, overlap, c, ss_c, es_c
    integer, parameter :: ndim = 1
    double precision prms, p2p, px, py
    double precision, allocatable, dimension (:,:) :: r, counts, bb, bestbeam
    type(Frequency) :: freq
    type(WFHeader) :: header

    allocate(bb(binsize,ndim))
    
    bb(1:binsize,1:ndim) = 0.

    do c=1,n_instr
      ss_c = start_sample - nint(header%srate*(px*r(c,1) + py*r(c,2)))
      es_c = ss_c + (binsize-1)
      bb(1:binsize,1) = bb(1:binsize,1) + counts(ss_c:es_c,c)
    end do

    bb = bb / n_instr

    prms = sqrt(sum(bb(:,1)**2)/size(bb) )
    p2p = maxval(bb(:,1)) - minval(bb(:,1))

    ! Measures from Barnes et al., 1993, Geophysics
    call get_freq_parameters(binsize,header%srate,bb,freq)

    if (mod(bin,int(binsize/overlap)) .eq. 0) then
      end_sample = start_sample + (binsize-1)
      bestbeam(start_sample:end_sample,1) = bb(1:binsize,1)
    endif    

    deallocate(bb)
  end subroutine


  subroutine get_XtX_matrices(coarray,n_pairs,XtX,XtXinv)
   integer n_pairs, i
   double precision, allocatable, dimension(:,:) :: coarray, XtX, XtXinv
   double precision determinant

   XtX(1,1) = 0.
   XtX(2,2) = 0.
   XtX(1,2) = 0.
   XtX(2,1) = 0.
   do i=1,n_pairs
    XtX(1,1) = XtX(1,1) + coarray(i,1)*coarray(i,1)
    XtX(1,2) = XtX(1,2) + coarray(i,1)*coarray(i,2)
    XtX(2,1) = XtX(2,1) + coarray(i,2)*coarray(i,1)
    XtX(2,2) = XtX(2,2) + coarray(i,2)*coarray(i,2)
   end do

   determinant = XtX(1,1)*XtX(2,2)-XtX(2,1)*XtX(1,2)
   XtXinv(1,1) = (1./determinant)*XtX(2,2)
   XtXinv(2,2) = (1./determinant)*XtX(1,1)
   XtXinv(1,2) = (-1./determinant)*XtX(2,1)
   XtXinv(2,1) = (-1./determinant)*XtX(1,2)
  end subroutine


  subroutine get_cc_traces(counts_bin,binsize,fbinsize,n_instr,cc_traces)
   integer i, j, n_instr, n_pairs, binsize, fbinsize, lag_max
   double precision c_max, energy(n_instr)
   double precision, allocatable, dimension (:,:) :: counts_bin, cc_traces
   double complex, allocatable, dimension (:,:)   :: spectra
   type(CrossCorrelator) :: cc

   allocate(spectra(binsize/2+1,n_instr))
   call xcorr_create(binsize,fbinsize,cc)

   do i = 1,n_instr
    call xcorr_spectrum(cc,counts_bin(:,i),spectra(:,i),energy(i))
   end do

   cc_traces = 0.0
   n_pairs = 0
   do i = 1,n_instr
    do j = i+1,n_instr
     n_pairs = n_pairs + 1
     call xcorr_spectra(cc,spectra(:,i),spectra(:,j),energy(i),energy(j), &
  &                     cc_traces(1:fbinsize,n_pairs),lag_max,c_max)
    end do 
   end do

   call xcorr_destroy(cc)
   deallocate(spectra)
  end subroutine

  end module
