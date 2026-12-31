  ! Entry points for the Python interface in python/beamforming
  !
  ! Data are passed in memory: nothing is read, written or printed. Python checks the
  ! arguments and determines the sizes of the output arrays with bf_grid_size,
  ! bf_windows and bf_bands. The calculations are done by the same routines as in the
  ! programs timefisher, ccts, tdoa and freqfisher.

  module beamform_c
  use, intrinsic :: iso_c_binding, only: c_int, c_double, c_float, c_ptr, c_associated, c_f_pointer
  use sa_array
  use sa_tdoa
  use sa_fk
  implicit none
  private
  public :: bf_grid_size, bf_grid, bf_windows, bf_bands, bf_array_response
  public :: bf_timefisher, bf_ccts, bf_tdoa, bf_freqfisher

  contains

  ! ---- Slowness grid, windows and frequency bands ----

  subroutine setup_grid(grid_type,limits,s_grid,sponge_factor,sponge_n,sponge)
    ! limits has the six grid parameters, in the order of the command line
    integer(c_int), intent(in) :: grid_type        ! 0: tele, 1: local, 2: square
    real(c_double), intent(in) :: limits(6)
    type(Slowness), intent(out) :: s_grid
    real(c_double), intent(in), optional :: sponge_factor
    integer(c_int), intent(in), optional :: sponge_n
    type(Slowness), intent(out), optional :: sponge

    s_grid%bearing_min = limits(1)
    s_grid%bearing_max = limits(2)
    s_grid%dth         = limits(3)
    s_grid%trcvel_min  = limits(4)
    s_grid%trcvel_max  = limits(5)
    s_grid%dc          = limits(6)
    select case (grid_type)
    case (0)
      s_grid%tele_local = 'tele'
    case (1)
      s_grid%tele_local = 'local'
    case default
      s_grid%tele_local = 'square'
    end select

    if (is_square(s_grid)) then
      call span_square_grid(s_grid)
    else
      call span_slowness_grid(s_grid)
    endif

    if (present(sponge)) then
      sponge%n_beams = 0
      if (sponge_factor > 0. .and. .not. is_square(s_grid)) then
        call span_sponge_grid(s_grid,sponge_factor,sponge_n,sponge)
      endif
    endif
  end subroutine

  subroutine bf_grid_size(grid_type,limits,n_b,n_c) bind(C, name='bf_grid_size')
    integer(c_int), value, intent(in) :: grid_type
    real(c_double), intent(in)  :: limits(6)
    integer(c_int), intent(out) :: n_b, n_c
    type(Slowness) :: s_grid

    call setup_grid(grid_type,limits,s_grid)
    n_b = s_grid%n_b
    n_c = s_grid%n_c
  end subroutine

  subroutine bf_grid(grid_type,limits,n_b,n_c,axis_b,axis_c,px,py,bearing,trcvel) bind(C, name='bf_grid')
    integer(c_int), value, intent(in) :: grid_type, n_b, n_c
    real(c_double), intent(in)  :: limits(6)
    real(c_double), intent(out) :: axis_b(n_b), axis_c(n_c)
    real(c_double), intent(out), dimension(n_b*n_c) :: px, py, bearing, trcvel
    type(Slowness) :: s_grid
    integer k

    call setup_grid(grid_type,limits,s_grid)
    if (is_square(s_grid)) then
      axis_b = s_grid%px_axis
      axis_c = s_grid%py_axis
    else
      axis_b = s_grid%bearing
      axis_c = s_grid%trcvel
    endif
    px = s_grid%px
    py = s_grid%py
    do k=1,s_grid%n_beams
      call beam_direction(s_grid,k,bearing(k),trcvel(k))
    end do
  end subroutine

  subroutine bf_windows(n_samples,srate,window,overlap,binsize,hop,n_win) bind(C, name='bf_windows')
    ! n_samples must be at least one window
    integer(c_int), value, intent(in) :: n_samples, overlap
    real(c_double), value, intent(in) :: srate, window
    integer(c_int), intent(out) :: binsize, hop, n_win

    call get_windows(window,overlap,make_header(n_samples,srate),binsize,hop,n_win)
  end subroutine

  subroutine bf_bands(srate,binsize,f_min,f_max,f_step,smoother,n_octave,n_max,n_band,step,centre,edges,n_freq) &
  &          bind(C, name='bf_bands')
    ! The arrays are only filled if they are large enough, so call this with n_max = 0
    ! to find n_band
    integer(c_int), value, intent(in) :: binsize, smoother, n_octave, n_max
    real(c_double), value, intent(in) :: srate, f_min, f_max, f_step
    integer(c_int), intent(out) :: n_band, n_freq(n_max)
    real(c_double), intent(out) :: step, centre(n_max), edges(2,n_max)
    type(FrequencyBands) :: bands

    call setup_bands(srate,binsize,make_frequency(f_min,f_max,f_step,smoother),int(n_octave),bands)
    n_band = bands%n_band
    step   = bands%step
    if (n_max < 1 .or. n_max < n_band) return
    centre(1:n_band)  = bands%centre
    edges(:,1:n_band) = bands%edges
    n_freq(1:n_band)  = bands%last - bands%first + 1
  end subroutine

  function make_header(n_samples,srate) result(header)
    integer(c_int), intent(in) :: n_samples
    real(c_double), intent(in) :: srate
    type(WFHeader) :: header

    header%n_samples = n_samples
    header%srate     = srate
    header%tzero     = 0.
  end function

  function make_frequency(f_min,f_max,f_step,smoother) result(freq)
    real(c_double), intent(in) :: f_min, f_max, f_step
    integer(c_int), intent(in) :: smoother
    type(Frequency) :: freq

    freq%f_min    = f_min
    freq%f_max    = f_max
    freq%f_step   = f_step
    freq%smoother = smoother
  end function

  subroutine setup_data(n_samples,n_instr,data,offsets,counts,r)
    ! Copies of the input, with the first sensor as beam reference
    integer(c_int), intent(in) :: n_samples, n_instr
    real(c_double), intent(in) :: data(n_samples,n_instr), offsets(n_instr,2)
    double precision, allocatable, dimension(:,:), intent(out) :: counts, r
    integer i

    allocate(counts(n_samples,n_instr), r(n_instr,2))
    counts = data
    do i=1,2
      r(:,i) = offsets(:,i) - offsets(1,i)
    end do
  end subroutine

  integer function set_threads(n_threads)
    ! Returns the previous number, to restore it afterwards. 0 changes nothing.
    !$ use omp_lib, only: omp_get_max_threads, omp_set_num_threads
    integer, intent(in) :: n_threads

    set_threads = 0
    !$ set_threads = omp_get_max_threads()
    !$ if (n_threads > 0) call omp_set_num_threads(n_threads)
  end function

  ! ---- Array response ----

  subroutine bf_array_response(n_instr,offsets,grid_type,limits,f_1,step,n_freq,n_beams,k_ref,response) &
  &          bind(C, name='bf_array_response')
    integer(c_int), value, intent(in) :: n_instr, grid_type, n_freq, n_beams
    real(c_double), value, intent(in) :: f_1, step
    real(c_double), intent(in)  :: offsets(n_instr,2), limits(6)
    integer(c_int), intent(out) :: k_ref           ! counted from 0
    real(c_double), intent(out) :: response(n_beams)
    double precision, allocatable :: r(:,:)
    type(Slowness) :: s_grid

    call setup_grid(grid_type,limits,s_grid)
    allocate(r(n_instr,2))
    r     = offsets
    k_ref = centre_beam(s_grid)
    call array_response(n_instr,r,s_grid,int(k_ref),f_1,step,int(n_freq),response)
    k_ref = k_ref - 1
  end subroutine

  ! ---- Time domain ----

  subroutine measure_beam(bin,n_win,header,segment,binsize,n_instr,hop,r,px,py,beam,measures)
    ! Amplitude and frequency of the best beam of one window, and store its samples
    integer, intent(in) :: bin, n_win, binsize, n_instr, hop
    type(WFHeader) :: header
    double precision, allocatable, dimension(:,:) :: segment, r, beam
    double precision, intent(in)  :: px, py
    real(c_double), intent(out) :: measures(5)     ! rms, peak to peak, f_centre, f_bandwidth, f_rms
    type(Frequency) :: freq
    double precision px_, py_, prms, p2p
    integer beam_bin

    ! get_bestbeam stores every (binsize/hop)-th window; also store the first and
    ! last one, so that the best beam covers all windows
    beam_bin = bin
    if (bin == 1 .or. bin == n_win) beam_bin = 0
    px_ = px
    py_ = py
    call get_bestbeam(beam_bin,(bin-1)*hop+1,header,segment,binsize,n_instr,hop,r,px_,py_,beam,prms,p2p,freq)
    measures = (/ prms, p2p, freq%center, freq%bandwith, freq%rms /)
  end subroutine

  subroutine grid_maxima(n_b,n_c,values,max_b,max_c)
    integer, intent(in) :: n_b, n_c
    double precision, intent(in) :: values(n_b,n_c)
    real(c_float), intent(out) :: max_b(n_b), max_c(n_c)

    max_b = real(maxval(values, dim=2), c_float)
    max_c = real(maxval(values, dim=1), c_float)
  end subroutine

  subroutine bf_timefisher(n_samples,n_instr,srate,data,offsets,window,overlap,grid_type,limits, &
  &                        sponge_factor,sponge_n,n_threads,n_b,n_c,n_win, &
  &                        best,fisher,valid,sponge_max,measures,max_b,max_c,best_beam,all_ptr) &
  &          bind(C, name='bf_timefisher')
    integer(c_int), value, intent(in) :: n_samples, n_instr, overlap, grid_type, sponge_n, n_threads
    integer(c_int), value, intent(in) :: n_b, n_c, n_win
    real(c_double), value, intent(in) :: srate, window, sponge_factor
    real(c_double), intent(in)  :: data(n_samples,n_instr), offsets(n_instr,2), limits(6)
    integer(c_int), intent(out) :: best(n_win), valid(n_win)          ! best is counted from 0
    real(c_double), intent(out) :: fisher(n_win), sponge_max(n_win), measures(5,n_win), best_beam(n_samples)
    real(c_float),  intent(out) :: max_b(n_b,n_win), max_c(n_c,n_win)
    type(c_ptr), value, intent(in) :: all_ptr      ! (n_b*n_c,n_win) for all beams, or null

    double precision, allocatable, dimension(:,:) :: counts, r, beam, cum_sq, segment, results, sponge_results
    real(bk), allocatable :: x(:,:)
    real(c_float), pointer :: all_beams(:,:)
    type(Slowness) :: s_grid, sponge
    type(WFHeader) :: header
    integer binsize, hop, n_bins, bin, bin_1, n, w, k, max_win, pad, lag_min, lag_max, n_old

    n_old = set_threads(n_threads)
    call setup_grid(grid_type,limits,s_grid,sponge_factor,sponge_n,sponge)
    call setup_data(n_samples,n_instr,data,offsets,counts,r)
    header = make_header(n_samples,srate)
    call get_windows(window,overlap,header,binsize,hop,n_bins)
    if (c_associated(all_ptr)) call c_f_pointer(all_ptr, all_beams, (/ n_b*n_c, n_win /))

    call sample_lag_range(s_grid,n_instr,r,srate,lag_min,lag_max)
    pad = max(lag_max,-lag_min)
    if (sponge%n_beams > 0) then
      call sample_lag_range(sponge,n_instr,r,srate,lag_min,lag_max)
      pad = max(pad,lag_max,-lag_min)
    endif
    call pad_timeseries(counts,n_samples,n_instr,pad,x,cum_sq)

    ! Caps the array with results at roughly 256 MB
    max_win = max(1, min(n_win, 32000000/s_grid%n_beams))
    allocate(results(s_grid%n_beams,max_win), beam(n_samples,1))
    if (sponge%n_beams > 0) allocate(sponge_results(sponge%n_beams,max_win))
    beam       = 0.
    sponge_max = 0.

    do bin_1 = 1, n_win, max_win
      n = min(max_win, n_win - bin_1 + 1)
      call beamgrid_windows(bin_1,n,binsize,hop,srate,s_grid,n_instr,r,x,cum_sq,results)
      if (sponge%n_beams > 0) then
        call beamgrid_windows(bin_1,n,binsize,hop,srate,sponge,n_instr,r,x,cum_sq,sponge_results)
      endif
      if (c_associated(all_ptr)) all_beams(:,bin_1:bin_1+n-1) = real(results(:,1:n), c_float)

      do w = 1, n
        bin = bin_1 + w - 1
        k   = maxloc(results(:,w), dim=1)
        best(bin)   = k - 1
        fisher(bin) = results(k,w)
        valid(bin)  = merge(0, 1, on_grid_edge(s_grid,k))
        if (sponge%n_beams > 0) then
          sponge_max(bin) = maxval(sponge_results(:,w))
          valid(bin) = merge(1, 0, fisher(bin) >= sponge_max(bin))
        endif
        call grid_maxima(int(n_b),int(n_c),results(:,w),max_b(:,bin),max_c(:,bin))
        call padded_segment(x,(bin-1)*hop+1,binsize,n_instr,pad,segment)
        call measure_beam(bin,int(n_win),header,segment,binsize,int(n_instr),hop,r,s_grid%px(k),s_grid%py(k), &
  &                       beam,measures(:,bin))
      end do
    end do
    best_beam = beam(:,1)
    n_old = set_threads(n_old)
  end subroutine

  subroutine bf_ccts(n_samples,n_instr,srate,data,offsets,window,overlap,oversampling,grid_type,limits, &
  &                  sponge_factor,sponge_n,n_threads,n_b,n_c,n_win, &
  &                  best,ccts,fisher,valid,sponge_max,measures,max_b,max_c,best_beam,all_ptr) &
  &          bind(C, name='bf_ccts')
    integer(c_int), value, intent(in) :: n_samples, n_instr, overlap, oversampling, grid_type, sponge_n, n_threads
    integer(c_int), value, intent(in) :: n_b, n_c, n_win
    real(c_double), value, intent(in) :: srate, window, sponge_factor
    real(c_double), intent(in)  :: data(n_samples,n_instr), offsets(n_instr,2), limits(6)
    integer(c_int), intent(out) :: best(n_win), valid(n_win)          ! best is counted from 0
    ! Fisher ratio of the correlation functions, and of the data for the same beam
    real(c_double), intent(out) :: ccts(n_win), fisher(n_win)
    real(c_double), intent(out) :: sponge_max(n_win), measures(5,n_win), best_beam(n_samples)
    real(c_float),  intent(out) :: max_b(n_b,n_win), max_c(n_c,n_win)
    type(c_ptr), value, intent(in) :: all_ptr      ! (n_b*n_c,n_win) for all beams, or null

    double precision, allocatable, dimension(:,:) :: counts, r, beam, counts_bin, segment, results, sponge_results
    double precision, allocatable, dimension(:,:) :: coarray, cc_traces, cc_cum_sq
    real(bk), allocatable :: cc_padded(:,:)
    real(c_float), pointer :: all_beams(:,:)
    type(Slowness) :: s_grid, sponge
    type(WFHeader) :: header
    double precision fsrate, px, py
    integer binsize, fbinsize, hop, n_bins, bin, start_sample, k, pad, lag_min, lag_max, n_pairs, n_old

    n_old = set_threads(n_threads)
    call setup_grid(grid_type,limits,s_grid,sponge_factor,sponge_n,sponge)
    call setup_data(n_samples,n_instr,data,offsets,counts,r)
    header = make_header(n_samples,srate)
    call get_windows(window,overlap,header,binsize,hop,n_bins)
    if (c_associated(all_ptr)) call c_f_pointer(all_ptr, all_beams, (/ n_b*n_c, n_win /))

    fbinsize = max(1,oversampling)*binsize
    fsrate   = (1.0*fbinsize/binsize)*srate
    n_pairs  = n_instr*(n_instr-1)/2
    allocate(coarray(n_pairs,2), counts_bin(binsize,n_instr), cc_traces(fbinsize,n_pairs))
    allocate(results(s_grid%n_beams,1), beam(n_samples,1))
    if (sponge%n_beams > 0) allocate(sponge_results(sponge%n_beams,1))
    beam       = 0.
    sponge_max = 0.

    call get_co_array(r,n_instr,coarray)
    call sample_lag_range(s_grid,n_pairs,coarray,fsrate,lag_min,lag_max)
    pad = max(lag_max,-lag_min)
    if (sponge%n_beams > 0) then
      call sample_lag_range(sponge,n_pairs,coarray,fsrate,lag_min,lag_max)
      pad = max(pad,lag_max,-lag_min)
    endif

    do bin = 1, n_win
      start_sample = (bin-1)*hop + 1
      counts_bin   = counts(start_sample:start_sample+binsize-1,:)
      call window_data(n_instr,binsize,counts_bin)
      call get_cc_traces(counts_bin,binsize,fbinsize,n_instr,cc_traces)
      call pad_timeseries(cc_traces,fbinsize,n_pairs,pad,cc_padded,cc_cum_sq)
      call beamgrid_windows(1,1,fbinsize,fbinsize,fsrate,s_grid,n_pairs,coarray,cc_padded,cc_cum_sq,results)
      if (c_associated(all_ptr)) all_beams(:,bin) = real(results(:,1), c_float)

      k  = maxloc(results(:,1), dim=1)
      px = s_grid%px(k)
      py = s_grid%py(k)
      best(bin)  = k - 1
      ccts(bin)  = results(k,1)
      valid(bin) = merge(0, 1, on_grid_edge(s_grid,k))
      if (sponge%n_beams > 0) then
        call beamgrid_windows(1,1,fbinsize,fbinsize,fsrate,sponge,n_pairs,coarray,cc_padded,cc_cum_sq,sponge_results)
        sponge_max(bin) = maxval(sponge_results)
        valid(bin) = merge(1, 0, ccts(bin) >= sponge_max(bin))
      endif
      call grid_maxima(int(n_b),int(n_c),results(:,1),max_b(:,bin),max_c(:,bin))

      call beam_segment(counts,n_samples,start_sample,binsize,n_instr,srate,r,px,py,segment)
      call compute_f_ratio(start_sample,binsize,int(n_instr),header%srate,segment,r,px,py,fisher(bin))
      call measure_beam(bin,int(n_win),header,segment,binsize,int(n_instr),hop,r,px,py,beam,measures(:,bin))
    end do
    best_beam = beam(:,1)
    n_old = set_threads(n_old)
  end subroutine

  subroutine bf_tdoa(n_samples,n_instr,srate,data,offsets,window,overlap,oversampling,robust,n_threads,n_win, &
  &                  px,py,fisher,mccm,error,sigma,q,bear_dev,vel_dev,n_used,bearing,trcvel,measures,best_beam) &
  &          bind(C, name='bf_tdoa')
    integer(c_int), value, intent(in) :: n_samples, n_instr, overlap, oversampling, robust, n_threads, n_win
    real(c_double), value, intent(in) :: srate, window
    real(c_double), intent(in)  :: data(n_samples,n_instr), offsets(n_instr,2)
    real(c_double), intent(out), dimension(n_win) :: px, py, fisher, mccm, error, sigma, q, bear_dev, vel_dev
    real(c_double), intent(out) :: bearing(n_win), trcvel(n_win), measures(5,n_win), best_beam(n_samples)
    integer(c_int), intent(out) :: n_used(n_win)

    double precision, allocatable, dimension(:,:) :: counts, r, beam, counts_bin, segment, coarray
    double precision, allocatable, dimension(:)   :: dt, c
    type(WFHeader) :: header
    type(CrossCorrelator) :: cc
    double precision fsrate
    integer binsize, fbinsize, hop, n_bins, bin, start_sample, n_pairs, n_old

    n_old = set_threads(n_threads)
    call setup_data(n_samples,n_instr,data,offsets,counts,r)
    header = make_header(n_samples,srate)
    call get_windows(window,overlap,header,binsize,hop,n_bins)
    fbinsize = max(1,oversampling)*binsize
    fsrate   = (1.0*fbinsize/binsize)*srate
    n_pairs  = n_instr*(n_instr-1)/2
    allocate(coarray(n_pairs,2), beam(n_samples,1))
    call get_co_array(r,n_instr,coarray)
    beam = 0.

    !$omp parallel default(shared) private(start_sample,counts_bin,dt,c,cc,segment)
    allocate(counts_bin(binsize,n_instr), dt(n_pairs), c(n_pairs))
    call xcorr_create(binsize,fbinsize,cc)

    !$omp do schedule(dynamic)
    do bin = 1, n_win
      start_sample = (bin-1)*hop + 1
      counts_bin(1:binsize,1:n_instr) = counts(start_sample:start_sample+binsize-1,1:n_instr)
      call window_data(n_instr,binsize,counts_bin)
      call get_timelags(counts_bin,binsize,fbinsize,fsrate,n_instr,cc,dt,c)
      mccm(bin) = sum(c)/n_pairs

      call fit_plane_wave(n_pairs,coarray,dt,srate,robust /= 0,px(bin),py(bin),error(bin), &
  &                      sigma(bin),q(bin),vel_dev(bin),bear_dev(bin),n_used(bin))
      call beam_segment(counts,n_samples,start_sample,binsize,n_instr,srate,r,px(bin),py(bin),segment)
      call compute_f_ratio(start_sample,binsize,int(n_instr),header%srate,segment,r,px(bin),py(bin),fisher(bin))
    end do
    !$omp end do

    call xcorr_destroy(cc)
    deallocate(counts_bin, dt, c)
    !$omp end parallel

    ! In order of time, as the best beams of successive windows can overlap
    do bin = 1, n_win
      call beam_segment(counts,n_samples,(bin-1)*hop+1,binsize,n_instr,srate,r,px(bin),py(bin),segment)
      call measure_beam(bin,int(n_win),header,segment,binsize,int(n_instr),hop,r,px(bin),py(bin),beam,measures(:,bin))
      call convert_slowness(px(bin),py(bin),bearing(bin),trcvel(bin))
    end do
    best_beam = beam(:,1)
    n_old = set_threads(n_old)
  end subroutine

  ! ---- Frequency domain ----

  subroutine bf_freqfisher(n_samples,n_instr,srate,data,offsets,window,overlap, &
  &                        f_min,f_max,f_step,smoother,n_octave,grid_type,limits, &
  &                        sponge_factor,sponge_n,n_threads,n_b,n_c,n_band,n_win, &
  &                        best,fisher,valid,sponge_max,sensor_power,max_b,max_c,k_ref,response,all_ptr) &
  &          bind(C, name='bf_freqfisher')
    integer(c_int), value, intent(in) :: n_samples, n_instr, overlap, smoother, n_octave, grid_type, sponge_n
    integer(c_int), value, intent(in) :: n_threads, n_b, n_c, n_band, n_win
    real(c_double), value, intent(in) :: srate, window, f_min, f_max, f_step, sponge_factor
    real(c_double), intent(in)  :: data(n_samples,n_instr), offsets(n_instr,2), limits(6)
    integer(c_int), intent(out) :: best(n_band,n_win), valid(n_band,n_win), k_ref    ! beams are counted from 0
    real(c_double), intent(out), dimension(n_band,n_win) :: fisher, sponge_max, sensor_power
    real(c_float),  intent(out) :: max_b(n_b,n_band,n_win), max_c(n_c,n_band,n_win), response(n_b*n_c,n_band)
    type(c_ptr), value, intent(in) :: all_ptr      ! (n_b*n_c,n_band,n_win) for all beams, or null

    double precision, allocatable, dimension(:,:) :: counts, r
    double precision, allocatable, dimension(:,:,:) :: results, sponge_results
    double complex, allocatable :: spectra(:,:,:)
    real(c_float), pointer :: all_beams(:,:,:)
    type(Slowness) :: s_grid, sponge
    type(WFHeader) :: header
    type(FrequencyBands) :: bands
    integer binsize, hop, n_bins, bin, bin_1, n, w, b, k, max_win, n_old

    n_old = set_threads(n_threads)
    call setup_grid(grid_type,limits,s_grid,sponge_factor,sponge_n,sponge)
    call setup_data(n_samples,n_instr,data,offsets,counts,r)
    header = make_header(n_samples,srate)
    call get_windows(window,overlap,header,binsize,hop,n_bins)
    call setup_bands(srate,binsize,make_frequency(f_min,f_max,f_step,smoother),int(n_octave),bands)
    if (c_associated(all_ptr)) call c_f_pointer(all_ptr, all_beams, (/ n_b*n_c, n_band, n_win /))

    ! Windows that are processed together; limits the arrays to roughly 256 MB each
    max_win = 32000000/max(s_grid%n_beams*n_band, sponge%n_beams*n_band, 2*n_instr*bands%n_freq)
    max_win = max(1, min(n_win, 256, max_win))
    allocate(spectra(n_instr,max_win,bands%n_freq), results(s_grid%n_beams,n_band,max_win))
    if (sponge%n_beams > 0) allocate(sponge_results(sponge%n_beams,n_band,max_win))
    sponge_max = 0.

    k = centre_beam(s_grid)
    do b = 1, n_band
      call array_response(n_instr,r,s_grid,k,bands%f_1+(bands%first(b)-1)*bands%step,bands%step, &
  &                       bands%last(b)-bands%first(b)+1,results(:,b,1))
      response(:,b) = real(results(:,b,1), c_float)
    end do
    k_ref = k - 1

    do bin_1 = 1, n_win, max_win
      n = min(max_win, n_win - bin_1 + 1)
      do w = 1, n
        bin = bin_1 + w - 1
        call window_spectra(bands,int(n_instr),(bin-1)*hop+1,binsize,counts,spectra(:,w,:),sensor_power(:,bin))
      end do
      call compute_fisher_ratio(int(n_instr),n,bands,s_grid,r,spectra,sensor_power(:,bin_1:bin_1+n-1),results)
      if (sponge%n_beams > 0) then
        call compute_fisher_ratio(int(n_instr),n,bands,sponge,r,spectra,sensor_power(:,bin_1:bin_1+n-1),sponge_results)
      endif
      if (c_associated(all_ptr)) all_beams(:,:,bin_1:bin_1+n-1) = real(results(:,:,1:n), c_float)

      do w = 1, n
        bin = bin_1 + w - 1
        do b = 1, n_band
          k = maxloc(results(:,b,w), dim=1)
          best(b,bin)   = k - 1
          fisher(b,bin) = results(k,b,w)
          valid(b,bin)  = merge(0, 1, on_grid_edge(s_grid,k))
          if (sponge%n_beams > 0) then
            sponge_max(b,bin) = maxval(sponge_results(:,b,w))
            valid(b,bin) = merge(1, 0, fisher(b,bin) >= sponge_max(b,bin))
          endif
          call grid_maxima(int(n_b),int(n_c),results(:,b,w),max_b(:,b,bin),max_c(:,b,bin))
        end do
      end do
    end do
    n_old = set_threads(n_old)
  end subroutine

  end module
