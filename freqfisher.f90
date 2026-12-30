  ! Frequency-Domain Fisher Detector with command line parameters
  ! based on "Fast Frequency-Wavenumber Analysis and Fisher Signal Detection
  ! in Real-Time Infrasonic Array Data Processing", by Smart & Flinn, GJI 1971

  ! Author     : Jelle D. Assink (assink@knmi.nl)
  ! Date       : November 2010

  module fk_fisher
  use string_utility
  use sa_array
  use sa_fourier
  use sa_netcdf
  implicit none

  contains 

  subroutine compute_fisher_ratio(n_instr,n_win,n_band,band_1,band_2,f_1,df,s_grid,r,spectra,energy,fisher)
    ! Fisher ratio of all beams, for all frequency bands and a number of windows
    !
    ! The steering vectors depend on frequency, beam and sensor, but not on time.
    ! They are therefore computed once for all windows.
    integer, parameter :: beam_block = 128
    integer, intent(in) :: n_instr, n_win, n_band
    integer, intent(in) :: band_1(n_band), band_2(n_band)   ! first and last frequency of the bands
    double precision, intent(in) :: f_1, df        ! first frequency and step [Hz]
    type(Slowness), intent(in) :: s_grid
    double precision, allocatable, dimension(:,:), intent(in) :: r
    double complex, intent(in) :: spectra(:,:,:)            ! sensor, window, frequency
    double precision, intent(in)  :: energy(:,:)            ! band, window
    double precision, intent(inout) :: fisher(:,:,:)        ! beam, band, window
    integer b, i, w, f, k, k_1, k_2, n, n_groups
    double precision wr(beam_block*n_instr), wi(beam_block*n_instr)
    double precision p(beam_block), power(beam_block,n_win), total

    n_groups = (s_grid%n_beams + beam_block - 1)/beam_block

    !$omp parallel do collapse(2) schedule(dynamic) private(f,w,k,k_1,k_2,n,wr,wi,p,power,total)
    do b=1,n_band
      do i=1,n_groups
        k_1 = (i-1)*beam_block + 1
        k_2 = min(i*beam_block, s_grid%n_beams)
        n   = k_2 - k_1 + 1

        power = 0.
        do f=band_1(b),band_2(b)
          call steering_vectors(n,s_grid%px(k_1:k_2),s_grid%py(k_1:k_2),n_instr,r,2*pi*(f_1 + (f-1)*df),wr,wi)
          do w=1,n_win
            call steered_power(n,n_instr,wr,wi,spectra(:,w,f),p)
            power(1:n,w) = power(1:n,w) + p(1:n)
          end do
        end do
        power = power/dble(n_instr)**2/(band_2(b) - band_1(b) + 1)

        do w=1,n_win
          total = energy(b,w)
          do k=1,n
            fisher(k_1+k-1,b,w) = 0.
            if (total > power(k,w)) fisher(k_1+k-1,b,w) = power(k,w)/(total - power(k,w))*(n_instr-1)
          end do
        end do
      end do
    end do
    !$omp end parallel do
  end subroutine

  subroutine fixed_bands(smoother,f_1,df,n_freq,n_band,band_1,band_2,centre,edges)
    ! Bands of smoother frequencies each, out of n_freq frequencies from f_1 in steps of df
    integer, intent(in) :: smoother, n_freq
    double precision, intent(in) :: f_1, df
    integer, intent(out) :: n_band
    integer, allocatable, intent(out) :: band_1(:), band_2(:)
    double precision, allocatable, intent(out) :: centre(:), edges(:,:)
    integer b

    n_band = n_freq/smoother
    allocate(band_1(n_band), band_2(n_band), centre(n_band), edges(2,n_band))
    do b=1,n_band
      band_1(b)  = (b-1)*smoother + 1
      band_2(b)  = b*smoother
      centre(b)  = f_1 + df*((b-1)*smoother + 0.5d0*(smoother-1))
      edges(1,b) = f_1 + df*((b-1)*smoother - 0.5d0)
      edges(2,b) = f_1 + df*(b*smoother - 0.5d0)
    end do
  end subroutine

  subroutine octave_bands(n_octave,f_min,f_max,f_1,df,n_freq,n_band,band_1,band_2,centre,edges)
    ! 1/n_octave octave bands around 1 Hz * 2**(i/n_octave), that are completely between
    ! f_min and f_max. A band has the frequencies between its edges, and is left out if
    ! there are none.
    integer, intent(in) :: n_octave, n_freq
    double precision, intent(in) :: f_min, f_max, f_1, df
    integer, intent(out) :: n_band
    integer, allocatable, intent(out) :: band_1(:), band_2(:)
    double precision, allocatable, intent(out) :: centre(:), edges(:,:)
    double precision, parameter :: eps = 1.d-6
    double precision f_c, lo, hi
    integer i, i_1, i_2, k_1, k_2, step

    i_1 = floor(n_octave*log(f_min)/log(2.d0))
    i_2 = ceiling(n_octave*log(f_max)/log(2.d0))
    do step=1,2                                    ! count the bands, then store them
      n_band = 0
      do i=i_1,i_2
        f_c = 2.d0**(dble(i)/n_octave)
        lo  = f_c*2.d0**(-0.5d0/n_octave)
        hi  = f_c*2.d0**( 0.5d0/n_octave)
        if (lo < f_min*(1.d0-eps) .or. hi > f_max*(1.d0+eps)) cycle
        k_1 = max(1, ceiling((lo - f_1)/df - eps) + 1)
        k_2 = min(n_freq, ceiling((hi - f_1)/df - eps))
        if (k_2 < k_1) cycle
        n_band = n_band + 1
        if (step == 1) cycle
        band_1(n_band)  = k_1
        band_2(n_band)  = k_2
        centre(n_band)  = f_c
        edges(:,n_band) = (/ lo, hi /)
      end do
      if (step == 1) allocate(band_1(n_band), band_2(n_band), centre(n_band), edges(2,n_band))
    end do
  end subroutine

  subroutine get_cmd_parameters(n_instr,r,tbinsize,overlap,freq,s_grid,timeseries, &
  &                            sponge_factor,sponge_n,write_pxpy,n_octave)
    integer i, n_instr, overlap, iargc, n_args, sponge_n, n_octave, eof
    logical write_pxpy
    double precision sponge_factor
    double precision tbinsize
    character(40), allocatable, dimension (:) :: timeseries
    character(40) coordinates, dummy
    double precision, allocatable, dimension(:,:) :: r

    type(Slowness) :: s_grid
    type(Frequency) :: freq

    call getarg(1, dummy)
    coordinates = dummy
    if (len_trim(coordinates) == 0) then
      call printUsage()
    endif
    call get_coordinates(coordinates,n_instr,r)

    ! Optional last arguments
    n_args        = iargc()
    sponge_factor = 0.
    sponge_n      = sponge_n_default
    write_pxpy    = .false.
    n_octave      = 0
    do while (n_args > 15)
      call getarg(n_args, dummy)
      if (dummy == '--pxpy') then
        write_pxpy = .true.
      elseif (index(dummy,'--octave=') == 1) then
        read(dummy(10:),*,iostat=eof) n_octave
        if (eof /= 0 .or. n_octave < 1) then
          write(6,*) 'ERROR: --octave needs a whole number of at least 1. Exiting ...'
          call exit(1)
        endif
      elseif (.not. sponge_option(dummy,sponge_factor,sponge_n)) then
        exit
      endif
      n_args = n_args - 1
    end do

    if (n_args .ne. 15 + n_instr) then
      deallocate(r)
      deallocate(timeseries)
      call printUsage()
    endif             
    call getarg(2, dummy)
    read(dummy,*) tbinsize
    call getarg(3, dummy)
    read(dummy,*) overlap
    call getarg(4, dummy)
    read(dummy,*) freq%f_min
    call getarg(5, dummy)
    read(dummy,*) freq%f_max
    call getarg(6, dummy)
    read(dummy,*) freq%f_step
    call getarg(7, dummy)
    read(dummy,*) freq%smoother
    call getarg(8, dummy)
    read(dummy,*) s_grid%bearing_min
    call getarg(9, dummy)
    read(dummy,*) s_grid%bearing_max
    call getarg(10, dummy)
    read(dummy,*) s_grid%dth
    call getarg(11, dummy)
    read(dummy,*) s_grid%trcvel_min
    call getarg(12, dummy)
    read(dummy,*) s_grid%trcvel_max
    call getarg(13, dummy)
    read(dummy,*) s_grid%dc
    call getarg(14, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%tele_local
    call getarg(15, dummy)
    dummy = StrLowCase(dummy)
    read(dummy,*) s_grid%max_all
    if (s_grid%max_all /= 'max' .and. s_grid%max_all /= 'all') then
      write(6,*) 'ERROR: Use max or all, instead of ', trim(dummy), '. Exiting ...'
      call exit(1)
    endif
    i = 1
    do while ( i < n_instr+1 )
      call getarg(i+15, timeseries(i) )
      i = i+1
    end do

    if (freq%f_step <= 0. .or. freq%smoother < 1) then
      write(6,*) 'ERROR: f_step must be positive, and f_averaging at least 1. Exiting ...'
      call exit(1)
    endif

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
    write(6,*) ' Frequency-domain Fisher detector and beamformer for SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'freqfisher <coordinate file> <binsize> <overlap>'
    write(6,*) '                  <f_min> <f_max> <f_step> <f_averaging>'
    write(6,*) '                  <th_min> <th_max> <dth> <c_min> <c_max> <dc>'
    write(6,*) '                  <tele|local|square> <max|all> <input SAC>'
    write(6,*) '                  [--octave=<N>] [--pxpy] [--sponge=<X>] [--sponge-n=<N>]'
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - The start time and sample rate are read from the SAC files'
    write(6,*) ' - f_step, f_averaging: f_averaging frequencies, f_step apart, are averaged. The bands are'
    write(6,*) '                  f_step * f_averaging wide. Averaging is effective if this is several'
    write(6,*) '                  times 1/binsize, the frequency resolution of a time bin.'
    write(6,*) ' - tele | local : toggle between far or near-field grid'
    write(6,*) ' - square       : regular grid in horizontal slowness. The grid parameters are then'
    write(6,*) '                  <px_min> <px_max> <dpx> <py_min> <py_max> <dpy> in s/m. --sponge is not used.'
    write(6,*) ' - max | all    : all also writes the Fisher ratio of all beams. This can be a lot of data:'
    write(6,*) '                  4 bytes for each beam, frequency band and time bin, before compression'
    write(6,*) ' - Options, after the input files:'
    write(6,*) '     --octave=<N>   : use 1/N octave bands, e.g. --octave=3, that are wider at higher'
    write(6,*) '                      frequencies. f_averaging is then not used, and f_step is made smaller'
    write(6,*) '                      if the narrowest band needs that.'
    write(6,*) '     --pxpy         : also write the Fisher ratio on a regular (px,py) grid, for each'
    write(6,*) '                      frequency band and time bin'
    write(6,*) '     --sponge=<X>   : add beams around the grid, up to X times its largest slowness (X > 1).'
    write(6,*) '                      A maximum on the edge of the grid is then valid, unless one of'
    write(6,*) '                      these beams has a higher Fisher ratio.'
    write(6,'(a,i0,a)') '      --sponge-n=<N> : number of these beams along px and py (default ', sponge_n_default, ')'
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'freqfisher stationtable 20.0 50'
    write(6,*) '           0.1 10.0 0.02 15'
    write(6,*) '           0.0 360.0 2.0 300.0 450.0 5.0'
    write(6,*) '           tele max DBN*.sac'
    write(6,*) ' '
    write(6,*) ' - FK Fisher processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 20.0 s, with 50% overlap = 10.0 s'
    write(6,*) ' - Processing between 0.1 and 10.0 Hz, in steps of 0.02 Hz'
    write(6,*) ' - It will average over 15 frequencies (output every 0.3 Hz).'
    write(6,*) ' - The beamforming resolution is 5 m/s and 2 deg.'
    write(6,*) ' - Trace velocity range: 300-450 m/s; bearing range: 0-360 deg.'
    write(6,*) '   -  [ tele: only search in specified trace velocity range     ]'
    write(6,*) '   -  [ local: include a search for (near) vertical propagation ]'
    write(6,*) ' - Binary SAC input is expected, files DBN*.sac'
    write(6,*) ''
    write(6,*) 'The output file is <freqfisher.nc> (NetCDF-4, CF conventions), with for each time bin'
    write(6,*) 'and frequency band:'
    write(6,*) ' '
    write(6,*) '   best_Fisher_ratio, best_back_azimuth, best_trace_velocity, best_px, best_py,'
    write(6,*) '   best_power                   beam with the highest Fisher ratio'
    write(6,*) '   best_is_valid                0 if that beam is on the edge of the grid or, with'
    write(6,*) '                                --sponge, if there is a higher maximum outside the grid'
    write(6,*) '   sensor_power                 average power of the sensors'
    write(6,*) '   frequency_bounds             edges of the frequency bands'
    write(6,*) '   Fisher_ratio_back_azimuth    maximum over trace velocity'
    write(6,*) '   Fisher_ratio_trace_velocity  maximum over back azimuth'
    write(6,*) '   array_response               theoretical response for each frequency band, to a plane wave'
    write(6,*) '                                with the slowness of the beam in the middle of the grid'
    write(6,*) '   Fisher_ratio                 all beams, only with all'
    write(6,*) '   Fisher_ratio_pxpy            only with --pxpy'
    write(6,*) '   Fisher_ratio_sponge          maximum of the sponge beams, only with --sponge'
    write(6,*) ' '
    write(6,*) 'With square: Fisher_ratio_px and Fisher_ratio_py instead of _back_azimuth and'
    write(6,*) '_trace_velocity. The time is that of the SAC files.'
    write(6,*) ' '
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  end module

!--------------------------------------------------------------------------------------

  program freqfisher
    use fk_fisher
    implicit none

    character(len=*), parameter :: nc_file = 'freqfisher.nc'
    character(len=*), parameter :: at_best = ' of the beam with the highest Fisher ratio'

    integer   n_instr, fr_min, fr_max, dfr, alloc_instr, alloc_samples, k, c, f
    integer   binsize, fbinsize, n_bins, overlap, hop, start_sample, n_step
    integer   n_band, n_freq, bin_1, n_win, max_win, w, b, sponge_n, epoch, n_octave, narrow
    double precision tbinsize, df, f_1, sponge_factor, offset, narrowest
    logical   write_pxpy

    double precision, allocatable, dimension(:) :: time, frequencies, px_grid, py_grid
    integer, allocatable, dimension(:) :: band_1, band_2
    integer, allocatable, dimension(:,:) :: beam
    double precision, allocatable, dimension(:,:) :: edges
    real, allocatable, dimension(:,:) :: f_pxpy
    double precision, allocatable, dimension(:,:) :: r, counts, counts_bin, energy
    double precision, allocatable, dimension(:,:) :: best_f, best_b, best_c, best_px, best_py, best_p
    integer, allocatable, dimension(:,:) :: best_ok
    double precision, allocatable, dimension(:,:,:) :: sponge_fisher
    double precision, allocatable, target, dimension(:,:,:) :: fisher
    double precision, pointer, contiguous, dimension(:,:,:,:) :: fisher_grid
    double complex, allocatable, dimension(:,:) :: ffisher_matrix
    double complex, allocatable, dimension(:,:,:) :: spectra
    character(40), allocatable, dimension (:) :: timeseries
    character(40) file_format

    type(Slowness)  :: s_grid, sponge
    type(Frequency) :: freq
    type(WFHeader) :: header

    ! NetCDF
    integer ncid, t_dimid, f_dimid, t_varid, f_varid, e_varid, a_varid, s_varid
    integer r_varid, k_ref
    integer nv_dimid, fb_varid, n_varid, pxg_varid, pyg_varid, fp_varid
    integer bmax_varid, cmax_varid, best_varid(7), chunk(2), n_chunk
    type(GridAxes) :: axes

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(r(alloc_instr,5))
    allocate(timeseries(alloc_instr))

    call get_cmd_parameters(n_instr,r,tbinsize,overlap,freq,s_grid,timeseries, &
  &                         sponge_factor,sponge_n,write_pxpy,n_octave)
    call span_grids(s_grid,sponge_factor,sponge_n,sponge)
    if (is_square(s_grid)) write_pxpy = .false.    ! is what the square grid already has

    allocate(counts(alloc_samples,n_instr))
    
    write(6,*) ' '
    write(6,*) ' '
    write(6,*) 'Reading files ...'
    write(6,*) '----------------------------------'
    file_format = 'sac'
    call get_timeseries(n_instr,file_format,timeseries,alloc_samples,header,counts)

    call get_start_time(header,epoch,offset)
    call get_windows(tbinsize,overlap,header,binsize,hop,n_bins)

    if (freq%f_min .lt. 1./tbinsize) then
      write(6,*)  'ERROR: Window size is too small to resolve minimum frequency.'
      write(6,*)  ''
      write(6,*)  ' - This can be changed by increasing the binsize'
      write(6,96) ' - f_min must be greater than ', 1./tbinsize, ' Hz (now: ', freq%f_min, ' Hz).'
      write(6,*)  ' - Exiting ...'
      96 format (a31, e10.3, a10, e10.3, a5)
      call exit(1)
    endif

    ! Zeropadding: n_step samples have the frequency step as resolution. Use a
    ! multiple of it that is not shorter than a time bin.
    n_step   = max(1, nint(header%srate/freq%f_step))
    if (n_octave > 0) then
      ! Every octave band has a frequency if the step is not larger than the width of
      ! the narrowest band, that starts at f_min or higher
      narrowest = freq%f_min*(2.d0**(1.d0/n_octave) - 1.d0)
      if (freq%f_step > narrowest) n_step = ceiling(header%srate/narrowest)
    endif
    dfr      = (binsize + n_step - 1)/n_step
    fbinsize = dfr*n_step
    df       = 1.0*header%srate/fbinsize
    fr_min   = nint(freq%f_min/df)+1
    fr_max   = min(nint(freq%f_max/df)+1, fbinsize/2+1)
    f_1      = (fr_min-1)*df

    ! Frequencies that are used, and how they are divided in bands
    n_freq = max(0, (fr_max - fr_min - 1)/dfr + 1)
    if (n_octave > 0) then
      n_freq = max(0, (fr_max - fr_min)/dfr + 1)
      call octave_bands(n_octave,freq%f_min,freq%f_max,f_1,dfr*df,n_freq,n_band,band_1,band_2,frequencies,edges)
    else
      call fixed_bands(freq%smoother,f_1,dfr*df,n_freq,n_band,band_1,band_2,frequencies,edges)
    endif
    if (n_band < 1) then
      write(6,*) 'ERROR: The frequency range is smaller than one frequency band. Exiting ...'
      call exit(1)
    endif
    n_freq = maxval(band_2)
    ! rounded, as the sampling interval in SAC files has single precision
    frequencies = anint(1.d6*frequencies)/1.d6
    edges       = anint(1.d6*edges)/1.d6

    ! Windows that are processed together; limits the arrays to roughly 256 MB each
    max_win = 32000000/max(s_grid%n_beams*n_band, sponge%n_beams*n_band, 2*n_instr*n_freq)
    max_win = max(1, min(n_bins, 256, max_win))

    allocate(counts_bin(fbinsize,n_instr))
    allocate(ffisher_matrix(fbinsize,n_instr))
    allocate(spectra(n_instr,max_win,n_freq))
    allocate(energy(n_band,max_win))
    allocate(fisher(s_grid%n_beams,n_band,max_win))
    if (sponge%n_beams > 0) allocate(sponge_fisher(sponge%n_beams,n_band,max_win))
    ! the same memory as (bearing, trace velocity, frequency, time) for NetCDF
    fisher_grid(1:s_grid%n_b,1:s_grid%n_c,1:n_band,1:max_win) => fisher
    allocate(best_f(n_band,max_win), best_b(n_band,max_win), best_c(n_band,max_win))
    allocate(best_px(n_band,max_win), best_py(n_band,max_win), best_p(n_band,max_win), best_ok(n_band,max_win))
    allocate(time(n_bins))

    write(6,*) ''
    write(6,*) ''
    write(6,*) 'F-K Fisher beamforming ...'
    write(6,*) '--------------------------'
    write(6,*) ''

    write(6,'(a32,a)') ' Start time : ', epoch_to_string(epoch)
    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,*) ''
    write(6,'(a32,f7.4,a4)') ' Frequency step : ', dfr*df, ' Hz'
    if (n_octave > 0 .and. dfr*df < 0.999d0*freq%f_step) then
      write(6,'(a32,a,f7.4,a)') '', '(smaller than f_step, ', freq%f_step, ' Hz, for the narrowest octave band)'
    endif
    if (n_octave > 0) then
      write(6,'(a32,i0,a,i0,a,f6.3,a,f6.3,a)') ' Frequency bands : ', n_band, ' of 1/', n_octave, &
  &     ' octave, ', edges(2,1)-edges(1,1), ' to ', edges(2,n_band)-edges(1,n_band), ' Hz wide'
    else
      write(6,'(a32,i0,a,f6.3,a)') ' Frequency bands : ', n_band, ', each ', edges(2,1)-edges(1,1), ' Hz wide'
    endif
    write(6,'(a32,f8.3,a3,f8.3,a5)') ' Frequency range : [ ', freq%f_min, ' - ', freq%f_max, ' ] Hz'
    write(6,*) ''
    ! A time bin resolves frequencies 1/tbinsize apart. Because of the taper, a band
    ! needs about three of them to have two independent values.
    narrow = count(edges(2,:) - edges(1,:) < 2.999d0/tbinsize)
    if (narrow > 0 .and. (n_octave > 0 .or. freq%smoother > 1)) then
      write(6,'(a,i0,a,i0,a,f6.3,a)') ' NOTE: ', narrow, ' of ', n_band, ' frequency bands are narrower than ', &
  &     3.d0/tbinsize, ' Hz (3/binsize).'
      write(6,*) '      Averaging over frequency has little effect there.'
      write(6,*) ''
    endif
    call print_grid(s_grid)
    if (sponge%n_beams > 0) then
      write(6,'(a32,i8,a,f8.5,a)') ' Sponge beams : ', sponge%n_beams, ' up to ', maxval(sponge%px), ' s/m'
    endif
    write(6,'(a32,a3)') ' Output type : ', s_grid%max_all
    if (s_grid%max_all == 'all') then
      write(6,'(a32,f8.2,a)') ' Size of all beams : ', 4.d-9*s_grid%n_beams*n_band*n_bins, ' GB before compression'
    endif
    if (write_pxpy) then
      call make_pxpy_grid(s_grid,px_grid,py_grid,beam)
      allocate(f_pxpy(size(px_grid),size(py_grid)))
      write(6,'(a32,f8.2,a)') ' Size of (px,py) grid : ', 4.d-9*size(beam)*n_band*n_bins, ' GB before compression'
    endif

    ! Create the NetCDF file
    call create_file(nc_file, "freqfisher", "Frequency-domain Fisher beamforming", &
  &                  (/ "Smart & Flinn, 1971, Geophysical Journal  ", &
  &                     "Evers, 2008 - https://tinyurl.com/yaxgeoet" /), &
  &                  r,n_instr,header,tbinsize,binsize,hop,s_grid,ncid)
    call check( nf90_put_att(ncid, NF90_GLOBAL, "frequency_step_Hz", anint(1.d6*dfr*df)/1.d6) )
    call check( nf90_put_att(ncid, NF90_GLOBAL, "frequency_bands", trim(band_type())) )
    call def_time(ncid,n_bins,epoch,t_dimid,t_varid)
    call check( nf90_def_dim(ncid, "frequency", n_band, f_dimid) )
    call def_variable(ncid, "frequency", NF90_DOUBLE, (/ f_dimid /), f_varid, "Hz", "centre of the frequency band")
    call check( nf90_put_att(ncid, f_varid, "bounds", "frequency_bounds") )
    call check( nf90_def_dim(ncid, "nv", 2, nv_dimid) )
    ! according to CF, the attributes are those of frequency
    call def_variable(ncid, "frequency_bounds", NF90_DOUBLE, (/ nv_dimid, f_dimid /), fb_varid, "", "")
    call def_variable(ncid, "number_of_frequencies", NF90_INT, (/ f_dimid /), n_varid, "1", &
  &                   "number of frequencies that are averaged")
    call def_slowness_grid(ncid,s_grid,axes)

    ! Chunks of up to about 1 MB
    n_chunk = max(1, min(n_bins, 250000/(n_band*max(s_grid%n_b,s_grid%n_c))))
    call def_grid_maxima(ncid,s_grid,axes,(/ f_dimid, t_dimid /),bmax_varid,cmax_varid,(/ n_band, n_chunk /))

    call def_best(1, "best_Fisher_ratio",   NF90_FLOAT, "1",      "highest Fisher ratio of all beams")
    call def_best(2, "best_back_azimuth",   NF90_FLOAT, "degree", "back azimuth"//at_best)
    call def_best(3, "best_trace_velocity", NF90_FLOAT, "m s-1",  "trace velocity"//at_best)
    call def_best(4, "best_px",             NF90_FLOAT, "s m-1",  "east component of slowness"//at_best)
    call def_best(5, "best_py",             NF90_FLOAT, "s m-1",  "north component of slowness"//at_best)
    call def_best(6, "best_power",          NF90_FLOAT, "",       "power"//at_best//", in squared units of the data")
    call def_best(7, "best_is_valid",       NF90_BYTE,  "", &
  &               "whether the highest Fisher ratio is a maximum within the slowness grid")
    call check( nf90_put_att(ncid, best_varid(7), "flag_values", (/ 0_1, 1_1 /)) )
    call check( nf90_put_att(ncid, best_varid(7), "flag_meanings", "not_valid valid") )
    call def_variable(ncid, "sensor_power", NF90_FLOAT, (/ f_dimid, t_dimid /), e_varid, "", &
  &                   "average power of the sensors, in squared units of the data")

    if (s_grid%max_all == 'all') then
      chunk(1) = max(1, min(n_band, 250000/s_grid%n_beams))
      chunk(2) = max(1, min(n_bins, 250000/(s_grid%n_beams*n_band)))
      call def_variable(ncid, "Fisher_ratio", NF90_FLOAT, (/ axes%b_dimid, axes%c_dimid, f_dimid, t_dimid /), &
  &                     a_varid, "1", "Fisher ratio", (/ s_grid%n_b, s_grid%n_c, chunk /))
      call check( nf90_put_att(ncid, a_varid, "coordinates", trim(axes%coordinates)) )
      call check( nf90_put_att(ncid, a_varid, "comment", &
  &               "beam power = sensor_power * F / (F + N - 1), with N = array_number_of_elements") )
    endif

    if (sponge%n_beams > 0) then
      call def_variable(ncid, "Fisher_ratio_sponge", NF90_FLOAT, (/ f_dimid, t_dimid /), s_varid, &
  &                     "1", "maximum Fisher ratio of the sponge beams, outside the slowness grid")
      call check( nf90_put_att(ncid, NF90_GLOBAL, "sponge_maximum_slowness_s_per_m", maxval(sponge%px)) )
      call check( nf90_put_att(ncid, NF90_GLOBAL, "sponge_number_of_beams", sponge%n_beams) )
    endif

    if (write_pxpy) then
      chunk(1) = max(1, min(n_band, 250000/size(beam)))
      chunk(2) = max(1, min(n_bins, 250000/(size(beam)*n_band)))
      call def_pxpy_grid(ncid,px_grid,py_grid,(/ f_dimid, t_dimid /),chunk,pxg_varid,pyg_varid,fp_varid)
    endif

    k_ref = centre_beam(s_grid)
    call def_array_response(ncid,s_grid,axes,k_ref,(/ f_dimid /),(/ max(1, min(n_band, 250000/s_grid%n_beams)) /),r_varid)

    call check( nf90_enddef(ncid) )
    call check( nf90_put_var(ncid, f_varid,  frequencies) )
    call check( nf90_put_var(ncid, fb_varid, edges) )
    call check( nf90_put_var(ncid, n_varid,  band_2 - band_1 + 1) )
    if (write_pxpy) then
      call check( nf90_put_var(ncid, pxg_varid, px_grid) )
      call check( nf90_put_var(ncid, pyg_varid, py_grid) )
    endif
    call put_slowness_grid(ncid,s_grid,axes)
    do b = 1, n_band
      call array_response(n_instr,r,s_grid,k_ref,f_1+(band_1(b)-1)*dfr*df,dfr*df,band_2(b)-band_1(b)+1,fisher(:,b,1))
      call check( nf90_put_var(ncid, r_varid, fisher_grid(:,:,b,1), start=(/ 1, 1, b /)) )
    end do

    do bin_1 = 1, n_bins, max_win
      n_win = min(max_win, n_bins - bin_1 + 1)

      do w = 1, n_win
        start_sample    = (bin_1+w-2)*hop + 1
        time(bin_1+w-1) = offset + ((2*start_sample + binsize - 2) / 2.d0 ) / header%srate

        call zeropadding(n_instr,start_sample,binsize,fbinsize,counts,counts_bin)
        call window_data(n_instr,binsize,counts_bin)
        call compute_dft_1d(n_instr,fbinsize,counts_bin,ffisher_matrix)
        ! Scale FFTW result appropriately for positive frequencies and binsize
        do f = 1, n_freq
          do c = 1, n_instr
            spectra(c,w,f) = 2*ffisher_matrix(fr_min+(f-1)*dfr,c)/binsize
          end do
        end do

        ! Average power of the sensors
        do b = 1, n_band
          energy(b,w) = sum(abs(spectra(:,w,band_1(b):band_2(b)))**2)/n_instr/(band_2(b) - band_1(b) + 1)
        end do
      end do

      call compute_fisher_ratio(n_instr,n_win,n_band,band_1,band_2,f_1,dfr*df,s_grid,r,spectra,energy,fisher)
      if (sponge%n_beams > 0) then
        call compute_fisher_ratio(n_instr,n_win,n_band,band_1,band_2,f_1,dfr*df,sponge,r, &
  &                               spectra,energy,sponge_fisher)
      endif

      do w = 1, n_win
        do b = 1, n_band
          k = maxloc(fisher(:,b,w), dim=1)
          best_f(b,w)  = fisher(k,b,w)
          best_p(b,w)  = energy(b,w)*fisher(k,b,w)/(fisher(k,b,w) + n_instr - 1)
          best_px(b,w) = s_grid%px(k)
          best_py(b,w) = s_grid%py(k)
          call beam_direction(s_grid,k,best_b(b,w),best_c(b,w))
          if (sponge%n_beams > 0) then
            best_ok(b,w) = merge(1, 0, best_f(b,w) >= maxval(sponge_fisher(:,b,w)))
          else
            best_ok(b,w) = merge(0, 1, on_grid_edge(s_grid,k))
          endif
          if (write_pxpy) then
            call to_pxpy_grid(beam,fisher(:,b,w),f_pxpy)
            call check( nf90_put_var(ncid, fp_varid, f_pxpy, start=(/ 1, 1, b, bin_1+w-1 /), &
  &                                  count=(/ size(px_grid), size(py_grid), 1, 1 /)) )
          endif
        end do
      end do

      call put(best_varid(1), best_f)
      call put(best_varid(2), best_b)
      call put(best_varid(3), best_c)
      call put(best_varid(4), best_px)
      call put(best_varid(5), best_py)
      call put(best_varid(6), best_p)
      call check( nf90_put_var(ncid, best_varid(7), best_ok(:,1:n_win), start=(/ 1, bin_1 /)) )
      call put(e_varid, energy)
      if (sponge%n_beams > 0) call put(s_varid, maxval(sponge_fisher, dim=1))
      call check( nf90_put_var(ncid, bmax_varid, maxval(fisher_grid(:,:,:,1:n_win), dim=2), start=(/ 1, 1, bin_1 /)) )
      call check( nf90_put_var(ncid, cmax_varid, maxval(fisher_grid(:,:,:,1:n_win), dim=1), start=(/ 1, 1, bin_1 /)) )
      if (s_grid%max_all == 'all') then
        call check( nf90_put_var(ncid, a_varid, fisher_grid(:,:,:,1:n_win), start=(/ 1, 1, 1, bin_1 /)) )
      endif
    end do

    call check( nf90_put_var(ncid, t_varid, time) )
    call check( nf90_close(ncid) )

    write(6,*) ''
    write(6,*) 'Results are in ', nc_file

  contains

  function band_type() result(text)
    character(40) text
    if (n_octave > 0) then
      write(text,'(a,i0,a)') '1/', n_octave, ' octave'
    else
      text = 'fixed width'
    endif
  end function

  subroutine def_best(i,name,xtype,units,long_name)
    integer, intent(in) :: i, xtype
    character(len=*), intent(in) :: name, units, long_name
    call def_variable(ncid, name, xtype, (/ f_dimid, t_dimid /), best_varid(i), units, long_name)
  end subroutine

  subroutine put(varid,values)
    ! Write the values of the windows of this batch. NetCDF gives an error if it has to
    ! convert an infinite trace velocity (zero slowness) itself.
    integer, intent(in) :: varid
    double precision, intent(in) :: values(:,:)
    call check( nf90_put_var(ncid, varid, real(values(:,1:n_win)), start=(/ 1, bin_1 /)) )
  end subroutine

  end program freqfisher
