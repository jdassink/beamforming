  ! Frequency-wavenumber (F-K) beamforming: frequency bands, spectra of the time
  ! windows and the Fisher ratio of all beams

  module sa_fk
  use sa_array
  use sa_fourier
  implicit none

  type :: FrequencyBands
    integer n_band
    integer n_freq                                          ! number of frequencies that are used
    double precision f_1, step                              ! the first one, and their step [Hz]
    integer, allocatable, dimension(:) :: first, last       ! frequencies of each band
    double precision, allocatable :: centre(:), edges(:,:)  ! [Hz]
    ! length of the zero-padded window, and where to find the frequencies in its FFT
    integer fbinsize, fr_min, dfr
  end type

  contains

  subroutine setup_bands(srate,binsize,freq,n_octave,bands)
    ! Frequency bands between freq%f_min and freq%f_max: with a width of freq%smoother
    ! frequencies, or 1/n_octave octave if n_octave > 0. n_band is 0 if none fit.
    double precision, intent(in) :: srate
    integer, intent(in) :: binsize, n_octave
    type(Frequency), intent(in) :: freq
    type(FrequencyBands), intent(out) :: bands
    integer n_step, fr_max
    double precision df, narrowest

    ! Zeropadding: n_step samples have the frequency step as resolution. Use a
    ! multiple of it that is not shorter than a time bin.
    n_step = max(1, nint(srate/freq%f_step))
    if (n_octave > 0) then
      ! Every octave band has a frequency if the step is not larger than the width of
      ! the narrowest band, that starts at f_min or higher
      narrowest = freq%f_min*(2.d0**(1.d0/n_octave) - 1.d0)
      if (freq%f_step > narrowest) n_step = ceiling(srate/narrowest)
    endif
    bands%dfr      = (binsize + n_step - 1)/n_step
    bands%fbinsize = bands%dfr*n_step
    df             = 1.0*srate/bands%fbinsize
    bands%fr_min   = nint(freq%f_min/df)+1
    fr_max         = min(nint(freq%f_max/df)+1, bands%fbinsize/2+1)
    bands%f_1      = (bands%fr_min-1)*df
    bands%step     = bands%dfr*df

    ! Frequencies that are used, and how they are divided in bands
    if (n_octave > 0) then
      bands%n_freq = max(0, (fr_max - bands%fr_min)/bands%dfr + 1)
      call octave_bands(n_octave,freq%f_min,freq%f_max,bands%f_1,bands%step,bands%n_freq, &
  &                     bands%n_band,bands%first,bands%last,bands%centre,bands%edges)
    else
      bands%n_freq = max(0, (fr_max - bands%fr_min - 1)/bands%dfr + 1)
      call fixed_bands(freq%smoother,bands%f_1,bands%step,bands%n_freq, &
  &                    bands%n_band,bands%first,bands%last,bands%centre,bands%edges)
    endif
    if (bands%n_band < 1) return

    bands%n_freq = maxval(bands%last)
    ! rounded, as the sampling interval in SAC files has single precision
    bands%centre = anint(1.d6*bands%centre)/1.d6
    bands%edges  = anint(1.d6*bands%edges)/1.d6
  end subroutine

  subroutine window_spectra(bands,n_instr,start_sample,binsize,counts,spectra,energy)
    ! Spectra of one time window, and the average power of the sensors for each band
    type(FrequencyBands), intent(in) :: bands
    integer, intent(in) :: n_instr, start_sample, binsize
    double precision, allocatable, dimension(:,:) :: counts
    double complex, intent(out)   :: spectra(:,:)           ! sensor, frequency
    double precision, intent(out) :: energy(:)
    double precision, allocatable, dimension(:,:) :: counts_bin
    double complex, allocatable, dimension(:,:) :: ffisher_matrix
    integer b, c, f

    allocate(counts_bin(bands%fbinsize,n_instr), ffisher_matrix(bands%fbinsize,n_instr))
    call zeropadding(n_instr,start_sample,binsize,bands%fbinsize,counts,counts_bin)
    call window_data(n_instr,binsize,counts_bin)
    call compute_dft_1d(n_instr,bands%fbinsize,counts_bin,ffisher_matrix)
    ! Scale FFTW result appropriately for positive frequencies and binsize
    do f = 1, bands%n_freq
      do c = 1, n_instr
        spectra(c,f) = 2*ffisher_matrix(bands%fr_min+(f-1)*bands%dfr,c)/binsize
      end do
    end do

    do b = 1, bands%n_band
      energy(b) = sum(abs(spectra(:,bands%first(b):bands%last(b)))**2)/n_instr/(bands%last(b) - bands%first(b) + 1)
    end do
  end subroutine

  subroutine compute_fisher_ratio(n_instr,n_win,bands,s_grid,r,spectra,energy,fisher)
    ! Fisher ratio of all beams, for all frequency bands and a number of windows
    !
    ! The steering vectors depend on frequency, beam and sensor, but not on time.
    ! They are therefore computed once for all windows.
    integer, parameter :: beam_block = 128
    integer, intent(in) :: n_instr, n_win
    type(FrequencyBands), intent(in) :: bands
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
    do b=1,bands%n_band
      do i=1,n_groups
        k_1 = (i-1)*beam_block + 1
        k_2 = min(i*beam_block, s_grid%n_beams)
        n   = k_2 - k_1 + 1

        power = 0.
        do f=bands%first(b),bands%last(b)
          call steering_vectors(n,s_grid%px(k_1:k_2),s_grid%py(k_1:k_2),n_instr,r,2*pi*(bands%f_1 + (f-1)*bands%step),wr,wi)
          do w=1,n_win
            call steered_power(n,n_instr,wr,wi,spectra(:,w,f),p)
            power(1:n,w) = power(1:n,w) + p(1:n)
          end do
        end do
        power = power/dble(n_instr)**2/(bands%last(b) - bands%first(b) + 1)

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

  end module
