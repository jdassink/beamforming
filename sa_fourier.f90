  ! Basic seismo-acoustic Fourier functions
 
  module sa_fourier
  use sa_math
  implicit none

  include 'fftw3.f'
  
  type :: Frequency
  double precision dominant, center, bandwith, rms
  double precision f_min, f_max, f_step, average
  integer smoother
  end type

  ! FFTW plans and work arrays for cross-correlations. Each thread needs its own.
  type :: CrossCorrelator
  integer n_samples, n_lags
  integer*8 plan, iplan
  double precision, allocatable, dimension(:) :: s, c_t
  double complex, allocatable, dimension(:)   :: s_fft, c_fft
  end type
  
  contains

  subroutine compute_dft_1d(m,n,input,output)
    ! Transforms M 1-D double precision arrays with N samples each
    ! to M 1-D double complex Fourier transformed arrays
    integer n, m, i
    integer*8 plan
    double precision, allocatable, dimension(:,:) :: input
    double complex, allocatable, dimension(:,:) :: output

    do i=1,m
      call dfftw_plan_dft_r2c_1d(plan,n,input(:,i),output(:,i),FFTW_ESTIMATE)
      call dfftw_execute_dft_r2c(plan,input(:,i),output(:,i))
      call dfftw_destroy_plan(plan)
    end do
  end subroutine

  subroutine compute_idft_1d(m,n,input,output)
    ! Inverse transform M 1-D double precision arrays with N samples each
    ! to M 1-D double complex Fourier transformed arrays
    integer n, m, i
    integer*8 iplan
    double precision, allocatable, dimension(:,:) :: output
    double complex, allocatable, dimension(:,:) :: input

    do i=1,m
      call dfftw_plan_dft_c2r_1d(iplan,n,input(:,i),output(:,i),FFTW_ESTIMATE)
      call dfftw_execute_dft_c2r(iplan,input(:,i),output(:,i))
      call dfftw_destroy_plan(iplan)
    end do
  end subroutine

  subroutine get_freq_parameters(n_samples,srate,input,freq)
    ! From Arthur E. Barnes, Geophysics, 1993
    integer n_samples, fr
    double precision srate, df, max_ampl, ampl, ampl_, Power, WPower, f
    double precision, allocatable, dimension (:,:) :: input
    double complex, allocatable, dimension(:,:) :: ft_input
    type(Frequency) :: freq

    allocate(ft_input(n_samples,1))

    call compute_dft_1d(1,n_samples,input,ft_input)

    df = 1.0*srate/n_samples
    
    max_ampl = 0.0
    f        = (2-1)*df
    ampl     = abs(ft_input(2,1))
    ampl_    = abs(ft_input(n_samples/2+1,1))
    WPower   = (0.5 * df) * f * (ampl**2 + ampl_**2)
    Power    = (0.5 * df) *     (ampl**2 + ampl_**2)

    do fr=3,n_samples/2
      ampl = abs(ft_input(fr,1))
      f    = (fr-1)*df
      if (ampl .ge. max_ampl) then
        freq%dominant = (fr-1)*df
        max_ampl = ampl
      endif
      WPower = WPower + df * ( f * ampl**2 )
      Power  = Power  + df * (     ampl**2 )
    end do
    
    freq%center = WPower / Power

    ! Start again for the bandiwth, as it is dependent on central frequency
    f      = (2-1)*df
    ampl   = abs(ft_input(2,1))
    ampl_  = abs(ft_input(n_samples/2+1,1))

    WPower = (0.5 * df) * (ampl**2 + ampl_**2) * (f - freq%center)**2

    do fr=3,n_samples/2
       ampl = abs(ft_input(fr,1))
       f    = (fr-1)*df
       WPower = WPower + df * ( ampl**2 * (f - freq%center)**2 )
    end do

    freq%bandwith = sqrt(WPower / Power)
    freq%rms = sqrt(freq%center**2 + freq%bandwith**2)
    
    deallocate(ft_input)
  end subroutine


  subroutine xcorr_create(n_samples,n_lags,cc)
    ! Prepare cross-correlations of signals with n_samples samples. If n_lags is
    ! larger than n_samples, the cross-correlation function is upsampled.
    ! FFTW can execute plans in several threads at once, but not create them.
    integer, intent(in) :: n_samples, n_lags
    type(CrossCorrelator), intent(out) :: cc

    cc%n_samples = n_samples
    cc%n_lags    = n_lags
    allocate(cc%s(n_samples))
    allocate(cc%s_fft(n_samples/2+1))
    allocate(cc%c_fft(n_lags/2+1))
    allocate(cc%c_t(0:n_lags-1))
    !$omp critical (fftw_planner)
    call dfftw_plan_dft_r2c_1d(cc%plan,n_samples,cc%s,cc%s_fft,FFTW_ESTIMATE)
    call dfftw_plan_dft_c2r_1d(cc%iplan,n_lags,cc%c_fft,cc%c_t,FFTW_ESTIMATE)
    !$omp end critical (fftw_planner)
  end subroutine

  subroutine xcorr_destroy(cc)
    type(CrossCorrelator), intent(inout) :: cc

    !$omp critical (fftw_planner)
    call dfftw_destroy_plan(cc%plan)
    call dfftw_destroy_plan(cc%iplan)
    !$omp end critical (fftw_planner)
    deallocate(cc%s, cc%s_fft, cc%c_fft, cc%c_t)
  end subroutine

  subroutine xcorr_spectrum(cc,s,s_fft,energy)
    ! Spectrum of a signal, and its auto-correlation at zero lag. The latter is
    ! the sum over the power spectrum, in which all frequencies count twice,
    ! except for zero and the Nyquist frequency.
    type(CrossCorrelator), intent(inout) :: cc
    double precision, intent(in)  :: s(cc%n_samples)
    double complex, intent(out)   :: s_fft(cc%n_samples/2+1)
    double precision, intent(out) :: energy
    double precision weight
    integer k, n_freq

    cc%s = s
    call dfftw_execute_dft_r2c(cc%plan,cc%s,cc%s_fft)
    s_fft = cc%s_fft

    n_freq = cc%n_samples/2 + 1
    weight = 2.
    if (cc%n_lags == cc%n_samples .and. mod(cc%n_samples,2) == 0) weight = 1.
    energy = abs(s_fft(1))**2 + weight*abs(s_fft(n_freq))**2
    do k=2,n_freq-1
      energy = energy + 2.*abs(s_fft(k))**2
    end do
  end subroutine

  subroutine xcorr_spectra(cc,s1_fft,s2_fft,energy_1,energy_2,c_wrap,lag_max,c_max)
    ! Cross-correlation function of two signals, from their spectra
    !
    ! Zero lag is at c_wrap(n_lags/2+1). It is normalized so that the
    ! auto-correlation at zero lag is unity. lag_max is the lag of the maximum, in
    ! (upsampled) samples, and c_max its value.
    type(CrossCorrelator), intent(inout) :: cc
    double complex, intent(in)    :: s1_fft(cc%n_samples/2+1), s2_fft(cc%n_samples/2+1)
    double precision, intent(in)  :: energy_1, energy_2
    double precision, intent(out) :: c_wrap(cc%n_lags), c_max
    integer, intent(out) :: lag_max
    integer j, half, n_freq

    c_wrap  = 0.
    c_max   = 0.
    lag_max = 0
    if (.not. energy_1*energy_2 > 0.) return

    ! Zeropadding in the frequency domain gives the upsampling
    n_freq = cc%n_samples/2 + 1
    cc%c_fft(1:n_freq)  = s1_fft*conjg(s2_fft)
    cc%c_fft(n_freq+1:) = (0.d0,0.d0)
    call dfftw_execute_dft_c2r(cc%iplan,cc%c_fft,cc%c_t)

    ! Negative lags are in the second half of c_t
    half = cc%n_lags/2
    c_wrap(1:half)  = cc%c_t(cc%n_lags-half:)       / sqrt(energy_1*energy_2)
    c_wrap(half+1:) = cc%c_t(0:cc%n_lags-half-1)    / sqrt(energy_1*energy_2)

    do j=1,cc%n_lags
      if (c_wrap(j) > c_max) then
        c_max   = c_wrap(j)
        lag_max = j - half - 1
      endif
    end do
  end subroutine

  subroutine xcorr(s1,s2,ndim,size,fft_size,srate,tau,c_wrap,t_max,c_max)
    ! Cross-correlation function of two signals. For many pairs of the same
    ! signals, it is faster to call xcorr_spectrum once for each signal, and
    ! xcorr_spectra for each pair.
    integer j, size, fft_size, ndim, lag_max
    double precision c_max, t_max, srate, energy_1, energy_2
    double precision, allocatable, dimension(:)   :: tau, c_wrap
    double precision, allocatable, dimension(:,:) :: s1, s2
    double complex, allocatable, dimension(:)     :: s1_fft, s2_fft
    type(CrossCorrelator) :: cc

    allocate(s1_fft(size/2+1))
    allocate(s2_fft(size/2+1))
    call xcorr_create(size,fft_size,cc)
    call xcorr_spectrum(cc,s1(:,ndim),s1_fft,energy_1)
    call xcorr_spectrum(cc,s2(:,ndim),s2_fft,energy_2)
    call xcorr_spectra(cc,s1_fft,s2_fft,energy_1,energy_2,c_wrap,lag_max,c_max)
    call xcorr_destroy(cc)

    do j=1,fft_size
      tau(j) = (j - fft_size/2 - 1)/srate
    end do
    t_max = lag_max/srate
    deallocate(s1_fft)
    deallocate(s2_fft)
  end subroutine xcorr 

  subroutine window_data(n_instr,binsize,counts_bin)
    integer   i, n_instr
    integer   binsize
    double precision hann
    double precision, allocatable, dimension(:,:) :: counts_bin

    do i=1,binsize
      hann = 0.5*(1.0-cos((2*pi*(i-1))/(binsize-1)))
      counts_bin(i,1:n_instr) = counts_bin(i,1:n_instr)*hann*2.0
    end do
  end subroutine

  subroutine zeropadding(n_instr,start_sample,tbinsize,fbinsize,counts,counts_bin)
    integer   n_instr
    integer   tbinsize, fbinsize, start_sample, end_sample
    double precision, allocatable, dimension(:,:) :: counts, counts_bin

    end_sample = start_sample + (tbinsize-1)
    counts_bin(1:fbinsize,1:n_instr) = 0.0
    counts_bin(1:tbinsize,1:n_instr) = counts(start_sample:end_sample,1:n_instr)
  end subroutine

  end module
