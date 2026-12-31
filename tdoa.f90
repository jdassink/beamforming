  ! Time-difference of Arrival (TDOA) analysis
  ! based on "Atmospheric infrasound parameter estimation", by Szuberla and Olson, JASA 2003

  ! The slowness vector is estimated using a least-squares estimater.

  ! Furthermore, the Fisher ratio and the Q-factor is computed, discriminating between
  ! near-field and far-field events
  ! Also, uncertainty values in bearing and velocity are computed from the error ellipse

  ! Author     : Jelle D. Assink
  ! Date       : November 2010
 
  module mod_tdoa
  use sa_array
  use sa_tdoa
  implicit none

  contains 

  subroutine get_cmd_parameters(n_instr,tbinsize,overlap,oversampling,r,file_format,timeseries,robust,write_beam)
    integer i, n_instr, overlap, iargc, oversampling, n_args
    logical robust, write_beam
    double precision tbinsize
    character(40), allocatable, dimension (:) :: timeseries
    character(40) coordinates, file_format, dummy
    double precision, allocatable, dimension(:,:) :: r

    call getarg(1, dummy)
    coordinates = dummy
    if (len_trim(coordinates) == 0) then
      call printUsage()
    endif
    call get_coordinates(coordinates,n_instr,r)

    ! Optional last arguments
    n_args     = iargc()
    robust     = .false.
    write_beam = .true.
    do while (n_args > 5)
      call getarg(n_args, dummy)
      if (dummy == '--robust') then
        robust = .true.
      elseif (dummy == '--no-bestbeam') then
        write_beam = .false.
      else
        exit
      endif
      n_args = n_args - 1
    end do

    if (n_args .ne. 5 + n_instr) then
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
    read(dummy,*) file_format
    i = 1
    do while ( i < n_instr+1 )
      call getarg(i+5, timeseries(i) )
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
    write(6,*) 'Time-difference of arrival (TDOA) analysis for ASCII/SAC formatted data'
    write(6,*) '________________________________________________________________________'
    write(6,*) ''
    write(6,*) 'Usage:'
    write(6,*) '------'
    write(6,*) 'tdoa <coordinate file> <binsize> <overlap> <oversampling> <ascii|sac> <files>'
    write(6,*) '                  [--no-bestbeam] [--robust]'
    write(6,*) ' '
    write(6,*) ' - Order of coordinates must match the order of input files'
    write(6,*) ' - Sample rate must be provided in the input file'
    write(6,*) ' - Options, after the input files:'
    write(6,*) '     --no-bestbeam : do not write bestbeam.sac'
    write(6,*) '     --robust      : leave out sensor pairs with a time lag that does not fit a'
    write(6,*) '                     plane wave, instead of a least-squares fit with all pairs'
    write(6,*) ' '
    write(6,*) ' '
    write(6,*) 'Example: '
    write(6,*) '-------- '
    write(6,*) 'tdoa stationtable 10.0 50 10 sac DBN*sac'
    write(6,*) ' '
    write(6,*) ' - Time-difference of arrival processing (max. 24 hours of data)'
    write(6,*) ' - Timebins of 10.0 s, with 50% overlap = 5.0 s'
    write(6,*) ' - Cross correlation function is oversampled using factor of 10'
    write(6,*) ' - Binary SAC input is expected, files DBN*.sac'
    write(6,*) ''
    write(6,*) ' The output file <tdoa.dat> format is:'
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
    write(6,*) '  10. Center frequency  [Hz]'
    write(6,*) '  11. ----------------------------------------'
    write(6,*) '  12. Mean of cross-correlation maximum (MCCM)'
    write(6,*) '  13. Least squares error'
    write(6,*) '  14. Sigma_t        [s]'
    write(6,*) '  15. Q-value'
    write(6,*) '  16. Std. error azimuth        [deg]'
    write(6,*) '  17. Std. error trace velocity [m/s]'
    write(6,*) '  18. # of sensor pairs used (only with --robust; 13-17 are for these pairs)'
    write(6,*) ' '
    write(6,*) ' High Q values are indicative of near field arrivals '
    write(6,*) ' '
    write(6,*) ' Bestbeam output is written out as SAC file <bestbeam.sac>'
    write(6,*) '________________________________________________________________________'
    write(6,*) ' '
    call exit(0)
  end subroutine

  end module mod_tdoa

!--------------------------------------------------------------------------------------
!-------------------------------START OF MAIN PROGRAM----------------------------------
!--------------------------------------------------------------------------------------
  program tdoa
    use mod_tdoa
    implicit none

    integer   i, n_instr, alloc_instr, alloc_samples, n_pairs
    integer   binsize, fbinsize, bin, n_bins, overlap, start_sample, end_sample, oversampling
    integer   hop, beam_bin
    logical   robust, write_beam
    integer, allocatable, dimension(:) :: n_used
    double precision tbinsize, bearing, velocity
    double precision prms, p2p, time, fsrate
    character(40) file_format, fid_beam

    double precision, allocatable, dimension(:,:) :: r, counts, counts_bin, bestbeam, segment
    double precision, allocatable, dimension(:,:) :: coarray
    double precision, allocatable, dimension(:)   :: dt, c
    ! results per window
    double precision, allocatable, dimension(:)   :: fisher, px, py, mccm, error
    double precision, allocatable, dimension(:)   :: sigma, Q, vel_dev, bear_dev

    character(40), allocatable, dimension (:)     :: timeseries

    type(Frequency) :: freq
    type(WFHeader) :: header
    type(CrossCorrelator) :: cc

    alloc_instr = 50
    alloc_samples = 2*24*3600*250

    allocate(timeseries(alloc_instr))
    allocate(r(alloc_instr,5))
    call get_cmd_parameters(n_instr,tbinsize,overlap,oversampling,r,file_format,timeseries,robust,write_beam)

    allocate(counts(alloc_samples,n_instr))
    allocate(bestbeam(alloc_samples,1))
    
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

    write(6,*) ''
    write(6,*) ''
    write(6,*) 'Time-delay of arrival (TDOA) analysis ...'
    write(6,*) '-----------------------------------------'
    write(6,*) ''

    write(6,'(a32,f8.2,a4)') ' Time-domain sampling : ', header%srate, ' Hz'
    write(6,'(a32,f8.2,a4)') ' Time bin length      : ', tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Time bin overlap     : ', overlap/100.*tbinsize, ' s'
    write(6,'(a32,f8.2,a4)') ' Interpolation factor : ', 1.0*fbinsize/binsize, ' x'
    write(6,'(a32,f8.2,a4)') ' Processing sampling  : ', fsrate, ' Hz'

    open (unit=30, file='tdoa.dat', status='replace')
    fid_beam = 'bestbeam.sac'

    call get_co_array(r,n_instr,coarray)


    allocate(fisher(n_bins), px(n_bins), py(n_bins), mccm(n_bins), error(n_bins))
    allocate(sigma(n_bins), Q(n_bins), vel_dev(n_bins), bear_dev(n_bins), n_used(n_bins))

    ! The windows are independent of each other
    !$omp parallel default(shared) private(start_sample,end_sample,counts_bin,dt,c,cc,segment)
    allocate(counts_bin(binsize,n_instr))
    allocate(dt(n_pairs))
    allocate(c(n_pairs))
    call xcorr_create(binsize,fbinsize,cc)

    !$omp do schedule(dynamic)
    do bin = 1, n_bins
      start_sample = (bin-1)*hop+1
      end_sample   = start_sample + (binsize-1)

      counts_bin(1:binsize,1:n_instr) = counts(start_sample:end_sample,1:n_instr)
      call window_data(n_instr,binsize,counts_bin)
      call get_timelags(counts_bin,binsize,fbinsize,fsrate,n_instr,cc,dt,c)
      mccm(bin) = sum(c)/max(1,size(c))
   
      call fit_plane_wave(n_pairs,coarray,dt,header%srate,robust,px(bin),py(bin),error(bin), &
  &                      sigma(bin),Q(bin),vel_dev(bin),bear_dev(bin),n_used(bin))
      call beam_segment(counts,header%n_samples,start_sample,binsize,n_instr,header%srate,r,px(bin),py(bin), &
  &                    segment)
      call compute_f_ratio(start_sample,binsize,n_instr,header%srate,segment,r,px(bin),py(bin),fisher(bin))
    end do
    !$omp end do

    call xcorr_destroy(cc)
    deallocate(counts_bin)
    deallocate(dt)
    deallocate(c)
    !$omp end parallel

    ! In order of time, as the best beams of successive windows can overlap
    do bin = 1, n_bins
      start_sample = (bin-1)*hop+1
      end_sample   = start_sample + (binsize-1)
      time         = header%tzero + ((start_sample + end_sample-1) / 2.d0 ) / header%srate

      ! get_bestbeam stores every (binsize/hop)-th window; also store the first
      ! and last one, so that the best beam covers all windows
      beam_bin = bin
      if (bin == 1 .or. bin == n_bins) beam_bin = 0
      call beam_segment(counts,header%n_samples,start_sample,binsize,n_instr,header%srate,r,px(bin),py(bin), &
  &                    segment)
      call get_bestbeam(beam_bin,start_sample,header,segment,binsize,n_instr,hop,r,px(bin),py(bin),bestbeam,prms,p2p,freq)
      call convert_slowness(px(bin),py(bin),bearing,velocity)

      write (30,99,advance='no') time, fisher(bin), bearing, velocity, px(bin), py(bin), prms, p2p, n_instr, &
&             freq%center, ' ---', mccm(bin), error(bin), sigma(bin), Q(bin), bear_dev(bin), vel_dev(bin)
99    format (f10.2, 1x, f10.2, 1x, f8.2, 1x, f10.2, 1x, e11.3, 1x, e11.3, 1x, e11.3, 1x, e11.3, 1x, i2, &
&                1x, f8.3 , a4, 1x, f4.2, 1x, e11.3, 1x, e11.3, 1x, f10.2, 1x, f10.2, 1x, f10.2)
      if (robust) write (30,'(1x,i4)',advance='no') n_used(bin)
      write (30,*)
    end do

    if (write_beam) call write_sac(fid_beam,header,bestbeam)

    close(30)

    deallocate(r)
    deallocate(counts)
    deallocate(coarray)
    deallocate(bestbeam)
    deallocate(timeseries)

  end program tdoa
