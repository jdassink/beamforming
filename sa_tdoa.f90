  ! Time-difference of arrival: time lags between sensor pairs, and the slowness that
  ! fits them, with its uncertainty

  module sa_tdoa
  use sa_array
  implicit none

  contains

  subroutine get_timelags(counts_bin,binsize,fbinsize,srate,n_instr,cc,dt,correlation)
   ! Time lag and value of the cross-correlation maximum for all sensor pairs
   integer i, j, n_instr, n_pairs, binsize, fbinsize, lag_max
   double precision c_max, srate, energy(n_instr)
   double precision, allocatable, dimension (:)   :: dt, correlation, c_wrap
   double precision, allocatable, dimension (:,:) :: counts_bin
   double complex, allocatable, dimension (:,:)   :: spectra
   type(CrossCorrelator) :: cc

   allocate(spectra(binsize/2+1,n_instr))
   allocate(c_wrap(fbinsize))

   do i = 1,n_instr
    call xcorr_spectrum(cc,counts_bin(:,i),spectra(:,i),energy(i))
   end do

   n_pairs = 0
   do i = 1,n_instr
    do j = i+1,n_instr
     call xcorr_spectra(cc,spectra(:,i),spectra(:,j),energy(i),energy(j),c_wrap,lag_max,c_max)

     n_pairs = n_pairs + 1
     dt(n_pairs) = -lag_max/srate
     correlation(n_pairs) = c_max
    end do
   end do

   deallocate(spectra)
   deallocate(c_wrap)
  end subroutine

  subroutine estimate_slowness(XtXinv,coarray,n_pairs,dt,px,py,error)
   integer n_pairs, j
   double precision px, py, error, Xf
   double precision, allocatable, dimension(:,:) :: XtXinv, coarray
   double precision, allocatable, dimension(:)   :: dt, XtTau

   allocate(XtTau(2))
   j = 1
   XtTau(1) = 0.
   XtTau(2) = 0.
   do while (j < n_pairs+1)
    XtTau(1) = XtTau(1) + coarray(j,1)*dt(j)
    XtTau(2) = XtTau(2) + coarray(j,2)*dt(j)
    j = j + 1
   end do 
   px = XtXinv(1,1)*XtTau(1) + XtXinv(1,2)*XtTau(2)
   py = XtXinv(2,1)*XtTau(1) + XtXinv(2,2)*XtTau(2)
   if (px .eq. 0) then
    px = 1.0E-5
   endif
   if (py .eq. 0) then
    py = 1.0E-5
   endif

   error = 0
   j = 1
   do while (j < n_pairs+1)
    Xf    = coarray(j,1)*px + coarray(j,2)*py
    error = error + (dt(j)-Xf)**2
    j     = j + 1
   end do
   deallocate(XtTau) 
  end subroutine
  
  subroutine select_pairs(n_pairs,coarray,dt,dt_min,use)
   ! Select the sensor pairs with a time lag that fits a plane wave
   !
   ! A pair for which the wrong cross-correlation peak was picked has a time lag
   ! that can be seconds off, and would dominate a least-squares fit. Least trimmed
   ! squares (Rousseeuw, 1984) finds the slowness that fits the best half of the
   ! pairs. All pairs that are close to that solution are then used.
   integer, intent(in) :: n_pairs
   double precision, intent(in) :: coarray(n_pairs,2), dt(n_pairs)
   double precision, intent(in) :: dt_min         ! deviation that is always accepted [s]
   logical, intent(out) :: use(n_pairs)

   integer, parameter :: n_trials = 500, n_refine = 20
   integer i, j, trial, half
   integer*8 seed
   double precision det, cost, best, px, py, px_, py_, limit, scale, a(2,2), b(2)
   double precision res(n_pairs), work(n_pairs)

   use = .true.
   if (n_pairs < 6) return

   ! Try the slowness that follows from two pairs, for many combinations. The
   ! same combinations are used in all windows, so that results are reproducible.
   half = n_pairs/2 + 1
   best = huge(best)
   px   = 0.
   py   = 0.
   seed = 1
   do trial=1,n_trials
    i = next_random(n_pairs)
    j = next_random(n_pairs)
    det = coarray(i,1)*coarray(j,2) - coarray(j,1)*coarray(i,2)
    ! skip baselines that are nearly parallel
    if (abs(det) <= 0.2*sqrt(sum(coarray(i,:)**2)*sum(coarray(j,:)**2))) cycle
    px_ = (dt(i)*coarray(j,2) - dt(j)*coarray(i,2))/det
    py_ = (dt(j)*coarray(i,1) - dt(i)*coarray(j,1))/det
    res = (dt - coarray(:,1)*px_ - coarray(:,2)*py_)**2
    call smallest_first(n_pairs,half,res)
    cost = sum(res(1:half))
    if (cost < best) then
     best = cost
     px   = px_
     py   = py_
    endif
   end do
   if (best == huge(best)) return

   ! Refine: least squares with the best half of the pairs, until it is stable
   do trial=1,n_refine
    res  = (dt - coarray(:,1)*px - coarray(:,2)*py)**2
    work = res
    call smallest_first(n_pairs,half,work)
    limit = work(half)
    a = 0.
    b = 0.
    do i=1,n_pairs
     if (res(i) > limit) cycle
     a(1,1) = a(1,1) + coarray(i,1)**2
     a(1,2) = a(1,2) + coarray(i,1)*coarray(i,2)
     a(2,2) = a(2,2) + coarray(i,2)**2
     b      = b + coarray(i,:)*dt(i)
    end do
    det = a(1,1)*a(2,2) - a(1,2)**2
    if (det <= 1.d-6*a(1,1)*a(2,2)) exit
    px_ = (a(2,2)*b(1) - a(1,2)*b(2))/det
    py_ = (a(1,1)*b(2) - a(1,2)*b(1))/det
    if (px_ == px .and. py_ == py) exit
    px = px_
    py = py_
   end do

   ! Scatter of the good pairs, from the median deviation
   res  = abs(dt - coarray(:,1)*px - coarray(:,2)*py)
   work = res
   call smallest_first(n_pairs,half,work)
   scale = 1.4826*work(half)
   use   = res <= max(2.5*scale, dt_min)

  contains
   integer function next_random(n)
    ! Park-Miller generator
    integer, intent(in) :: n
    seed = mod(48271*seed, 2147483647_8)
    next_random = 1 + int(mod(seed,int(n,8)))
   end function
  end subroutine

  subroutine smallest_first(n,k,x)
   ! Reorder x such that x(k) is its k-th smallest value, preceded by the smaller ones
   integer, intent(in) :: n, k
   double precision, intent(inout) :: x(n)
   integer i, j, left, right
   double precision pivot, tmp

   left  = 1
   right = n
   do while (left < right)
    pivot = x(k)
    i = left
    j = right
    do while (i <= j)
     do while (x(i) < pivot)
      i = i + 1
     end do
     do while (pivot < x(j))
      j = j - 1
     end do
     if (i <= j) then
      tmp  = x(i)
      x(i) = x(j)
      x(j) = tmp
      i = i + 1
      j = j - 1
     endif
    end do
    if (j < k) left  = i
    if (k < i) right = j
   end do
  end subroutine

  subroutine fit_plane_wave(n_pairs,coarray,dt,srate,robust,px,py,error,sigma,Q,vel_dev,bear_dev,n_used)
   ! Slowness and its uncertainty, from all pairs or (robust) from those that fit
   integer, intent(in) :: n_pairs
   double precision, intent(in) :: srate
   logical, intent(in) :: robust
   double precision, allocatable, dimension(:)   :: dt, dt_used
   double precision, allocatable, dimension(:,:) :: coarray, coarray_used, XtX, XtXinv
   double precision, intent(out) :: px, py, error, sigma, Q, vel_dev, bear_dev
   integer, intent(out) :: n_used
   double precision lambda_x, lambda_y, angle
   logical use(n_pairs)
   integer i

   use = .true.
   if (robust) call select_pairs(n_pairs,coarray,dt,1.d0/srate,use)
   n_used = count(use)

   allocate(coarray_used(n_used,2), dt_used(n_used), XtX(2,2), XtXinv(2,2))
   dt_used = pack(dt,use)
   do i=1,2
    coarray_used(:,i) = pack(coarray(:,i),use)
   end do

   call get_XtX_matrices(coarray_used,n_used,XtX,XtXinv)
   call compute_uncertainty_params(XtX,lambda_x,lambda_y,angle)
   call estimate_slowness(XtXinv,coarray_used,n_used,dt_used,px,py,error)
   call estimate_sigma_Q(n_used,coarray_used,XtXinv,srate,error,sigma,Q)
   call compute_uncertainties(sigma,lambda_x,lambda_y,angle,px,py,vel_dev,bear_dev)
  end subroutine

  subroutine estimate_sigma_Q(n_pairs,coarray,XtXinv,srate,error,sigma,Q)
   integer i, j, n_pairs
   double precision srate, error, sigma, Q, trc_R
   double precision, allocatable, dimension(:,:) :: coarray, XtXinv, Rmat

   allocate(Rmat(n_pairs,n_pairs))
   trc_R = 0
   do i=1,n_pairs
    do j=1,n_pairs
     Rmat(i,j) = (coarray(i,1)*XtXinv(1,1)+coarray(i,2)*XtXinv(2,1))*coarray(j,1) + &
  &   (coarray(i,1)*XtXinv(1,2)+coarray(i,2)*XtXinv(2,2))*coarray(j,2)
     if (i == j) then
      trc_R = trc_R + Rmat(i,j) 
     endif
    end do
   end do

   sigma = sqrt(error/(n_pairs-trc_R))
   Q     = sigma*srate
   deallocate(Rmat)
  end subroutine

  subroutine compute_uncertainty_params(XtX,lambda_x,lambda_y,angle)
   integer nrot
   double precision lambda_x,lambda_y, angle
   double precision, allocatable, dimension(:,:) :: a, XtX, v
   double precision, allocatable, dimension(:) :: d
 
   allocate(d(2)) 
   allocate(v(2,2))
   allocate(a(2,2))
   a = XtX
   call jacobi(a,2,d,v,nrot)
   lambda_y = minval(d,1)
   lambda_x = maxval(d,1)
   angle    = (180./pi)*Atan(v(2,maxloc(d,1))/v(1,maxloc(d,1)))
   deallocate(v)
   deallocate(d)
   deallocate(a)
  end subroutine

  subroutine compute_uncertainties(sigma,lambda_x,lambda_y,angle,px,py,vel_dev,bear_dev)
   ! Uncertainties from the 95% confidence ellipse around (px,py)
   !
   ! vel_dev is the largest deviation in trace velocity of the two ends of the
   ! long axis. bear_dev is the largest angle between (px,py) and the tangents to
   ! the ellipse through the origin, or 180 if the origin is within the ellipse.
   double precision, intent(in)  :: sigma, lambda_x, lambda_y, angle, px, py
   double precision, intent(out) :: vel_dev, bear_dev
   double precision, parameter :: dchi2 = 5.9915
   double precision a, b, ca, sa, x, y, dx, dy, d, root, t
   integer i

   ! half the short and long axis; the short one makes an angle with px
   a  = sigma*sqrt(dchi2/lambda_x)
   b  = sigma*sqrt(dchi2/lambda_y)
   ca = cos((pi/180.)*angle)
   sa = sin((pi/180.)*angle)

   vel_dev  = 0.
   bear_dev = 0.
   if (.not. sigma > 0.) return

   do i=-1,1,2
    vel_dev = max(vel_dev, abs(1./sqrt((px-i*b*sa)**2+(py+i*b*ca)**2) - 1./sqrt(px**2+py**2)))
   end do

   ! (px,py) along the axes of the ellipse
   x =  ca*px + sa*py
   y = -sa*px + ca*py

   d = (x*b)**2 + (y*a)**2 - (a*b)**2
   if (d <= 0.) then
    bear_dev = 180.
    return
   endif

   ! The tangents have direction (dx,dy), and touch the ellipse at t*(dx,dy)
   do i=-1,1,2
    root = i*sign(sqrt(d),x*y)
    if (i == 1) then
     dx = x**2 - a**2
     dy = x*y + root
    else
     dx = x*y - root
     dy = y**2 - b**2
    endif
    t  = (x*dx/a**2 + y*dy/b**2) / ((dx/a)**2 + (dy/b)**2)
    dx = t*dx
    dy = t*dy
    bear_dev = max(bear_dev, (180./pi)*abs(atan2(x*dy-y*dx, x*dx+y*dy)))
   end do
  end subroutine

  end module
