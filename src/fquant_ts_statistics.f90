!> Rolling statistics of time series: a translation of gs_quant.timeseries.statistics
!> (gs-quant, Copyright Goldman Sachs, Apache License 2.0), without the epidemic
!> models.
!>
!> Each function takes an optional window (see fquant_ts_core): absent, the
!> statistic is computed over all the observations up to each date; window(22)
!> uses the last 22 observations (and drops the first 22 results); window('1m')
!> the dates in the last month. The rules for missing values are those of pandas
!> rolling windows with min_periods=0.
module fquant_ts_statistics
use fqts_kinds, only: nan, is_nan, is_finite
use fqts_regression, only: ols_result, ols
use fquant_ts_core
implicit none
private
public :: min_, max_, range_, mean, median, mode, sum_, product, std, var, cov, &
   exponential_std, zscores, winsorize, percentiles, percentile, percentile_value, &
   linear_trend, linear_regression, rolling_linear_regression, generate_series, &
   min_of, max_of, sum_of, mean_of, ewm_mean, ewm_std, roll, nan_var, &
   extrapolate_none, extrapolate_forward, extrapolate_backward, extrapolate_both, line_series

integer, parameter :: extrapolate_none = 0, extrapolate_forward = 1, extrapolate_backward = 2, &
   extrapolate_both = 3

abstract interface
   function reducer(v) result(r)
      import :: dp
      real(kind=dp), intent(in) :: v(:)
      real(kind=dp) :: r
   end function reducer
end interface

!> ordinary least squares of y on the series x(:) (and a constant)
type :: linear_regression
   type(ols_result) :: res
   logical :: fit_intercept = .true.
   integer, allocatable :: dates(:)  !< the dates of the observations used
contains
   procedure :: init => lr_init
   procedure :: coefficient => lr_coefficient
   procedure :: r_squared => lr_r_squared
   procedure :: fitted_values => lr_fitted_values
   procedure :: predict => lr_predict
   procedure :: standard_deviation_of_errors => lr_std_errors
end type linear_regression

!> least squares of y on x(:) over a rolling window of w observations
type :: rolling_linear_regression
   integer, allocatable :: dates(:)
   real(kind=dp), allocatable :: x(:, :)       !< design matrix (with the constant)
   real(kind=dp), allocatable :: params(:, :)  !< (observation, coefficient)
   real(kind=dp), allocatable :: rsq(:), mse(:)
   logical :: fit_intercept = .true.
contains
   procedure :: init => rlr_init
   procedure :: coefficient => rlr_coefficient
   procedure :: r_squared => rlr_r_squared
   procedure :: fitted_values => rlr_fitted_values
   procedure :: standard_deviation_of_errors => rlr_std_errors
end type rolling_linear_regression

contains

!-----------------------------------------------------------------------------
! rolling machinery
!-----------------------------------------------------------------------------

!> apply a reducer to the window ending at each observation
function roll(x, w, f) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in) :: w
procedure(reducer) :: f
type(tseries) :: y
integer, allocatable :: lo(:)
integer :: i
lo = window_bounds(x%dates, w)
y%dates = x%dates
allocate (y%values(n_obs(x)))
do i = 1, n_obs(x)
   y%values(i) = f(x%values(lo(i):i))
end do
end function roll

function r_min(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
if (all(is_nan(v))) then
   r = nan()
else
   r = minval(v, mask=.not. is_nan(v))
end if
end function r_min

function r_max(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
if (all(is_nan(v))) then
   r = nan()
else
   r = maxval(v, mask=.not. is_nan(v))
end if
end function r_max

function r_mean(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
r = nan_mean(v)
end function r_mean

function r_median(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
r = quantile_linear(v, 0.5_dp)
end function r_median

!> sum of the non-NaN values, 0 if none (pandas, min_periods=0)
function r_sum(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
r = sum(v, mask=.not. is_nan(v))
end function r_sum

!> sum of the non-NaN values, NaN if none (pandas time-based windows)
function r_sum_nan(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
if (all(is_nan(v))) then
   r = nan()
else
   r = sum(v, mask=.not. is_nan(v))
end if
end function r_sum_nan

function r_prod(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
integer :: i
r = 1.0_dp ! the intrinsic product is hidden by the function product of this module
do i = 1, size(v)
   if (.not. is_nan(v(i))) r = r*v(i)
end do
end function r_prod

function r_std(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
r = nan_std(v)
end function r_std

function r_var(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
r = nan_var(v)
end function r_var

!> variance (ddof 1) of the non-NaN values
pure real(kind=dp) function nan_var(v) result(s)
real(kind=dp), intent(in) :: v(:)
integer :: n
real(kind=dp) :: m
n = count(.not. is_nan(v))
if (n < 2) then
   s = nan()
else
   m = sum(v, mask=.not. is_nan(v))/n
   s = sum((v - m)**2, mask=.not. is_nan(v))/(n - 1)
end if
end function nan_var

!> most frequent value, the smallest of ties (scipy.stats.mstats.mode)
function r_mode(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
real(kind=dp), allocatable :: s(:)
integer :: i, run, best
s = sort_values(v)
r = nan()
if (size(s) == 0) return
best = 0
run = 0
do i = 1, size(s)
   if (i > 1) then
      if (s(i) == s(i - 1)) then
         run = run + 1
      else
         run = 1
      end if
   else
      run = 1
   end if
   if (run > best) then
      best = run
      r = s(i)
   end if
end do
end function r_mode

!-----------------------------------------------------------------------------
! statistics
!-----------------------------------------------------------------------------

!> rolling minimum
function min_(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_min), win)
end function min_

!> rolling maximum
function max_(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_max), win)
end function max_

!> rolling range, max - min
function range_(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y, a, b
type(window_t) :: win, w0
win = normalize_window(n_obs(x), w)
w0 = win
w0%r_is_tenor = .false.
w0%r = 0
a = max_(x, w0)
b = min_(x, w0)
y = a
y%values = a%values - b%values
y = apply_ramp(y, win)
end function range_

!> rolling mean; with quadratic, the root mean square
function mean(x, w, quadratic) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
logical, intent(in), optional :: quadratic
type(tseries) :: y, x2
type(window_t) :: win
logical :: quad
quad = .false.
if (present(quadratic)) quad = quadratic
win = normalize_window(n_obs(x), w)
x2 = x
if (quad) x2%values = x%values**2
y = roll(x2, win, r_mean)
if (quad) y%values = sqrt(y%values)
y = apply_ramp(y, win)
end function mean

!> rolling median
function median(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_median), win)
end function median

!> rolling mode (the most frequent value, the smallest of ties)
function mode(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_mode), win)
end function mode

!> rolling sum
function sum_(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
if (win%w_is_tenor .and. win%wt%unit == 'd') then
   y = roll(x, win, r_sum_nan) ! pandas time-based rolling
else
   y = roll(x, win, r_sum)
end if
y = apply_ramp(y, win)
end function sum_

!> rolling product
function product(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_prod), win)
end function product

!> rolling standard deviation (ddof 1)
function std(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
if (n_obs(x) == 0) then
   y = x
   return
end if
win = normalize_window(n_obs(x), w)
y = roll(x, win, r_std)
if (win%w_is_tenor) y%values(1) = nan()
y = apply_ramp(y, win)
end function std

!> rolling variance (ddof 1)
function var(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_var), win)
end function var

!> rolling covariance (ddof 1) of x and y, on the dates of either series
function cov(x, y, w) result(c)
type(tseries), intent(in) :: x, y
type(window_t), intent(in), optional :: w
type(tseries) :: c
type(tseries) :: xa, ya
type(window_t) :: win
integer, allocatable :: lo(:)
integer :: i
win = normalize_window(n_obs(x), w)
if (win%w_is_tenor) then
   ! Series.cov over the window of x, aligned with y
   lo = window_bounds(x%dates, win)
   c%dates = x%dates
   allocate (c%values(n_obs(x)))
   ya = reindex(y, x%dates, nan())
   do i = 1, n_obs(x)
      c%values(i) = pair_cov(x%values(lo(i):i), ya%values(lo(i):i))
   end do
else
   ! pandas rolling cov: both series on the union of the dates
   call align(x, y, interp_nan, xa, ya)
   where (is_nan(ya%values)) xa%values = nan()
   where (is_nan(xa%values)) ya%values = nan()
   lo = window_bounds(xa%dates, win)
   c%dates = xa%dates
   allocate (c%values(n_obs(xa)))
   do i = 1, n_obs(xa)
      c%values(i) = pair_cov(xa%values(lo(i):i), ya%values(lo(i):i))
   end do
end if
c = apply_ramp(c, win)
end function cov

!> covariance (ddof 1) of the pairs where both values are present
pure real(kind=dp) function pair_cov(a, b) result(c)
real(kind=dp), intent(in) :: a(:), b(:)
logical :: ok(size(a))
integer :: n
real(kind=dp) :: ma, mb
ok = .not. (is_nan(a) .or. is_nan(b))
n = count(ok)
if (n < 2) then
   c = nan()
   return
end if
ma = sum(a, mask=ok)/n
mb = sum(b, mask=ok)/n
c = sum((a - ma)*(b - mb), mask=ok)/(n - 1)
end function pair_cov

!> exponentially weighted mean (pandas ewm(alpha).mean(), ignore_na=False)
function ewm_mean(v, alpha, adjust) result(m)
real(kind=dp), intent(in) :: v(:), alpha
logical, intent(in) :: adjust
real(kind=dp) :: m(size(v))
real(kind=dp) :: weighted, old_wt, new_wt, old_wt_factor, cur
integer :: i
logical :: is_obs
if (size(v) == 0) return
old_wt_factor = 1.0_dp - alpha
if (adjust) then
   new_wt = 1.0_dp
else
   new_wt = alpha
end if
weighted = v(1)
old_wt = 1.0_dp
m(1) = weighted
do i = 2, size(v)
   cur = v(i)
   is_obs = .not. is_nan(cur)
   if (.not. is_nan(weighted)) then
      old_wt = old_wt*old_wt_factor
      if (is_obs) then
         if (weighted /= cur) weighted = (old_wt*weighted + new_wt*cur)/(old_wt + new_wt)
         if (adjust) then
            old_wt = old_wt + new_wt
         else
            old_wt = 1.0_dp
         end if
      end if
   else if (is_obs) then
      weighted = cur
   end if
   m(i) = weighted
end do
end function ewm_mean

!> exponentially weighted standard deviation (pandas ewm(alpha).std(), bias=False)
function ewm_std(v, alpha, adjust) result(s)
real(kind=dp), intent(in) :: v(:), alpha
logical, intent(in) :: adjust
real(kind=dp) :: s(size(v))
real(kind=dp) :: mean_x, cv, sum_wt, sum_wt2, old_wt, new_wt, old_wt_factor, cur, old_mean, &
   wt_sum, numerator, denominator
integer :: i, nobs
logical :: is_obs
if (size(v) == 0) return
old_wt_factor = 1.0_dp - alpha
if (adjust) then
   new_wt = 1.0_dp
else
   new_wt = alpha
end if
mean_x = v(1)
cv = 0.0_dp
sum_wt = 1.0_dp
sum_wt2 = 1.0_dp
old_wt = 1.0_dp
nobs = merge(1, 0, .not. is_nan(v(1)))
s(1) = nan()
do i = 2, size(v)
   cur = v(i)
   is_obs = .not. is_nan(cur)
   if (is_obs) nobs = nobs + 1
   if (.not. is_nan(mean_x)) then
      sum_wt = sum_wt*old_wt_factor
      sum_wt2 = sum_wt2*old_wt_factor**2
      old_wt = old_wt*old_wt_factor
      if (is_obs) then
         old_mean = mean_x
         wt_sum = old_wt + new_wt
         if (mean_x /= cur) mean_x = (old_wt*old_mean + new_wt*cur)/wt_sum
         cv = (old_wt*(cv + (old_mean - mean_x)**2) + new_wt*(cur - mean_x)**2)/wt_sum
         sum_wt = sum_wt + new_wt
         sum_wt2 = sum_wt2 + new_wt*new_wt
         old_wt = old_wt + new_wt
         if (.not. adjust) then
            sum_wt = sum_wt/old_wt
            sum_wt2 = sum_wt2/(old_wt*old_wt)
            old_wt = 1.0_dp
         end if
      end if
   else if (is_obs) then
      mean_x = cur
   end if
   s(i) = nan()
   if (nobs >= 1) then
      numerator = sum_wt*sum_wt
      denominator = numerator - sum_wt2
      if (denominator > 0.0_dp) s(i) = sqrt(max(0.0_dp, numerator/denominator*cv))
   end if
end do
end function ewm_std

!> exponentially weighted standard deviation with weight beta on the previous
!> value (pandas ewm(alpha=1-beta, adjust=False).std())
function exponential_std(x, beta) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: beta
type(tseries) :: y
real(kind=dp) :: b
b = 0.75_dp
if (present(beta)) b = beta
y = x
y%values = ewm_std(x%values, 1.0_dp - b, .false.)
end function exponential_std

!> z-score of the last value of a window (0 for a single value)
function r_zscore(v) result(r)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: r
if (size(v) == 1) then
   r = 0.0_dp
else if (any(is_nan(v))) then
   r = nan()
else
   r = (v(size(v)) - sum(v)/size(v))/nan_std(v)
end if
end function r_zscore

!> rolling z-scores; without a window, the z-scores of all the observations
function zscores(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y, clean
type(window_t) :: win
logical :: whole
real(kind=dp) :: m, s
if (n_obs(x) < 1) then
   y = x
   return
end if
whole = .not. present(w)
if (present(w)) whole = w%w_none
if (whole) then
   if (n_obs(x) == 1) then
      y = x
      y%values = 0.0_dp
      return
   end if
   clean = drop_nan(x)
   m = sum(clean%values)/n_obs(clean)
   s = nan_std(clean%values)
   clean%values = (clean%values - m)/s
   y = interpolate(clean, x%dates, interp_nan)
   return
end if
win = normalize_window(n_obs(x), w)
y = apply_ramp(roll(x, win, r_zscore), win)
end function zscores

!> limit the values to mean +/- limit standard deviations (of all observations)
function winsorize(x, limit, w) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: limit
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
real(kind=dp) :: lim, mu, sigma
lim = 2.5_dp
if (present(limit)) lim = limit
win = normalize_window(n_obs(x), w)
if (n_obs(x) < 1) then
   y = x
   return
end if
mu = nan_mean(x%values)
sigma = nan_std(x%values)
y = x
where (.not. is_nan(y%values)) y%values = max(min(y%values, mu + sigma*lim), mu - sigma*lim)
y = apply_ramp(y, win)
end function winsorize

!> percentile rank of score in a sample (scipy percentileofscore, kind='mean');
!> NaN if the sample is empty or contains NaN
pure real(kind=dp) function percentile_of_score(a, score) result(p)
real(kind=dp), intent(in) :: a(:), score
integer :: n
n = size(a)
if (n == 0 .or. any(is_nan(a)) .or. is_nan(score)) then
   p = nan()
   return
end if
p = 0.5_dp*(count(a < score) + count(a <= score))*100.0_dp/n
end function percentile_of_score

!> rolling percentile rank of the values of y within the window of x
!> (y defaults to x)
function percentiles(x, y, w) result(res)
type(tseries), intent(in) :: x
type(tseries), intent(in), optional :: y
type(window_t), intent(in), optional :: w
type(tseries) :: res
type(tseries) :: yy, px
type(window_t) :: win
integer, allocatable :: lo(:)
integer :: i, nx, k, minp
if (n_obs(x) == 0) then
   res = x
   return
end if
if (present(y)) then
   yy = y
else
   yy = x
end if
win = normalize_window(n_obs(yy), w)
if (.not. win%r_is_tenor .and. win%r > n_obs(yy)) &
   call fqts_error('Ramp value must be less than the length of the series y.')
if (.not. win%w_is_tenor .and. win%w > n_obs(x)) then
   res = empty_series()
   return
end if
if (win%w_is_tenor) then
   res%dates = yy%dates
   allocate (res%values(n_obs(yy)))
   do i = 1, n_obs(yy)
      k = searchsorted_right_(x%dates, shift_date(yy%dates(i), win%wt, -1)) + 1
      nx = searchsorted_right_(x%dates, yy%dates(i))
      res%values(i) = percentile_of_score(x%values(k:nx), yy%values(i))
   end do
else if (n_obs(yy) > 0) then
   minp = 0
   if (.not. win%r_is_tenor) minp = win%r
   ! x up to the last date of y
   nx = searchsorted_right_(x%dates, yy%dates(n_obs(yy)))
   px%dates = x%dates(1:nx)
   allocate (px%values(nx))
   lo = window_bounds(px%dates, win)
   do i = 1, nx
      if (count(.not. is_nan(x%values(lo(i):i))) < max(minp, 1) .and. minp > 0) then
         px%values(i) = nan()
      else
         k = searchsorted_left_(yy%dates, px%dates(i))
         px%values(i) = percentile_of_score(x%values(lo(i):i), yy%values(k))
      end if
   end do
   ! forward-fill onto the dates of y
   res%dates = yy%dates
   allocate (res%values(n_obs(yy)))
   do i = 1, n_obs(yy)
      k = searchsorted_right_(px%dates, yy%dates(i))
      if (k == 0) then
         res%values(i) = nan()
      else
         res%values(i) = px%values(k)
      end if
   end do
else
   res = empty_series()
end if
res = apply_ramp(res, win)
end function percentiles

pure integer function searchsorted_right_(a, x) result(j)
integer, intent(in) :: a(:), x
integer :: lo, hi, mid
lo = 0; hi = size(a)
do while (lo < hi)
   mid = (lo + hi + 1)/2
   if (a(mid) <= x) then
      lo = mid
   else
      hi = mid - 1
   end if
end do
j = lo
end function searchsorted_right_

pure integer function searchsorted_left_(a, x) result(j)
integer, intent(in) :: a(:), x
integer :: lo, hi, mid
lo = 1; hi = size(a) + 1
do while (lo < hi)
   mid = (lo + hi)/2
   if (a(mid) < x) then
      lo = mid + 1
   else
      hi = mid
   end if
end do
j = lo
end function searchsorted_left_

!> the n-th percentile (0 to 100) of all the non-NaN values
real(kind=dp) function percentile_value(x, n) result(p)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: n
if (n < 0.0_dp .or. n > 100.0_dp) call fqts_error('percentile must be in range [0, 100]')
p = quantile_linear(x%values, n/100.0_dp)
end function percentile_value

!> rolling n-th percentile (0 to 100) of the non-NaN values
function percentile(x, n, w) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: n
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(tseries) :: xx
type(window_t) :: win
integer, allocatable :: lo(:)
integer :: i
if (n < 0.0_dp .or. n > 100.0_dp) call fqts_error('percentile must be in range [0, 100]')
xx = drop_nan(x)
if (n_obs(xx) < 1) then
   y = xx
   return
end if
win = normalize_window(n_obs(xx), w)
lo = window_bounds(xx%dates, win)
y%dates = xx%dates
allocate (y%values(n_obs(xx)))
do i = 1, n_obs(xx)
   y%values(i) = quantile_linear(xx%values(lo(i):i), n/100.0_dp)
end do
y = apply_ramp(y, win)
end function percentile

!> straight line between dates, as in gs-quant: level + slope*(date - origin)
!> on the dates of domain, or daily dates from start to end; with extrapolation,
!> the line extends before start (backward) or after end (forward) to the domain
!> or to context_start / context_end
function line_series(origin, level, slope, start, end, extrapolate, domain, context_start, &
   context_end) result(y)
integer, intent(in) :: origin, start
integer, intent(in) :: end
real(kind=dp), intent(in) :: level, slope
integer, intent(in) :: extrapolate
type(tseries), intent(in), optional :: domain
integer, intent(in), optional :: context_start, context_end
type(tseries) :: y
integer, allocatable :: idx(:)
logical, allocatable :: keep(:)
logical :: backward, forward
integer :: lo, hi, i
backward = extrapolate == extrapolate_backward .or. extrapolate == extrapolate_both
forward = extrapolate == extrapolate_forward .or. extrapolate == extrapolate_both
if (present(domain)) then
   idx = domain%dates
else
   lo = start
   hi = end
   if (backward .and. present(context_start)) lo = min(start, context_start)
   if (forward .and. present(context_end)) hi = max(end, context_end)
   idx = [(i, i=lo, hi)]
end if
keep = [(.true., i=1, size(idx))]
if (.not. backward) keep = keep .and. idx >= start
if (.not. forward) keep = keep .and. idx <= end
y%dates = pack(idx, keep)
y%values = level + slope*real(y%dates - origin, dp)
end function line_series

!> least-squares line through the observations between start_date and end_date
!> (all of them by default), over the fitted range or, with extrapolation, beyond
function linear_trend(x, start_date, end_date, extrapolate, domain, context_start, context_end) &
   result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: start_date, end_date, extrapolate
type(tseries), intent(in), optional :: domain
integer, intent(in), optional :: context_start, context_end
type(tseries) :: y
type(tseries) :: fit
logical, allocatable :: inside(:)
real(kind=dp), allocatable :: t(:)
real(kind=dp) :: tm, vm, slope, level
integer :: ext, i
inside = [(.true., i=1, n_obs(x))]
ext = extrapolate_none
if (present(extrapolate)) ext = extrapolate
if (present(start_date)) inside = inside .and. x%dates >= start_date
if (present(end_date)) inside = inside .and. x%dates <= end_date
fit = drop_nan(subset(x, inside))
if (n_obs(fit) < 2) call fqts_error('at least two valid observations are needed to fit a trend')
t = real(fit%dates - fit%dates(1), dp)
tm = sum(t)/size(t)
vm = sum(fit%values)/size(t)
slope = sum((t - tm)*(fit%values - vm))/sum((t - tm)**2)
level = vm - slope*tm
y = line_series(fit%dates(1), level, slope, fit%dates(1), fit%dates(n_obs(fit)), ext, domain, &
   context_start, context_end)
end function linear_trend

!-----------------------------------------------------------------------------
! several series
!-----------------------------------------------------------------------------

!> the series on the union of their dates as columns; a constant series is
!> broadcast to all dates when broadcast_constants (gs-quant _concat_series)
subroutine concat_columns(xs, dates, cols, broadcast_constants)
type(tseries), intent(in) :: xs(:)
integer, allocatable, intent(out) :: dates(:)
real(kind=dp), allocatable, intent(out) :: cols(:, :)
logical, intent(in) :: broadcast_constants
type(tseries) :: r
integer :: k
logical :: constant
allocate (dates(0))
do k = 1, size(xs)
   constant = .false.
   if (broadcast_constants .and. n_obs(xs(k)) > 0) constant = &
      minval(xs(k)%values, mask=.not. is_nan(xs(k)%values)) == &
      maxval(xs(k)%values, mask=.not. is_nan(xs(k)%values))
   if (.not. constant) dates = union_dates(dates, xs(k)%dates)
end do
allocate (cols(size(dates), size(xs)))
do k = 1, size(xs)
   constant = .false.
   if (broadcast_constants .and. n_obs(xs(k)) > 0) constant = &
      minval(xs(k)%values, mask=.not. is_nan(xs(k)%values)) == &
      maxval(xs(k)%values, mask=.not. is_nan(xs(k)%values))
   if (constant) then
      cols(:, k) = minval(xs(k)%values, mask=.not. is_nan(xs(k)%values))
   else
      r = reindex(xs(k), dates, nan())
      cols(:, k) = r%values
   end if
end do
end subroutine concat_columns

!> pointwise minimum of several series (then rolling, with a window)
function min_of(xs, w) result(y)
type(tseries), intent(in) :: xs(:)
type(window_t), intent(in), optional :: w
type(tseries) :: y
real(kind=dp), allocatable :: cols(:, :)
integer :: i
call concat_columns(xs, y%dates, cols, .true.)
allocate (y%values(size(y%dates)))
do i = 1, size(y%dates)
   y%values(i) = r_min(cols(i, :))
end do
y = min_(y, w)
end function min_of

!> pointwise maximum of several series (then rolling, with a window)
function max_of(xs, w) result(y)
type(tseries), intent(in) :: xs(:)
type(window_t), intent(in), optional :: w
type(tseries) :: y
real(kind=dp), allocatable :: cols(:, :)
integer :: i
call concat_columns(xs, y%dates, cols, .true.)
allocate (y%values(size(y%dates)))
do i = 1, size(y%dates)
   y%values(i) = r_max(cols(i, :))
end do
y = max_(y, w)
end function max_of

!> pointwise sum of several series (missing values count as 0), then rolling
function sum_of(xs, w) result(y)
type(tseries), intent(in) :: xs(:)
type(window_t), intent(in), optional :: w
type(tseries) :: y
real(kind=dp), allocatable :: cols(:, :)
integer :: i
call concat_columns(xs, y%dates, cols, .false.)
allocate (y%values(size(y%dates)))
do i = 1, size(y%dates)
   y%values(i) = r_sum(cols(i, :))
end do
y = sum_(y, w)
end function sum_of

!> rolling mean over the values of several series in each window
function mean_of(xs, w, quadratic) result(y)
type(tseries), intent(in) :: xs(:)
type(window_t), intent(in), optional :: w
logical, intent(in), optional :: quadratic
type(tseries) :: y
real(kind=dp), allocatable :: cols(:, :)
type(window_t) :: win
integer, allocatable :: lo(:)
integer :: i
logical :: quad
quad = .false.
if (present(quadratic)) quad = quadratic
call concat_columns(xs, y%dates, cols, .false.)
if (quad) cols = cols**2
win = normalize_window(size(y%dates), w)
lo = window_bounds(y%dates, win)
allocate (y%values(size(y%dates)))
do i = 1, size(y%dates)
   y%values(i) = nan_mean(reshape(cols(lo(i):i, :), [size(cols(lo(i):i, :))]))
end do
if (quad) y%values = sqrt(y%values)
y = apply_ramp(y, win)
end function mean_of

!-----------------------------------------------------------------------------
! regressions
!-----------------------------------------------------------------------------

!> rows where all x and y are present and finite, on the common dates
subroutine regression_data(x, y, fit_intercept, dates, design, yv)
type(tseries), intent(in) :: x(:), y
logical, intent(in) :: fit_intercept
integer, allocatable, intent(out) :: dates(:)
real(kind=dp), allocatable, intent(out) :: design(:, :), yv(:)
integer, allocatable :: d(:)
real(kind=dp), allocatable :: cols(:, :)
type(tseries) :: r
logical, allocatable :: ok(:)
integer :: k, off, i
call concat_columns(x, d, cols, .false.)
allocate (ok(size(d)))
do i = 1, size(d)
   ok(i) = all(is_finite(cols(i, :)))
end do
r = reindex(y, d, nan())
ok = ok .and. is_finite(r%values)
dates = pack(d, ok)
yv = pack(r%values, ok)
off = merge(1, 0, fit_intercept)
allocate (design(size(dates), size(x) + off))
if (fit_intercept) design(:, 1) = 1.0_dp
do k = 1, size(x)
   design(:, k + off) = pack(cols(:, k), ok)
end do
end subroutine regression_data

!> fit y on the series x(:) (plus a constant, unless fit_intercept is .false.)
subroutine lr_init(self, x, y, fit_intercept)
class(linear_regression), intent(inout) :: self
type(tseries), intent(in) :: x(:), y
logical, intent(in), optional :: fit_intercept
real(kind=dp), allocatable :: design(:, :), yv(:)
self%fit_intercept = .true.
if (present(fit_intercept)) self%fit_intercept = fit_intercept
call regression_data(x, y, self%fit_intercept, self%dates, design, yv)
self%res = ols(yv, design)
end subroutine lr_init

!> coefficient i: 0 is the intercept, i the coefficient of x(i)
real(kind=dp) function lr_coefficient(self, i) result(c)
class(linear_regression), intent(in) :: self
integer, intent(in) :: i
if (self%fit_intercept) then
   c = self%res%params(i + 1)
else
   c = self%res%params(i)
end if
end function lr_coefficient

real(kind=dp) function lr_r_squared(self) result(r)
class(linear_regression), intent(in) :: self
r = self%res%rsquared
end function lr_r_squared

function lr_fitted_values(self) result(y)
class(linear_regression), intent(in) :: self
type(tseries) :: y
y = tseries(self%dates, self%res%fittedvalues)
end function lr_fitted_values

!> predictions for new values of the explanatory series
function lr_predict(self, x) result(y)
class(linear_regression), intent(in) :: self
type(tseries), intent(in) :: x(:)
type(tseries) :: y
real(kind=dp), allocatable :: cols(:, :)
integer :: off
call concat_columns(x, y%dates, cols, .false.)
off = merge(1, 0, self%fit_intercept)
y%values = matmul(cols, self%res%params(1 + off:))
if (self%fit_intercept) y%values = y%values + self%res%params(1)
end function lr_predict

!> standard deviation of the residuals, sqrt(SSR/(n - k))
real(kind=dp) function lr_std_errors(self) result(s)
class(linear_regression), intent(in) :: self
s = sqrt(self%res%scale)
end function lr_std_errors

!> fit over rolling windows of w observations (statsmodels RollingOLS)
subroutine rlr_init(self, x, y, w, fit_intercept)
class(rolling_linear_regression), intent(inout) :: self
type(tseries), intent(in) :: x(:), y
integer, intent(in) :: w
logical, intent(in), optional :: fit_intercept
real(kind=dp), allocatable :: yv(:)
type(ols_result) :: r
integer :: n, k, i
self%fit_intercept = .true.
if (present(fit_intercept)) self%fit_intercept = fit_intercept
k = size(x) + merge(1, 0, self%fit_intercept)
if (w <= k) call fqts_error('Window length must be larger than the number of explanatory variables')
call regression_data(x, y, self%fit_intercept, self%dates, self%x, yv)
n = size(yv)
allocate (self%params(n, k), self%rsq(n), self%mse(n))
self%params = nan()
self%rsq = nan()
self%mse = nan()
do i = w, n
   r = ols(yv(i - w + 1:i), self%x(i - w + 1:i, :))
   self%params(i, :) = r%params
   self%rsq(i) = r%rsquared
   self%mse(i) = r%scale
end do
end subroutine rlr_init

function rlr_coefficient(self, i) result(y)
class(rolling_linear_regression), intent(in) :: self
integer, intent(in) :: i
type(tseries) :: y
if (self%fit_intercept) then
   y = tseries(self%dates, self%params(:, i + 1))
else
   y = tseries(self%dates, self%params(:, i))
end if
end function rlr_coefficient

function rlr_r_squared(self) result(y)
class(rolling_linear_regression), intent(in) :: self
type(tseries) :: y
y = tseries(self%dates, self%rsq)
end function rlr_r_squared

function rlr_fitted_values(self) result(y)
class(rolling_linear_regression), intent(in) :: self
type(tseries) :: y
y = tseries(self%dates, sum(self%x*self%params, dim=2))
end function rlr_fitted_values

function rlr_std_errors(self) result(y)
class(rolling_linear_regression), intent(in) :: self
type(tseries) :: y
y = tseries(self%dates, sqrt(self%mse))
end function rlr_std_errors

!-----------------------------------------------------------------------------
! random series
!-----------------------------------------------------------------------------

!> a random walk of length observations starting at 100, on consecutive days
!> starting at start (today by default) or, with end_today, ending at today
function generate_series(length, end_today, start) result(y)
integer, intent(in) :: length
logical, intent(in), optional :: end_today
integer, intent(in), optional :: start
type(tseries) :: y
real(kind=dp) :: u1, u2, z
integer :: i, first
first = today()
if (present(start)) first = start
if (present(end_today)) then
   if (end_today) first = today() - (length - 1)
end if
allocate (y%dates(length), y%values(length))
y%dates = [(first + i - 1, i=1, length)]
y%values(1) = 100.0_dp
do i = 2, length
   call random_number(u1)
   call random_number(u2)
   z = sqrt(-2.0_dp*log(max(u1, tiny(1.0_dp))))*cos(2.0_dp*acos(-1.0_dp)*u2)
   y%values(i) = y%values(i - 1) + z
end do
end function generate_series

end module fquant_ts_statistics
