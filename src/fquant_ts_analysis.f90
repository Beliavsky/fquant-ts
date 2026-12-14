!> Lags, differences, smoothing, filling and counting: a translation of
!> gs_quant.timeseries.analysis (gs-quant, Copyright Goldman Sachs, Apache License 2.0).
module fquant_ts_analysis
use fqts_kinds, only: nan, is_nan
use fqts_dates, only: add_months, weekday, searchsorted_right
use fquant_ts_core
implicit none
private
public :: lag, lag_tenor, diff, diff_tenor, compare, smooth_spikes, smooth_outliers, repeat, &
   fill_missing, first, last, last_value, count, consecutive, lag_extend, lag_truncate, &
   threshold_percentage, threshold_absolute, fill_step, fill_linear, fill_zero, &
   freq_none, freq_day, freq_weekday, rolling_median_centered

integer, parameter :: lag_extend = 1, lag_truncate = 2
integer, parameter :: threshold_percentage = 1, threshold_absolute = 2
integer, parameter :: fill_step = 1, fill_linear = 2, fill_zero = 3
integer, parameter :: freq_none = 0, freq_day = 1, freq_weekday = 2

contains

!> shift the values by obs observations (positive: later). With lag_extend
!> (default), the dates are extended by obs calendar days so no value is lost.
function lag(x, obs, mode) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: obs, mode
type(tseries) :: y
integer :: k, m, n, i
integer, allocatable :: extra(:)
type(tseries) :: xe
k = 1
if (present(obs)) k = obs
m = lag_extend
if (present(mode)) m = mode
n = n_obs(x)
if (m == lag_extend) then
   if (n == 0) then
      y = x
      return
   end if
   if (k > 0) then
      extra = [(x%dates(n) + i, i=0, abs(k))]
   else
      extra = [(x%dates(1) - abs(k) + i, i=0, abs(k))]
   end if
   xe = reindex(x, union_dates(x%dates, extra), nan())
else
   xe = x
end if
y = xe
n = n_obs(xe)
y%values = nan()
do i = 1, n
   if (i - k >= 1 .and. i - k <= n) y%values(i) = xe%values(i - k)
end do
end function lag

!> shift the dates by a tenor: 'Ny' adds N years (keeping the first value of
!> dates that coincide), other tenors add days (1m = 30 days, 1w = 7, 1y = 365 when
!> not in years, as gs-quant's relative_date_add). With lag_truncate, dates after
!> the last date of x are dropped.
function lag_tenor(x, obs, mode) result(y)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: obs
integer, intent(in), optional :: mode
type(tseries) :: y
type(tenor_t) :: t
integer :: m, i, k, ndays, nn
integer, allocatable :: d(:)
logical, allocatable :: keep(:)
m = lag_extend
if (present(mode)) m = mode
if (scan(obs, 'bB') > 0) call fqts_error("Business day offset '"//trim(obs)//"' is not supported.")
t = parse_tenor(obs)
nn = n_obs(x)
if (t%unit == 'y') then
   d = [(add_months(x%dates(i), 12*t%n), i=1, nn)]
   allocate (keep(nn))
   keep = .true.
   do i = 2, nn
      if (d(i) == d(i - 1)) keep(i) = .false.
   end do
   y%dates = pack(d, keep)
   y%values = pack(x%values, keep)
else
   select case (t%unit)
   case ('d'); ndays = t%n
   case ('w'); ndays = 7*t%n
   case default; ndays = 30*t%n
   end select
   y%dates = x%dates + ndays
   y%values = x%values
end if
if (m == lag_truncate .and. nn > 0) then
   k = searchsorted_right(y%dates, x%dates(nn))
   y = tseries(y%dates(1:k), y%values(1:k))
end if
end function lag_tenor

!> x minus x lagged by obs observations
function diff(x, obs) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: obs
type(tseries) :: y, l
l = lag(x, obs, lag_truncate)
y = x
y%values = x%values - l%values
end function diff

!> x minus x lagged by a tenor (on the dates of either)
function diff_tenor(x, obs) result(y)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: obs
type(tseries) :: y, l, xa
l = lag_tenor(x, obs, lag_truncate)
call align(x, l, interp_nan, xa, y)
y%values = xa%values - y%values
end function diff_tenor

!> 1 where x > y, -1 where x < y, 0 otherwise (step alignment by default)
function compare(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, xa, ya
integer :: m
m = interp_step
if (present(method)) m = method
call align(x, y, m, xa, ya)
z = xa
z%values = merge(1.0_dp, 0.0_dp, xa%values > ya%values) - merge(1.0_dp, 0.0_dp, xa%values < ya%values)
end function compare

!> replace a value that exceeds both neighbours by more than the threshold
!> (relative by default) with their mean; the first and last values are dropped
function smooth_spikes(x, threshold, threshold_type) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: threshold
integer, intent(in), optional :: threshold_type
type(tseries) :: y
real(kind=dp) :: th, prev, cur, nxt
integer :: tt, i, n
logical :: spike
tt = threshold_percentage
if (present(threshold_type)) tt = threshold_type
n = n_obs(x)
if (n < 3) then
   y = empty_series()
   return
end if
y = x
do i = 2, n - 1
   prev = x%values(i - 1)
   cur = x%values(i)
   nxt = x%values(i + 1)
   if (tt == threshold_absolute) then
      th = threshold
      spike = (cur > prev + th .and. cur > nxt + th) .or. (prev > cur + th .and. nxt > cur + th)
   else
      th = 1.0_dp + threshold
      spike = (cur > prev*th .and. cur > nxt*th) .or. (prev > cur*th .and. nxt > cur*th)
   end if
   if (spike) y%values(i) = (prev + nxt)/2.0_dp
end do
y = tseries(y%dates(2:n - 1), y%values(2:n - 1))
end function smooth_spikes

!> centred rolling median with min_periods=1 (pandas rolling(win, center=True))
function rolling_median_centered(v, win) result(m)
real(kind=dp), intent(in) :: v(:)
integer, intent(in) :: win
real(kind=dp) :: m(size(v))
integer :: i, lo, hi, n
n = size(v)
do i = 1, n
   hi = min(n, i + win/2)
   lo = max(1, i + win/2 - win + 1)
   m(i) = quantile_linear(v(lo:hi), 0.5_dp)
end do
end function rolling_median_centered

!> linear interpolation in time of NaN values, then forward and backward fill
function interp_fill(dates, v) result(w)
integer, intent(in) :: dates(:)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
w = bfill(ffill(interpolate_time_inside(dates, v)))
end function interp_fill

!> iteratively replace values deviating from a centred rolling median by more
!> than threshold (relative) with interpolated values
function smooth_outliers(x, threshold) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: threshold
type(tseries) :: y
real(kind=dp), allocatable :: values(:), expected(:), dev(:)
logical, allocatable :: ever(:), is_out(:), new_out(:)
real(kind=dp) :: th
integer :: it, n, win
th = 0.5_dp
if (present(threshold)) th = threshold
n = n_obs(x)
y = x
if (n < 3) return
if (th <= 0.0_dp) call fqts_error('threshold must be positive')
values = x%values
allocate (ever(n), dev(n))
ever = .false.
win = max(n*3/4, min(n, 30))
do it = 1, 10
   expected = values
   where (ever) expected = nan()
   expected = interp_fill(x%dates, expected)
   expected = rolling_median_centered(expected, win)
   where (expected /= 0.0_dp)
      dev = abs((values - expected)/expected)
   elsewhere
      dev = nan()
   end where
   is_out = dev > th .and. .not. is_nan(dev)
   new_out = is_out .and. .not. ever
   if (.not. any(new_out)) exit
   ever = ever .or. new_out
   y%values = values
   where (ever) y%values = nan()
   y%values = interp_fill(x%dates, y%values)
end do
end function smooth_outliers

!> the series on every n-th calendar day from its first to its last date, each
!> date taking the value of the last observation on or before it
function repeat(x, n) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: n
type(tseries) :: y
integer :: step, i, k, m
step = 1
if (present(n)) step = n
if (step <= 0 .or. step >= 367) call fqts_error('n must be between 0 and 367')
if (n_obs(x) == 0) then
   y = x
   return
end if
m = (x%dates(n_obs(x)) - x%dates(1))/step + 1
y%dates = [(x%dates(1) + i*step, i=0, m - 1)]
allocate (y%values(m))
do i = 1, m
   k = searchsorted_right(x%dates, y%dates(i))
   y%values(i) = x%values(k)
end do
end function repeat

!> fill missing values between the first and last valid ones: linearly in time
!> (default), with the last value (fill_step) or with zero (fill_zero); with
!> frequency freq_day or freq_weekday, missing calendar days or weekdays are
!> added first
function fill_missing(x, method, frequency) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: method, frequency
type(tseries) :: y
real(kind=dp), allocatable :: f(:)
logical, allocatable :: inside(:)
integer, allocatable :: cal(:)
integer :: m, fr, i
m = fill_linear
if (present(method)) m = method
fr = freq_none
if (present(frequency)) fr = frequency
if (n_obs(x) == 0) then
   y = x
   return
end if
y = x
if (fr /= freq_none) then
   cal = [(i, i=x%dates(1), x%dates(n_obs(x)))]
   if (fr == freq_weekday) cal = pack(cal, weekday(cal) < 5)
   y = reindex(x, union_dates(x%dates, cal), nan())
end if
select case (m)
case (fill_step)
   f = ffill(y%values)
case (fill_zero)
   f = y%values
   where (is_nan(f)) f = 0.0_dp
case default
   f = interpolate_time_inside(y%dates, y%values)
end select
inside = .not. is_nan(ffill(y%values)) .and. .not. is_nan(bfill(y%values))
where (inside) y%values = f
end function fill_missing

!> the first value, on all dates
function first(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = x%values(1)
end function first

!> the last non-NaN value, on all dates
function last(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = last_value(x)
end function last

!> the last non-NaN value
real(kind=dp) function last_value(x) result(v)
type(tseries), intent(in) :: x
integer :: k
if (n_obs(x) == 0) call fqts_error('cannot get last value of an empty series')
k = last_valid(x)
if (k == 0) then
   v = nan()
else
   v = x%values(k)
end if
end function last_value

!> cumulative number of non-NaN values
function count(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
integer :: i, c
y = x
c = 0
do i = 1, n_obs(x)
   if (.not. is_nan(x%values(i))) c = c + 1
   y%values(i) = c
end do
end function count

!> number of consecutive positive (negative, with negative=.true.) values up to
!> each date
function consecutive(x, negative) result(y)
type(tseries), intent(in) :: x
logical, intent(in), optional :: negative
type(tseries) :: y
logical :: neg, cond
integer :: i, c
neg = .false.
if (present(negative)) neg = negative
y = x
c = 0
do i = 1, n_obs(x)
   if (neg) then
      cond = x%values(i) < 0.0_dp
   else
      cond = x%values(i) > 0.0_dp
   end if
   if (cond) then
      c = c + 1
   else
      c = 0
   end if
   y%values(i) = c
end do
end function consecutive

end module fquant_ts_analysis
