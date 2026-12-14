!> The time-series type and the machinery shared by the analytics: windows (a
!> number of observations or a calendar tenor, with a ramp-up), rolling windows,
!> alignment and interpolation of series. A translation of the corresponding parts
!> of gs_quant.timeseries.helper and gs_quant.timeseries.datetime (gs-quant,
!> Copyright Goldman Sachs, Apache License 2.0).
!>
!> A series has integer dates (days since 1970-01-01, the pandas epoch; see
!> fqts_dates) in increasing order and real values, NaN for missing ones.
module fquant_ts_core
use fqts_kinds, only: dp, nan, is_nan, is_finite
use fqts_dates, only: ymd_to_date, date_to_ymd, add_months, parse_date, date_str, &
   searchsorted_right, searchsorted_left
implicit none
private
public :: dp, tseries, tenor_t, window_t, window, no_window, parse_tenor, shift_date, &
   normalize_window, apply_ramp, check_window, window_bounds, fqts_error, &
   interp_intersect, interp_nan, interp_zero, interp_step, interp_time, align, interpolate, &
   series_value, subset, union_dates, reindex, nan_mean, nan_std, empty_series, &
   n_obs, is_empty, last_valid, first_valid, sort_values, quantile_linear, ts_print, &
   int_window, ffill, bfill, interpolate_time_inside, drop_nan, today

integer, parameter :: interp_intersect = 1 !< keep the dates of both series
integer, parameter :: interp_nan = 2       !< all dates, NaN where missing
integer, parameter :: interp_zero = 3      !< all dates, zero where missing
integer, parameter :: interp_step = 4      !< all dates, the last value carried forward
integer, parameter :: interp_time = 5      !< all dates, linear in time inside the range

!> a time series: dates (increasing) and values
type :: tseries
   integer, allocatable :: dates(:)
   real(kind=dp), allocatable :: values(:)
end type tseries

!> a calendar period such as 3d, 2w, 1m or 1y (pandas.DateOffset)
type :: tenor_t
   integer :: n = 0
   character(len=1) :: unit = 'd' !< d, w, m or y
end type tenor_t

!> a window: its size w (observations or a tenor) and ramp-up r (observations or a
!> tenor), the number of initial results that are dropped
type :: window_t
   logical :: w_none = .true.     !< size not given: the whole series
   logical :: w_is_tenor = .false.
   integer :: w = 0
   type(tenor_t) :: wt
   logical :: r_is_tenor = .false.
   integer :: r = 0
   type(tenor_t) :: rt
end type window_t

interface window
   module procedure window_ii, window_ss, window_is, window_si
end interface window

contains

!> stop with an error message (MqValueError and the like)
subroutine fqts_error(msg)
character(len=*), intent(in) :: msg
write (*, '(a)') 'fquant-ts error: '//trim(msg)
error stop 1
end subroutine fqts_error

!> today's date (days since 1970-01-01)
integer function today()
integer :: v(8)
call date_and_time(values=v)
today = ymd_to_date(v(1), v(2), v(3))
end function today

!> parse a tenor such as '3d', '2w', '1m', '1y'
function parse_tenor(s) result(t)
character(len=*), intent(in) :: s
type(tenor_t) :: t
integer :: ios, k
character(len=:), allocatable :: u
u = trim(adjustl(s))
k = len(u)
if (k < 2) call fqts_error('invalid tenor '//u)
read (u(1:k - 1), *, iostat=ios) t%n
if (ios /= 0 .or. verify(u(1:k - 1), '0123456789') /= 0) call fqts_error('invalid tenor '//u)
t%unit = u(k:k)
if (index('dwmy', t%unit) == 0) call fqts_error('invalid tenor '//u)
end function parse_tenor

!> date + sign*tenor (pandas: Timestamp +/- DateOffset; months clip to the month end)
elemental integer function shift_date(d, t, sign) result(res)
integer, intent(in) :: d
type(tenor_t), intent(in) :: t
integer, intent(in) :: sign
select case (t%unit)
case ('d')
   res = d + sign*t%n
case ('w')
   res = d + sign*7*t%n
case ('m')
   res = add_months(d, sign*t%n)
case default
   res = add_months(d, sign*12*t%n)
end select
end function shift_date

!> Window(w, r) with w and r numbers of observations; r defaults to w
function window_ii(w, r) result(win)
integer, intent(in) :: w
integer, intent(in), optional :: r
type(window_t) :: win
win%w_none = .false.
win%w = w
win%r = w
if (present(r)) win%r = r
end function window_ii

!> Window(w, r) with tenors such as '1m'; r defaults to w
function window_ss(w, r) result(win)
character(len=*), intent(in) :: w
character(len=*), intent(in), optional :: r
type(window_t) :: win
win%w_none = .false.
win%w_is_tenor = .true.
win%wt = parse_tenor(w)
win%r_is_tenor = .true.
win%rt = win%wt
if (present(r)) win%rt = parse_tenor(r)
end function window_ss

function window_is(w, r) result(win)
integer, intent(in) :: w
character(len=*), intent(in) :: r
type(window_t) :: win
win%w_none = .false.
win%w = w
win%r_is_tenor = .true.
win%rt = parse_tenor(r)
end function window_is

function window_si(w, r) result(win)
character(len=*), intent(in) :: w
integer, intent(in) :: r
type(window_t) :: win
win%w_none = .false.
win%w_is_tenor = .true.
win%wt = parse_tenor(w)
win%r = r
end function window_si

!> Window(None, r): the whole series, ramp-up r (default 0)
function no_window(r) result(win)
integer, intent(in), optional :: r
type(window_t) :: win
win%w_none = .true.
win%r = 0
if (present(r)) win%r = r
end function no_window

!> a window of w observations and ramp-up r, with the ramp of win (for Window(w.w, 0))
function int_window(w, r) result(win)
integer, intent(in) :: w, r
type(window_t) :: win
win = window_ii(w, r)
end function int_window

!> check the sizes of a window (count window and count ramp only)
subroutine check_window(series_length, w)
integer, intent(in) :: series_length
type(window_t), intent(in) :: w
if (series_length > 0 .and. .not. w%w_is_tenor .and. .not. w%r_is_tenor) then
   if (w%w <= 0) call fqts_error('Window value must be greater than zero.')
   if (w%r > series_length .or. w%r < 0) call fqts_error('Ramp value must be less than '// &
      'the length of the series and greater than zero.')
end if
end subroutine check_window

!> normalize_window: an absent window, or one without size, covers the whole series
function normalize_window(n, w, default_window) result(win)
integer, intent(in) :: n
type(window_t), intent(in), optional :: w
integer, intent(in), optional :: default_window
type(window_t) :: win
integer :: dw
dw = n
if (present(default_window)) dw = default_window
if (present(w)) then
   win = w
   if (win%w_none) then
      win%w_none = .false.
      win%w_is_tenor = .false.
      win%w = dw
   end if
else
   win = window_ii(dw, 0)
end if
call check_window(dw, win)
end function normalize_window

!> drop the ramp-up: the first r observations, or those before first date + r
function apply_ramp(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in) :: w
type(tseries) :: y
integer :: cutoff, k
call check_window(n_obs(x), w)
if (.not. w%w_is_tenor .and. w%w > n_obs(x)) then
   y = empty_series()
   return
end if
if (n_obs(x) == 0) then
   y = x
   return
end if
if (w%r_is_tenor) then
   cutoff = shift_date(x%dates(1), w%rt, 1)
   k = searchsorted_left(x%dates, cutoff)
else
   k = w%r + 1
end if
y = tseries(x%dates(k:), x%values(k:))
end function apply_ramp

!> first index of the window ending at each observation: the last w observations,
!> or the dates in (date - tenor, date]
function window_bounds(dates, w) result(lo)
integer, intent(in) :: dates(:)
type(window_t), intent(in) :: w
integer :: lo(size(dates))
integer :: i
do i = 1, size(dates)
   if (w%w_is_tenor) then
      lo(i) = searchsorted_right(dates, shift_date(dates(i), w%wt, -1)) + 1
   else
      lo(i) = max(1, i - w%w + 1)
   end if
end do
end function window_bounds

pure integer function n_obs(x)
type(tseries), intent(in) :: x
if (allocated(x%dates)) then
   n_obs = size(x%dates)
else
   n_obs = 0
end if
end function n_obs

pure logical function is_empty(x)
type(tseries), intent(in) :: x
is_empty = n_obs(x) == 0
end function is_empty

pure function empty_series() result(y)
type(tseries) :: y
allocate (y%dates(0), y%values(0))
end function empty_series

!> the observations where mask is true
pure function subset(x, mask) result(y)
type(tseries), intent(in) :: x
logical, intent(in) :: mask(:)
type(tseries) :: y
y%dates = pack(x%dates, mask)
y%values = pack(x%values, mask)
end function subset

!> the observations with non-NaN values
pure function drop_nan(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = subset(x, .not. is_nan(x%values))
end function drop_nan

!> sorted union of two increasing date vectors
pure function union_dates(a, b) result(u)
integer, intent(in) :: a(:), b(:)
integer, allocatable :: u(:)
integer :: tmp(size(a) + size(b))
integer :: i, j, k
i = 1; j = 1; k = 0
do while (i <= size(a) .or. j <= size(b))
   k = k + 1
   if (j > size(b)) then
      tmp(k) = a(i); i = i + 1
   else if (i > size(a)) then
      tmp(k) = b(j); j = j + 1
   else if (a(i) < b(j)) then
      tmp(k) = a(i); i = i + 1
   else if (b(j) < a(i)) then
      tmp(k) = b(j); j = j + 1
   else
      tmp(k) = a(i); i = i + 1; j = j + 1
   end if
end do
u = tmp(1:k)
end function union_dates

!> values of x at the given dates (fill where a date is not in x)
pure function reindex(x, dates, fill) result(y)
type(tseries), intent(in) :: x
integer, intent(in) :: dates(:)
real(kind=dp), intent(in) :: fill
type(tseries) :: y
integer :: i, j
y%dates = dates
allocate (y%values(size(dates)))
j = 1
do i = 1, size(dates)
   do while (j <= n_obs(x))
      if (x%dates(j) >= dates(i)) exit
      j = j + 1
   end do
   y%values(i) = fill
   if (j <= n_obs(x)) then
      if (x%dates(j) == dates(i)) y%values(i) = x%values(j)
   end if
end do
end function reindex

!> carry the last non-NaN value forward
pure function ffill(v) result(w)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
integer :: i
w = v
do i = 2, size(v)
   if (is_nan(w(i))) w(i) = w(i - 1)
end do
end function ffill

!> carry the next non-NaN value backward
pure function bfill(v) result(w)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
integer :: i
w = v
do i = size(v) - 1, 1, -1
   if (is_nan(w(i))) w(i) = w(i + 1)
end do
end function bfill

!> linear interpolation in time of the NaN values between valid ones
!> (pandas interpolate('time', limit_area='inside'))
pure function interpolate_time_inside(dates, v) result(w)
integer, intent(in) :: dates(:)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: w(size(v))
integer :: i, prev, nxt
w = v
prev = 0
do i = 1, size(v)
   if (.not. is_nan(v(i))) then
      prev = i
      cycle
   end if
   if (prev == 0) cycle
   nxt = i + 1
   do while (nxt <= size(v))
      if (.not. is_nan(v(nxt))) exit
      nxt = nxt + 1
   end do
   if (nxt > size(v)) exit
   w(i) = v(prev) + (v(nxt) - v(prev))*real(dates(i) - dates(prev), dp)/real(dates(nxt) - dates(prev), dp)
end do
end function interpolate_time_inside

!> align two series on their dates (pandas Series.align and gs-quant align):
!> interp_intersect keeps the common dates; the others use all dates, with NaN,
!> zero, the last value (step: forward then backward fill) or a linear
!> interpolation in time (inside the range) where a series has no value
subroutine align(x, y, method, xa, ya)
type(tseries), intent(in) :: x, y
integer, intent(in) :: method
type(tseries), intent(out) :: xa, ya
integer, allocatable :: d(:)
logical, allocatable :: inx(:)
integer :: i
if (method == interp_intersect) then
   allocate (inx(n_obs(x)))
   do i = 1, n_obs(x)
      inx(i) = searchsorted_left(y%dates, x%dates(i)) <= n_obs(y)
      if (inx(i)) inx(i) = y%dates(searchsorted_left(y%dates, x%dates(i))) == x%dates(i)
   end do
   d = pack(x%dates, inx)
   xa = reindex(x, d, nan())
   ya = reindex(y, d, nan())
   return
end if
d = union_dates(x%dates, y%dates)
select case (method)
case (interp_nan)
   xa = reindex(x, d, nan())
   ya = reindex(y, d, nan())
case (interp_zero)
   xa = reindex(x, d, 0.0_dp)
   ya = reindex(y, d, 0.0_dp)
case (interp_step)
   xa = reindex(x, d, nan())
   ya = reindex(y, d, nan())
   xa%values = bfill(ffill(xa%values))
   ya%values = bfill(ffill(ya%values))
case (interp_time)
   xa = reindex(x, d, nan())
   ya = reindex(y, d, nan())
   xa%values = interpolate_time_inside(d, xa%values)
   ya%values = interpolate_time_inside(d, ya%values)
case default
   call fqts_error('Unknown intersection type')
end select
end subroutine align

!> x at the given dates (gs-quant interpolate): interp_intersect keeps the dates in
!> both, interp_nan / interp_zero give NaN / zero where x has no value,
!> interp_step the last value (the first one before the start), interp_time a
!> linear interpolation in time inside the range of x
function interpolate(x, dates, method) result(y)
type(tseries), intent(in) :: x
integer, intent(in) :: dates(:)
integer, intent(in), optional :: method
type(tseries) :: y
type(tseries) :: t, dummy
integer :: m, i, k
real(kind=dp) :: current
integer, allocatable :: d(:)
m = interp_intersect
if (present(method)) m = method
select case (m)
case (interp_intersect)
   dummy = tseries(dates, [(nan(), i=1, size(dates))])
   call align(x, dummy, interp_intersect, y, t)
case (interp_nan)
   y = reindex(x, dates, nan())
case (interp_zero)
   y = reindex(x, dates, 0.0_dp)
case (interp_step)
   if (n_obs(x) == 0) call fqts_error('Cannot perform step interpolation on an empty series')
   if (size(dates) == 0) then
      y = empty_series()
      return
   end if
   if (dates(1) < x%dates(1)) then
      current = x%values(1)
   else
      current = x%values(searchsorted_right(x%dates, dates(1)))
   end if
   y = reindex(x, dates, nan())
   do i = 1, size(dates)
      if (is_nan(y%values(i))) then
         y%values(i) = current
      else
         current = y%values(i)
      end if
   end do
case (interp_time)
   d = union_dates(x%dates, dates)
   t = reindex(x, d, nan())
   t%values = interpolate_time_inside(d, t%values)
   y%dates = dates
   allocate (y%values(size(dates)))
   do i = 1, size(dates)
      k = searchsorted_left(d, dates(i))
      y%values(i) = t%values(k)
   end do
case default
   call fqts_error('Unknown intersection type')
end select
end function interpolate

!> the value of x on a date (step interpolation by default); NaN if none
real(kind=dp) function series_value(x, date, method) result(v)
type(tseries), intent(in) :: x
integer, intent(in) :: date
integer, intent(in), optional :: method
type(tseries) :: y
integer :: m
m = interp_step
if (present(method)) m = method
y = interpolate(x, [date], m)
if (n_obs(y) == 0) then
   v = nan()
else
   v = y%values(1)
end if
end function series_value

!> mean of the non-NaN values (NaN if none)
pure real(kind=dp) function nan_mean(v) result(m)
real(kind=dp), intent(in) :: v(:)
integer :: n
n = count(.not. is_nan(v))
if (n == 0) then
   m = nan()
else
   m = sum(v, mask=.not. is_nan(v))/n
end if
end function nan_mean

!> standard deviation (ddof 1) of the non-NaN values (NaN if fewer than two)
pure real(kind=dp) function nan_std(v) result(s)
real(kind=dp), intent(in) :: v(:)
integer :: n
real(kind=dp) :: m
n = count(.not. is_nan(v))
if (n < 2) then
   s = nan()
else
   m = sum(v, mask=.not. is_nan(v))/n
   s = sqrt(sum((v - m)**2, mask=.not. is_nan(v))/(n - 1))
end if
end function nan_std

!> ascending sort (insertion sort for short vectors, merge sort otherwise)
pure function sort_values(v) result(s)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: s(size(v))
real(kind=dp) :: tmp(size(v))
s = v
call msort(s, tmp, 1, size(v))
contains
pure recursive subroutine msort(a, t, lo, hi)
real(kind=dp), intent(inout) :: a(:), t(:)
integer, intent(in) :: lo, hi
integer :: mid, i, j, k
real(kind=dp) :: key
if (hi - lo < 16) then
   do i = lo + 1, hi
      key = a(i)
      j = i - 1
      do while (j >= lo)
         if (a(j) <= key) exit
         a(j + 1) = a(j)
         j = j - 1
      end do
      a(j + 1) = key
   end do
   return
end if
mid = (lo + hi)/2
call msort(a, t, lo, mid)
call msort(a, t, mid + 1, hi)
i = lo; j = mid + 1; k = lo
do while (i <= mid .and. j <= hi)
   if (a(j) < a(i)) then
      t(k) = a(j); j = j + 1
   else
      t(k) = a(i); i = i + 1
   end if
   k = k + 1
end do
do while (i <= mid)
   t(k) = a(i); i = i + 1; k = k + 1
end do
do while (j <= hi)
   t(k) = a(j); j = j + 1; k = k + 1
end do
a(lo:hi) = t(lo:hi)
end subroutine msort
end function sort_values

!> the q-quantile (0 <= q <= 1) of the non-NaN values with linear interpolation
!> (numpy.percentile and pandas quantile); NaN if there are none
pure real(kind=dp) function quantile_linear(v, q) result(r)
real(kind=dp), intent(in) :: v(:), q
real(kind=dp), allocatable :: s(:)
real(kind=dp) :: h
integer :: n, k
s = sort_values(pack(v, .not. is_nan(v)))
n = size(s)
if (n == 0) then
   r = nan()
   return
end if
h = (n - 1)*q
k = floor(h)
if (k >= n - 1) then
   r = s(n)
else
   r = s(k + 1) + (h - k)*(s(k + 2) - s(k + 1))
end if
end function quantile_linear

!> index of the last non-NaN value (0 if none)
pure integer function last_valid(x)
type(tseries), intent(in) :: x
integer :: i
last_valid = 0
do i = n_obs(x), 1, -1
   if (.not. is_nan(x%values(i))) then
      last_valid = i
      return
   end if
end do
end function last_valid

!> index of the first non-NaN value (0 if none)
pure integer function first_valid(x)
type(tseries), intent(in) :: x
integer :: i
first_valid = 0
do i = 1, n_obs(x)
   if (.not. is_nan(x%values(i))) then
      first_valid = i
      return
   end if
end do
end function first_valid

!> print a series as "date value" lines
subroutine ts_print(x, unit, name)
type(tseries), intent(in) :: x
integer, intent(in), optional :: unit
character(len=*), intent(in), optional :: name
integer :: u, i
u = 6
if (present(unit)) u = unit
if (present(name)) write (u, '(a)') trim(name)
do i = 1, n_obs(x)
   write (u, '(a,1x,g0.10)') date_str(x%dates(i)), x%values(i)
end do
end subroutine ts_print

end module fquant_ts_core
