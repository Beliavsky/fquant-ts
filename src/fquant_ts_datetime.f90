!> Date functions of time series: selecting, combining and splicing series,
!> bucketing by period, business-day counts and straight lines. A translation of
!> gs_quant.timeseries.datetime (gs-quant, Copyright Goldman Sachs, Apache License
!> 2.0); alignment and interpolation are in fquant_ts_core. Relative dates such as
!> "-1y" and holiday calendars, which need the Marquee service, are not supported:
!> dates are given as integers (see fqts_dates: ymd_to_date, parse_date).
module fquant_ts_datetime
use fqts_kinds, only: nan, is_nan
use fqts_dates, only: date_to_ymd, ymd_to_date, weekday, days_in_month, searchsorted_right, &
   searchsorted_left
use fquant_ts_core
use fquant_ts_statistics, only: line_series, extrapolate_none, extrapolate_forward, &
   extrapolate_backward, extrapolate_both
use fquant_ts_econometrics, only: day_count_fraction
implicit none
private
public :: day, month, year, quarter, ts_weekday, day_count_fractions, ts_date_range, &
   exclude_range, in_range, replace_range, append, prepend, union, splice, bucketize, &
   day_count, day_countdown, constant, line, line_slope, splice_none, splice_additive, &
   splice_multiplicative, anchor_later, anchor_earlier, agg_max, agg_min, agg_mean, agg_sum, &
   agg_first, agg_last, period_week, period_month, period_quarter, period_year

integer, parameter :: splice_none = 0, splice_additive = 1, splice_multiplicative = 2
integer, parameter :: anchor_later = 1, anchor_earlier = 2
integer, parameter :: agg_max = 1, agg_min = 2, agg_mean = 3, agg_sum = 4, agg_first = 5, agg_last = 6
integer, parameter :: period_week = 1, period_month = 2, period_quarter = 3, period_year = 4

contains

!> day of the month of each date
function day(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
integer :: i, yy, mm, dd
y = x
do i = 1, n_obs(x)
   call date_to_ymd(x%dates(i), yy, mm, dd)
   y%values(i) = dd
end do
end function day

function month(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
integer :: i, yy, mm, dd
y = x
do i = 1, n_obs(x)
   call date_to_ymd(x%dates(i), yy, mm, dd)
   y%values(i) = mm
end do
end function month

function year(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
integer :: i, yy, mm, dd
y = x
do i = 1, n_obs(x)
   call date_to_ymd(x%dates(i), yy, mm, dd)
   y%values(i) = yy
end do
end function year

function quarter(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
integer :: i, yy, mm, dd
y = x
do i = 1, n_obs(x)
   call date_to_ymd(x%dates(i), yy, mm, dd)
   y%values(i) = (mm - 1)/3 + 1
end do
end function quarter

!> day of the week of each date, 0 = Monday ... 6 = Sunday
function ts_weekday(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = weekday(x%dates)
end function ts_weekday

!> day count fractions between consecutive dates (NaN at the first date)
function day_count_fractions(dates, convention, frequency) result(y)
integer, intent(in) :: dates(:)
integer, intent(in), optional :: convention, frequency
type(tseries) :: y
integer :: i
if (size(dates) < 2) then
   y = empty_series()
   return
end if
y%dates = dates
allocate (y%values(size(dates)))
y%values(1) = nan()
do i = 2, size(dates)
   y%values(i) = day_count_fraction(dates(i - 1), dates(i), convention, frequency)
end do
end function day_count_fractions

!> the observations between start_date and end_date (inclusive), or from
!> observation start_obs (0-based, as gs-quant) to the end_obs-th from the end;
!> with weekdays_only, Monday to Friday only
function ts_date_range(x, start_date, end_date, start_obs, end_obs, weekdays_only) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: start_date, end_date, start_obs, end_obs
logical, intent(in), optional :: weekdays_only
type(tseries) :: y
logical, allocatable :: keep(:)
integer :: n, first, last
n = n_obs(x)
allocate (keep(n))
keep = .true.
first = 1
last = n
if (present(start_obs)) then
   if (start_obs < 0 .or. start_obs >= n) call fqts_error('start_date is out of range')
   first = start_obs + 1
end if
if (present(end_obs)) then
   if (end_obs < 0 .or. end_obs >= n) call fqts_error('end_date is out of range')
   last = n - end_obs
end if
if (first > last) call fqts_error('start_date is after end_date')
keep(1:first - 1) = .false.
keep(last + 1:) = .false.
if (present(start_date)) keep = keep .and. x%dates >= start_date
if (present(end_date)) keep = keep .and. x%dates <= end_date
if (present(weekdays_only)) then
   if (weekdays_only) keep = keep .and. weekday(x%dates) < 5
end if
y = subset(x, keep)
end function ts_date_range

!> mask of the dates within [start_date, end_date]
function within(dates, start_date, end_date) result(m)
integer, intent(in) :: dates(:)
integer, intent(in), optional :: start_date, end_date
logical :: m(size(dates))
m = .true.
if (present(start_date) .and. present(end_date)) then
   if (start_date > end_date) call fqts_error('start date is after end date')
end if
if (present(start_date)) m = m .and. dates >= start_date
if (present(end_date)) m = m .and. dates <= end_date
end function within

!> the observations outside [start_date, end_date]
function exclude_range(x, start_date, end_date) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: start_date, end_date
type(tseries) :: y
if (.not. present(start_date) .and. .not. present(end_date)) &
   call fqts_error('exclude_range needs a start date, an end date or both')
y = subset(x, .not. within(x%dates, start_date, end_date))
end function exclude_range

!> 1 on the dates within [start_date, end_date], 0 elsewhere
function in_range(x, start_date, end_date) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: start_date, end_date
type(tseries) :: y
y = x
y%values = merge(1.0_dp, 0.0_dp, within(x%dates, start_date, end_date))
end function in_range

!> the observations of two series in date order (stable: a first for equal dates)
function concat_sorted(a, b) result(z)
type(tseries), intent(in) :: a, b
type(tseries) :: z
integer :: i, j, k, n
n = n_obs(a) + n_obs(b)
allocate (z%dates(n), z%values(n))
i = 1; j = 1
do k = 1, n
   if (j > n_obs(b)) then
      z%dates(k) = a%dates(i); z%values(k) = a%values(i); i = i + 1
   else if (i > n_obs(a)) then
      z%dates(k) = b%dates(j); z%values(k) = b%values(j); j = j + 1
   else if (a%dates(i) <= b%dates(j)) then
      z%dates(k) = a%dates(i); z%values(k) = a%values(i); i = i + 1
   else
      z%dates(k) = b%dates(j); z%values(k) = b%values(j); j = j + 1
   end if
end do
end function concat_sorted

!> x with the observations within [start_date, end_date] replaced by those of y
!> (without bounds, the range of y)
function replace_range(x, y, start_date, end_date) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: start_date, end_date
type(tseries) :: z
logical, allocatable :: inside(:)
if (n_obs(y) == 0 .and. .not. present(start_date) .and. .not. present(end_date)) then
   z = x
   return
end if
inside = within(x%dates, start_date, end_date)
if (n_obs(y) > 0) then
   if (.not. present(start_date)) inside = inside .and. x%dates >= y%dates(1)
   if (.not. present(end_date)) inside = inside .and. x%dates <= y%dates(n_obs(y))
end if
z = concat_sorted(subset(x, .not. inside), subset(y, within(y%dates, start_date, end_date)))
end function replace_range

!> each series continued by the observations of the next one after its last date
function append(series) result(z)
type(tseries), intent(in) :: series(:)
type(tseries) :: z, cur
integer :: k
logical :: started
started = .false.
z = empty_series()
do k = 1, size(series)
   if (n_obs(series(k)) == 0) cycle
   if (.not. started) then
      z = series(k)
      started = .true.
   else
      cur = subset(series(k), series(k)%dates > z%dates(n_obs(z)))
      z = tseries([z%dates, cur%dates], [z%values, cur%values])
   end if
end do
end function append

!> each series up to the first date of the next one, then the last series
function prepend(series) result(z)
type(tseries), intent(in) :: series(:)
type(tseries) :: z, part
integer, allocatable :: idx(:)
integer :: k, i
idx = pack([(i, i=1, size(series))], [(n_obs(series(i)) > 0, i=1, size(series))])
if (size(idx) == 0) then
   z = empty_series()
   return
end if
if (size(idx) == 1) then
   z = series(idx(1))
   return
end if
z = empty_series()
do k = 1, size(idx) - 1
   part = subset(series(idx(k)), series(idx(k))%dates < series(idx(k + 1))%dates(1))
   z = tseries([z%dates, part%dates], [z%values, part%values])
end do
z = tseries([z%dates, series(idx(size(idx)))%dates], [z%values, series(idx(size(idx)))%values])
end function prepend

!> on the union of the dates, the value of the first series that has a non-NaN
!> value on the date
function union(series) result(z)
type(tseries), intent(in) :: series(:)
type(tseries) :: z, r
integer, allocatable :: d(:)
integer :: k
if (size(series) == 0) then
   z = empty_series()
   return
end if
d = series(1)%dates
do k = 2, size(series)
   d = union_dates(d, series(k)%dates)
end do
z%dates = d
allocate (z%values(size(d)))
z%values = nan()
do k = 1, size(series)
   r = reindex(series(k), d, nan())
   where (is_nan(z%values)) z%values = r%values
end do
end function union

!> x up to the join, then y: the join is date (the first date of y by default);
!> with adjust, the earlier (anchor_later, default) or later part is shifted
!> (additive) or scaled (multiplicative) so the levels meet at the join
function splice(x, y, date, adjust, anchor) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: date, adjust, anchor
type(tseries) :: z, earlier, later, el, ll
logical, allocatable :: before(:), up_to_join(:), from_join(:)
integer :: adj, anc
real(kind=dp) :: e, l
adj = splice_none
if (present(adjust)) adj = adjust
anc = anchor_later
if (present(anchor)) anc = anchor
if (.not. present(date) .and. n_obs(y) == 0) then
   z = x
   return
end if
if (.not. present(date)) then
   before = x%dates < y%dates(1)
   up_to_join = x%dates <= y%dates(1)
   allocate (from_join(n_obs(y)))
   from_join = .true.
else
   before = x%dates < date
   up_to_join = x%dates <= date
   from_join = y%dates >= date
end if
earlier = subset(x, before)
later = subset(y, from_join)
if (adj /= splice_none .and. n_obs(earlier) > 0 .and. n_obs(later) > 0) then
   el = drop_nan(subset(x, up_to_join))
   ll = drop_nan(later)
   if (n_obs(el) == 0 .or. n_obs(ll) == 0) &
      call fqts_error('cannot adjust levels: no valid values at the join')
   e = el%values(n_obs(el))
   l = ll%values(1)
   if (adj == splice_multiplicative) then
      if (e*l <= 0.0_dp) call fqts_error('cannot adjust levels multiplicatively: the levels '// &
         'at the join are zero or of opposite sign')
      if (anc == anchor_later) then
         earlier%values = earlier%values*(l/e)
      else
         later%values = later%values*(e/l)
      end if
   else if (anc == anchor_later) then
      earlier%values = earlier%values + (l - e)
   else
      later%values = later%values + (e - l)
   end if
end if
z = tseries([earlier%dates, later%dates], [earlier%values, later%values])
end function splice

!> the end of the period (week ending Sunday, month, quarter, year) of a date
elemental integer function period_end(d, period) result(e)
integer, intent(in) :: d, period
integer :: y, m, dd
select case (period)
case (period_week)
   e = d + (6 - weekday(d))
case (period_month)
   call date_to_ymd(d, y, m, dd)
   e = ymd_to_date(y, m, days_in_month(y, m))
case (period_quarter)
   call date_to_ymd(d, y, m, dd)
   m = 3*((m - 1)/3) + 3
   e = ymd_to_date(y, m, days_in_month(y, m))
case default
   call date_to_ymd(d, y, m, dd)
   e = ymd_to_date(y, 12, 31)
end select
end function period_end

!> aggregate the observations of each period (pandas resample): one value per
!> period end, the last labelled with the last date of the series
function bucketize(x, aggregate_function, period) result(z)
type(tseries), intent(in) :: x
integer, intent(in) :: aggregate_function, period
type(tseries) :: z
integer, allocatable :: ends(:)
integer :: e, k, i, lo, hi, cnt
real(kind=dp), allocatable :: v(:)
if (n_obs(x) == 0) then
   z = empty_series()
   return
end if
allocate (ends(0))
e = period_end(x%dates(1), period)
do
   ends = [ends, e]
   if (e >= x%dates(n_obs(x))) exit
   e = period_end(e + 1, period)
end do
z%dates = ends
allocate (z%values(size(ends)))
lo = 1
do k = 1, size(ends)
   hi = searchsorted_right(x%dates, ends(k))
   v = x%values(lo:hi)
   v = pack(v, .not. is_nan(v))
   cnt = size(v)
   select case (aggregate_function)
   case (agg_max)
      z%values(k) = merge(maxval(v), nan(), cnt > 0)
   case (agg_min)
      z%values(k) = merge(minval(v), nan(), cnt > 0)
   case (agg_mean)
      z%values(k) = merge(sum(v)/max(cnt, 1), nan(), cnt > 0)
   case (agg_sum)
      z%values(k) = sum(v)
   case (agg_first)
      if (cnt > 0) then
         z%values(k) = v(1)
      else
         z%values(k) = nan()
      end if
   case default
      if (cnt > 0) then
         z%values(k) = v(cnt)
      else
         z%values(k) = nan()
      end if
   end select
   lo = hi + 1
end do
i = size(ends)
z%dates(i) = min(x%dates(n_obs(x)), ends(i))
end function bucketize

!> number of weekdays in [first, second) (numpy busday_count; if second < first,
!> minus the number in (second, first])
integer function day_count(first, second) result(c)
integer, intent(in) :: first, second
integer :: d
c = 0
if (second >= first) then
   do d = first, second - 1
      if (weekday(d) < 5) c = c + 1
   end do
else
   do d = second + 1, first ! numpy: the weekdays in (second, first], negated
      if (weekday(d) < 5) c = c - 1
   end do
end if
end function day_count

!> days (or weekdays) remaining until end_date, on each day (weekday) from
!> start_date (today by default)
function day_countdown(end_date, start_date, business_days) result(z)
integer, intent(in) :: end_date
integer, intent(in), optional :: start_date
logical, intent(in), optional :: business_days
type(tseries) :: z
integer :: s, i
logical :: bus
s = today()
if (present(start_date)) s = start_date
bus = .false.
if (present(business_days)) bus = business_days
if (s > end_date) then
   z = empty_series()
   return
end if
z%dates = [(i, i=s, end_date)]
if (bus) z%dates = pack(z%dates, weekday(z%dates) < 5)
allocate (z%values(size(z%dates)))
do i = 1, size(z%dates)
   if (bus) then
      z%values(i) = day_count(z%dates(i), end_date)
   else
      z%values(i) = end_date - z%dates(i)
   end if
end do
end function day_countdown

!> a constant series on the given dates
function constant(value, dates) result(z)
real(kind=dp), intent(in) :: value
integer, intent(in) :: dates(:)
type(tseries) :: z
z%dates = dates
allocate (z%values(size(dates)))
z%values = value
end function constant

!> the straight line through (x1, y1) and (x2, y2), dates x1 and x2, on daily dates
!> between them (or the dates of domain), extended with extrapolate
function line(x1, y1, x2, y2, extrapolate, domain, context_start, context_end) result(z)
integer, intent(in) :: x1, x2
real(kind=dp), intent(in) :: y1, y2
integer, intent(in), optional :: extrapolate
type(tseries), intent(in), optional :: domain
integer, intent(in), optional :: context_start, context_end
type(tseries) :: z
integer :: ext, a, b
real(kind=dp) :: ya, yb
ext = extrapolate_none
if (present(extrapolate)) ext = extrapolate
if (x1 == x2) call fqts_error('x1 and x2 must be different')
if (x1 < x2) then
   a = x1; ya = y1; b = x2; yb = y2
else
   a = x2; ya = y2; b = x1; yb = y1
end if
z = line_series(a, ya, (yb - ya)/real(b - a, dp), a, b, ext, domain, context_start, context_end)
end function line

!> the line through (x1, y1) with slope per period ('1y' by default: 1d, 1w, 1m =
!> 365/12 days, 1y = 365 days), up to x2 if given (else extended forward)
function line_slope(x1, y1, slope, x2, period, extrapolate, domain, context_start, context_end) &
   result(z)
integer, intent(in) :: x1
real(kind=dp), intent(in) :: y1, slope
integer, intent(in), optional :: x2
character(len=*), intent(in), optional :: period
integer, intent(in), optional :: extrapolate
type(tseries), intent(in), optional :: domain
integer, intent(in), optional :: context_start, context_end
type(tseries) :: z
type(tenor_t) :: t
real(kind=dp) :: days, per_day
integer :: ext, s, e
ext = extrapolate_none
if (present(extrapolate)) ext = extrapolate
if (present(period)) then
   t = parse_tenor(period)
else
   t = parse_tenor('1y')
end if
select case (t%unit)
case ('d'); days = t%n
case ('w'); days = 7.0_dp*t%n
case ('m'); days = t%n*365.0_dp/12.0_dp
case default; days = 365.0_dp*t%n
end select
per_day = slope/days
if (present(x2)) then
   s = min(x1, x2)
   e = max(x1, x2)
else
   s = x1
   e = x1
   ! no end: the line always extends forward
   if (ext == extrapolate_none) then
      ext = extrapolate_forward
   else if (ext == extrapolate_backward) then
      ext = extrapolate_both
   end if
end if
z = line_series(x1, y1, per_day, s, e, ext, domain, context_start, context_end)
end function line_slope

end module fquant_ts_datetime
