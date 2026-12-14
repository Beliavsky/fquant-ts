!> analysis, algebra and datetime functions against gs-quant
program test_analysis_algebra_datetime
use fquant_ts
use fqts_test_utils
implicit none
type(tseries) :: t, spiky, f1, f2, xa, ya, neg_r, s30, s60, sn40
character(len=8) :: aggs(6), pers(4)
integer :: aggc(6), perc(4), i, j

call load_reference()
call load_data()

! analysis
call check_series('lag.1', lag(s, 1))
call check_series('lag.m2', lag(s, -2))
call check_series('lag.3t', lag(s, 3, lag_truncate))
call check_series('lag.1m', lag_tenor(s, '1m'))
call check_series('lag.1mt', lag_tenor(s, '1m', lag_truncate))
call check_series('lag.1y', lag_tenor(s, '1y'))
call check_series('diff.1', diff(s))
call check_series('diff.3', diff(s, 3))
call check_series('diff.2w', diff_tenor(s, '2w'))
t = g
t%values = g%values/3.0_dp
call check_series('compare', compare(s, t))
t = short
t%values = 2.0_dp*short%values
call check_series('compare.short', compare(s, t))
call check_series('spikes.pct', smooth_spikes(s, 0.02_dp))
call check_series('spikes.abs', smooth_spikes(s, 2.0_dp, threshold_absolute))
spiky = s
spiky%values([21, 101, 102, 401]) = spiky%values([21, 101, 102, 401])*2.5_dp
call check_series('outliers', smooth_outliers(spiky, 0.3_dp))
s60 = tseries(s%dates(1:60), s%values(1:60))
call check_series('repeat.1', repeat(s60))
call check_series('repeat.3', repeat(s60, 3))
call check_series('fill.linear', fill_missing(sn))
call check_series('fill.step', fill_missing(sn, fill_step))
call check_series('fill.zero', fill_missing(sn, fill_zero))
sn40 = tseries(sn%dates(1:40), sn%values(1:40))
call check_series('fill.day', fill_missing(sn40, fill_linear, freq_day))
call check_series('fill.weekday', fill_missing(sn40, fill_step, freq_weekday))
call check_series('first', first(s))
call check_series('last', last(sn))
call check('last_value', [last_value(sn)])
call check_series('count', count(sn))
call check_series('consecutive.pos', consecutive(r))
call check_series('consecutive.neg', consecutive(r, negative=.true.))

! algebra
call check_series('add', add(s, short))
call check_series('add.nan', add(s, short, interp_nan))
call check_series('add.time', add(s, short, interp_time))
call check_series('subtract', subtract(s, short))
call check_series('multiply.intersect', multiply(s, short, interp_intersect))
call check_series('divide.zero', divide(s, short, interp_zero))
call check_series('floordiv', floordiv(s, short))
call check_series('floordiv.scalar', floordiv(s, 7.3_dp))
call check_series('exp', ts_exp(r))
call check_series('log', ts_log(s))
call check_series('power', power(s, 0.5_dp))
call check_series('sqrt', ts_sqrt(s))
call check_series('abs', abs_(r))
call check_series('floor', floor_(r, 0.0_dp))
call check_series('ceil', ceil_(r, 0.01_dp))
call check_series('filter.gt', filter_(s, op_greater, 150.0_dp))
call check_series('filter.le', filter_(s, op_l_equals, 150.0_dp))
t = s
t%values = round_even(s%values)
call check_series('filter.ne', filter_(t, op_not_equals, 150.0_dp))
call check_series('filter.nan', filter_(sn))
call check_series('filter_dates.lt', filter_dates(s, op_less, [s%dates(701)]))
call check_series('filter_dates.eq', filter_dates(s, op_equals, [s%dates(4), s%dates(10)]))
call check_series('filter_dates.ne', filter_dates(s, op_not_equals, [s%dates(4), s%dates(10)]))
f1 = r
f1%values = merge(1.0_dp, 0.0_dp, r%values > 0.0_dp)
f2 = drop_nan(spy_r)
f2%values = merge(1.0_dp, 0.0_dp, f2%values > 0.0_dp)
call check_series('and', and_([f1, f2]))
call check_series('or', or_([f1, f2]))
call check_series('not', not_(f1))
neg_r = r
neg_r%values = -r%values
call check_series('if.tt', if_(f1, r, neg_r))
call check_series('if.tr', if_(f1, r, 0.0_dp))
call check_series('weighted_sum', weighted_sum([s, g, short], [1.0_dp, 2.0_dp, 0.5_dp]))
call check_series('geo', geometrically_aggregate(r))

! datetime
s30 = tseries(s%dates(1:300), s%values(1:300))
call check_series('interp.step', interpolate(short, s30%dates, interp_step))
call check_series('interp.time', interpolate(short, s30%dates, interp_time))
call check_series('interp.nan', interpolate(short, s30%dates, interp_nan))
call check_series('interp.zero', interpolate(short, s30%dates, interp_zero))
call check_series('interp.intersect', interpolate(s, short%dates))
call align(s, short, interp_step, xa, ya)
call check_series('align.step.x', xa)
call check_series('align.step.y', ya)
call align(s, short, interp_time, xa, ya)
call check_series('align.time.y', ya)
call check('value', [series_value(short, s%dates(34))])
call check_series('day', day(s))
call check_series('month', month(s))
call check_series('year', year(s))
call check_series('quarter', quarter(s))
call check_series('weekday', ts_weekday(s))
call check_series('date_range.dates', ts_date_range(s, s%dates(11), s%dates(51)))
call check_series('date_range.obs', ts_date_range(s, start_obs=5, end_obs=7))
t = tseries(s%dates(1:30), s%values(1:30))
call check_series('date_range.weekdays', ts_date_range(repeat(t), weekdays_only=.true.))
call check_series('exclude_range', exclude_range(s, s%dates(11), s%dates(701)))
call check_series('in_range', in_range(s, s%dates(11), s%dates(701)))
call check_series('replace_range', replace_range(s, g, s%dates(101), s%dates(201)))
call check_series('replace_range.y', replace_range(s, short))
call check_series('append', append([tseries(s%dates(1:100), s%values(1:100)), &
   tseries(g%dates(51:150), g%values(51:150)), short]))
call check_series('prepend', prepend([tseries(s%dates(1:100), s%values(1:100)), &
   tseries(g%dates(51:150), g%values(51:150))]))
call check_series('union', union([sn, g]))
call check_series('splice', splice(s, g))
call check_series('splice.date.mul', splice(s, g, s%dates(401), splice_multiplicative))
call check_series('splice.date.add.earlier', splice(s, g, s%dates(401), splice_additive, anchor_earlier))
aggs = [character(len=8) :: 'max', 'min', 'mean', 'sum', 'first', 'last']
aggc = [agg_max, agg_min, agg_mean, agg_sum, agg_first, agg_last]
pers = [character(len=8) :: 'week', 'month', 'quarter', 'year']
perc = [period_week, period_month, period_quarter, period_year]
do i = 1, 6
   do j = 1, 4
      call check_series('bucket.'//trim(aggs(i))//'.'//trim(pers(j)), bucketize(s, aggc(i), perc(j)))
   end do
end do
call check('day_count', real([day_count(ymd_to_date(2020, 1, 1), ymd_to_date(2020, 3, 15)), &
   day_count(ymd_to_date(2021, 7, 9), ymd_to_date(2021, 7, 3))], dp))
call check_series('countdown', day_countdown(ymd_to_date(2020, 3, 15), ymd_to_date(2020, 1, 30)))
call check_series('countdown.bus', day_countdown(ymd_to_date(2020, 3, 15), ymd_to_date(2020, 1, 30), &
   .true.))
call check_series('constant', constant(2.5_dp, s%dates(1:10)))
call check_series('line', line(ymd_to_date(2020, 1, 1), 1.0_dp, ymd_to_date(2020, 3, 1), 3.0_dp))
call check_series('line.domain', line(s%dates(51), 100.0_dp, s%dates(151), 120.0_dp, extrapolate_both, &
   domain=s))
call check_series('line_slope', line_slope(s%dates(11), 50.0_dp, 12.0_dp, s%dates(201), '1m', &
   domain=s))
call check_series('line_slope.fwd', line_slope(s%dates(11), 50.0_dp, 3.65_dp, domain=s))
call finish_tests()

contains

elemental real(kind=dp) function round_even(x) result(y)
real(kind=dp), intent(in) :: x
y = anint(x)
if (abs(x - aint(x)) == 0.5_dp) y = 2.0_dp*anint(x/2.0_dp)
end function round_even

end program test_analysis_algebra_datetime
