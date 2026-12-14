!> Arithmetic, filtering and logic on time series: a translation of
!> gs_quant.timeseries.algebra (gs-quant, Copyright Goldman Sachs, Apache License 2.0).
!>
!> Binary operations align the two series first (step interpolation by default:
!> each series takes its last value on the dates of the other).
module fquant_ts_algebra
use fqts_kinds, only: nan, is_nan, is_finite, neg_inf
use fquant_ts_core
implicit none
private
public :: add, subtract, multiply, divide, floordiv, ts_exp, ts_log, power, ts_sqrt, abs_, &
   floor_, ceil_, filter_, filter_dates, and_, or_, not_, if_, weighted_sum, &
   geometrically_aggregate, op_less, op_greater, op_l_equals, op_g_equals, op_equals, &
   op_not_equals, py_floordiv

integer, parameter :: op_less = 1, op_greater = 2, op_l_equals = 3, op_g_equals = 4, &
   op_equals = 5, op_not_equals = 6

interface add
   module procedure add_tt, add_tr, add_rt
end interface add
interface subtract
   module procedure sub_tt, sub_tr, sub_rt
end interface subtract
interface multiply
   module procedure mul_tt, mul_tr, mul_rt
end interface multiply
interface divide
   module procedure div_tt, div_tr, div_rt
end interface divide
interface floordiv
   module procedure fdiv_tt, fdiv_tr, fdiv_rt
end interface floordiv
interface if_
   module procedure if_tt, if_rr, if_tr, if_rt
end interface if_

contains

subroutine aligned(x, y, method, xa, ya)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries), intent(out) :: xa, ya
integer :: m
m = interp_step
if (present(method)) m = method
call align(x, y, m, xa, ya)
end subroutine aligned

function add_tt(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, ya
call aligned(x, y, method, z, ya)
z%values = z%values + ya%values
end function add_tt

function add_tr(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: y
type(tseries) :: z
z = x
z%values = x%values + y
end function add_tr

function add_rt(x, y) result(z)
real(kind=dp), intent(in) :: x
type(tseries), intent(in) :: y
type(tseries) :: z
z = y
z%values = x + y%values
end function add_rt

function sub_tt(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, ya
call aligned(x, y, method, z, ya)
z%values = z%values - ya%values
end function sub_tt

function sub_tr(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: y
type(tseries) :: z
z = x
z%values = x%values - y
end function sub_tr

function sub_rt(x, y) result(z)
real(kind=dp), intent(in) :: x
type(tseries), intent(in) :: y
type(tseries) :: z
z = y
z%values = x - y%values
end function sub_rt

function mul_tt(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, ya
call aligned(x, y, method, z, ya)
z%values = z%values*ya%values
end function mul_tt

function mul_tr(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: y
type(tseries) :: z
z = x
z%values = x%values*y
end function mul_tr

function mul_rt(x, y) result(z)
real(kind=dp), intent(in) :: x
type(tseries), intent(in) :: y
type(tseries) :: z
z = y
z%values = x*y%values
end function mul_rt

function div_tt(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, ya
call aligned(x, y, method, z, ya)
z%values = z%values/ya%values
end function div_tt

function div_tr(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: y
type(tseries) :: z
z = x
z%values = x%values/y
end function div_tr

function div_rt(x, y) result(z)
real(kind=dp), intent(in) :: x
type(tseries), intent(in) :: y
type(tseries) :: z
z = y
z%values = x/y%values
end function div_rt

!> Python's (numpy's) floor division of floats, a // b
elemental real(kind=dp) function py_floordiv(a, b) result(q)
real(kind=dp), intent(in) :: a, b
real(kind=dp) :: md, dv
if (b == 0.0_dp .or. is_nan(a) .or. is_nan(b) .or. .not. is_finite(a)) then
   q = a/b
   if (b == 0.0_dp .and. a == 0.0_dp) q = nan()
   return
end if
md = mod(a, b)
dv = (a - md)/b
if (md /= 0.0_dp) then
   if ((b < 0.0_dp) .neqv. (md < 0.0_dp)) then
      md = md + b
      dv = dv - 1.0_dp
   end if
end if
if (dv /= 0.0_dp) then
   q = real(floor(dv, kind=8), dp)
   if (dv - q > 0.5_dp) q = q + 1.0_dp
else
   q = sign(0.0_dp, a/b)
end if
end function py_floordiv

function fdiv_tt(x, y, method) result(z)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: method
type(tseries) :: z, ya
call aligned(x, y, method, z, ya)
z%values = py_floordiv(z%values, ya%values)
end function fdiv_tt

function fdiv_tr(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: y
type(tseries) :: z
z = x
z%values = py_floordiv(x%values, y)
end function fdiv_tr

function fdiv_rt(x, y) result(z)
real(kind=dp), intent(in) :: x
type(tseries), intent(in) :: y
type(tseries) :: z
z = y
z%values = py_floordiv(x, y%values)
end function fdiv_rt

function ts_exp(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = exp(x%values)
end function ts_exp

!> natural logarithm (NaN for negative values, -Inf for zero)
function ts_log(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
where (x%values > 0.0_dp)
   y%values = log(x%values)
elsewhere (x%values == 0.0_dp)
   y%values = neg_inf()
elsewhere
   y%values = nan()
end where
end function ts_log

function power(x, y) result(z)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: y
type(tseries) :: z
real(kind=dp) :: p
p = 1.0_dp
if (present(y)) p = y
z = x
z%values = x%values**p
end function power

function ts_sqrt(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
where (x%values >= 0.0_dp)
   y%values = sqrt(x%values)
elsewhere
   y%values = nan()
end where
end function ts_sqrt

function abs_(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = abs(x%values)
end function abs_

!> max(x, value): values below value are raised to it (NaN stays NaN)
function floor_(x, value) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: value
type(tseries) :: y
real(kind=dp) :: v
v = 0.0_dp
if (present(value)) v = value
y = x
where (.not. is_nan(x%values)) y%values = max(x%values, v)
end function floor_

!> min(x, value): values above value are lowered to it (NaN stays NaN)
function ceil_(x, value) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: value
type(tseries) :: y
real(kind=dp) :: v
v = 0.0_dp
if (present(value)) v = value
y = x
where (.not. is_nan(x%values)) y%values = min(x%values, v)
end function ceil_

!> remove the observations whose values satisfy the condition (operator, value);
!> without arguments, remove the NaN values
function filter_(x, operator, value) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: operator
real(kind=dp), intent(in), optional :: value
type(tseries) :: y
logical, allocatable :: remove(:)
if (.not. present(operator) .and. .not. present(value)) then
   y = drop_nan(x)
   return
end if
if (.not. present(value)) call fqts_error('No value is specified for the operator')
if (.not. present(operator)) call fqts_error('No operator is specified')
select case (operator)
case (op_equals); remove = x%values == value
case (op_greater); remove = x%values > value
case (op_less); remove = x%values < value
case (op_l_equals); remove = x%values <= value
case (op_g_equals); remove = x%values >= value
case (op_not_equals); remove = x%values /= value .or. is_nan(x%values)
case default; call fqts_error('Unexpected operator')
end select
y = subset(x, .not. remove)
end function filter_

!> remove the observations whose dates satisfy the condition (operator, dates):
!> op_equals removes the dates listed, op_not_equals keeps only them; the order
!> operators take a single date; without arguments, remove the NaN values
function filter_dates(x, operator, dates) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: operator
integer, intent(in), optional :: dates(:)
type(tseries) :: y
logical, allocatable :: keep(:)
integer :: i
if (.not. present(operator) .and. .not. present(dates)) then
   y = drop_nan(x)
   return
end if
if (.not. present(dates)) call fqts_error('No date is specified for the operator')
if (.not. present(operator)) call fqts_error('No operator is specified')
if (size(dates) /= 1 .and. operator /= op_equals .and. operator /= op_not_equals) &
   call fqts_error('Operator does not work for list of dates')
allocate (keep(n_obs(x)))
do i = 1, n_obs(x)
   select case (operator)
   case (op_equals); keep(i) = .not. any(dates == x%dates(i))
   case (op_not_equals); keep(i) = any(dates == x%dates(i))
   case (op_greater); keep(i) = x%dates(i) <= dates(1)
   case (op_less); keep(i) = x%dates(i) >= dates(1)
   case (op_l_equals); keep(i) = x%dates(i) > dates(1)
   case (op_g_equals); keep(i) = x%dates(i) < dates(1)
   case default; call fqts_error('Unexpected operator')
   end select
end do
y = subset(x, keep)
end function filter_dates

!> sum of 0/1 series on the union of their dates (missing values count as 0)
function sum_boolean(series) result(s)
type(tseries), intent(in) :: series(:)
type(tseries) :: s, r
integer, allocatable :: d(:)
integer :: k
if (size(series) < 2 .or. size(series) > 100) call fqts_error('expected between 2 and 100 arguments')
allocate (d(0))
do k = 1, size(series)
   if (any(series(k)%values /= 0.0_dp .and. series(k)%values /= 1.0_dp)) &
      call fqts_error('cannot perform operation on series with value(s) other than 1 and 0')
   d = union_dates(d, series(k)%dates)
end do
s%dates = d
allocate (s%values(size(d)))
s%values = 0.0_dp
do k = 1, size(series)
   r = reindex(series(k), d, 0.0_dp)
   s%values = s%values + r%values
end do
end function sum_boolean

!> logical and of 0/1 series
function and_(series) result(y)
type(tseries), intent(in) :: series(:)
type(tseries) :: y
y = sum_boolean(series)
y%values = merge(1.0_dp, 0.0_dp, y%values == size(series))
end function and_

!> logical or of 0/1 series
function or_(series) result(y)
type(tseries), intent(in) :: series(:)
type(tseries) :: y
y = sum_boolean(series)
y%values = merge(1.0_dp, 0.0_dp, y%values > 0.0_dp)
end function or_

!> logical not of a 0/1 series
function not_(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
if (any(x%values /= 0.0_dp .and. x%values /= 1.0_dp)) &
   call fqts_error('cannot negate series with value(s) other than 1 and 0')
y = x
y%values = 1.0_dp - x%values
end function not_

subroutine check_flags(flags)
type(tseries), intent(in) :: flags
if (any(flags%values /= 0.0_dp .and. flags%values /= 1.0_dp)) &
   call fqts_error('cannot perform "if" on series with value(s) other than 1 and 0')
end subroutine check_flags

!> x where flags is 1, y where it is 0 (on the dates of flags present in x or y)
function if_tt(flags, x, y) result(z)
type(tseries), intent(in) :: flags, x, y
type(tseries) :: z, fx, xx, fy, yy
logical, allocatable :: kx(:), ky(:)
call check_flags(flags)
call align(flags, x, interp_nan, fx, xx)
call align(flags, y, interp_nan, fy, yy)
kx = fx%values == 1.0_dp
ky = fy%values == 0.0_dp
z = merge_sorted(subset(xx, kx), subset(yy, ky))
end function if_tt

function if_rr(flags, x, y) result(z)
type(tseries), intent(in) :: flags
real(kind=dp), intent(in) :: x, y
type(tseries) :: z
call check_flags(flags)
z = flags
z%values = merge(x, y, flags%values == 1.0_dp)
end function if_rr

function if_tr(flags, x, y) result(z)
type(tseries), intent(in) :: flags, x
real(kind=dp), intent(in) :: y
type(tseries) :: z, yy
yy = flags
yy%values = y
z = if_tt(flags, x, yy)
end function if_tr

function if_rt(flags, x, y) result(z)
type(tseries), intent(in) :: flags, y
real(kind=dp), intent(in) :: x
type(tseries) :: z, xx
xx = flags
xx%values = x
z = if_tt(flags, xx, y)
end function if_rt

!> the observations of two series in date order
function merge_sorted(a, b) result(z)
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
end function merge_sorted

!> weighted average of series on their common dates
function weighted_sum(series, weights) result(y)
type(tseries), intent(in) :: series(:)
real(kind=dp), intent(in) :: weights(:)
type(tseries) :: y, r
integer, allocatable :: d(:)
integer :: k, i
if (size(weights) /= size(series)) call fqts_error('must have one weight for each time series')
d = series(1)%dates
do k = 2, size(series)
   d = pack(d, [(any(series(k)%dates == d(i)), i=1, size(d))])
end do
y%dates = d
allocate (y%values(size(d)))
y%values = 0.0_dp
do k = 1, size(series)
   r = reindex(series(k), d, nan())
   y%values = y%values + weights(k)*r%values
end do
y%values = y%values/sum(weights)
end function weighted_sum

!> cumulative compounded return, prod(1 + x) - 1 (NaN values are skipped)
function geometrically_aggregate(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
real(kind=dp) :: p
integer :: i
y = x
p = 1.0_dp
do i = 1, n_obs(x)
   if (is_nan(x%values(i))) then
      y%values(i) = nan()
   else
      p = p*(1.0_dp + x%values(i))
      y%values(i) = p - 1.0_dp
   end if
end do
end function geometrically_aggregate

end module fquant_ts_algebra
