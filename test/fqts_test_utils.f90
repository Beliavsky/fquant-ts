!> Helpers for the tests: the reference results of gs-quant written by
!> tools/make_reference.py, comparisons, and the test data.
module fqts_test_utils
use fquant_ts
implicit none
private
public :: load_reference, ref, check, check_series, check_true, finish_tests, load_data, s, g, &
   xom, spy, r, sn, m, short, spy_r, g_r

type :: ref_entry
   character(len=:), allocatable :: name
   real(kind=dp), allocatable :: values(:)
end type ref_entry

type(ref_entry), allocatable, save :: entries(:)
integer, save :: nfail = 0, npass = 0
type(tseries), save :: s, g, xom, spy, r, sn, m, short, spy_r, g_r

contains

subroutine load_reference(filename)
character(len=*), intent(in), optional :: filename
character(len=:), allocatable :: fname
character(len=:), allocatable :: line
character(len=200) :: name
integer :: unit, ios, n, nlines, k
fname = 'test/reference.txt'
if (present(filename)) fname = filename
open (newunit=unit, file=fname, status='old', action='read')
nlines = 0
do
   call read_line(unit, line, ios)
   if (ios /= 0) exit
   nlines = nlines + 1
end do
rewind (unit)
allocate (entries(nlines))
do k = 1, nlines
   call read_line(unit, line, ios)
   read (line, *) name, n
   entries(k)%name = trim(name)
   allocate (entries(k)%values(n))
   if (n > 0) read (line, *) name, n, entries(k)%values
end do
close (unit)
end subroutine load_reference

subroutine read_line(unit, line, ios)
integer, intent(in) :: unit
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: ios
character(len=4096) :: buf
integer :: nread
line = ''
do
   read (unit, '(a)', advance='no', iostat=ios, size=nread) buf
   line = line//buf(1:nread)
   if (ios /= 0) exit
end do
if (is_iostat_eor(ios)) ios = 0
end subroutine read_line

function ref(name) result(v)
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:)
integer :: k
do k = 1, size(entries)
   if (entries(k)%name == name) then
      v = entries(k)%values
      return
   end if
end do
write (*, '(a)') 'reference value not found: '//name
error stop 2
end function ref

logical function close_enough(a, b, atol, rtol)
real(kind=dp), intent(in) :: a, b, atol, rtol
if (is_nan(a) .or. is_nan(b)) then
   close_enough = is_nan(a) .and. is_nan(b)
else if (.not. is_finite(a) .or. .not. is_finite(b)) then
   close_enough = a == b
else
   close_enough = abs(a - b) <= atol + rtol*abs(b)
end if
end function close_enough

!> compare values with reference name
subroutine check(name, actual, atol, rtol, expected)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: actual(:)
real(kind=dp), intent(in), optional :: atol, rtol, expected(:)
real(kind=dp), allocatable :: e(:)
real(kind=dp) :: at, rt, err
logical :: ok
integer :: i
at = 1.0e-10_dp
if (present(atol)) at = atol
rt = 1.0e-10_dp
if (present(rtol)) rt = rtol
if (present(expected)) then
   e = expected
else
   e = ref(name)
end if
if (size(e) /= size(actual)) then
   write (*, '(a,i0,a,i0)') 'FAIL '//name//': size ', size(actual), ', expected ', size(e)
   nfail = nfail + 1
   return
end if
ok = .true.
err = 0.0_dp
do i = 1, size(e)
   if (.not. close_enough(actual(i), e(i), at, rt)) then
      if (ok) write (*, '(a,i0,a,g0.12,a,g0.12)') 'FAIL '//name//': element ', i, ': ', actual(i), &
         ', expected ', e(i)
      ok = .false.
   else if (.not. is_nan(e(i)) .and. is_finite(e(i))) then
      err = max(err, abs(actual(i) - e(i)))
   end if
end do
if (ok) then
   npass = npass + 1
   write (*, '(a,es9.2)') 'pass '//name//'  max abs diff ', err
else
   nfail = nfail + 1
end if
end subroutine check

!> compare a series with the reference dates (name.d) and values (name.v)
subroutine check_series(name, y, atol, rtol)
character(len=*), intent(in) :: name
type(tseries), intent(in) :: y
real(kind=dp), intent(in), optional :: atol, rtol
real(kind=dp), allocatable :: d(:)
d = ref(name//'.d')
if (size(d) /= n_obs(y)) then
   write (*, '(a,i0,a,i0)') 'FAIL '//name//': ', n_obs(y), ' observations, expected ', size(d)
   nfail = nfail + 1
   return
end if
if (any(nint(d) /= y%dates)) then
   write (*, '(a)') 'FAIL '//name//': dates differ'
   nfail = nfail + 1
   return
end if
call check(name, y%values, atol, rtol, ref(name//'.v'))
end subroutine check_series

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
if (cond) then
   npass = npass + 1
   write (*, '(a)') 'pass '//name
else
   nfail = nfail + 1
   write (*, '(a)') 'FAIL '//name
end if
end subroutine check_true

subroutine finish_tests()
write (*, '(/,i0,a,i0,a)') npass, ' passed, ', nfail, ' failed'
if (nfail > 0) error stop 1
end subroutine finish_tests

!> the series of the tests (as in tools/make_reference.py)
subroutine load_data()
type(tseries) :: t
s = read_series_csv('data/prices.csv', 'AAPL')
g = read_series_csv('data/prices.csv', 'GOOG')
xom = read_series_csv('data/prices.csv', 'XOM')
spy = read_series_csv('data/prices.csv', 'SPY')
sn = read_series_csv('data/aapl_nan.csv')
m = read_series_csv('data/aapl_monthly.csv')
short = read_series_csv('data/short.csv')
t = returns(s)
r = tseries(t%dates(2:), t%values(2:))
spy_r = returns(spy)
g_r = returns(g)
end subroutine load_data

end module fqts_test_utils
