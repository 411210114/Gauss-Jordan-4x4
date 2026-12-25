program inverse_4x4
  use iso_fortran_env, only: real64
  implicit none
  integer, parameter :: n = 4
  real(real64) :: a(n,n), ainv(n,n), product(n,n), identity(n,n)
  real(real64) :: error
  integer :: i, info

  ! 原始 4x4 矩陣
  a(1,:) = [4.0_real64, 1.0_real64, 2.0_real64, 0.0_real64]
  a(2,:) = [1.0_real64, 3.0_real64, 0.0_real64, 1.0_real64]
  a(3,:) = [2.0_real64, 0.0_real64, 5.0_real64, 1.0_real64]
  a(4,:) = [0.0_real64, 1.0_real64, 1.0_real64, 2.0_real64]

  call gaussj(a, n, ainv, info)
  if (info /= 0) then
    print *, 'Error: matrix is singular.'
    stop 1
  end if

  print *, 'Inverse matrix A^(-1):'
  do i = 1, n
    print '(4(F12.6,1X))', ainv(i,:)
  end do

  ! 驗算：A * A^(-1) 應等於單位矩陣 I
  product = matmul(a, ainv)
  identity = 0.0_real64
  do i = 1, n
    identity(i,i) = 1.0_real64
  end do

  print *, 'A * A^(-1):'
  do i = 1, n
    print '(4(F12.6,1X))', product(i,:)
  end do

  error = maxval(abs(product - identity))
  print '(A,ES12.4)', 'Maximum verification error = ', error
  if (error < 1.0e-10_real64) then
    print *, 'Verification PASSED.'
  else
    print *, 'Verification FAILED.'
  end if

contains

  subroutine gaussj(matrix, n, inverse, info)
    ! 使用 Gauss-Jordan 消去法與部分選主元法求反矩陣
    integer, intent(in) :: n
    real(real64), intent(in) :: matrix(n,n)
    real(real64), intent(out) :: inverse(n,n)
    integer, intent(out) :: info
    real(real64) :: aug(n,2*n), pivot, factor, temp, largest
    integer :: i, j, k, pivot_row

    info = 0
    aug(:,1:n) = matrix
    aug(:,n+1:2*n) = 0.0_real64
    do i = 1, n
      aug(i,n+i) = 1.0_real64
    end do

    do k = 1, n
      ! 尋找目前欄位中絕對值最大的主元素
      pivot_row = k
      largest = abs(aug(k,k))
      do i = k+1, n
        if (abs(aug(i,k)) > largest) then
          largest = abs(aug(i,k))
          pivot_row = i
        end if
      end do

      if (largest < 1.0e-12_real64) then
        info = 1
        return
      end if

      ! 交換主元素列與目前列
      if (pivot_row /= k) then
        do j = 1, 2*n
          temp = aug(k,j)
          aug(k,j) = aug(pivot_row,j)
          aug(pivot_row,j) = temp
        end do
      end if

      ! 主元素化為 1
      pivot = aug(k,k)
      aug(k,:) = aug(k,:) / pivot

      ! 其他列在第 k 欄化為 0
      do i = 1, n
        if (i /= k) then
          factor = aug(i,k)
          aug(i,:) = aug(i,:) - factor * aug(k,:)
        end if
      end do
    end do

    inverse = aug(:,n+1:2*n)
  end subroutine gaussj

end program inverse_4x4
