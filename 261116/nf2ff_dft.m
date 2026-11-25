## ========================================================================
##  nf2ff_dft.m
##  평면 근접장 -> 평면파 스펙트럼, 임의의 (kx, ky) 점에서 직접 DFT 로 계산
##
##  U = nf2ff_dft (E_nf, x, y, z0, frequency, KX, KY)
##
##  입력:
##    E_nf      - 근접장 복소 전기장 행렬 (Ny x Nx, 행 = Y, 열 = X)
##    x, y      - X, Y 좌표 벡터 [m]  (등간격, 스캔 중심 샘플이 위상 기준점)
##    z0        - 프로브-AUT 거리 [m]
##    frequency - 주파수 [Hz]
##    KX, KY    - 스펙트럼을 구할 점의 공간 주파수 [rad/m] (같은 크기의 행렬, NaN 이면 건너뜀)
##
##  출력:
##    U - KX 와 같은 크기. AUT 개구면 쪽으로 거리 보정한 평면파 스펙트럼 W*exp(+j*kz*z0)
##        (가시영역 kx^2+ky^2 < k^2 밖은 NaN).  아직 프로브 보정은 되어 있지 않다.
##
##  nf2ff_transform.m (제로패딩 FFT) 과 같은 규약이며, 같은 (kx, ky) 점에서는 같은 값이다:
##    - 위상 규약: 커널 e^{+j(kx x + ky y)},  합 * dx * dy 로 연속 변환을 근사
##    - 위상 기준점: 스캔 중심 샘플 (인덱스 floor (N/2) + 1)
##    FFT 격자에 묶이지 않으므로 제로패딩이 필요 없고, 점마다 독립이라 어떤 격자에도 쓸 수 있다.
## ========================================================================
function U = nf2ff_dft (E_nf, x, y, z0, frequency, KX, KY)

  ## 상수
  c = 299792458;                  # 광속 [m/s]
  wavelength = c / frequency;
  k = 2 * pi / wavelength;

  ## 데이터 크기와 샘플링 간격
  [Ny, Nx] = size (E_nf);
  dx = x(2) - x(1);
  dy = y(2) - y(1);

  ## 스캔 중심 샘플을 원점으로 한 좌표 (행벡터)
  xr = ((1:Nx) - (floor (Nx / 2) + 1)) * dx;
  yr = ((1:Ny) - (floor (Ny / 2) + 1)) * dy;

  ## 가시영역 (kz 가 실수인 점)
  kz_squared = k^2 - KX.^2 - KY.^2;
  visible    = kz_squared > 0;

  ## ----------------------------------------------------------------------
  ## 열 단위로 계산 (메모리를 줄이기 위해).  한 열의 가시점 Nv 개에 대해
  ##   U(p) = sum_iy sum_ix E(iy,ix) e^{+j kx(p) xr(ix)} e^{+j ky(p) yr(iy)} * dx * dy
  ## 를 행렬곱으로 한꺼번에 구한다.
  ## ----------------------------------------------------------------------
  U = NaN (size (KX));
  for j = 1:columns (KX)
    vis = visible(:, j);
    if (! any (vis))
      continue;
    endif
    ex = exp (1j * KX(vis, j) * xr);             # Nv x Nx
    ey = exp (1j * KY(vis, j) * yr);             # Nv x Ny
    kz = sqrt (kz_squared(vis, j));              # Nv x 1
    U(vis, j) = (sum ((ex * E_nf.') .* ey, 2) * dx * dy) .* exp (1j * kz * z0);
  endfor

endfunction
