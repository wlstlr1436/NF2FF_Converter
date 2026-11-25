## ========================================================================
##  nf2ff_transform.m
##  평면 근접장 -> 평면파 스펙트럼 변환 (제로패딩 + 2D FFT + 거리 보정)
##
##  [E_ff, kx, ky, theta, phi] = nf2ff_transform (E_nf, x, y, z0, frequency, zero_padding_factor)
##
##  입력:
##    E_nf                - 근접장 복소 전기장 행렬 (Ny x Nx, 행 = Y, 열 = X)
##    x, y                - X, Y 좌표 벡터 [m]  (등간격, 스캔 중심이 위상 기준점)
##    z0                  - 프로브-AUT 거리 [m]
##    frequency           - 주파수 [Hz]
##    zero_padding_factor - 제로패딩 배율 (정수)
##
##  출력:
##    E_ff  - AUT 개구면 쪽으로 거리 보정한 평면파 스펙트럼 W*exp(+j*kz*z0)
##            (가시영역 밖은 NaN).  아직 프로브 보정은 되어 있지 않다.
##    kx    - X 방향 공간 주파수 행벡터 [rad/m]  (0 이 가운데, 오름차순)
##    ky    - Y 방향 공간 주파수 행벡터 [rad/m]
##    theta - 천정각 행렬 [deg], 0 이상 (가시영역 밖은 NaN)
##    phi   - 방위각 행렬 [deg], atan2 (ky, kx)
##
##  규약 (기존 코드 대비 수정한 부분):
##    - 위상 규약: 측정 위상이 거리에 따라 감소하는 VNA 관례 (시간 규약 e^{+jwt},
##      평면파 e^{-j k.r}).  이때 스펙트럼 커널은 e^{+j(kx x + ky y)} 이다.
##      (fft2 의 커널은 e^{-j} 이므로 ifft2 를 쓰고 N 을 곱해 합으로 되돌린다)
##    - 중심 샘플(스캔 중심)을 FFT 원점에 맞춰 배치한다 (짝수/홀수 모두 동일).
##    - 공간 주파수 축은 N 이 짝수/홀수 어느 쪽이든 정수 인덱스가 되도록 만든다.
##    - 비가시 영역(kx^2+ky^2 >= k^2)은 NaN 으로 두어 컷/맵에서 제외한다.
## ========================================================================
function [E_ff, kx, ky, theta, phi] = nf2ff_transform (E_nf, x, y, z0, frequency, zero_padding_factor)

  ## 상수
  c = 299792458;                  # 광속 [m/s]
  wavelength = c / frequency;
  k = 2 * pi / wavelength;

  ## 데이터 크기
  [Ny, Nx] = size (E_nf);

  ## 제로패딩 후 크기
  Nx_pad = Nx * zero_padding_factor;
  Ny_pad = Ny * zero_padding_factor;

  ## 샘플링 간격
  dx = x(2) - x(1);
  dy = y(2) - y(1);

  ## ----------------------------------------------------------------------
  ## 제로패딩: 데이터의 중심 샘플이 패딩 배열의 "원점 인덱스"에 오도록 배치
  ##   원점 인덱스 = floor (N/2) + 1  (fftshift 후 0 주파수가 오는 위치와 같음)
  ## ----------------------------------------------------------------------
  ix0 = floor (Nx / 2) + 1;       # 데이터의 중심 샘플 인덱스
  iy0 = floor (Ny / 2) + 1;
  cx  = floor (Nx_pad / 2) + 1;   # 패딩 배열의 원점 인덱스
  cy  = floor (Ny_pad / 2) + 1;

  start_x = cx - ix0 + 1;
  start_y = cy - iy0 + 1;

  E_padded = zeros (Ny_pad, Nx_pad);
  E_padded(start_y:start_y+Ny-1, start_x:start_x+Nx-1) = E_nf;

  ## ----------------------------------------------------------------------
  ## 2D 푸리에 변환 (커널 e^{+j(kx x + ky y)})
  ##   ifftshift : 원점 인덱스를 1번 위치로 옮김
  ##   ifft2 * N : 합 sum(E * e^{+j...}) 로 환산,  * dx*dy : 연속 변환 근사
  ##   fftshift  : 0 주파수를 가운데로 이동
  ## ----------------------------------------------------------------------
  E_spectrum = fftshift (ifft2 (ifftshift (E_padded))) * (Nx_pad * Ny_pad) * dx * dy;

  ## ----------------------------------------------------------------------
  ## 공간 주파수 축 (짝수/홀수 N 모두 정수 인덱스)
  ## ----------------------------------------------------------------------
  kx = 2 * pi * (-floor (Nx_pad / 2) : ceil (Nx_pad / 2) - 1) / (Nx_pad * dx);
  ky = 2 * pi * (-floor (Ny_pad / 2) : ceil (Ny_pad / 2) - 1) / (Ny_pad * dy);

  [Kx, Ky] = meshgrid (kx, ky);

  ## ----------------------------------------------------------------------
  ## kz 계산 및 거리 보정 (프로브 위치 -> AUT 위치)
  ## ----------------------------------------------------------------------
  kz_squared   = k^2 - Kx.^2 - Ky.^2;
  visible_mask = kz_squared > 0;              # 가시영역 마스크

  kz = zeros (size (kz_squared));
  kz(visible_mask) = sqrt (kz_squared(visible_mask));

  E_ff = E_spectrum .* exp (1j * kz * z0);
  E_ff(! visible_mask) = NaN;                 # 비가시 영역은 사용하지 않음

  ## ----------------------------------------------------------------------
  ## 각도 계산:  sin(theta) = sqrt (kx^2 + ky^2) / k
  ## ----------------------------------------------------------------------
  theta = NaN (size (Kx));
  theta(visible_mask) = rad2deg (asin (sqrt (Kx(visible_mask).^2 + Ky(visible_mask).^2) / k));
  phi = rad2deg (atan2 (Ky, Kx));

endfunction
