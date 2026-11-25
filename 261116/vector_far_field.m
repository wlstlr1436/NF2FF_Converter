## ========================================================================
##  vector_far_field.m
##  두 편파(E//X, E//Y) 프로브 스펙트럼 -> 프로브 보정 -> 벡터 원거리장 -> Ludwig-3 공/교차편파
##
##  [E_theta, E_phi, E_co, E_cross] = vector_far_field (E_ff, E_ff_y, kx, ky, frequency, probe_width, probe_height)
##
##  입력:
##    E_ff         - E//X 프로브(Roll = H-pol) 의 스펙트럼 (nf2ff_transform 출력, 비가시 = NaN)
##    E_ff_y       - E//Y 프로브 의 스펙트럼 (같은 격자)
##    kx, ky       - 공간 주파수 행벡터 [rad/m]  (nf2ff_transform 출력).
##                   또는 E_ff 와 같은 크기의 행렬 (임의의 점 집합, nf2ff_dft 의 KX, KY)
##    frequency    - 주파수 [Hz]
##    probe_width  - 프로브 개구 폭 [m]   (헤더 값)
##    probe_height - 프로브 개구 높이 [m] (헤더 값)
##
##  출력 (모두 E_ff 와 같은 크기, 비가시 영역 = NaN, 공통 상수 j*k*e^{-jkr}/(2*pi*r) 생략):
##    E_theta, E_phi  - 원거리장의 theta, phi 성분
##    E_co, E_cross   - Ludwig-3 공편파/교차편파 (주편파 = X)
##
##  이론 요약:
##    프로브 = TE10 개구 전계 모델 (무한 플랜지 가정). E 방향이 좁은 변(b) 쪽이고
##    넓은 변(a) 쪽으로 cos 분포를 가진다.  E//X 프로브의 개구 스펙트럼:
##        G1(kx,ky) = b*sinc(kx*b/2) * (2a/pi)*cos(ky*a/2) / (1 - (ky*a/pi)^2)
##    E//Y 프로브는 kx 와 ky 를 바꾼 G2(kx,ky) = G1(ky,kx).
##    평면파 하나에 대한 프로브 출력 (상반정리) 은 AUT 개구면 스펙트럼 Tx, Ty 에 대해
##        U1 = (G1/kz) * [(k^2-ky^2)*Tx + kx*ky*Ty]
##        U2 = (G2/kz) * [kx*ky*Tx + (k^2-kx^2)*Ty]
##    이다 (U = 거리 보정된 측정 스펙트럼).  이 2x2 를 풀어 원거리장으로 옮기면
##    P1 = U1/G1, P2 = U2/G2 에 대해 다음과 같이 간단해진다:
##        E_theta = cos(theta) * (P1*cos(phi) + P2*sin(phi)) / k
##        E_phi   = (-P1*sin(phi) + P2*cos(phi)) / k
##    (= Tx*cos(phi)+Ty*sin(phi),  cos(theta)*(-Tx*sin(phi)+Ty*cos(phi)) 와 동일)
##    Ludwig-3:  E_co = E_theta*cos(phi) - E_phi*sin(phi)
##               E_cross = E_theta*sin(phi) + E_phi*cos(phi)
## ========================================================================
function [E_theta, E_phi, E_co, E_cross] = vector_far_field (E_ff, E_ff_y, kx, ky, frequency, probe_width, probe_height)

  ## 상수
  c = 299792458;                  # 광속 [m/s]
  k = 2 * pi * frequency / c;

  ## kx, ky 가 E_ff 와 같은 크기의 행렬이면 (임의의 점 집합) 그대로 쓰고,
  ## 행벡터이면 (kx, ky) 직사각 격자로 만든다
  if (isequal (size (kx), size (E_ff)) && isequal (size (ky), size (E_ff)))
    Kx = kx;
    Ky = ky;
  else
    [Kx, Ky] = meshgrid (kx, ky);
  endif

  ## ----------------------------------------------------------------------
  ## 프로브 개구 스펙트럼
  ##   a = 넓은 변, b = 좁은 변 (TE10 에서 E 는 좁은 변과 평행)
  ##   E//X 프로브: 좁은 변이 X 방향,  E//Y 프로브: 좁은 변이 Y 방향
  ## ----------------------------------------------------------------------
  a = max (probe_width, probe_height);
  b = min (probe_width, probe_height);

  G1 = probe_aperture_spectrum (Kx, Ky, a, b);      # E//X 프로브
  G2 = probe_aperture_spectrum (Ky, Kx, a, b);      # E//Y 프로브 (kx, ky 교환)

  ## 프로브 응답으로 나눈 스펙트럼
  P1 = E_ff   ./ G1;
  P2 = E_ff_y ./ G2;

  ## ----------------------------------------------------------------------
  ## 각도 (rad).  비가시 영역은 E_ff 가 NaN 이므로 결과도 NaN 이 된다.
  ## ----------------------------------------------------------------------
  cos_theta = sqrt (max (1 - (Kx.^2 + Ky.^2) / k^2, 0));
  phi_rad   = atan2 (Ky, Kx);

  ## ----------------------------------------------------------------------
  ## 벡터 원거리장
  ## ----------------------------------------------------------------------
  E_theta = cos_theta .* (P1 .* cos (phi_rad) + P2 .* sin (phi_rad)) / k;
  E_phi   = (-P1 .* sin (phi_rad) + P2 .* cos (phi_rad)) / k;

  ## Ludwig-3 공편파/교차편파 (주편파 = X)
  E_co    = E_theta .* cos (phi_rad) - E_phi .* sin (phi_rad);
  E_cross = E_theta .* sin (phi_rad) + E_phi .* cos (phi_rad);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: TE10 개구 전계 모델의 개구 스펙트럼
##   ke : E 방향(좁은 변 b) 쪽 공간 주파수,  kt : 넓은 변 a 쪽 공간 주파수
##   G = b*sinc(ke*b/2) * (2a/pi)*cos(kt*a/2)/(1-(kt*a/pi)^2)   (sinc(u) = sin(u)/u)
## ------------------------------------------------------------------------
function G = probe_aperture_spectrum (ke, kt, a, b)

  ## 좁은 변 방향: 균일 분포 -> sin(u)/u  (u = 0 에서는 1)
  u1 = ke * b / 2;
  f1 = merge (u1 == 0, 1, sin (u1) ./ u1);

  ## 넓은 변 방향: cos 분포 -> cos(u)/(1-(2u/pi)^2)
  ## 분모가 0 이 되는 점(u = pi/2)은 제거 가능한 특이점이며 극한값은 pi/4
  u2  = kt * a / 2;
  den = 1 - (2 * u2 / pi).^2;
  f2  = merge (abs (den) < 1e-8, pi / 4, cos (u2) ./ den);

  G = b * f1 .* (2 * a / pi) .* f2;

endfunction
