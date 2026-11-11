## ========================================================================
##  test_nf2ff.m
##  NF2FF 코드 검증 스크립트 (합성 데이터 + 실측 파일), 결과는 PASS/FAIL 로 출력
##
##  실행: main_nf2ff.m 과 같은 폴더에서  >> test_nf2ff
##  T1 은 Temp_01_01_P2.nfp, Temp_01_01_P1.nfp 가 같은 폴더에 있을 때만 실행한다.
##
##  T1 파서                    T2 방향/부호/빔폭 (공간영역 적분으로 만든 근접장)
##  T3 짝수/홀수 크기            T4 프로브 개구 스펙트럼과 결합식 (두 가지 경로)
##  T5 Ludwig-3 주평면 값        T6 컷 추출 (부호 있는 theta, 가시영역만, 대칭)
## ========================================================================
1;      # 스크립트 파일 안에서 함수를 정의하기 위한 표시

## ------------------------------------------------------------------------
##  보조 함수들
## ------------------------------------------------------------------------
function report (name, ok, detail)
  global n_fail
  if (ok)
    printf ("  PASS  %-30s %s\n", name, detail);
  else
    printf ("  FAIL  %-30s %s\n", name, detail);
    n_fail += 1;
  endif
endfunction

function s = sinc_u (u)
  ## sin(u)/u (정규화하지 않은 sinc), u = 0 에서 1
  s = merge (u == 0, 1, sin (u) ./ u);
endfunction

function E_nf = synth_nf_rs (x, y, z0, k, D, ds, tilt_deg)
  ## 한 변 D 인 정사각 개구(균일 진폭, X 방향으로 tilt_deg 만큼 기울어진 위상)의 근접장을
  ## Rayleigh-Sommerfeld 적분으로 직접 계산한다 (FFT 와 무관한 독립 방법, e^{+jwt} 규약).
  xs = (-D/2 + ds/2) : ds : (D/2 - ds/2);
  [XS, YS] = meshgrid (xs, xs);
  XS  = XS(:).';
  YS  = YS(:).';
  u_s = exp (-1j * k * sind (tilt_deg) * XS);       # 개구면 전계
  E_nf = zeros (numel (y), numel (x));
  for iy = 1:numel (y)
    R    = sqrt ((x(:) - XS).^2 + (y(iy) - YS).^2 + z0^2);     # Nx x Ns
    kern = (z0 ./ R) .* (1j * k + 1 ./ R) .* exp (-1j * k * R) ./ R;
    E_nf(iy, :) = ((kern * u_s.') * ds^2 / (2 * pi)).';
  endfor
endfunction

function [Fe, Ft] = probe_factors_numeric (kvec, a, b)
  ## 프로브 개구 스펙트럼의 두 인수를 수치 적분(중점법)으로 계산 (해석식 검증용)
  ##   Fe : 좁은 변(b) 방향 균일 분포의 적분,  Ft : 넓은 변(a) 방향 cos 분포의 적분
  n = 4000;
  e = ((1:n) - 0.5) / n * b - b / 2;
  t = ((1:n) - 0.5) / n * a - a / 2;
  Fe = exp (1j * kvec(:) * e) * ones (n, 1) * (b / n);
  Ft = exp (1j * kvec(:) * t) * cos (pi * t(:) / a) * (a / n);
endfunction

## ------------------------------------------------------------------------
##  공통 설정
## ------------------------------------------------------------------------
global n_fail
n_fail = 0;

c = 299792458;
frequency = 22e9;
k = 2 * pi * frequency / c;
wavelength = c / frequency;

printf ("\n=== test_nf2ff (Octave %s) ===\n", OCTAVE_VERSION);

## ------------------------------------------------------------------------
##  T1. 파서 (실측 파일)
## ------------------------------------------------------------------------
printf ("\nT1 parser\n");
if (exist ("Temp_01_01_P2.nfp", "file") && exist ("Temp_01_01_P1.nfp", "file"))
  [h2, x2, y2, A2, P2] = parse_nfd_file ("Temp_01_01_P2.nfp");
  [h1, x1, y1, A1, P1] = parse_nfd_file ("Temp_01_01_P1.nfp");

  ok = (size (A2, 1) == 63) && (size (A2, 2) == 63) && (size (A2, 3) == 2) ...
       && isequal (h2.roll_deg, [90, 0]) && (h2.frequency_ghz == 22) ...
       && (h2.probe_distance_cm == 6) && (h2.hpol_roll_deg == 0);
  report ("P2 size/header", ok, sprintf ("%dx%dx%d, roll %s", size (A2, 1), size (A2, 2), size (A2, 3), mat2str (h2.roll_deg)));

  ok = (abs (x2(1) + 14.88) < 1e-9) && (abs (x2(end) - 14.88) < 1e-9) ...
       && (abs (y2(1) + 14.88) < 1e-9) && (abs (y2(end) - 14.88) < 1e-9) ...
       && (abs (x2(2) - x2(1) - 0.48) < 1e-9);
  report ("P2 coordinates", ok, sprintf ("X %.2f..%.2f, step %.2f cm", x2(1), x2(end), x2(2) - x2(1)));

  amp1 = A2(:, :, 1);
  [amp_max, i_max] = max (amp1(:));
  [iy_max, ix_max] = ind2sub (size (amp1), i_max);
  ok = (abs (amp_max - h2.emax_db) < 1e-6) && (abs (x2(ix_max) - h2.emax_x_cm) < 1e-9) ...
       && (abs (y2(iy_max) - h2.emax_y_cm) < 1e-9);
  report ("P2 Emax vs header", ok, sprintf ("%.4f dB @ (%.2f, %.2f) cm", amp_max, x2(ix_max), y2(iy_max)));

  ok = (max (abs (P2(:))) <= 180 + 1e-6) && (ndims (A1) == 2) && isequal (A1, A2(:, :, 1)) ...
       && isequal (P1, P2(:, :, 1)) && (h1.roll_deg == 90);
  report ("P1 == roll-90 step of P2", ok, "single-step file stays 2-D");
else
  printf ("  SKIP  .nfp files not found in this folder\n");
endif

## ------------------------------------------------------------------------
##  T2. 방향/부호/빔폭: 공간영역 적분으로 만든 근접장 -> nf2ff_transform
##      균일 96 mm 정사각 개구: HPBW = 0.886*lambda/D = 7.21 deg
## ------------------------------------------------------------------------
printf ("\nT2 direction / sign / beamwidth (Rayleigh-Sommerfeld synthetic NF)\n");
D  = 0.096;                             # 개구 크기 [m]
z0 = 0.06;                              # 프로브 거리 [m]
x  = (-31:31) * 0.0048;                 # 63 x 63, 스텝 4.8 mm (실측과 동일)
y  = x;

E_nf0 = synth_nf_rs (x, y, z0, k, D, 0.0024, 0);
[E_ff0, kx0, ky0, th0, ph0] = nf2ff_transform (E_nf0, x, y, z0, frequency, 4);
[e0, h0] = get_pattern_cuts (E_ff0, th0, 60);

hpbw_ref = rad2deg (2 * asin (0.4430 * wavelength / D));
report ("HPBW phi=0 (7.2 deg)", abs (e0.hpbw - hpbw_ref) < 0.3, sprintf ("%.2f deg (ref %.2f)", e0.hpbw, hpbw_ref));
report ("HPBW phi=90 (7.2 deg)", abs (h0.hpbw - hpbw_ref) < 0.3, sprintf ("%.2f deg (ref %.2f)", h0.hpbw, hpbw_ref));
report ("peak at boresight", abs (e0.peak_theta) < 0.7 && abs (h0.peak_theta) < 0.7, ...
        sprintf ("%.2f / %.2f deg", e0.peak_theta, h0.peak_theta));

## 주빔(-15 dB 이내) 형상: 해석 스펙트럼 |sinc(kx*D/2)| 와 비교
cy = floor (numel (ky0) / 2) + 1;
row_db = 20 * log10 (abs (E_ff0(cy, :)) / max (abs (E_ff0(cy, :))));
ana_db = 20 * log10 (abs (sinc_u (kx0 * D / 2)));
sel = ana_db > -15;
report ("main-lobe shape (<0.5 dB)", max (abs (row_db(sel) - ana_db(sel))) < 0.5, ...
        sprintf ("max dev %.2f dB", max (abs (row_db(sel) - ana_db(sel)))));

## +10 deg 틸트: 피크가 +10 deg 에 나와야 한다 (부호 확인)
E_nf10 = synth_nf_rs (x, y, z0, k, D, 0.0024, 10);
[E_ff10, ~, ~, th10] = nf2ff_transform (E_nf10, x, y, z0, frequency, 4);
[e10, h10] = get_pattern_cuts (E_ff10, th10, 60);
report ("+10 deg tilt peak", abs (e10.peak_theta - 10) < 0.7, sprintf ("%.2f deg (expect +10)", e10.peak_theta));

## ------------------------------------------------------------------------
##  T3. 짝수/홀수 크기: 패딩 1배(63점, 홀수)와 4배(252점, 짝수)
## ------------------------------------------------------------------------
printf ("\nT3 odd / even grid size\n");
[E_ff1, kx1, ~, th1] = nf2ff_transform (E_nf0, x, y, z0, frequency, 1);
[e1, ~] = get_pattern_cuts (E_ff1, th1, 60);
ok = (kx1(floor (numel (kx1) / 2) + 1) == 0) && (kx0(floor (numel (kx0) / 2) + 1) == 0);
report ("zero frequency at center", ok, sprintf ("N = %d and %d", numel (kx1), numel (kx0)));
report ("odd N peak / HPBW", abs (e1.peak_theta) < 2.7 && abs (e1.hpbw - hpbw_ref) < 1.0, ...
        sprintf ("peak %.2f deg, HPBW %.2f deg", e1.peak_theta, e1.hpbw));

## ------------------------------------------------------------------------
##  T4. 프로브 개구 스펙트럼 / 결합식 (두 가지 경로)
## ------------------------------------------------------------------------
printf ("\nT4 probe aperture spectrum and coupling\n");
probe_w = 4.318e-3;                     # 헤더 값: 폭(좁은 변)
probe_h = 8.636e-3;                     # 헤더 값: 높이(넓은 변)
a = probe_h;
b = probe_w;

kv = linspace (-1.2 * k, 1.2 * k, 121);       # 가시영역을 포함하는 격자 (0 포함)
[Kx, Ky] = meshgrid (kv, kv);
kt  = sqrt (Kx.^2 + Ky.^2);
vis = kt < 0.98 * k;                          # 가시영역 가장자리 근처는 제외
kz  = sqrt (max (k^2 - kt.^2, 0));
cos_t = kz / k;
phi_t = atan2 (Ky, Kx);

[Fe, Ft] = probe_factors_numeric (kv, a, b);
G1 = Ft * Fe.';                         # E//X 프로브: G1(ky_i, kx_j) = Ft(ky_i) * Fe(kx_j)
G2 = Fe * Ft.';                         # E//Y 프로브: G2(ky_i, kx_j) = Fe(ky_i) * Ft(kx_j)

## (a) 해석식 G 검증: 수치 적분 G 를 스펙트럼으로 넣으면 P1 = P2 = 1 이 되어야 한다
nanmask = ones (size (Kx));
nanmask(! vis) = NaN;
[Et, Ep] = vector_far_field (G1 .* nanmask, G2 .* nanmask, kv, kv, frequency, probe_w, probe_h);
Et_ref = cos_t .* (cos (phi_t) + sin (phi_t)) / k;
Ep_ref = (-sin (phi_t) + cos (phi_t)) / k;
err_t = max (abs (Et(vis) - Et_ref(vis))) / max (abs (Et_ref(vis)));
err_p = max (abs (Ep(vis) - Ep_ref(vis))) / max (abs (Ep_ref(vis)));
err = max (err_t, err_p);
report ("analytic G vs numeric", err < 1e-5, sprintf ("max rel err %.1e", err));

## (b) 결합식: 텐서 경로 (U = G/kz*[...]) 와 원거리장 기저 경로 (theta, phi 내적)
Tx = (1 + 0.3j) * exp (-(Kx.^2 + 2 * Ky.^2) / (0.4 * k)^2);
Ty = (0.2 - 0.1j) * exp (-(2 * Kx.^2 + Ky.^2) / (0.5 * k)^2 + 1j * Kx / k);

UA1 = G1 ./ kz .* ((k^2 - Ky.^2) .* Tx + Kx .* Ky .* Ty);
UA2 = G2 ./ kz .* (Kx .* Ky .* Tx + (k^2 - Kx.^2) .* Ty);

Eth = Tx .* cos (phi_t) + Ty .* sin (phi_t);
Eph = cos_t .* (-Tx .* sin (phi_t) + Ty .* cos (phi_t));
UB1 = k * G1 ./ cos_t .* (Eth .* cos (phi_t) - cos_t .* Eph .* sin (phi_t));
UB2 = k * G2 ./ cos_t .* (Eth .* sin (phi_t) + cos_t .* Eph .* cos (phi_t));

err1 = max (abs (UA1(vis) - UB1(vis))) / max (abs (UA1(vis)));
err2 = max (abs (UA2(vis) - UB2(vis))) / max (abs (UA2(vis)));
err = max (err1, err2);
report ("two coupling routes agree", err < 1e-10, sprintf ("max rel diff %.1e", err));

## (c) 결합 결과를 vector_far_field 로 되돌리면 원래의 theta, phi 성분이 나와야 한다
[Et, Ep] = vector_far_field (UA1 .* nanmask, UA2 .* nanmask, kv, kv, frequency, probe_w, probe_h);
err_t = max (abs (Et(vis) - Eth(vis))) / max (abs (Eth(vis)));
err_p = max (abs (Ep(vis) - Eph(vis))) / max (abs (Eph(vis)));
err = max (err_t, err_p);
report ("inversion recovers E_theta/E_phi", err < 1e-5, sprintf ("max rel err %.1e", err));

## ------------------------------------------------------------------------
##  T5. Ludwig-3 주평면 값: Tx = Ty = 1 (45 deg 선형)
##      phi=0 : E_co = Tx, E_cross = Ty*cos(theta)    phi=90 : E_co = Tx*cos(theta), E_cross = Ty
## ------------------------------------------------------------------------
printf ("\nT5 Ludwig-3 principal planes\n");
Tx = ones (size (Kx));
Ty = ones (size (Kx));
U1 = G1 ./ kz .* ((k^2 - Ky.^2) .* Tx + Kx .* Ky .* Ty);
U2 = G2 ./ kz .* (Kx .* Ky .* Tx + (k^2 - Kx.^2) .* Ty);
[~, ~, Eco, Ecx] = vector_far_field (U1 .* nanmask, U2 .* nanmask, kv, kv, frequency, probe_w, probe_h);

jc = (numel (kv) + 1) / 2;              # kx = 0, ky = 0 인덱스
row_vis = vis(jc, :);                   # phi = 0 (ky = 0 행)
col_vis = vis(:, jc);                   # phi = 90 (kx = 0 열)
err0 = max (max (abs (abs (Eco(jc, row_vis)) - 1)), ...
            max (abs (abs (Ecx(jc, row_vis)) - cos_t(jc, row_vis))));
err9 = max (max (abs (abs (Eco(col_vis, jc)) - cos_t(col_vis, jc))), ...
            max (abs (abs (Ecx(col_vis, jc)) - 1)));
report ("phi=0 plane", err0 < 1e-5, sprintf ("max abs err %.1e", err0));
report ("phi=90 plane", err9 < 1e-5, sprintf ("max abs err %.1e", err9));

## ------------------------------------------------------------------------
##  T6. 컷 추출: 부호 있는 theta, 가시영역만, 대칭
## ------------------------------------------------------------------------
printf ("\nT6 pattern cuts\n");
N = 101;
kq = linspace (-1.3 * k, 1.3 * k, N);
[Qx, Qy] = meshgrid (kq, kq);
qt = sqrt (Qx.^2 + Qy.^2);
th_q = NaN (size (qt));
th_q(qt < k) = rad2deg (asin (qt(qt < k) / k));
E_q = exp (-(Qx.^2 + 2 * Qy.^2) / (0.3 * k)^2);        # 좌우/상하 대칭 입력
E_q(qt >= k) = NaN;

max_theta = 60;
[eq, hq] = get_pattern_cuts (E_q, th_q, max_theta);
ok = all (diff (eq.theta) > 0) && all (diff (hq.theta) > 0) ...
     && (max (abs (eq.theta)) <= max_theta) && (max (abs (hq.theta)) <= max_theta) ...
     && ! any (isnan (eq.pattern_db)) && ! any (isnan (hq.pattern_db));
report ("monotonic, in range, no NaN", ok, sprintf ("%d / %d points", numel (eq.theta), numel (hq.theta)));
report ("negative theta present", min (eq.theta) < -50 && min (hq.theta) < -50, ...
        sprintf ("min %.1f / %.1f deg", min (eq.theta), min (hq.theta)));
sym = max (abs (eq.pattern_db - flipud (eq.pattern_db)));
report ("symmetric input -> symmetric cut", sym < 1e-9, sprintf ("max asym %.1e dB", sym));

## ------------------------------------------------------------------------
##  요약
## ------------------------------------------------------------------------
printf ("\n");
if (n_fail == 0)
  printf ("All tests passed.\n");
else
  printf ("%d test(s) FAILED.\n", n_fail);
endif
