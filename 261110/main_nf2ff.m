## ========================================================================
##  평면 근접장(Planar Near-Field) -> 원거리장(Far-Field) 변환
##  GNU Octave 전용, 벡터 변환 (직교 편파 2개) + 프로브 보정
##
##  필요 파일: parse_nfd_file.m, nf2ff_transform.m, vector_far_field.m,
##             get_pattern_cuts.m, plot_results.m  (같은 폴더)
##  입력 파일: Roll 스텝 2개(H-pol Roll 각도, 그에 직교한 Roll)가 들어 있는 .nfp
## ========================================================================
clear; clc; close all;

## ========================================================================
##  1. 측정 파일 파싱
## ========================================================================
filename = "Temp_01_01_P2.nfp";       # 실제 파일명으로 변경

printf ("============================================================\n");
printf (" Planar NF2FF (vector, probe-corrected)\n");
printf ("============================================================\n");

[header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename);

c = 299792458;                         # 광속 [m/s]
frequency_hz = header.frequency_ghz * 1e9;
wavelength = c / frequency_hz;

## 좌표 변환 (cm -> m)
x_m = x_coords * 1e-2;
y_m = y_coords * 1e-2;
z0  = header.probe_distance_cm * 1e-2;          # 프로브 거리 [m]

## 스캔 영역과 유효 각도: theta = atan ((L - D) / (2 d))  (L: 스캔 길이, D: AUT 크기, d: 프로브 거리)
Lx = x_m(end) - x_m(1);
Ly = y_m(end) - y_m(1);
valid_angle = rad2deg (min (atan ((Lx - header.aut_width_cm * 1e-2) / (2 * z0)), ...
                            atan ((Ly - header.aut_height_cm * 1e-2) / (2 * z0))));

pol_names = {"HP", "VP", "LHCP", "RHCP"};
printf (" File        : %s\n", filename);
printf (" Frequency   : %.3f GHz (lambda = %.2f mm)\n", header.frequency_ghz, wavelength * 1e3);
printf (" Probe dist. : %.2f cm (%.2f lambda)\n", header.probe_distance_cm, z0 / wavelength);
printf (" Probe       : %.3f x %.3f mm (W x H), H-pol roll = %g deg\n", ...
        header.probe_width_cm * 10, header.probe_height_cm * 10, header.hpol_roll_deg);
printf (" Scan        : %d x %d pts, step %.2f cm (%.3f lambda)\n", ...
        numel (x_m), numel (y_m), x_coords(2) - x_coords(1), (x_m(2) - x_m(1)) / wavelength);
printf (" AUT         : %.1f x %.1f cm, main pol = %s\n", ...
        header.aut_width_cm, header.aut_height_cm, pol_names{header.aut_main_pol + 1});
printf (" Valid angle : +/-%.1f deg\n", valid_angle);

## ========================================================================
##  2. 복소 전기장 생성
## ========================================================================
## 프로브 E//X = 헤더의 H-pol Roll 각도 스텝, 프로브 E//Y = 그 외 Roll 스텝
## (두 스텝의 대응이 반대라면 이 두 줄의 비교 방향을 바꾼다)
idx_x = find (header.roll_deg == header.hpol_roll_deg, 1);
idx_y = find (header.roll_deg != header.hpol_roll_deg, 1);
if (isempty (idx_x) || isempty (idx_y))
  error ("main_nf2ff: file needs two roll steps (H-pol roll = %g deg and another one)", ...
         header.hpol_roll_deg);
endif
printf (" Roll map    : E//X = roll %g deg, E//Y = roll %g deg\n", ...
        header.roll_deg(idx_x), header.roll_deg(idx_y));

## dB -> 선형 (20*log10 기준), deg -> rad
E_nf   = 10 .^ (amplitude_data(:, :, idx_x) / 20) .* exp (1j * deg2rad (phase_data(:, :, idx_x)));
E_nf_y = 10 .^ (amplitude_data(:, :, idx_y) / 20) .* exp (1j * deg2rad (phase_data(:, :, idx_y)));

## 근접장 피크와 가장자리 절단 레벨 (피크 대비)
edge_mask = false (size (E_nf));
edge_mask([1, end], :) = true;
edge_mask(:, [1, end]) = true;

peak_x_db = 20 * log10 (max (abs (E_nf(:))));
peak_y_db = 20 * log10 (max (abs (E_nf_y(:))));
edge_x_db = 20 * log10 (abs (E_nf(edge_mask))) - peak_x_db;
edge_y_db = 20 * log10 (abs (E_nf_y(edge_mask))) - peak_y_db;

printf (" NF peak     : E//X %.2f dB, E//Y %.2f dB (header Emax %.2f dB)\n", ...
        peak_x_db, peak_y_db, header.emax_db);
printf (" NF edge     : E//X max %.1f / mean %.1f dB, E//Y max %.1f / mean %.1f dB (rel. to peak)\n", ...
        max (edge_x_db), mean (edge_x_db), max (edge_y_db), mean (edge_y_db));

## ========================================================================
##  3. 근접장 -> 평면파 스펙트럼 -> 프로브 보정 -> 벡터 원거리장
## ========================================================================
zero_padding_factor = 4;

[E_ff, kx, ky, theta, phi] = nf2ff_transform (E_nf, x_m, y_m, z0, frequency_hz, zero_padding_factor);
E_ff_y = nf2ff_transform (E_nf_y, x_m, y_m, z0, frequency_hz, zero_padding_factor);

[E_theta, E_phi, E_co, E_cross] = vector_far_field (E_ff, E_ff_y, kx, ky, frequency_hz, ...
                                                    header.probe_width_cm * 1e-2, ...
                                                    header.probe_height_cm * 1e-2);

## ========================================================================
##  4. 패턴 컷 추출 (공편파 피크 기준으로 정규화)
## ========================================================================
max_theta = 60;                        # 최대 표시 각도 [deg]

ref_max = max (abs (E_co(theta <= max_theta)));

[e_plane,    h_plane]    = get_pattern_cuts (E_co,    theta, max_theta, ref_max);
[e_plane_cx, h_plane_cx] = get_pattern_cuts (E_cross, theta, max_theta, ref_max);

## ========================================================================
##  5. 결과 시각화
## ========================================================================
dynamic_range = 40;                    # 동적 범위 [dB]

plot_results (E_nf, E_nf_y, E_co, x_m, y_m, kx, ky, theta, ...
              e_plane, h_plane, e_plane_cx, h_plane_cx, frequency_hz, max_theta, dynamic_range);

## ========================================================================
##  6. 주요 결과 출력
## ========================================================================
co_abs = abs (E_co);
co_abs(! (theta <= max_theta)) = NaN;
[~, i_pk] = max (co_abs(:));

printf ("------------------------------------------------------------\n");
printf (" Far-field co-pol (Ludwig-3, x-pol ref.), display +/-%g deg\n", max_theta);
printf ("   Peak          : theta = %.2f deg, phi = %.1f deg\n", theta(i_pk), phi(i_pk));
printf ("   phi=0  (XZ)   : peak %.2f deg, HPBW %.2f deg\n", e_plane.peak_theta, e_plane.hpbw);
printf ("   phi=90 (YZ)   : peak %.2f deg, HPBW %.2f deg\n", h_plane.peak_theta, h_plane.hpbw);
printf ("   Cross-pol max : phi=0 %.1f dB, phi=90 %.1f dB (rel. to co peak)\n", ...
        max (e_plane_cx.pattern_db), max (h_plane_cx.pattern_db));
printf ("============================================================\n");
printf (" Done. Figure saved: nf2ff_results.png\n");
printf ("============================================================\n");
